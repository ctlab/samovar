"""Flexible FASTA/FASTQ I/O: uncompressed or gzip, several extensions.

Hard-coded ``.fa`` / ``.fq`` suffixes live here so genome prep, database
builders, ISS, and annotator workflows can share the same lookup rules.
"""

from __future__ import annotations

from functools import lru_cache
import gzip
import os
import re
import shutil
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Iterable, Iterator, List, Mapping, Optional, Sequence, TextIO, Tuple, Union

PathLike = Union[str, os.PathLike]

NUCLEOTIDE_FASTA_EXTS = (".fasta", ".fna", ".fa", ".fsa", ".ffn")
PROTEIN_FASTA_EXTS = (".faa", ".faa.gz")
GFF_EXTS = (".gff", ".gff3", ".gtf")
FASTQ_EXTS = (".fastq", ".fq")
COMPRESSION_EXTS = (".gz",)

# ISS writes ``prefix_R1.fastq``; Illumina/CASAVA often uses ``prefix_1.fastq``.
# Longer ``_R1`` / ``_R2`` suffixes MUST come first: ``foo_R1.fastq`` also ends
# with ``_1.fastq``.
FASTQ_R1_SUFFIXES = (
    "_R1.fastq.gz",
    "_R1.fq.gz",
    "_R1.fastq",
    "_R1.fq",
    "_1.fastq.gz",
    "_1.fq.gz",
    "_1.fastq",
    "_1.fq",
)
FASTQ_R2_SUFFIXES = (
    "_R2.fastq.gz",
    "_R2.fq.gz",
    "_R2.fastq",
    "_R2.fq",
    "_2.fastq.gz",
    "_2.fq.gz",
    "_2.fastq",
    "_2.fq",
)

# Bare FASTQ names are single-end; explicit mate suffixes take precedence.
FASTQ_SE_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq")

PROCESSED_FASTA_EXTS = (
    ".fa.gz",
    ".fa",
    "-processed.fasta.gz",
    "-processed.fna.gz",
    "-processed.fa.gz",
    "-processed.fasta",
    "-processed.fna",
    "-processed.fa",
)


def as_path(path: PathLike) -> Path:
    return Path(path)


def is_gzip_path(path: PathLike) -> bool:
    name = as_path(path).name.lower()
    return name.endswith(".gz") or name.endswith(".bgz") or name.endswith(".gzip")


def is_gzip_file(path: PathLike) -> bool:
    """True when the path looks gzipped or the file starts with gzip magic."""
    target = as_path(path)
    if is_gzip_path(target):
        return True
    try:
        with open(target, "rb") as raw:
            return raw.read(2) == b"\x1f\x8b"
    except OSError:
        return False


def strip_compression_suffix(name: str) -> str:
    lower = name.lower()
    for ext in (".gz", ".bgz", ".gzip", ".bz2", ".xz"):
        if lower.endswith(ext):
            return name[: -len(ext)]
    return name


def sequence_stem(path: PathLike) -> str:
    """Filename without compression or sequence-format suffix.

    ``123.fna.gz`` → ``123``; ``562-processed.fasta.gz`` → ``562-processed``.
    """
    name = strip_compression_suffix(as_path(path).name)
    lower = name.lower()
    for ext in NUCLEOTIDE_FASTA_EXTS + (".faa", ".frn") + FASTQ_EXTS + GFF_EXTS:
        if lower.endswith(ext):
            return name[: -len(ext)]
    return Path(name).stem


def taxid_from_fasta_name(path: PathLike) -> Optional[str]:
    """Numeric taxid or assembly accession from a processed/raw FASTA name."""
    name = strip_compression_suffix(as_path(path).name)
    lower = name.lower()
    for marker in ("-processed.fasta", "-processed.fna", "-processed.fa"):
        if lower.endswith(marker):
            stem = name[: -len(marker)]
            return stem or None
    stem = sequence_stem(path)
    return stem or None


def is_fasta_name(name: str, *, protein: bool = True, nucleotide: bool = True) -> bool:
    base = strip_compression_suffix(name).lower()
    if nucleotide and any(base.endswith(ext) for ext in NUCLEOTIDE_FASTA_EXTS + (".frn",)):
        return True
    if protein and base.endswith(".faa"):
        return True
    return False


def is_fastq_name(name: str) -> bool:
    base = strip_compression_suffix(name).lower()
    return any(base.endswith(ext) for ext in FASTQ_EXTS)


def is_gff_name(name: str) -> bool:
    base = strip_compression_suffix(name).lower()
    return any(base.endswith(ext) for ext in GFF_EXTS)


def open_text(path: PathLike, mode: str = "rt") -> TextIO:
    """Open a text file, using gzip when the path (or content) is compressed."""
    path = as_path(path)
    if "b" in mode:
        raise ValueError("open_text is for text modes only")
    gzipped = is_gzip_path(path)
    if not gzipped and "r" in mode:
        gzipped = is_gzip_file(path)
    if gzipped:
        return gzip.open(path, mode, encoding="utf-8", errors="replace")
    return open(path, mode, encoding="utf-8", errors="replace")


@contextmanager
def fasta_handle(path: PathLike, mode: str = "rt") -> Iterator[TextIO]:
    handle = open_text(path, mode)
    try:
        yield handle
    finally:
        handle.close()


def iter_seqio_fasta(path: PathLike):
    """Yield Biopython SeqRecords from an uncompressed or gzipped FASTA."""
    from Bio import SeqIO

    with fasta_handle(path) as handle:
        yield from SeqIO.parse(handle, "fasta")


def gzip_file(path: PathLike, *, remove_source: bool = True) -> Path:
    """Compress ``path`` to ``path.gz`` (no-op if already gzipped)."""
    src = as_path(path)
    if not src.exists():
        raise FileNotFoundError(src)
    if is_gzip_path(src):
        return src
    dest = Path(str(src) + ".gz")
    with atomic_genome_output(dest) as pending:
        with open(src, "rb") as fin, gzip.open(pending, "wb") as fout:
            shutil.copyfileobj(fin, fout)
    if remove_source:
        try:
            src.unlink()
        except OSError:
            pass
    return dest


def gunzip_file(path: PathLike, dest: Optional[PathLike] = None, *, remove_source: bool = False) -> Path:
    src = as_path(path)
    if not is_gzip_file(src):
        return src
    if dest is not None:
        out = as_path(dest)
    elif is_gzip_path(src):
        out = Path(strip_compression_suffix(str(src)))
    else:
        out = src
    out.parent.mkdir(parents=True, exist_ok=True)
    same = src.resolve() == out.resolve()
    write_to = Path(str(out) + ".ungz.tmp") if same else out
    with atomic_genome_output(write_to) as pending:
        with gzip.open(src, "rb") as fin, open(pending, "wb") as fout:
            shutil.copyfileobj(fin, fout)
    if same:
        write_to.replace(out)
    elif remove_source:
        try:
            src.unlink()
        except OSError:
            pass
    return out


def maybe_gzip(path: PathLike, enabled: bool = True) -> Path:
    src = as_path(path)
    if not enabled or not src.exists():
        return src
    return gzip_file(src)


def processed_genome_path(genome_dir: PathLike, taxid: str, gzip_genomes: bool = True) -> Path:
    ident = str(taxid).strip()
    suffix = ".fa.gz" if gzip_genomes else ".fa"
    return as_path(genome_dir) / f"{ident}{suffix}"


def find_existing_processed_genome(genome_dir: PathLike, taxid: str) -> Optional[Path]:
    ident = str(taxid).strip()
    directory = as_path(genome_dir)
    names = [ident]
    search_dirs = [directory, directory / "processed", directory / ".genomes" / "processed"]
    preferred = (
        ".fa.gz",
        "-processed.fasta.gz",
        "-processed.fna.gz",
        "-processed.fa.gz",
        "-processed.fasta",
        "-processed.fna",
        "-processed.fa",
        ".fa",
    )
    for folder in search_dirs:
        if not folder.is_dir() and folder != directory:
            continue
        for name in names:
            for ext in preferred:
                candidate = folder / f"{name}{ext}"
                if usable_genome_file(candidate):
                    return candidate
    return None


def genome_lookup_extensions() -> Tuple[str, ...]:
    """Prefer processed genomes, then gzipped raw, then uncompressed raw."""
    return PROCESSED_FASTA_EXTS + (
        ".fa.gz",
        ".fna.gz",
        ".fasta.gz",
        ".fsa.gz",
        ".fa",
        ".fna",
        ".fasta",
        ".fsa",
    )


def find_genome_file(genome_dir: PathLike, taxid: str) -> Optional[str]:
    ident = str(taxid).strip()
    found = find_existing_processed_genome(genome_dir, ident)
    if found is not None:
        return str(found)
    directory = as_path(genome_dir)
    for ext in genome_lookup_extensions():
        candidate = directory / f"{ident}{ext}"
        if candidate.exists():
            return str(candidate)
    return None


def list_fasta_files(
    directory: PathLike,
    *,
    nucleotide: bool = True,
    protein: bool = False,
) -> List[Path]:
    directory = as_path(directory)
    if not directory.is_dir():
        return []
    found: List[Path] = []
    for path in sorted(directory.iterdir()):
        if not path.is_file():
            continue
        if is_fasta_name(path.name, protein=protein, nucleotide=nucleotide):
            found.append(path)
    return found


def mate_suffixes(mate: str) -> Tuple[str, ...]:
    mate = mate.upper()
    if mate == "R1":
        return FASTQ_R1_SUFFIXES + FASTQ_SE_SUFFIXES
    if mate == "R2":
        return FASTQ_R2_SUFFIXES
    raise ValueError(f"mate must be R1 or R2, not {mate!r}")


def sample_name_from_r1(path: PathLike) -> str:
    name = as_path(path).name
    if name.endswith(FASTQ_R2_SUFFIXES):
        raise ValueError(f"Not a recognised R1 FASTQ name: {path}")
    for suffix in mate_suffixes("R1"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    raise ValueError(f"Not a recognised R1 FASTQ name: {path}")


def r2_for_r1(r1: PathLike) -> Path:
    path = as_path(r1)
    name = path.name
    for s1, s2 in zip(FASTQ_R1_SUFFIXES, FASTQ_R2_SUFFIXES):
        if name.endswith(s1):
            return path.with_name(name[: -len(s1)] + s2)
    if not name.endswith(FASTQ_R2_SUFFIXES):
        for suffix in FASTQ_SE_SUFFIXES:
            if name.endswith(suffix):
                return path.with_name(name[: -len(suffix)] + "_R2" + suffix)
    raise ValueError(f"Not a recognised R1 FASTQ name: {r1}")


def find_fastq_mate(directory: PathLike, sample: str, mate: str = "R1") -> Optional[Path]:
    directory = as_path(directory)
    candidates = [directory / f"{sample}{suffix}" for suffix in mate_suffixes(mate)]
    found = [path for path in candidates if path.is_file()]
    if len(found) > 1:
        raise ValueError(
            f"Multiple {mate} FASTQ files for sample {sample!r}: "
            + ", ".join(str(path) for path in found)
            + ". Use unique sample names."
        )
    return found[0] if found else None


# CAMISIM harvest writes ``{n}_{tech}_R1.fastq`` then copies to ``{n}_full_``.
# Annotators must only see the ISS-style ``*_full`` names.
_CAMISIM_TECH_TAIL = re.compile(
    r"_(illumina|bgi|mgi|ont|wgsim|nanosim3|art|sequence_type|read_type)$",
    re.IGNORECASE,
)
_CAMISIM_TECH_SAMPLE = re.compile(
    r"^(?P<n>\d+)_(illumina|bgi|mgi|ont|wgsim|nanosim3|art|sequence_type|read_type)$",
    re.IGNORECASE,
)
_FULL_SAMPLE = re.compile(r"^(?P<n>\d+)_full$", re.IGNORECASE)


def _drop_duplicate_camisim_tech_samples(samples: Sequence[str]) -> List[str]:
    stems = set(samples)
    full_ns = {m.group("n") for s in samples if (m := _FULL_SAMPLE.match(s))}
    out: List[str] = []
    for s in samples:
        m = _CAMISIM_TECH_SAMPLE.match(s)
        if m and m.group("n") in full_ns:
            continue
        tail = _CAMISIM_TECH_TAIL.search(s)
        if tail:
            parent = s[: tail.start()]
            if parent in stems or f"{parent}_full" in stems:
                continue
        out.append(s)
    return out


def list_fastq_samples(directory: PathLike, *, include_libraries: bool = False) -> List[str]:
    directory = as_path(directory)
    if not directory.is_dir():
        return []
    samples: List[str] = []
    seen = set()
    for path in sorted(directory.iterdir()):
        if not path.is_file():
            continue
        name = path.name
        if name.endswith(FASTQ_R2_SUFFIXES):
            continue
        for suffix in mate_suffixes("R1"):
            if name.endswith(suffix):
                sample = name[: -len(suffix)]
                if sample not in seen:
                    seen.add(sample)
                    samples.append(sample)
                break
    for sample in samples:
        for mate in ("R1", "R2"):
            find_fastq_mate(directory, sample, mate)
    return samples if include_libraries else _drop_duplicate_camisim_tech_samples(samples)


def list_r1_files(directory: PathLike, *, include_libraries: bool = False) -> List[Path]:
    directory = as_path(directory)
    files: List[Path] = []
    for sample in list_fastq_samples(directory, include_libraries=include_libraries):
        found = find_fastq_mate(directory, sample, "R1")
        if found is not None:
            files.append(found)
    return files


def fastq_pair_paths(prefix: PathLike, gzip_reads: bool = False) -> Tuple[str, str]:
    """Return ``{prefix}_R1.fastq[.gz]`` and R2 paths (not necessarily existing)."""
    prefix_s = str(prefix)
    ext = ".fastq.gz" if gzip_reads else ".fastq"
    return f"{prefix_s}_R1{ext}", f"{prefix_s}_R2{ext}"


def strip_mate_suffix(read_id: str) -> str:
    """Drop only a trailing ``/1`` or ``/2``. ``r/10`` stays ``r/10``."""
    token = str(read_id)
    if len(token) >= 2 and token[-2] == "/" and token[-1] in "12":
        return token[:-2]
    return token


def fastq_record_id(header: str) -> str:
    """Read id with only a trailing ``/1`` or ``/2`` mate suffix removed.

    ``r/10`` stays ``r/10``. A suffix in the middle of the token is not a mate mark.
    """
    token = str(header or "").strip()
    if token.startswith("@"):
        token = token[1:]
    token = token.split()[0] if token else ""
    if not token:
        raise ValueError(f"FASTQ record has an empty read id: {header!r}")
    return strip_mate_suffix(token)


def normalize_single_end_read_ids(directory: PathLike) -> List[Path]:
    """Strip one shared trailing ``/1`` or ``/2`` from single-end working copies.

    A file with an R2 mate is a pair and is left unchanged. A file that contains
    both ``/1`` and ``/2`` holds different reads and is left unchanged. ``r/10``
    is not a mate mark. A symlink is replaced by a new file; its target is not
    written. The ``taxid:`` token stays in the id.
    """
    directory = as_path(directory)
    if not directory.is_dir():
        return []
    written: List[Path] = []
    for path in list_r1_files(directory):
        sample = sample_name_from_r1(path)
        if find_fastq_mate(directory, sample, "R2") is not None:
            continue
        if _rewrite_uniform_mate_suffix(path):
            written.append(path)
    return written


def _record_id(header: str) -> str:
    token = header[1:] if header.startswith("@") else header
    return token.split()[0].strip()


def _header_without_mate_suffix(header: str) -> str:
    newline = "\n" if header.endswith("\n") else ""
    raw = header[:-1] if newline else header
    prefix = "@" if raw.startswith("@") else ""
    body = raw[1:] if prefix else raw
    token, sep, rest = body.partition(" ")
    return f"{prefix}{strip_mate_suffix(token)}{sep}{rest}{newline}"


def _has_uniform_mate_suffix(path: Path) -> bool:
    suffix = ""
    stripped = []
    for header, _, _, _ in iter_fastq_records(path):
        token = _record_id(header)
        mark = token[-2:] if len(token) >= 2 and token[-2] == "/" and token[-1] in "12" else ""
        if mark and suffix and mark != suffix:
            return False
        if mark:
            suffix = mark
        stripped.append(strip_mate_suffix(token))
    return bool(suffix) and len(set(stripped)) == len(stripped)


def _rewrite_uniform_mate_suffix(path: Path) -> bool:
    if not _has_uniform_mate_suffix(path):
        return False
    temp = path.with_name(path.name + ".se-id")
    with open_text(temp, "wt") as handle:
        for header, seq, plus, qual in iter_fastq_records(path):
            handle.write(_header_without_mate_suffix(header))
            handle.write(seq)
            handle.write(plus)
            handle.write(qual)
    temp.replace(path)
    return True


def iter_fastq_records(path: PathLike) -> Iterator[Tuple[str, str, str, str]]:
    """Yield ``(header, seq, plus, qual)`` lines, including their newlines.

    A blank line or a record cut off before the quality line is an error.
    """
    target = as_path(path)
    with open_text(target) as handle:
        line_no = 0
        while True:
            header = handle.readline()
            if not header:
                return
            line_no += 1
            if not header.strip():
                raise ValueError(f"Blank line in FASTQ {target} at line {line_no}")
            if not header.startswith("@"):
                raise ValueError(f"FASTQ record at {target}:{line_no} does not start with @")
            seq = handle.readline()
            plus = handle.readline()
            qual = handle.readline()
            line_no += 3
            if not (seq and plus and qual):
                raise ValueError(f"Truncated FASTQ record in {target} at line {line_no}")
            if not plus.startswith("+"):
                raise ValueError(f"FASTQ record at {target}:{line_no} is missing the + line")
            yield header, seq, plus, qual


def sorted_fastq_records(path: PathLike):
    """Stable fragment order used by sort_reads and validation of its working copies."""
    return sorted(((fastq_record_id(row[0]), *row) for row in iter_fastq_records(path)),
                  key=lambda row: row[0])


def _matches_working_copy(source: Path, existing: Path, single: bool) -> bool:
    from itertools import zip_longest
    from samovar.exec_control import redo_requested

    def matches(records):
        return all(a == b for a, b in zip_longest(records, iter_fastq_records(existing)))

    normalize = single and _has_uniform_mate_suffix(source)
    if normalize and matches((_header_without_mate_suffix(h), *rest)
                             for h, *rest in iter_fastq_records(source)):
        return True
    if not redo_requested() and not (existing.parent.parent / ".log/samovar.sh").is_file():
        return False
    rows = sorted_fastq_records(source)
    if matches(row[1:] for row in rows):
        return True
    return normalize and matches((_header_without_mate_suffix(h), *rest) for _, h, *rest in rows)


INTERLEAVED_GROUPS = ("illumina", "bgi", "mgi", "ont", "wgsim", "nanosim3", "art")


def normalize_interleaved_groups(raw: Any) -> List[str]:
    """Group tokens marked paired-in-one-file. Empty input is no groups."""
    if raw in (None, "", False):
        return []
    items = [raw] if isinstance(raw, str) else list(raw)
    parts = [part for item in items for part in str(item).replace(",", " ").split()]
    groups: List[str] = []
    known = set(INTERLEAVED_GROUPS)
    for item in parts:
        name = str(item).strip().lower()
        if not name or name in groups:
            continue
        if name not in known:
            raise ValueError(
                f"Unknown interleaved group {name!r}. "
                f"Use one of: {', '.join(INTERLEAVED_GROUPS)}"
            )
        groups.append(name)
    return groups


def _interleaved_mate(header: str) -> Optional[int]:
    """Read mate from /1 or /2 and CASAVA's whitespace-delimited field."""
    fields = header.strip().split()
    token = fields[0] if fields else ""
    suffix = int(token[-1]) if len(token) >= 2 and token[-2:] in ("/1", "/2") else None
    field = int(fields[1][0]) if len(fields) > 1 and re.match(r"^[12]:", fields[1]) else None
    if suffix is not None and field is not None and suffix != field:
        raise ValueError(f"Conflicting FASTQ mate markers in {header.strip()!r}")
    return suffix if suffix is not None else field


def _publish_interleaved_pairs(path: Path, directory: Path, sample: str) -> Tuple[Path, Path]:
    """Write R1/R2 beside ``path`` only after every record pair validates."""
    ext = ".fastq.gz" if path.name.endswith(".gz") else ".fastq"
    r1 = directory / f"{sample}_R1{ext}"
    r2 = directory / f"{sample}_R2{ext}"
    if r1.exists() or r2.exists():
        raise ValueError(f"Partial deinterleave for {path}: {r1.name} / {r2.name}")
    with tempfile.TemporaryDirectory(prefix=".deinterleave-", dir=directory) as tmp:
        left_path, right_path = Path(tmp) / r1.name, Path(tmp) / r2.name
        count = 0
        with open_text(left_path, "wt") as left, open_text(right_path, "wt") as right:
            records = iter_fastq_records(path)
            for first in records:
                second = next(records, None)
                if second is None:
                    raise ValueError(
                        f"Interleaved FASTQ {path} has an odd number of records; paired ends need a positive even count"
                    )
                count += 2
                a, b = first[0], second[0]
                a_id, b_id = fastq_record_id(a), fastq_record_id(b)
                a_mate, b_mate = _interleaved_mate(a), _interleaved_mate(b)
                if a_id != b_id or a_mate not in (None, 1) or b_mate not in (None, 2):
                    raise ValueError(
                        f"Interleaved FASTQ {path}: records {count - 1} and {count} "
                        f"are not mates in R1/R2 order: {a.strip()!r}, {b.strip()!r}"
                    )
                left.writelines(first)
                right.writelines(second)
        if not count:
            raise ValueError(f"Interleaved FASTQ {path} is empty; paired ends need a positive even count")
        left_path.replace(r1)
        right_path.replace(r2)
    _park_interleaved(path, directory)
    return r1, r2


def _unmarked_is_interleaved(path: Path, sample: str) -> bool:
    """True when an unpaired file is already paired mates.

    Explicit ``/1`` then ``/2`` is enough. Identical consecutive ids are enough
    only for a known technology suffix. A broken mate order is an error.
    Anything else stays single-end.
    """
    tail = _CAMISIM_TECH_TAIL.search(sample)
    group = tail.group(1).lower() if tail else ""
    named = group in set(INTERLEAVED_GROUPS)
    saw_one = saw_two = False
    count = 0
    records = iter_fastq_records(path)
    for first in records:
        second = next(records, None)
        count += 1
        if second is None:
            if saw_one and saw_two:
                raise ValueError(
                    f"Interleaved FASTQ {path} has an odd number of records; paired ends need a positive even count"
                )
            return False
        a_mate, b_mate = _interleaved_mate(first[0]), _interleaved_mate(second[0])
        saw_one = saw_one or a_mate == 1 or b_mate == 1
        saw_two = saw_two or a_mate == 2 or b_mate == 2
        a_id, b_id = fastq_record_id(first[0]), fastq_record_id(second[0])
        mates = a_id == b_id and a_mate in (None, 1) and b_mate in (None, 2)
        if not mates:
            if saw_one and saw_two:
                raise ValueError(
                    f"Interleaved FASTQ {path}: records are not mates in R1/R2 order: "
                    f"{first[0].strip()!r}, {second[0].strip()!r}"
                )
            return False
        if not (saw_one and saw_two) and not named:
            return False
    return count > 0 and (saw_one and saw_two or named)


def _library_scope(sample, library):
    """Injective scope for libraries whose names can contain our separators."""
    from urllib.parse import quote

    escape = lambda value: quote(str(value), safe="").replace("_", "%5F")
    return f"{escape(sample)}__{escape(library)}"


def validate_annotation_routing(routing):
    if not isinstance(routing or {}, dict):
        raise ValueError("routing must be a mapping of initial/regenerated stages")
    for stage, tools in (routing or {}).items():
        if stage not in {"initial", "regenerated"} or not isinstance(tools, dict):
            raise ValueError("routing stages must be initial or regenerated tool mappings")
        for name, route in tools.items():
            if not isinstance(route, dict) or set(route) != {"pool"} or route["pool"] != "pool":
                raise ValueError(f"routing {stage}/{name} requires pool: pool")


def configure_pool_groups(config, groups):
    """Derive the existing manifest pool column from explicit sample groups."""
    if groups is None:
        return
    if not isinstance(groups, dict):
        raise ValueError("pool_groups requires a mapping")
    if not config.reads_rows:
        if (Path(config.output_dir) / ".generate" / "generate.sh").is_file():
            return  # Generation runs before setup_reads; validate its manifest then.
        raise ValueError("pool_groups requires a reads manifest or a prepared generate")
    assignments = {}
    samples = {row["sample_id"] for row in config.reads_rows}
    for pool, members in groups.items():
        if not isinstance(members, list) or not members:
            raise ValueError(f"pool {pool!r} requires a nonempty list of sample IDs")
        for sample in map(str, members):
            if sample not in samples or sample in assignments:
                raise ValueError(f"unknown or repeated pool sample {sample!r}")
            assignments[sample] = str(pool)
    if set(assignments) != samples:
        raise ValueError("mixed pooled and unpooled samples are not supported")
    from samovar.config import write_reads_manifest

    config.reads_rows = [{**row, "pool": assignments[row["sample_id"]]} for row in config.reads_rows]
    target = Path(config.output_dir).resolve() / ".log" / "inputs" / "pooled_reads_manifest.tsv"
    config.reads_manifest = write_reads_manifest(str(target), config.reads_rows)


def validate_routing_resume(config):
    """Never reinterpret an existing CAT using a different pooling selection."""
    import yaml

    root = Path(config.output_dir)
    for stage, filename in (("initial", "config_init.yaml"), ("regenerated", "config_reannotate.yaml")):
        previous = root / ".log" / "configs" / filename
        if not previous.is_file():
            continue
        old = yaml.safe_load(previous.read_text()) or {}
        routing = config.routing or {}
        selected = routing.get(stage, routing.get('initial', {}) if stage == 'regenerated' else {})
        changed = (old.get("routing") or {}) != selected
        if stage == "initial" and "pool_groups" in old:
            changed = changed or old["pool_groups"] != config.pool_groups
        if changed and (any((root / f"{stage}_annotations").glob("*.csv")) or
                        any((root / f"{stage}_reports").glob("*.ingested"))):
            raise ValueError(f"{stage} routing changed after annotation; use a fresh run directory")


def stage_pool_groups(manifest, output_dir, groups):
    from types import SimpleNamespace
    from samovar.config import load_reads_manifest, record_reads_manifest

    config = SimpleNamespace(output_dir=output_dir, reads_rows=load_reads_manifest(manifest))
    configure_pool_groups(config, groups)
    record_reads_manifest(output_dir, config.reads_manifest, config.reads_rows)
    return stage_manifest_rows(config.reads_rows, Path(output_dir) / "initial")


def manifest_working_read(directory, row, mate):
    """Resolve a manifest library against its QC working FASTQ names."""
    scope = _library_scope(row['sample_id'], row['library_id'])
    path = find_fastq_mate(directory, scope, mate)
    if path is None:
        original = sample_name_from_r1(row['path']) if mate == 'R1' else _stem_before_r2(Path(row['path']).name)
        path = find_fastq_mate(directory, original, mate) if original else None
    return path


def annotation_pool_rows(config, run):
    """Plan compatible pooled inputs from the manifest and the QC working files."""
    route = (config.get("routing") or {}).get(run["run_name"])
    if route is None:
        route = (config.get("routing") or {}).get(run["type"])
    if route is None and run.get("output_level", "read") == "read" and run["type"] not in {"assembly", "assembly_profiling"}:
        route = (config.get("routing") or {}).get("annotator")
    manifest_annotations = bool(config.get('manifest_annotations') and Path(config.get('reads_manifest') or '').is_file())
    if not route and ((not config.get("routing") and not manifest_annotations) or run.get("output_level") == "profile"):
        return []
    if run.get("output_level") == "profile":
        raise ValueError("native profiler depooling is not supported")
    from samovar.config import load_reads_manifest

    if not config.get("reads_manifest"):
        raise ValueError("pooled annotation requires a stage-specific reads manifest")
    rows = load_reads_manifest(config["reads_manifest"])
    if not rows or (route and any(not row.get(route["pool"]) for row in rows)):
        raise ValueError("mixed pooled and unpooled reads cannot be routed")
    grouped = {}
    for row in rows:
        if row.get("hybrid", "").lower() == "na":
            continue
        stem = _library_scope(row['sample_id'], row['library_id'])
        mates = ("R1", "R2") if row["layout"] == "interleaved" else (row.get("mate") or "R1",)
        for mate in mates:
            path = manifest_working_read(config["r1_dir"], row, mate)
            if path is None:
                raise ValueError(f"QC working FASTQ is missing for {stem}/{mate}")
            layout = "pe" if row["layout"] == "interleaved" else row["layout"]
            pool = row[route["pool"]] if route else row["sample_id"]
            key = (pool, row["technology"], layout, _manifest_role(row))
            if run["type"] in {"assembly", "assembly_profiling"}:
                key = (pool,)
            grouped.setdefault(key, []).append({**row, "pool": pool, "path": str(path), "layout": layout, "mate": mate})
    if not grouped:
        raise ValueError("routing selected no input libraries")
    return [grouped[key] for key in sorted(grouped)]


def stage_manifest_rows(rows: Sequence[Mapping[str, str]], dest_dir: PathLike) -> List[Path]:
    """Stage manifest files by sample and library. The source name is not kept."""
    dest = as_path(dest_dir)
    dest.mkdir(parents=True, exist_ok=True)
    written: List[Path] = []
    for row in rows:
        src = Path(str(row["path"]))
        ext = ".fastq.gz" if src.name.endswith(".gz") else ".fastq"
        stem = _library_scope(row['sample_id'], row['library_id'])
        layout = str(row.get("layout") or "")
        if layout == "interleaved":
            staged = _link_staged_read(src, dest / f"{stem}{ext}")
            r1, r2 = dest / f'{stem}_R1{ext}', dest / f'{stem}_R2{ext}'
            if r1.is_file() and r2.is_file():
                _park_interleaved(staged, dest)
                written.extend((r1, r2))
                continue
            written.extend(_publish_interleaved_pairs(staged, dest, stem))
            continue
        if layout == "pe":
            name = f"{stem}_{row['mate']}{ext}"
        else:
            name = f"{stem}{ext}"
        target = dest / name
        if target.is_file() and not target.is_symlink() and _matches_working_copy(src, target, layout == 'se'):
            written.append(target)
            continue
        written.append(_link_staged_read(src, target))
    return written


def _link_staged_read(src: Path, dest: Path) -> Path:
    if dest.exists() or dest.is_symlink():
        if dest.resolve() == src.resolve():
            return dest
        raise ValueError(f"refusing to replace staged read {dest}")
    try:
        dest.symlink_to(src.resolve())
    except OSError:
        shutil.copy2(src, dest)
    return dest


def deinterleave_unmarked(directory: PathLike) -> List[Path]:
    """Split unpaired FASTQ that is already stored as paired mates."""
    directory = as_path(directory)
    if not directory.is_dir():
        return []
    written: List[Path] = []
    for path in sorted(directory.iterdir()):
        if not path.is_file() or not is_fastq_name(path.name):
            continue
        if path.name.endswith(FASTQ_R1_SUFFIXES + FASTQ_R2_SUFFIXES):
            continue
        sample = sample_name_from_r1(path)
        if find_fastq_mate(directory, sample, "R2") is not None:
            continue
        if not _unmarked_is_interleaved(path, sample):
            continue
        written.extend(_publish_interleaved_pairs(path, directory, sample))
    return written


def deinterleave_marked_groups(directory: PathLike, groups: Any) -> List[Path]:
    """Split interleaved FASTQ for the named groups into R1 and R2.

    The working copy is moved to ``.interleaved/`` and is not overwritten.
    Groups that already have an R2 mate are left paired. Other groups stay
    single-end. An empty file or an odd number of records is an error.
    """
    wanted = set(normalize_interleaved_groups(groups))
    directory = as_path(directory)
    if not wanted or not directory.is_dir():
        return []
    written: List[Path] = []
    matched = False
    for path in sorted(directory.iterdir()):
        if not path.is_file() or not is_fastq_name(path.name):
            continue
        if path.name.endswith(FASTQ_R2_SUFFIXES):
            continue
        sample = sample_name_from_r1(path)
        tail = _CAMISIM_TECH_TAIL.search(sample)
        group = tail.group(1).lower() if tail else ""
        if group not in wanted:
            continue
        matched = True
        if path.name.endswith(FASTQ_R1_SUFFIXES):
            if find_fastq_mate(directory, sample, "R2") is None:
                raise ValueError(f"Missing R2 mate for {path}")
            continue
        if find_fastq_mate(directory, sample, "R2") is not None:
            _park_interleaved(path, directory)
            continue
        written.extend(_publish_interleaved_pairs(path, directory, sample))
    if not matched:
        raise ValueError(
            f"No FASTQ sample matched interleaved group(s) {', '.join(sorted(wanted))} in {directory}; "
            "provide a working input name with a technology suffix such as _illumina"
        )
    return written


def _park_interleaved(path: Path, directory: Path) -> None:
    """Move a working interleaved copy aside. A repeat link is dropped."""
    aside = directory / ".interleaved"
    aside.mkdir(exist_ok=True)
    dest = aside / path.name
    if dest.exists():
        path.unlink()
        return
    path.rename(dest)


def validate_fastq_directory(directory: PathLike) -> None:
    """Read every FASTQ in ``directory``. A blank or truncated record raises."""
    directory = as_path(directory)
    if not directory.is_dir():
        return
    for path in sorted(directory.iterdir()):
        if path.is_file() and is_fastq_name(path.name):
            for _ in iter_fastq_records(path):
                pass


DEFAULT_MIN_FASTQ_BYTES = 1
DEFAULT_MIN_FASTQ_READS = 1


def fastq_has_reads(
    path: PathLike,
    *,
    min_bytes: Optional[int] = None,
    min_reads: Optional[int] = None,
) -> bool:
    """True when ``path`` is a FASTQ with enough bytes and complete records.

    Empty or 1-byte stubs (and gzip files that decompress to no records) fail.
    Tiny valid test records such as ``@a\\nA\\n+\\nI\\n`` still pass.
    """
    target = as_path(path)
    try:
        if not target.is_file():
            return False
        size = target.stat().st_size
    except OSError:
        return False
    if size <= 0:
        return False
    need_bytes = DEFAULT_MIN_FASTQ_BYTES if min_bytes is None else int(min_bytes)
    if need_bytes > 0 and size < need_bytes:
        return False
    need_reads = DEFAULT_MIN_FASTQ_READS if min_reads is None else int(min_reads)
    if need_reads <= 0:
        return True
    try:
        n = 0
        for _ in iter_fastq_records(target):
            n += 1
            if n >= need_reads:
                return True
    except (OSError, ValueError):
        return False
    return False


def require_generated_samples(directory: PathLike, samples: Sequence[str], annotator: str = "full") -> None:
    """Reject a successful simulation that left any requested sample empty."""
    if not samples:
        raise ValueError("No samples requested for read generation")
    empty = []
    for sample in samples:
        path = find_fastq_mate(directory, f"{sample}_{annotator}", "R1")
        if path is None or not fastq_has_reads(path):
            empty.append(str(sample))
    if empty:
        raise RuntimeError(
            f"Read generation produced empty sample(s) {', '.join(empty)} under {directory}. "
            "Increase --total_reads or check the simulator output."
        )


def has_r1_reads(
    directory: PathLike,
    *,
    min_bytes: Optional[int] = None,
    min_reads: Optional[int] = None,
) -> bool:
    """True when the directory has at least one R1 FASTQ with real records."""
    for r1 in list_r1_files(directory):
        if fastq_has_reads(r1, min_bytes=min_bytes, min_reads=min_reads):
            return True
    return False


def write_text_lines(path: PathLike, chunks: Iterable[str]) -> None:
    dest = as_path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open_text(dest, "wt") as handle:
        for chunk in chunks:
            handle.write(chunk)


def concat_fastq_files(sources: Sequence[PathLike], dest: PathLike) -> Path:
    dest_p = as_path(dest)
    dest_p.parent.mkdir(parents=True, exist_ok=True)
    with open_text(dest_p, "wt") as out:
        for src in sources:
            src_p = as_path(src)
            if not src_p.exists():
                continue
            with open_text(src_p) as handle:
                text = handle.read()
            if text.strip():
                out.write(text)
                if not text.endswith("\n"):
                    out.write("\n")
    return dest_p


def concat_r1_fastqs(directory: PathLike, dest: PathLike) -> Path:
    return concat_fastq_files(list_r1_files(directory), dest)


def _fastq_r2_name(name: str) -> bool:
    return any(name.endswith(suffix) for suffix in FASTQ_R2_SUFFIXES)


def _stem_before_r2(name: str) -> Optional[str]:
    for suffix in FASTQ_R2_SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return None


def single_end_sample_names(directory: PathLike) -> List[str]:
    """Sample stems in ``directory`` that have R1 and no non-empty R2."""
    directory = as_path(directory)
    names: List[str] = []
    for r1 in list_r1_files(directory):
        sample = sample_name_from_r1(r1)
        mate = find_fastq_mate(directory, sample, "R2")
        if mate is not None and mate.is_file() and mate.stat().st_size > 0:
            continue
        if sample not in names:
            names.append(sample)
    return names


def canonicalize_single_end_fastqs(directory: PathLike) -> dict[Path, Path]:
    """Use bare FASTQ names for generated unpaired libraries; preserve pairs."""
    renamed = {}
    for r1 in list_r1_files(directory, include_libraries=True):
        sample = sample_name_from_r1(r1)
        r2 = find_fastq_mate(directory, sample, "R2")
        if r2 is not None and r2.stat().st_size > 0:
            continue
        for suffix in FASTQ_R1_SUFFIXES:
            if r1.name.endswith(suffix):
                dest = r1.with_name(sample + suffix[suffix.index("."):])
                r1.rename(dest)
                renamed[r1] = dest
                break
        if r2 is not None:
            r2.unlink()
    return renamed


def drop_r2_if_source_single_end(output_dir: PathLike) -> List[Path]:
    """Delete regenerated R2 when the matching input sample was single-end.

    ISS and ONT simulators write ``*_R2.fastq`` even for an unpaired source.
    A present R2 file, including an empty one, makes later stages call the
    paired CLI. The surviving unpaired file uses a bare FASTQ name; its record
    count is the pair count the abundance table already uses.
    """
    dest = as_path(output_dir)
    if (dest / 'reads_manifest.tsv').is_file():
        return []  # The versioned per-library layout is authoritative.
    if not dest.is_dir():
        return []
    root = dest.resolve().parent
    source: Optional[Path] = None
    for name in ("initial_trimmed", "initial"):
        candidate = root / name
        if candidate.is_dir() and candidate.resolve() != dest.resolve() and list_r1_files(candidate):
            source = candidate
            break
    se_names = set(single_end_sample_names(source)) if source is not None else set()
    source_names = list_fastq_samples(source) if source is not None else []
    all_se = bool(se_names) and len(se_names) == len(source_names)
    removed: List[Path] = []
    for path in list(dest.iterdir()):
        if not path.is_file() or not _fastq_r2_name(path.name):
            continue
        stem = _stem_before_r2(path.name) or ""
        # A hybrid canonical R1 is SE, but its Illumina library is still paired.
        tail = _CAMISIM_TECH_TAIL.search(stem)
        if tail and tail.group(1).lower() in {"illumina", "art", "wgsim", "bgi", "mgi"}:
            base = stem[:tail.start()]
            if any(find_fastq_mate(dest, f"{base}_{tech}") for tech in ("ont", "nanosim3")):
                continue
        if all_se:
            drop = True
        else:
            hits = [
                sample
                for sample in source_names
                if stem == sample or stem.startswith(sample + "_")
            ]
            owner = max(hits, key=len) if hits else None
            drop = owner in se_names
        if not drop:
            continue
        try:
            path.unlink()
        except OSError:
            continue
        removed.append(path)
    canonicalize_single_end_fastqs(dest)
    return removed


def link_or_copy_reads(src_dir: PathLike, dst_dir: PathLike, *, validate_only: bool = False) -> int:
    """Validate sample identities, then symlink/copy pairs unless validate_only."""
    src = as_path(src_dir).resolve()
    dst = as_path(dst_dir).resolve()
    sources = list_r1_files(src, include_libraries=True)
    list_fastq_samples(dst)
    # External hybrids use the same canonical classifier input as generated hybrids.
    groups = {}
    for path in sources:
        sample = sample_name_from_r1(path)
        tail = _CAMISIM_TECH_TAIL.search(sample)
        if tail and tail.group(1).lower() not in {"sequence_type", "read_type"}:
            base = sample[:tail.start()]
            kind = "long" if tail.group(1).lower() in {"ont", "nanosim3"} else "short"
            groups.setdefault(base, {"short": [], "long": []})[kind].append(sample)
    hybrids = {}
    for base, libraries in groups.items():
        if not libraries["short"] or not libraries["long"]:
            continue
        if find_fastq_mate(src, base) or find_fastq_mate(src, base + "_full"):
            continue
        if any(len(names) != 1 for names in libraries.values()):
            raise ValueError(f"Ambiguous hybrid libraries for sample {base!r}")
        hybrids[base] = libraries["short"] + libraries["long"]
    import filecmp

    filecmp.clear_cache()  # Copies must be rechecked even if file timestamps did not change.
    transfers = []
    for r1 in sources:
        sample = sample_name_from_r1(r1)
        for mate in ("R1", "R2"):
            src_file = find_fastq_mate(src, sample, mate)
            existing = find_fastq_mate(dst, sample, mate)
            if src_file is not None and existing is not None:
                same = existing.name == src_file.name and (
                    existing.samefile(src_file) or (
                        not existing.is_symlink() and (
                            filecmp.cmp(existing, src_file, shallow=False)
                            or _matches_working_copy(
                                src_file, existing, mate == "R1" and find_fastq_mate(src, sample, "R2") is None
                            )
                        )
                    )
                )
                if not same:
                    raise ValueError(f"Sample name collision for {sample!r} ({mate}): {src_file} and {existing}")
            if src_file is not None:
                transfers.append(src_file)
    if validate_only:
        return 0
    dst.mkdir(parents=True, exist_ok=True)
    n = 0
    for src_file in transfers:
        target = dst / src_file.name
        if target.exists() or target.is_symlink():
            continue
        try:
            target.symlink_to(src_file.resolve())
        except OSError:
            shutil.copy2(src_file, target)
        n += 1
    for base, libraries in hybrids.items():
        canonical = dst / f"{base}_full.fastq"
        if find_fastq_mate(dst, base + "_full"):
            continue
        parts = [
            path for sample in libraries for mate in ("R1", "R2")
            if (path := find_fastq_mate(dst, sample, mate)) is not None
        ]
        concat_fastq_files(parts, canonical)
        n += 1
    return n


@contextmanager
def uncompressed_fasta_for_tool(path: PathLike) -> Iterator[str]:
    """Yield a plain FASTA path; decompress to a temp file only when needed.

    ISS (and a few other CLIs) do not read ``.gz`` genomes. The original
    gzipped file is left in place.
    """
    src = as_path(path)
    if not is_gzip_path(src):
        yield str(src)
        return
    fd, tmp = tempfile.mkstemp(suffix=".fasta", prefix="samovar_ungz_")
    os.close(fd)
    tmp_path = Path(tmp)
    try:
        gunzip_file(src, tmp_path, remove_source=False)
        yield str(tmp_path)
    finally:
        try:
            tmp_path.unlink()
        except OSError:
            pass


def sibling_candidates(path: PathLike, taxid: str, suffixes: Sequence[str]) -> List[Path]:
    """Candidate sibling files for a genome (plain and gzipped suffixes)."""
    p = as_path(path)
    parent = p.parent
    stem = sequence_stem(p)
    names = []
    for suffix in suffixes:
        names.extend(
            [
                parent / f"{taxid}{suffix}",
                parent / f"{taxid}{suffix}.gz" if not suffix.endswith(".gz") else parent / f"{taxid}{suffix}",
                parent / f"{stem}{suffix}",
                parent / f"{stem}{suffix}.gz" if not suffix.endswith(".gz") else parent / f"{stem}{suffix}",
            ]
        )
    # Also try replacing the current extension.
    uncompressed = Path(strip_compression_suffix(str(p)))
    for suffix in suffixes:
        names.append(uncompressed.with_suffix(suffix if suffix.startswith(".") else f".{suffix}"))
        if not suffix.endswith(".gz"):
            names.append(Path(str(uncompressed.with_suffix(suffix)) + ".gz"))
    seen = set()
    ordered: List[Path] = []
    for cand in names:
        key = str(cand)
        if key in seen:
            continue
        seen.add(key)
        ordered.append(cand)
    return ordered


_SHORT_ROLES = {"illumina", "bgi", "mgi", "art", "wgsim", "short:pe", "short:se"}
_LONG_ROLES = {"ont", "pacbio", "nanosim", "nanosim3", "long:ont", "long:pacbio"}


def _manifest_role(row: Mapping) -> str:
    hybrid = str(row.get("hybrid") or "").strip().lower()
    if hybrid in {"", "na", "1", "selected"}:
        return str(row.get("technology") or "").strip().lower()
    return hybrid


def _anchor_manifest_rows(manifest: Path, anchor: Path) -> list:
    """Resolve a copied manifest whose relative paths are not beside the copy."""
    import csv

    target = anchor.resolve()
    with manifest.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    root = None
    for row in rows:
        raw = Path((row.get("path") or "").strip())
        if raw.parts and target.parts[-len(raw.parts):] == raw.parts:
            root = Path(*target.parts[: -len(raw.parts)])
            break
    if root is None:
        return []
    located = []
    for row in rows:
        raw = Path((row.get("path") or "").strip())
        found = raw if raw.is_absolute() else root / raw
        if not found.is_file():
            raise ValueError(f"reads manifest file not found: {found}")
        copied = {key: (value or "").strip() for key, value in row.items()}
        copied["path"] = str(found.resolve())
        located.append(copied)
    return located


def _manifest_table(r1: Path) -> Optional[list]:
    """Every manifest row, or None when this run has no manifest."""
    run = r1.parent.parent if r1.parent.name == "initial" else r1.parent
    manifest = next(
        (
            candidate
            for candidate in (run / "reads_manifest.tsv", run / ".log" / "reads_manifest.tsv")
            if candidate.is_file()
        ),
        None,
    )
    if manifest is None:
        return None
    from samovar.config import load_reads_manifest

    try:
        return load_reads_manifest(str(manifest))
    except ValueError as exc:
        if "file not found" not in str(exc):
            raise
        return _anchor_manifest_rows(manifest, r1)


def manifest_sample_rows(r1: Path) -> Optional[list]:
    """Rows for this file's sample, or None when no manifest names the file."""
    rows = _manifest_table(r1)
    if not rows:
        return None
    resolved = r1.resolve()
    sample = next(
        (row["sample_id"] for row in rows if Path(row["path"]).resolve() == resolved),
        "",
    )
    if not sample:
        return None
    chosen = [row for row in rows if row["sample_id"] == sample]
    pools = {str(row.get("pool") or "").strip() for row in chosen}
    if "" in pools and len(pools) > 1:
        raise ValueError("mixed pooled and unpooled reads cannot be routed")
    if any(str(row.get("hybrid") or "").strip() for row in chosen):
        chosen = [
            row
            for row in chosen
            if str(row.get("hybrid") or "").strip().lower() not in {"", "na"}
        ]
    return chosen


def _pool_members(r1: Path, chosen: list) -> Optional[list]:
    """Rows that share this sample's pool, or None when the sample is unpooled."""
    pool_ids = {str(row.get("pool") or "").strip() for row in chosen}
    pool_ids.discard("")
    if not pool_ids:
        return None
    if len(pool_ids) != 1:
        raise ValueError("a sample cannot belong to two pools")
    pool_id = next(iter(pool_ids))
    members = [
        row
        for row in (_manifest_table(r1) or [])
        if str(row.get("pool") or "").strip() == pool_id
    ]
    if any(str(row.get("hybrid") or "").strip() for row in members):
        members = [
            row
            for row in members
            if str(row.get("hybrid") or "").strip().lower() not in {"", "na"}
        ]
    return members


def _pooled_fastq(sources: list, dest: Path, mate: str) -> str:
    """Concatenate one mate and retain membership even for a single source."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    membership = dest.with_name(dest.name + ".membership.tsv")
    with dest.open("w", encoding="utf-8") as out, membership.open("w", encoding="utf-8") as table:
        table.write("pooled_read_id\tread_id\tsample_id\tlibrary_id\tsource\tmate\n")
        for row in sources:
            sample = row.get("sample_id") or ""
            library = row.get("library_id") or ""
            scope = _library_scope(sample, library)
            for header, seq, plus, qual in iter_fastq_records(row["path"]):
                text = header[1:].rstrip("\n")
                ident = text.split()[0]
                pooled = f"{scope}__{ident}"
                out.write(f"@{pooled}{text[len(ident):]}\n")
                out.write(seq)
                out.write(plus)
                out.write(qual)
                table.write(
                    f"{pooled}\t{ident}\t{sample}\t{library}\t{row['path']}\t{mate}\n"
                )
    return str(dest)


def _assemble_pool(anchor: Path, rows: list, *, folder=None):
    """One short pair and one long file for a single pool."""
    groups: dict = {}
    for row in rows:
        role = _manifest_role(row)
        if role not in _SHORT_ROLES and role not in _LONG_ROLES:
            raise ValueError(f"unknown hybrid role: {role}")
        layout = str(row.get("layout") or "").strip().lower()
        groups.setdefault((role, layout), []).append(row)
    shorts = [key for key in groups if key[0] in _SHORT_ROLES]
    longs = [key for key in groups if key[0] in _LONG_ROLES]
    if len(shorts) > 1 or len(longs) > 1:
        raise ValueError("Hybrid assembly requires one short-read and one ONT library")
    pool_id = str(rows[0].get("pool") or "").strip()
    if not pool_id or pool_id in {".", ".."} or "/" in pool_id or "\\" in pool_id:
        raise ValueError(f"pool id {pool_id!r} must be a single path segment")
    run = anchor.parent.parent if anchor.parent.name == "initial" else anchor.parent
    folder = Path(folder) if folder is not None else run / ".pools" / pool_id

    def mates(key):
        if key is None:
            return "", ""
        role, layout = key
        libs: dict = {}
        for row in groups[key]:
            libs.setdefault((row.get("sample_id") or "", row.get("library_id") or ""), []).append(row)
        r1_rows = []
        r2_rows = []
        for lib in sorted(libs):
            by_mate = {}
            for row in libs[lib]:
                by_mate[(row.get("mate") or "").strip() or "R1"] = row
            if "R1" not in by_mate:
                raise ValueError(f"pool library {lib[1]!r} has no R1")
            r1_rows.append(by_mate["R1"])
            if layout == "pe":
                if "R2" not in by_mate:
                    raise ValueError(f"pool library {lib[1]!r} has no R2")
                r2_rows.append(by_mate["R2"])
        stem = folder / f"{role}_{layout}"
        return (
            _pooled_fastq(r1_rows, stem.with_name(stem.name + "_R1.fastq"), "R1"),
            _pooled_fastq(r2_rows, stem.with_name(stem.name + "_R2.fastq"), "R2") if r2_rows else "",
        )

    short_r1, short_r2 = mates(shorts[0] if shorts else None)
    ont, _long_r2 = mates(longs[0] if longs else None)
    return short_r1, short_r2, ont, True


def assembly_pool_inputs(rows, folder):
    """Stage compatible pooled assembly inputs, retaining native library roles."""
    from samovar.config import write_reads_manifest

    short, mate, long, _ = _assemble_pool(Path(rows[0]["path"]), rows, folder=folder)
    library_rows = []
    for path, label, is_long in ((short, "R1", False), (mate, "R2", False), (long, "", True)):
        if path:
            template = next(row for row in rows if (_manifest_role(row) in _LONG_ROLES) == is_long)
            library_rows.append({**template, "path": path, "mate": label, "library_id": "long" if is_long else "short"})
    write_reads_manifest(str(Path(folder) / "reads_manifest.tsv"), [
        {**row, "sample_id": "pool", "pool": "", "hybrid": ""} for row in library_rows
    ])
    return short or long, mate, library_rows


@contextmanager
def assembly_read_libraries(r1: PathLike, r2: PathLike = "", *, pool: bool = False):
    """Yield (short R1, short R2, ONT, typed) without guessing lost pairing.

    Generated hybrids retain libraries beside the canonical classifier input.
    Older flattened inputs can only recover short reads as an unpaired library.
    Untagged inputs retain their caller's existing interpretation. A reads
    manifest selects libraries by technology and hybrid columns.
    """
    r1 = as_path(r1)
    chosen = manifest_sample_rows(r1)
    if chosen is not None:
        if pool:
            members = _pool_members(r1, chosen)
            if members is not None:
                yield _assemble_pool(r1, members)
                return
        shorts: dict = {}
        longs = []
        for row in chosen:
            role = _manifest_role(row)
            if role in _LONG_ROLES:
                longs.append(row["path"])
            elif role in _SHORT_ROLES:
                shorts.setdefault(row.get("library_id") or "", {})[row.get("mate") or "R1"] = row["path"]
            else:
                raise ValueError(f"unknown hybrid role: {role}")
        if len(shorts) > 1 or len(longs) > 1:
            raise ValueError("Hybrid assembly requires one short-read and one ONT library")
        mates = next(iter(shorts.values()), {})
        yield mates.get("R1", ""), mates.get("R2", ""), longs[0] if longs else "", True
        return
    try:
        stem = sample_name_from_r1(r1)
    except ValueError:
        stem = r1.stem
    bases = [stem]
    if stem.endswith("_full"):
        bases.append(stem[:-5])
    for base in bases:
        short = []
        long = []
        present = set()
        for tech in ("illumina", "art", "wgsim", "bgi", "mgi", "ont", "nanosim3"):
            path = find_fastq_mate(r1.parent, f"{base}_{tech}")
            kind = "long" if tech in {"ont", "nanosim3"} else "short"
            if path:
                present.add(kind)
                if path.stat().st_size:
                    (long if kind == "long" else short).append(path)
        # A lone alias is not enough to replace a potentially mixed canonical R1.
        if present != {"short", "long"}:
            continue
        if len(short) > 1 or len(long) > 1:
            raise ValueError("Hybrid assembly requires one short-read and one ONT library")
        mate = find_fastq_mate(r1.parent, sample_name_from_r1(short[0]), "R2") if short else None
        yield str(short[0]) if short else "", str(mate or ""), str(long[0]) if long else "", True
        return
    with tempfile.TemporaryDirectory(prefix="samovar_libraries_") as tmp:
        short_path = Path(tmp) / "short.fastq"
        long_path = Path(tmp) / "ont.fastq"
        tagged = untagged = 0
        with short_path.open("w") as sh, long_path.open("w") as lg:
            for path in (r1, as_path(r2) if r2 else None):
                if path is None or not path.is_file():
                    continue
                for record in iter_fastq_records(path):
                    match = re.search(r"(?:^|[|\s])read_type:([^|\s/]+)", record[0].lstrip("@"))
                    if not match:
                        untagged += 1
                        continue
                    tech = match.group(1).lower()
                    if tech not in {"illumina", "art", "wgsim", "bgi", "mgi", "ont", "nanosim", "nanosim3"}:
                        raise ValueError(f"Unsupported assembly read_type: {tech}")
                    tagged += 1
                    (lg if tech in {"ont", "nanosim", "nanosim3"} else sh).writelines(record)
        if tagged and untagged:
            raise ValueError("Cannot assemble a mixture of tagged and untagged read types")
        if not tagged:
            yield str(r1), str(r2 or ""), "", False
        elif long_path.stat().st_size:
            yield str(short_path) if short_path.stat().st_size else "", "", str(long_path), True
        else:
            # Pure short reads retain their original pairing.
            yield str(r1), str(r2 or ""), "", True


@contextmanager
def atomic_genome_output(destination):
    """Serialize writers and publish only closed output; retain interrupted staging."""
    import fcntl
    import logging

    dest = Path(destination)
    dest.parent.mkdir(parents=True, exist_ok=True)
    pending = dest.with_name("." + dest.name + ".pending" + (".gz" if str(dest).endswith(".gz") else ""))
    locks = dest.parent / ".locks"
    locks.mkdir(exist_ok=True)
    with (locks / dest.name).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if pending.exists():
            logging.getLogger(__name__).warning("Retrying interrupted genome write: %s", dest)
        yield pending
        pending.replace(dest)


def usable_genome_file(path):
    """Validate cached FASTA/gzip once per file identity; never reuse broken data."""
    import logging

    path = Path(path)
    try:
        st = path.stat()
        valid = _valid_genome_content(str(path), st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    except OSError:
        return False
    if not valid:
        logging.getLogger(__name__).warning("Ignoring damaged/empty genome %s; will retry download", path)
    return valid


@lru_cache(maxsize=4096)
def _valid_genome_content(path, inode, size, mtime, ctime):
    import zlib

    try:
        with open_text(path) as handle:
            first = next((line for line in handle if line.strip()), "")
            if not first.startswith(">"):
                return False
            bases = False
            for line in handle:
                if line.strip() and not line.startswith(">"):
                    bases = True
            return bases
    except (OSError, EOFError, UnicodeError, zlib.error):
        return False


def _header_taxid(header: str) -> str:
    match = re.search(r"taxid[:|]([0-9]+)", header, flags=re.IGNORECASE)
    return match.group(1) if match else ""


def _plain_fastq(path: Path):
    """Return a seekable FASTQ. A gzip source is streamed to a temp file."""
    if not is_gzip_file(path):
        return path, None
    import tempfile

    handle = tempfile.NamedTemporaryFile(prefix="samovar-fastq-", suffix=".fastq", delete=False)
    handle.close()
    dest = Path(handle.name)
    with gzip.open(path, "rb") as src, dest.open("wb") as out:
        shutil.copyfileobj(src, out)
    return dest, dest


def _index_fastq(path: Path):
    """Byte offsets and source ids. Record bodies stay on disk."""
    import array

    plain, temporary = _plain_fastq(path)
    offsets = array.array("Q")
    ids: List[str] = []
    seen = set()
    try:
        with plain.open("rb") as handle:
            while True:
                offset = handle.tell()
                header = handle.readline()
                if not header:
                    break
                seq = handle.readline()
                plus = handle.readline()
                qual = handle.readline()
                if not header.startswith(b"@") or not seq or not plus or not qual or not plus.startswith(b"+"):
                    raise ValueError(f"invalid FASTQ record in {path}")
                if len(seq.strip()) != len(qual.strip()):
                    raise ValueError(f"FASTQ sequence and quality differ in length in {path}")
                try:
                    ident = fastq_record_id(header.decode())
                except ValueError as exc:
                    raise ValueError(f"invalid FASTQ record in {path}") from exc
                if ident in seen:
                    raise ValueError(
                        f"duplicate source read id {ident} in {path}; the output mapping would be ambiguous"
                    )
                seen.add(ident)
                offsets.append(offset)
                ids.append(ident)
    except Exception:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
        raise
    if not offsets:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
        raise ValueError(f"empty FASTQ input: {path}")
    return plain, temporary, offsets, ids


def _record_at(plain: Path, offset: int):
    with plain.open("rb") as handle:
        handle.seek(offset)
        header = handle.readline()
        seq = handle.readline()
        plus = handle.readline()
        qual = handle.readline()
    return header, seq, plus, qual


def _truth_by_id(path: Optional[PathLike]) -> dict:
    if not path:
        return {}
    from samovar.ground_truth import iter_truth_pairs

    found = {}
    for seq, tax in iter_truth_pairs(path):
        seq = strip_mate_suffix(seq)
        if seq in found and found[seq] != tax:
            raise ValueError(f"ambiguous truth for read id {seq}")
        found[seq] = tax
    return found


def _scan_bootstrap(src: PathLike, truth_table: Optional[PathLike] = None):
    src = as_path(src)
    truth = _truth_by_id(truth_table)
    samples = list_fastq_samples(src)
    if not samples:
        raise ValueError("empty FASTQ input; refusing to bootstrap")
    partitions = []
    try:
        for sample in samples:
            left = find_fastq_mate(src, sample, "R1")
            right = find_fastq_mate(src, sample, "R2")
            if left is None:
                raise ValueError(f"sample {sample} has no FASTQ")
            indexed_left = _index_fastq(left)
            try:
                indexed_right = _index_fastq(right) if right is not None else None
                if indexed_right is not None:
                    if len(indexed_left[3]) != len(indexed_right[3]):
                        raise ValueError(f"paired FASTQ files for {sample} have different record counts")
                    for one, two in zip(indexed_left[3], indexed_right[3]):
                        if one != two:
                            raise ValueError(f"paired FASTQ ids for {sample} do not match: {one} vs {two}")
            except Exception:
                if indexed_left[1] is not None:
                    indexed_left[1].unlink(missing_ok=True)
                raise
            partitions.append((sample, left, indexed_left, right, indexed_right))
    except Exception:
        for item in partitions:
            for indexed in (item[2], item[4]):
                if indexed is not None and indexed[1] is not None:
                    indexed[1].unlink(missing_ok=True)
        raise
    return truth, partitions


def assert_bootstrap_fastq(src: PathLike, truth_table: Optional[PathLike] = None) -> None:
    """Reject an unusable FASTQ directory before a package is created."""
    _, partitions = _scan_bootstrap(src, truth_table)
    for item in partitions:
        for indexed in (item[2], item[4]):
            if indexed is not None and indexed[1] is not None:
                indexed[1].unlink(missing_ok=True)


def bootstrap_fastq_directory(
    src: PathLike,
    dest: PathLike,
    *,
    seed: int,
    repeat_id: str,
    truth_table: Optional[PathLike] = None,
) -> dict:
    """Draw each sample with replacement, one index list per PE fragment.

    seqtk sample cannot draw with replacement. Output order is the draw order.
    ONT and other single-end partitions are drawn separately from paired files.
    """
    import numpy as np

    truth, partitions = _scan_bootstrap(src, truth_table)
    dest = as_path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    mapping = dest.parent / ".log" / "fastq_bootstrap.tsv"
    mapping.parent.mkdir(parents=True, exist_ok=True)
    truth_out = dest.parent / ".log" / "bootstrap_truth.tsv"
    rng = np.random.Generator(np.random.PCG64(int(seed)))
    counts = {}
    wrote_truth = False
    try:
        with mapping.open("w", encoding="utf-8") as mapped, truth_out.open("w", encoding="utf-8") as truth_handle:
            mapped.write("sample\tmate\tdraw\tsource_id\toutput_id\ttaxid\n")
            truth_handle.write("seq\ttaxid\n")
            for sample, left, indexed_left, right, indexed_right in partitions:
                count = len(indexed_left[3])
                draws = rng.integers(0, count, size=count)
                counts[sample] = int(count)
                mates = [(left, indexed_left, "R1")]
                if indexed_right is not None:
                    mates.append((right, indexed_right, "R2"))
                outputs = []
                for path, indexed, mate in mates:
                    plain = indexed[0]
                    name = path.name[:-3] if path.name.endswith(".gz") else path.name
                    out_path = dest / name
                    outputs.append(out_path)
                    with out_path.open("wb") as out:
                        for draw, choice in enumerate(draws):
                            choice = int(choice)
                            header, seq, plus, qual = _record_at(plain, int(indexed[2][choice]))
                            source_id = indexed[3][choice]
                            header_tax = _header_taxid(header.decode())
                            table_tax = truth.get(source_id, "")
                            if table_tax and header_tax and table_tax != header_tax:
                                raise ValueError(
                                    f"truth table taxid {table_tax} disagrees with header taxid {header_tax} for {source_id}"
                                )
                            tax = table_tax or header_tax
                            output_id = f"b{repeat_id}_{draw:06d}|library:{sample}|src:{source_id}"
                            if tax:
                                output_id = f"{output_id}|taxid:{tax}"
                            rest = header.decode().split(maxsplit=1)
                            suffix = (" " + rest[1].rstrip("\n")) if len(rest) > 1 else ""
                            out.write(f"@{output_id}{suffix}\n".encode())
                            out.write(seq)
                            out.write(plus)
                            out.write(qual)
                            mapped.write(
                                f"{sample}\t{mate}\t{draw}\t{source_id}\t{output_id}\t{tax}\n"
                            )
                            if tax and mate == "R1":
                                truth_handle.write(f"{output_id}\t{tax}\n")
                                wrote_truth = True
        if not wrote_truth:
            truth_out.unlink()
            truth_out = None
        link_or_copy_reads(dest, dest)
    finally:
        for item in partitions:
            for indexed in (item[2], item[4]):
                if indexed is not None and indexed[1] is not None:
                    indexed[1].unlink(missing_ok=True)
    return {
        "method": "index-with-replacement",
        "seed": int(seed),
        "n_source": counts,
        "mapping": ".log/fastq_bootstrap.tsv",
        "truth": ".log/bootstrap_truth.tsv" if wrote_truth else "",
    }


def publish_genome_file(source, destination, *, move=False):
    """Stage a complete hardlink/copy, including cross-filesystem moves."""
    src, dest = Path(source), Path(destination)
    with atomic_genome_output(dest) as pending:
        pending.unlink(missing_ok=True)
        try:
            os.link(src, pending)
        except OSError:
            shutil.copy2(src, pending)
    if move:
        src.unlink()
    return dest
