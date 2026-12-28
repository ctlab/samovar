"""Helpers for the C++ annotation sort-merge combiner."""

from __future__ import annotations

import csv
import errno
import fcntl
import gzip
import os
import shlex
import shutil
import subprocess
import tempfile
import time
from contextlib import contextmanager, ExitStack
from pathlib import Path
from typing import Iterator, Optional, Sequence

from samovar.parse_annotators import (
    DEFAULT_TAX_RANK,
    ensure_taxid_rank_map,
    canonical_taxid,
    taxid_value_columns,
)
from samovar.seqio import is_gzip_file


def repo_root() -> Path:
    from samovar.paths import repo_root as _root

    return _root()


def combine_binary() -> Path:
    return repo_root() / "bin" / "samovar_combine_annotations"


def _cxx() -> str:
    from samovar.paths import cxx_compiler

    found = cxx_compiler()
    if not found:
        raise FileNotFoundError(
            "No C++ compiler found (g++, c++, or clang++). "
            "Install a compiler or set CXX."
        )
    return found


def ensure_combine_binary() -> Path:
    """Verify the helper on this node; build if needed and a compiler is available."""
    from samovar.paths import cpp_binary_loadable, cxx_compiler

    binary = combine_binary()
    source = repo_root() / "src" / "cpp" / "combine_annotations.cpp"
    usable = cpp_binary_loadable(binary)
    stale = source.is_file() and binary.is_file() and source.stat().st_mtime > binary.stat().st_mtime
    # Copied source mtimes do not require a compiler on a worker with a usable helper.
    needs_build = not usable or (stale and cxx_compiler() is not None)
    if needs_build:
        if not source.is_file():
            raise RuntimeError(f"SAMOVAR annotation combiner {binary} is unavailable; source missing: {source}. Run ./install.sh in this checkout.")
        try:
            compiler = _cxx()
        except FileNotFoundError as exc:
            raise RuntimeError(
                f"SAMOVAR annotation combiner {binary} is missing or cannot load on this node. "
                "Build it with ./install.sh using a C++17 compiler (g++, c++, or clang++), "
                "or supply a compatible built helper and its shared libraries before annotation."
            ) from exc
        binary.parent.mkdir(parents=True, exist_ok=True)
        # Publish only a loadable helper; other workers may still use the old one.
        with tempfile.TemporaryDirectory(prefix="combine-build-", dir=binary.parent) as folder:
            built = Path(folder) / binary.name
            flags = shlex.split(os.environ.get("CXXFLAGS", "-O3 -std=c++17 -Wall -Wextra -Wno-unused-parameter"))
            subprocess.check_call(
                [compiler, *flags, "-o", str(built), str(source)]
            )
            if not cpp_binary_loadable(built):
                raise RuntimeError(f"SAMOVAR annotation combiner {binary} cannot load on this node after compilation; check its shared libraries.")
            os.replace(built, binary)
    return binary


def apply_rank_level_csv(path: str, level: str = DEFAULT_TAX_RANK, cache_path: str = None) -> None:
    """Rewrite a CSV copy's taxID columns using the cached rank map.

    Do not use this on combined annotation tables used for genome fetch.
    """
    src = Path(path)
    with src.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            return
        fieldnames = list(reader.fieldnames)
        tax_cols = taxid_value_columns(fieldnames)
        unique = set()
        for row in reader:
            for col in tax_cols:
                value = (row.get(col) or "").strip()
                if value:
                    unique.add(value)

    taxid_map = ensure_taxid_rank_map(unique, level, cache_path)

    scratch = src.parent / ".tmp"
    scratch.mkdir(parents=True, exist_ok=True)
    tmp = scratch / (src.name + ".tmp")
    with src.open(newline="") as fin, tmp.open("w", newline="") as fout:
        reader = csv.DictReader(fin)
        writer = csv.DictWriter(fout, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in reader:
            for col in tax_cols:
                value = row.get(col) or "0"
                key = canonical_taxid(value)
                row[col] = taxid_map.get(value, taxid_map.get(key, key))
            writer.writerow(row)
    tmp.replace(src)


def apply_species_level_csv(path: str, level: str = DEFAULT_TAX_RANK) -> None:
    """Backward-compatible alias for :func:`apply_rank_level_csv`."""
    apply_rank_level_csv(path, level=level)


@contextmanager
def _truth_table_for_cpp(truth_table: Optional[str]) -> Iterator[Optional[str]]:
    """Path the C++ combiner can read. Gzip is unpacked; the combiner does not."""
    if not truth_table:
        yield None
        return
    src = Path(truth_table)
    if not is_gzip_file(src):
        yield str(src)
        return
    tmp = tempfile.NamedTemporaryFile(prefix="samovar_truth_", suffix=".tsv", delete=False)
    tmp.close()
    path = Path(tmp.name)
    try:
        with gzip.open(src, "rt", encoding="utf-8", errors="replace") as inn, path.open(
            "w", encoding="utf-8"
        ) as out:
            while True:
                chunk = inn.read(1 << 20)
                if not chunk:
                    break
                out.write(chunk)
        yield str(path)
    finally:
        path.unlink(missing_ok=True)


def ambiguous_sample_run_stems(samples, run_names):
    """Pairs whose ``{sample}_{run}`` output stem is not unique.

    ``sample_one`` + ``kmcp`` and ``sample`` + ``one_kmcp`` write the same
    filename. The workflow must stop instead of assigning one sample.
    """
    owners = {}
    conflicts = []
    for sample in samples:
        for run in run_names:
            stem = f"{sample}_{run}"
            owner = (str(sample), str(run))
            previous = owners.get(stem)
            if previous and previous != owner:
                conflicts.append((stem, previous, owner))
            else:
                owners[stem] = owner
    return conflicts


def _mapped_batch_dir(input_dir: str):
    """Stage ``*.out`` under ``{sample}_bN`` when the workflow recorded the sample.

    Returns a temporary directory, or None when no sidecar is present and the
    combiner may keep its filename rule. A partial map is an error.
    """
    folder = Path(input_dir)
    outs = [path for path in folder.iterdir() if path.is_file() and path.name.endswith(".out")]
    recorded = [path for path in outs if Path(str(path) + ".sample").is_file()]
    if not recorded:
        return None
    missing = [path.name for path in outs if not Path(str(path) + ".sample").is_file()]
    if missing:
        raise ValueError(
            "Batch combine is missing sample ids for: "
            + ", ".join(sorted(missing))
            + ". The annotation workflow records them; the sample is not inferred from underscores."
        )
    staged = tempfile.TemporaryDirectory(prefix="samovar_batch_")
    root = Path(staged.name)
    for index, out in enumerate(sorted(outs, key=lambda path: path.name)):
        sample = Path(str(out) + ".sample").read_text(encoding="utf-8").strip()
        if not sample or any(char in sample for char in "/\\\n"):
            staged.cleanup()
            raise ValueError(f"Invalid sample id for {out.name}: {sample!r}")
        dot = out.name.find(".")
        if dot < 0:
            staged.cleanup()
            raise ValueError(f"Annotator output has no tool suffix: {out.name}")
        alias = root / f"{sample}_b{index}{out.name[dot:]}"
        try:
            os.link(out, alias)
        except OSError:
            shutil.copy2(out, alias)
    return staged


def combine_with_cpp(
    input_dir: str,
    output_dir: str,
    split_n: int,
    chunk_rows: int = 500000,
    truth_table: Optional[str] = None,
) -> None:
    binary = ensure_combine_binary()
    os.makedirs(output_dir, exist_ok=True)
    staged = _mapped_batch_dir(input_dir)
    source = staged.name if staged is not None else input_dir
    cmd = [
        str(binary),
        "-i",
        source,
        "-o",
        output_dir,
        "-s",
        str(split_n),
        "--chunk-rows",
        str(chunk_rows),
    ]
    try:
        with _routed_truth_table(output_dir, truth_table) as routed, _truth_table_for_cpp(routed) as table_path:
            if table_path:
                cmd.extend(["--truth-table", table_path])
            subprocess.check_call(cmd)
    finally:
        if staged is not None:
            staged.cleanup()
    publish_membership_columns(output_dir)


def sample_name_from(filename: str, split_n: int = 1) -> str:
    """Sample id from ``{sample}_{run}.{tool}.out``, matching the C++ combiner."""
    name = Path(filename).name
    last = name.rfind(".")
    prev = name.rfind(".", 0, last) if last > 0 else -1
    if prev > 0:
        stem = name[:prev]
        us = stem.rfind("_")
        if us > 0:
            return stem[:us]
        if stem:
            return stem
    parts = name.split("_")
    n = max(int(split_n), 1)
    if len(parts) < n:
        return name
    return "_".join(parts[:n])


def annotation_csv_path(annotation_dir: Path, sample: str) -> Path:
    return Path(annotation_dir) / f"{sample}.annotation.csv"


def _sidecar(csv_path: Path) -> Path:
    return Path(str(csv_path) + ".tools")


def _tool_already_ingested(csv_path: Path, filename: str) -> bool:
    side = _sidecar(csv_path)
    if not side.is_file():
        return False
    name = Path(filename).name
    for line in side.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.split("\t", 1)[0] == name:
            return True
    return False


def _has_data_lines(path: Path) -> bool:
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            text = line.strip()
            if text and not text.startswith("#"):
                return True
    return False


def _remove_scratch(path: Path) -> None:
    # NFS returns EBUSY while a just-closed sort file still has a silly rename.
    for _ in range(4):
        try:
            shutil.rmtree(path)
            return
        except OSError as err:
            if err.errno == errno.ENOENT:
                return
            if err.errno not in (errno.EBUSY, errno.ENOTEMPTY):
                raise
            time.sleep(0.25)
    # shortcut: leftover scratch after repeated EBUSY, delete when scratch usage grows
    shutil.rmtree(path, ignore_errors=True)


def _append_annotator(
    out_file: Path,
    csv_path: Path,
    *,
    truth_table: Optional[str] = None,
    chunk_rows: int = 500000,
) -> None:
    binary = ensure_combine_binary()
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(binary),
        "--add",
        str(out_file),
        "--name",
        out_file.name,
        "--out",
        str(csv_path),
        "--chunk-rows",
        str(chunk_rows),
    ]
    if csv_path.is_file():
        cmd.extend(["--base", str(csv_path)])
    # Per-sample locks do not protect other samples sharing this directory.
    # The native combiner already accepts a private sort/merge workspace.
    scratch_root = csv_path.parent / ".tmp"
    scratch_root.mkdir(parents=True, exist_ok=True)
    scratch = tempfile.mkdtemp(prefix="combine_", dir=scratch_root)
    try:
        cmd.extend(["--tmp", scratch])
        with _truth_table_for_cpp(truth_table) as table_path:
            if table_path:
                cmd.extend(["--truth-table", table_path])
            subprocess.check_call(cmd)
    finally:
        _remove_scratch(Path(scratch))


def _annotator_log_tail(out_file: Path, limit: int = 40) -> str:
    """Last lines of the Snakemake rule log next to a missing annotator file."""
    log = out_file.parent / "logs" / f"{out_file.stem}.log"
    if not log.is_file():
        return ""
    try:
        lines = log.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return ""
    tail = [line for line in lines[-limit:] if line.strip()]
    return "\n".join(tail)


def ingest_annotator(
    out_file: Path,
    annotation_dir: Path,
    sentinel: Path,
    *,
    split_n: int = 1,
    sample: Optional[str] = None,
    truth_table: Optional[str] = None,
    chunk_rows: int = 500000,
) -> Path:
    """Fold one per-read annotator file into the sample CSV, then drop that file.

    The sample CSV is replaced only after the combiner exits 0. A parse failure
    leaves both the CSV and the per-read file in place and does not write the sentinel.
    """
    out_file = Path(out_file)
    annotation_dir = Path(annotation_dir)
    sentinel = Path(sentinel)
    # The workflow knows the sample; guessing from the last underscore loses
    # its identity when a named tool itself contains underscores.
    sample = sample if sample is not None else sample_name_from(out_file.name, split_n)
    csv_path = annotation_csv_path(annotation_dir, sample)
    annotation_dir.mkdir(parents=True, exist_ok=True)
    sentinel.parent.mkdir(parents=True, exist_ok=True)
    lock_dir = annotation_dir / ".tmp" / "locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    # Keep the inode stable for waiting writers; cleanup runs after the stage.
    lock_path = lock_dir / f"{sample}.annotation.lock"
    with lock_path.open("a+") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        if not out_file.is_file():
            if _tool_already_ingested(csv_path, out_file.name):
                sentinel.write_text("ok\n", encoding="utf-8")
                return csv_path
            message = f"Annotator output is missing: {out_file}"
            tail = _annotator_log_tail(out_file)
            if tail:
                message = f"{message}\n{tail}"
            raise FileNotFoundError(message)
        if not _has_data_lines(out_file):
            sentinel.write_text("empty\n", encoding="utf-8")
            return csv_path
        if not csv_path.is_file():
            _restore_sample_csv(csv_path, sample)
        _append_annotator(
            out_file, csv_path, truth_table=truth_table, chunk_rows=chunk_rows
        )
        if not csv_path.is_file() or not _tool_already_ingested(csv_path, out_file.name):
            raise RuntimeError(f"Annotator {out_file.name} was not committed to {csv_path}")
        out_file.unlink()
        sentinel.write_text("ok\n", encoding="utf-8")
    return csv_path


def ingest_pooled_annotators(outputs, annotation_dir, sentinel, *, truth_table=None, require_complete=True, logical_name=None, reports_dir=None):
    """Split native per-read outputs before the ordinary incremental combiner.

    Only the read-ID field is inspected. Taxonomic, confidence and feature
    fields pass through unchanged to the existing parser.
    """
    from samovar.annotation_io import pool_membership
    from samovar.seqio import strip_mate_suffix, _truth_by_id

    annotation_dir = Path(annotation_dir)
    scratch_root = annotation_dir / ".tmp"
    scratch_root.mkdir(parents=True, exist_ok=True)
    members = [path for _, paths in outputs for path in paths]
    truth = _truth_by_id(truth_table)
    from samovar.ground_truth import truth_lookup

    lookup_truth = truth_lookup(truth.items())
    with tempfile.TemporaryDirectory(prefix="depool_", dir=scratch_root) as scratch, ExitStack() as streams:
        scratch = Path(scratch)
        with pool_membership(members, scratch) as db:
            db.execute("CREATE TABLE seen(seq TEXT PRIMARY KEY, record TEXT)")
            sample_ids = [sample for (sample,) in db.execute("SELECT DISTINCT sample FROM fragments")]
            for sample in sample_ids:
                if Path(sample).name != sample or sample in {".", ".."} or "\\" in sample:
                    raise ValueError(f"invalid membership sample {sample!r}")
            split_files = {}
            writers = {}
            def close_writers():
                for writer in writers.values():
                    writer.close()
                writers.clear()
            streams.callback(close_writers)
            schema = None
            for source, _ in outputs:
                source = Path(source)
                kind = source.name.split(".")[-2]
                if kind != Path(outputs[0][0]).name.split(".")[-2]:
                    raise ValueError("pooled outputs use different annotator formats")
                native = kind in {"kaiju", "kraken", "kraken2", "krakenuniq", "kraken1"}
                header = None
                seq_column = 1 if native else 0
                with source.open(encoding="utf-8") as handle:
                    for line in handle:
                        if not line.strip() or line.startswith("#"):
                            continue
                        fields = line.rstrip("\r\n").split("\t")
                        if not native and header is None:
                            aliases = {"seq", "read_id", "readid", "sequenceid", "anonymous_read_id"}
                            found = [i for i, field in enumerate(fields) if field.lower() in aliases]
                            header = line if found else ""
                            if schema is not None and schema != header:
                                raise ValueError("pooled outputs have different annotation columns")
                            schema = header
                            if found:
                                seq_column = found[0]
                                continue
                        if seq_column >= len(fields):
                            raise ValueError(f"malformed pooled annotator output: {source}")
                        seq = strip_mate_suffix(fields[seq_column])
                        owner = db.execute("SELECT sample FROM fragments WHERE seq=?", (seq,)).fetchone()
                        if owner is None:
                            raise ValueError(f"missing membership for annotator read {seq!r}")
                        fields[seq_column] = seq
                        record = "\t".join(fields)
                        previous = db.execute("SELECT record FROM seen WHERE seq=?", (seq,)).fetchone()
                        if previous:
                            if previous[0] != record:
                                raise ValueError(f"conflicting assignments for paired fragment {seq!r}; emit one fragment-level assignment")
                            continue
                        sample = owner[0]
                        dest = scratch / sample / source.name
                        # All compatible input groups of one run share one parser/schema.
                        dest = dest.with_name(logical_name or Path(outputs[0][0]).name)
                        key = sample
                        if key not in split_files:
                            dest.parent.mkdir(parents=True, exist_ok=True)
                            dest.write_text(header or "", encoding="utf-8")
                            split_files[key] = dest
                        if key not in writers:
                            if len(writers) >= 64:
                                writers.pop(next(iter(writers))).close()
                            writers[key] = split_files[key].open("a", encoding="utf-8")
                        writers[key].write(record + "\n")
                        db.execute("INSERT INTO seen VALUES(?,?)", (seq, record))
            streams.close()
            if not require_complete and schema:
                # Empty assembly results still declare their columns. Otherwise
                # tool indexes would change in samples where no MAG was found.
                for sample in sample_ids:
                    if sample not in split_files:
                        dest = scratch / sample / (logical_name or Path(outputs[0][0]).name)
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        dest.write_text(schema, encoding="utf-8")
                        split_files[sample] = dest
            missing = db.execute("SELECT seq FROM fragments WHERE seq NOT IN (SELECT seq FROM seen) LIMIT 1").fetchone()
            if missing and require_complete:
                raise ValueError(f"pooled annotator omitted fragment {missing[0]!r}")
            remapped = scratch / "truth.tsv"
            with remapped.open("w", encoding="utf-8") as out:
                out.write("seq\ttaxid\n")
                for seq, original in db.execute("SELECT seq,original FROM fragments"):
                    value = truth.get(seq, truth.get(original))
                    if value is None:
                        value = lookup_truth(original) or lookup_truth(seq)
                    if value is not None:
                        out.write(f"{seq}\t{value}\n")
            # Membership is a durable output needed after raw reports are ingested.
            provenance = annotation_dir / ".membership" / Path(sentinel).stem
            provenance.mkdir(parents=True, exist_ok=True)
            for index, path in enumerate(members):
                shutil.copyfile(path, provenance / f"{index}.tsv")
            for sample, path in sorted(split_files.items()):
                if reports_dir is not None:
                    dest = Path(reports_dir) / f"{sample}_{path.name}"
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(path, dest)
                    Path(str(dest) + ".sample").write_text(sample + "\n", encoding="utf-8")
                else:
                    ingest_annotator(path, annotation_dir, scratch / f"{sample}.done", sample=sample,
                                     truth_table=str(remapped) if truth else None)
    Path(sentinel).parent.mkdir(parents=True, exist_ok=True)
    Path(sentinel).write_text("ok\n", encoding="utf-8")


def publish_membership_columns(annotation_dir):
    """Keep reversible read/library identities in ordinary per-sample and CAT CSVs."""
    from samovar.annotation_io import pool_membership

    annotation_dir = Path(annotation_dir)
    members = sorted((annotation_dir / ".membership").glob("*/*.tsv"))
    if not members:
        return
    read_types = {}
    config_name = 'config_reannotate.yaml' if annotation_dir.name == 'regenerated_annotations' else 'config_init.yaml'
    config_path = annotation_dir.parent / ".log" / "configs" / config_name
    if config_path.is_file():
        import yaml
        from samovar.config import load_reads_manifest

        config = yaml.safe_load(config_path.read_text()) or {}
        if config.get("reads_manifest"):
            read_types = {(row["sample_id"], row["library_id"]): row["technology"].lower()
                          for row in load_reads_manifest(config["reads_manifest"])}
    with pool_membership(members, annotation_dir / ".tmp", repeated_tools=True) as db:
        for path in sorted(annotation_dir.glob("*.csv")):
            if path.name != "combined_annotation_table.csv" and not path.name.endswith(".annotation.csv"):
                continue
            with path.open(newline="", encoding="utf-8") as src:
                reader = csv.DictReader(src)
                if "seq" not in (reader.fieldnames or []):
                    continue
                columns = list(reader.fieldnames)
                columns += [name for name in ("library_id", "read_id") if name not in columns]
                target = annotation_dir / ".tmp" / (path.name + ".membership.tmp")
                with target.open("w", newline="", encoding="utf-8") as dest:
                    writer = csv.DictWriter(dest, fieldnames=columns, lineterminator="\n")
                    writer.writeheader()
                    for row in reader:
                        member = db.execute("SELECT sample,library,original FROM fragments WHERE seq=?", (row["seq"],)).fetchone()
                        if member:
                            if row.get("sample") and row["sample"] != member[0]:
                                raise ValueError(f"pooled sample identity changed for {row['seq']}")
                            row.update(library_id=member[1], read_id=member[2])
                            if (member[0], member[1]) in read_types:
                                row["read_type"] = read_types[(member[0], member[1])]
                        writer.writerow(row)
            target.replace(path)


@contextmanager
def _routed_truth_table(annotation_dir, truth_table):
    """External truth uses original IDs; pooled working copies use scoped IDs."""
    members = sorted((Path(annotation_dir) / ".membership").glob("*/*.tsv"))
    if not truth_table or not members:
        yield truth_table
        return
    from samovar.annotation_io import pool_membership
    from samovar.seqio import _truth_by_id

    truth = _truth_by_id(truth_table)
    from samovar.ground_truth import truth_lookup

    lookup_truth = truth_lookup(truth.items())
    scratch = Path(annotation_dir) / ".tmp"
    with tempfile.TemporaryDirectory(prefix="truth_", dir=scratch) as folder:
        target = Path(folder) / "truth.tsv"
        with pool_membership(members, scratch, repeated_tools=True) as db, target.open("w") as out:
            out.write("seq\ttaxid\n")
            for seq, taxid in truth.items():
                out.write(f"{seq}\t{taxid}\n")
            for seq, original in db.execute("SELECT seq,original FROM fragments"):
                if seq not in truth:
                    value = truth.get(original) or lookup_truth(original) or lookup_truth(seq)
                    if value:
                        out.write(f"{seq}\t{value}\n")
        yield str(target)


def _restore_sample_csv(csv_path: Path, sample: str) -> None:
    """Ask the combiner to rebuild one sample CSV from the combined table."""
    binary = ensure_combine_binary()
    proc = subprocess.run(
        [str(binary), "--restore", str(csv_path), "--sample", sample],
        check=False,
    )
    if proc.returncode == 0:
        return
    if proc.returncode == 3:
        raise RuntimeError(
            f"Cannot add a tool for {sample}: it is already in the combined "
            "table but its columns could not be restored"
        )
    raise subprocess.CalledProcessError(
        proc.returncode, [str(binary), "--restore", str(csv_path), "--sample", sample]
    )


def finalize_annotations(
    annotation_dir: Path,
    *,
    truth_table: Optional[str] = None,
    delete_parts: bool = True,
) -> Path:
    """Stream per-sample CSVs into ``combined_annotation_table.csv`` via the combiner."""
    annotation_dir = Path(annotation_dir)
    binary = ensure_combine_binary()
    cmd = [str(binary), "--finalize", str(annotation_dir)]
    if not delete_parts:
        cmd.append("--keep-parts")
    with _routed_truth_table(annotation_dir, truth_table) as routed, _truth_table_for_cpp(routed) as table_path:
        if table_path:
            cmd.extend(["--truth-table", table_path])
        subprocess.check_call(cmd)
    publish_membership_columns(annotation_dir)
    return annotation_dir / "combined_annotation_table.csv"


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse

    parser = argparse.ArgumentParser(prog="python -m samovar.combine_tables")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("preflight", help="Verify/build the native annotation combiner before classification")

    ingest = sub.add_parser("ingest")
    ingest.add_argument("--out", required=True)
    ingest.add_argument("--annotations", required=True)
    ingest.add_argument("--sentinel", required=True)
    ingest.add_argument("--split", type=int, default=1)
    ingest.add_argument("--sample", help="Explicit sample ID supplied by the workflow")
    ingest.add_argument("--truth-table", default="")
    ingest.add_argument("--chunk-rows", type=int, default=500000)

    final = sub.add_parser("finalize")
    final.add_argument("--annotations", required=True)
    final.add_argument("--truth-table", default="")
    final.add_argument("--keep-parts", action="store_true")

    args = parser.parse_args(argv)
    if args.cmd == "preflight":
        try:
            print(f"SAMOVAR annotation combiner ready: {ensure_combine_binary()}")
        except (OSError, RuntimeError, subprocess.CalledProcessError) as exc:
            parser.exit(1, f"SAMOVAR annotation combiner preflight failed: {exc}\n")
        return 0
    if args.cmd == "ingest" and not str(args.annotations).strip():
        parser.error("--annotations must be a directory")
    if args.cmd == "ingest":
        ingest_annotator(
            Path(args.out),
            Path(args.annotations),
            Path(args.sentinel),
            split_n=args.split,
            sample=args.sample,
            truth_table=args.truth_table or None,
            chunk_rows=args.chunk_rows,
        )
        return 0
    finalize_annotations(
        Path(args.annotations),
        truth_table=args.truth_table or None,
        delete_parts=not args.keep_parts,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
