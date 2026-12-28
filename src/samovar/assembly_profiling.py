"""Assembly-based annotation: nested contracts plus a composite annotator.

Outer CLI matches ``annotator`` (``-i/-I/-d/-o/-t`` → headered TSV with
``seq``, ``taxID``, and Feature ``MAG_ID``). Inner stages are importable
groups (assembler, gene_caller, binner, binner_qc, binner_combine,
mag_taxonomy, aligner, mag_quantifier, taxon_quantifier, read_assigner).
"""

from __future__ import annotations

import argparse
import csv
import logging
import os
import shlex
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from samovar.main_config import imported_flags_for_names, iter_tools
from samovar.paths import command_argv, load_config, resolve_executable
from samovar.seqio import assembly_read_libraries

MAG_SUFFIXES = (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz")
BINARY_NAMES = {
    "megahit": "megahit",
    "spades": "spades.py",
    "flye": "flye",
    "metaflye": "flye",
    "meta-flye": "flye",
    "minimap2": "minimap2",
    "samtools": "samtools",
    "coverm": "coverm",
    "checkm2": "checkm2",
    "gtdbtk": "gtdbtk",
    "prodigal": "prodigal",
    "dastool": "DAS_Tool",
    "DAS_Tool": "DAS_Tool",
    "anvio": "anvi-gen-contigs-database",
    "anvi-gen-contigs-database": "anvi-gen-contigs-database",
    "anvi-profile": "anvi-profile",
    "anvi-merge": "anvi-merge",
    "anvi-cluster-contigs": "anvi-cluster-contigs",
    "anvi-summarize": "anvi-summarize",
    "metabat2": "metabat2",
}
STAGE_NAMES = (
    "assembler",
    "gene_caller",
    "binner",
    "binner_qc",
    "binner_combine",
    "mag_taxonomy",
    "aligner",
    "mag_quantifier",
    "taxon_quantifier",
    "read_assigner",
    "annotator",
)


def as_path(value: Any) -> Path:
    return Path(str(value)).expanduser()


def _resolved_executable(token: str, tool_key: str) -> str:
    """Absolute executable from config, or empty when the token was not resolved."""
    resolved = command_argv(resolve_executable(token, tool_key=tool_key) or "")
    first = resolved[0] if resolved else ""
    if not first:
        return ""
    path = Path(first).expanduser()
    try:
        if path.is_file() and os.access(path, os.X_OK):
            return str(path.resolve())
    except OSError:
        return ""
    return ""


def which_tool(name: str, default: str = "") -> str:
    binary = BINARY_NAMES.get(name, name)
    raw = default or binary
    # resolve_executable returns the original token when nothing matches, so each
    # key has to be checked on its own. anvio stores anvi-gen-contigs-database;
    # dastool stores DAS_Tool.
    keys = [name, binary, raw]
    if str(binary).startswith("anvi-"):
        keys.append("anvio")
    if binary == "DAS_Tool":
        keys.append("dastool")
    seen = set()
    for key in keys:
        if not key or key in seen:
            continue
        seen.add(key)
        hit = _resolved_executable(binary, key)
        if not hit:
            continue
        if key in {"anvio", "dastool"} and Path(hit).name != binary:
            continue
        return hit
    from samovar.paths import sidecar_envs_dir

    envs = sidecar_envs_dir()
    candidates = []
    if envs.is_dir():
        candidates.extend(envs.glob(f"*/bin/{binary}"))
    for folder in (
        name,
        Path(binary).name.split("-")[0],
        "anvio",
        "dastool",
        "gtdbtk",
        "checkm2",
        "minimap2",
        "megahit",
        "flye",
        "prodigal",
    ):
        candidates.append(envs / folder / "bin" / binary)
    for cand in candidates:
        if cand.is_file() and os.access(cand, os.X_OK):
            return str(cand)
    found = shutil.which(binary) or shutil.which(name) or shutil.which(raw)
    if found:
        return found
    raise FileNotFoundError(
        f"{name} is not installed. Import it with samovar tools import "
        f"or ./install.sh {name}"
    )


def gtdbtk_db_ready(path: str) -> bool:
    """True when GTDB-Tk data is extracted (not only a download directory)."""
    root = as_path(path)
    if not root.is_dir():
        return False
    if (root / "metadata").is_dir() or (root / "taxonomy").is_dir():
        return True
    if (root / "tigrfam").is_dir() or (root / "hmm_metadata").is_dir():
        return True
    return False


def gtdbtk_data_path(explicit: str = "") -> str:
    if explicit and gtdbtk_db_ready(explicit):
        return str(as_path(explicit))
    env = os.environ.get("GTDBTK_DATA_PATH", "").strip()
    if env and gtdbtk_db_ready(env):
        return env
    for shared in (
        Path("/mnt/tank/scratch/partition-metagenomics/databases/GTDB"),
        Path("/mnt/tank/scratch/partition-metagenomics/databases/gtdbtk"),
    ):
        if gtdbtk_db_ready(str(shared)):
            return str(shared)
    return explicit or env


def assembly_slot_extra(
    *,
    assembler: str = "",
    gene_caller: str = "",
    binners: Optional[Sequence[str]] = None,
    binner_qc: str = "",
    binner_combine: str = "",
    mag_taxonomy: str = "",
    aligner: str = "",
    mag_quantifier: str = "",
    mag_mode: str = "",
    mag_homology="tetra", mag_min_ani=None, mag_min_af=None,
) -> str:
    parts: List[str] = []
    if assembler:
        parts.extend(["--assembler", str(assembler)])
    if gene_caller:
        parts.extend(["--gene-caller", str(gene_caller)])
    for name in binners or []:
        if name:
            parts.extend(["--binner", str(name)])
    if binner_qc:
        parts.extend(["--binner-qc", str(binner_qc)])
    if binner_combine:
        parts.extend(["--binner-combine", str(binner_combine)])
    if mag_taxonomy:
        parts.extend(["--mag-taxonomy", str(mag_taxonomy)])
    if aligner:
        parts.extend(["--aligner", str(aligner)])
    if mag_quantifier:
        parts.extend(["--mag-quantifier", str(mag_quantifier)])
    if mag_mode:
        parts.extend(["--mag-mode", str(mag_mode)])
    from samovar.MAG.ani import validate_backend
    validate_backend(mag_homology, mag_min_ani, mag_min_af, mag_mode or "homology")
    if mag_homology == "skani":
        parts.extend(["--mag-homology", "skani", "--mag-min-ani", str(float(mag_min_ani)),
                      "--mag-min-af", str(float(mag_min_af))])
    return " ".join(parts)


def parse_slot_extra(extra: str) -> Dict[str, Any]:
    tokens = str(extra or "").split()
    out: Dict[str, Any] = {"binners": []}
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        nxt = tokens[i + 1] if i + 1 < len(tokens) else ""
        if tok == "--assembler" and nxt:
            out["assembler"] = nxt
            i += 2
            continue
        if tok in {"--gene-caller", "--gene_caller", "--gene-annotation"} and nxt:
            out["gene_caller"] = nxt
            i += 2
            continue
        if tok == "--binner" and nxt:
            out["binners"].append(nxt)
            i += 2
            continue
        if tok == "--binner-qc" and nxt:
            out["binner_qc"] = nxt
            i += 2
            continue
        if tok == "--binner-combine" and nxt:
            out["binner_combine"] = nxt
            i += 2
            continue
        if tok == "--mag-taxonomy" and nxt:
            out["mag_taxonomy"] = nxt
            i += 2
            continue
        if tok == "--aligner" and nxt:
            out["aligner"] = nxt
            i += 2
            continue
        if tok == "--mag-quantifier" and nxt:
            out["mag_quantifier"] = nxt
            i += 2
            continue
        if tok in {"--taxon-quantifier", "--taxon_quantifier"} and nxt:
            out["taxon_quantifier"] = nxt
            i += 2
            continue
        if tok in {"--read-assigner", "--read_assigner"} and nxt:
            out["read_assigner"] = nxt
            i += 2
            continue
        if tok in {"--mag-homology", "--mag-min-ani", "--mag-min-af"} and nxt:
            out[tok[2:].replace("-", "_")] = nxt if tok == "--mag-homology" else float(nxt)
            i += 2
            continue
        if tok in {"--mag-mode", "--mag_mode"} and nxt:
            out["mag_mode"] = nxt
            i += 2
            continue
        if tok in {"--keep-candidate-vector", "--keep_candidate_vector"}:
            out["keep_candidate_vector"] = True
            i += 1
            continue
        i += 1
    return out


def _run(cmd: Sequence[str], **kwargs: Any) -> None:
    env = dict(kwargs.pop("env", None) or os.environ)
    env.setdefault("PYTHONNOUSERSITE", "1")
    executable = Path(str(cmd[0]))
    if executable.is_absolute():
        env["PATH"] = str(executable.parent) + os.pathsep + env.get("PATH", "")
    subprocess.check_call([str(c) for c in cmd], env=env, **kwargs)


def _anvio_env() -> Dict[str, str]:
    env = os.environ.copy()
    env.setdefault("PYTHONNOUSERSITE", "1")
    try:
        bin_dir = str(Path(which_tool("anvi-profile")).parent)
        env["PATH"] = bin_dir + os.pathsep + env.get("PATH", "")
    except FileNotFoundError:
        pass
    return env


def _is_mag_fasta(path: Path) -> bool:
    name = path.name.lower()
    return any(name.endswith(suf) for suf in MAG_SUFFIXES)


def _fasta_has_records(path: Path) -> bool:
    """True when the FASTA has a header and at least one sequence base.

    A header with an empty sequence is not a MAG. GTDB-Tk divides by genome
    length, and minimap2 writes ``LN:0``, which samtools sort rejects.
    """
    src = as_path(path)
    if not src.is_file() or src.stat().st_size == 0:
        return False
    in_record = False
    with src.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                in_record = True
                continue
            if in_record and line.strip():
                return True
    return False


def _iter_mag_fastas(mag_dir: Path) -> List[Path]:
    if mag_dir.is_file() and _is_mag_fasta(mag_dir):
        return [mag_dir]
    if not mag_dir.is_dir():
        return []
    found: List[Path] = []
    for path in sorted(mag_dir.rglob("*")):
        if not path.is_file() or not _is_mag_fasta(path):
            continue
        rel = path.relative_to(mag_dir)
        if any(part.startswith(".") for part in rel.parts):
            continue
        found.append(path)
    mag_bins = [p for p in found if p.stem.lower().startswith(("mag", "bin"))]
    if mag_bins and any(p.stem.lower() == "contigs" for p in found):
        return mag_bins
    return found


def _prefix_fasta_headers(src: Path, dest: Path, mag_id: str) -> Path:
    """Rewrite ``>c1`` to ``>mag_id~c1`` so CoverM/minimap contig names are unique."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    parts: List[str] = []
    prefix = f"{mag_id}~"
    try:
        text = src.read_text(encoding="utf-8", errors="replace")
    except OSError:
        dest.write_text("", encoding="utf-8")
        return dest
    for line in text.splitlines():
        if line.startswith(">"):
            contig = line[1:].split()[0]
            if contig.startswith(prefix):
                parts.append(f">{contig}")
            else:
                parts.append(f">{prefix}{contig}")
        else:
            parts.append(line)
    dest.write_text("\n".join(parts) + ("\n" if parts else ""), encoding="utf-8")
    return dest


def _copy_fasta(src: Path, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)


def _touch_empty_fasta(dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text("", encoding="utf-8")


# Threads for one step inside an assembly job. MegaHIT / Flye: the k-mer table,
# not the core count, is the limit. Prodigal is one thread per genome, so the
# cap is how many genomes are called at once. GTDB-Tk's pplacer is RAM-bound.
ASSEMBLY_STAGE_CAP = {
    "megahit": 16,
    "spades": 16,
    "flye": 16,
    "metaflye": 16,
    "prodigal": 8,
    "anvio": 8,
    "metabat2": 8,
    "metabat": 8,
    "gtdbtk": 8,
    "gtdb": 8,
    "minimap2": 8,
    "coverm": 4,
    "checkm2": 4,
    "dastool": 4,
}


def assembly_stage_threads(stage: str, budget: int) -> int:
    """Threads for one assembly step, given the job budget."""
    allowed = max(1, int(budget or 1))
    key = str(stage or "").strip().lower().replace("-", "_")
    cap = ASSEMBLY_STAGE_CAP.get(key)
    if cap is None:
        return allowed
    return max(1, min(allowed, cap))


def _job_threads(stage: str, threads: int) -> int:
    return assembly_stage_threads(stage, threads)


def _mem_argv(name: str, threads: int, existing: Sequence[str]) -> List[str]:
    """``-m`` / ``--asm-coverage`` from flags-translate, skipped when already set."""
    from samovar.memory import translated_mem_flag

    token = translated_mem_flag(
        name, threads, existing=" ".join(str(x) for x in (existing or []))
    )
    return shlex.split(token) if token else []


def _imported_tool_flags(name: str) -> List[str]:
    """Flags stored by ``samovar tools import --flags`` / ``--mem``."""
    from samovar.paths import load_config

    return shlex.split(imported_flags_for_names(iter_tools(load_config()), name))


def run_megahit(
    r1: str,
    r2: str = "",
    dest: str = "",
    threads: int = 1,
    extra: Optional[Sequence[str]] = None,
    exe: str = "",
) -> Path:
    """Assemble paired (or single) FASTQ with MegaHIT; write contig FASTA to dest."""
    threads = _job_threads("megahit", threads)
    out = as_path(dest)
    work = out.parent / (out.stem + ".megahit")
    if work.exists():
        shutil.rmtree(work)
    cmd = [which_tool("megahit", exe), "-t", str(int(threads)), "-o", str(work), "-f"]
    stage_flags = _imported_tool_flags("megahit") + [str(x) for x in (extra or [])]
    cmd.extend(_mem_argv("megahit", threads, stage_flags))
    if r2 and as_path(r2).is_file() and as_path(r2).stat().st_size > 0:
        cmd.extend(["-1", str(r1), "-2", str(r2)])
    else:
        cmd.extend(["-r", str(r1)])
    cmd.extend(stage_flags)
    _run(cmd)
    contigs = work / "final.contigs.fa"
    out.parent.mkdir(parents=True, exist_ok=True)
    if contigs.is_file() and contigs.stat().st_size > 0:
        shutil.copy2(contigs, out)
    else:
        _touch_empty_fasta(out)
    return out


class FlyeMemoryError(RuntimeError):
    """Flye was killed for lack of RAM. No contig FASTA is written."""


def _flye_out_of_memory(returncode: int, log: str) -> bool:
    # Python reports a killed child as -9. A shell reports the same SIGKILL as 137.
    if returncode == -9 or returncode == 137:
        return True
    return "Looks like the system ran out of memory" in log


def _flye_memory_error(returncode: int, log_path: Path) -> FlyeMemoryError:
    return FlyeMemoryError(
        f"Flye ran out of memory (exit {returncode}) and wrote no contig FASTA. "
        "Flye 2.9.6 benchmarks use about 2 GB for an E. coli isolate and "
        "72 GB (HMP mock), 76 GB (Zymo log, ONT), and 129 GB (Zymo even, ONT) "
        "for metagenomes. A 15 GB machine without swap is below those metagenome rows. "
        "Pass Flye's --asm-coverage and --genome-size to lower the peak; "
        "40x of the longest reads is its usual disjointig coverage. "
        f"See {log_path}."
    )


def run_metaflye(
    r1: str,
    r2: str = "",
    dest: str = "",
    threads: int = 1,
    extra: Optional[Sequence[str]] = None,
    exe: str = "",
) -> Path:
    """Assemble FASTQ with metaFlye (``flye --meta``); write contig FASTA to dest.

    Same shape as ``run_megahit``: native Flye CLI, contig FASTA copied to the
    assembler-contract ``-o``. Default to noisy ONT (``--nano-raw``); read-mode
    flags in ``extra`` override imported Flye flags. A non-empty R2 is another
    file of the same type. Flye's explicit no-assembly outcome yields empty FASTA.
    An out-of-memory kill raises ``FlyeMemoryError`` instead.
    """
    threads = _job_threads("flye", threads)
    out = as_path(dest)
    work = out.parent / (out.stem + ".metaflye")
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    read_modes = {
        "--nano-raw", "--nano-hq", "--nano-corr", "--pacbio-raw",
        "--pacbio-corr", "--pacbio-hifi", "--subassemblies",
    }
    imported = shlex.split(imported_flags_for_names(
        iter_tools(load_config()), "flye", "metaflye", "meta-flye"
    ))
    extra_args = [str(x) for x in (extra or [])]
    if any(arg in read_modes for arg in extra_args):
        imported = [arg for arg in imported if arg not in read_modes]
    extra_args = imported + extra_args
    selected_modes = {arg for arg in extra_args if arg in read_modes}
    if len(selected_modes) > 1:
        raise ValueError("Flye requires exactly one read mode")
    read_mode = next(iter(selected_modes), "--nano-raw")
    from samovar.tool_contracts import validate_native_hybrid

    validate_native_hybrid("flye", ["pacbio" if read_mode.startswith("--pacbio") else "ont"])
    extra_args = [arg for arg in extra_args if arg not in read_modes]
    cmd = [which_tool("flye", exe), "--meta", "-o", str(work), "-t", str(int(threads))]
    cmd.extend(_mem_argv("flye", threads, extra_args))
    cmd.extend(extra_args)
    # Flye's read-mode option takes the following filenames (nargs='+').
    cmd.append(read_mode)
    cmd.append(str(r1))
    if r2 and as_path(r2).is_file() and as_path(r2).stat().st_size > 0:
        cmd.append(str(r2))
    try:
        _run(cmd)
    except subprocess.CalledProcessError as exc:
        log_path = work / "flye.log"
        log = log_path.read_text(encoding="utf-8", errors="replace") if log_path.is_file() else ""
        if _flye_out_of_memory(exc.returncode, log):
            raise _flye_memory_error(exc.returncode, log_path) from exc
        if exc.returncode != 1 or not any(message in log for message in (
            "No contigs were assembled",
            "No disjointigs were assembled",
            "No reads above minimum length threshold",
        )):
            raise
        logging.getLogger(__name__).warning("Flye assembled no contigs; writing empty FASTA (see %s)", log_path)
        _touch_empty_fasta(out)
        return out
    contigs = work / "assembly.fasta"
    out.parent.mkdir(parents=True, exist_ok=True)
    if contigs.is_file() and contigs.stat().st_size > 0:
        shutil.copy2(contigs, out)
    else:
        _touch_empty_fasta(out)
    return out


def run_spades(r1, r2, ont, dest, threads=1, extra=None):
    """Assemble short reads with an optional ONT library through native SPAdes."""
    if not r1:
        raise ValueError("SPAdes hybrid assembly requires short reads")
    from samovar.tool_contracts import validate_native_hybrid

    validate_native_hybrid("spades", ["illumina"] + (["ont"] if ont else []))
    threads = _job_threads("spades", threads)
    out = as_path(dest)
    work = out.parent / (out.stem + ".spades")
    if work.exists():
        shutil.rmtree(work)
    cmd = [which_tool("spades"), "--only-assembler", "-t", str(int(threads)), "-o", str(work)]
    stage_flags = _imported_tool_flags("spades") + [str(x) for x in (extra or [])]
    cmd.extend(_mem_argv("spades", threads, stage_flags))
    if r2 and as_path(r2).is_file() and as_path(r2).stat().st_size:
        cmd.extend(["-1", r1, "-2", r2])
    else:
        cmd.extend(["-s", r1])
    if ont:
        cmd.extend(["--nanopore", ont])
    cmd.extend(stage_flags)
    try:
        _run(cmd)
    except subprocess.CalledProcessError:
        log_path = work / "spades.log"
        log = log_path.read_text(encoding="utf-8", errors="replace") if log_path.is_file() else ""
        if "Invalid kmer coverage histogram" not in log:
            raise
        logging.getLogger(__name__).warning(
            "SPAdes assembled no contigs; writing empty FASTA (see %s)", log_path
        )
        _touch_empty_fasta(out)
        return out
    contigs = work / "contigs.fasta"
    out.parent.mkdir(parents=True, exist_ok=True)
    if contigs.is_file() and contigs.stat().st_size:
        shutil.copy2(contigs, out)
    else:
        _touch_empty_fasta(out)
    return out


def run_assembler(
    r1: str,
    r2: str = "",
    dest: str = "",
    threads: int = 1,
    name: str = "megahit",
    extra: Optional[Sequence[str]] = None,
) -> Path:
    key = str(name or "megahit").lower()
    if key in {"identity", "concat", "baseline"}:
        from samovar.baselines.identity_assembler import main as _main

        dest_path = as_path(dest)
        dest_path.parent.mkdir(parents=True, exist_ok=True)
        _main(["-i", str(r1), "-I", str(r2 or ""), "-o", str(dest_path), "-t", str(int(threads))])
        return dest_path
    if key in {"megahit", "assembler", "", "metaflye", "flye", "meta-flye", "spades"}:
        with assembly_read_libraries(r1, r2, pool=True) as (short, mate, ont, typed):
            if key == "spades":
                return run_spades(short, mate, ont, dest, threads=threads, extra=extra)
            if key in {"metaflye", "flye", "meta-flye"}:
                if typed and not ont:
                    raise ValueError("Flye requires long reads; this sample contains only short reads")
                return run_metaflye(ont or r1, "" if typed else r2, dest, threads=threads, extra=extra)
            if not short:
                raise ValueError("MEGAHIT requires short reads; this sample contains only ONT reads")
            return run_megahit(short, mate, dest, threads=threads, extra=extra)
    exe = which_tool(name)
    out = as_path(dest)
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = [exe, "-i", str(r1), "-I", str(r2 or ""), "-o", str(out), "-t", str(int(threads))]
    cmd.extend(str(x) for x in (extra or []))
    _run(cmd)
    return out


def _fasta_inputs(src: Path) -> List[Path]:
    if src.is_file() and _is_mag_fasta(src):
        return [src]
    return _iter_mag_fastas(src)


def run_prodigal(
    contigs: str,
    dest: str,
    threads: int = 1,
    extra: Optional[Sequence[str]] = None,
    exe: str = "",
) -> Path:
    """Call genes with Prodigal; write ``*.faa`` and ``*.gff`` under dest.

    Prodigal itself has no thread flag. ``threads`` is how many genomes are
    called at once, each in its own process.
    """
    from concurrent.futures import ThreadPoolExecutor

    workers = _job_threads("prodigal", threads)
    out = as_path(dest)
    out.mkdir(parents=True, exist_ok=True)
    prodigal = which_tool("prodigal", exe)
    files = _fasta_inputs(as_path(contigs))
    if not files and as_path(contigs).is_file():
        files = [as_path(contigs)]

    def _one(fasta: Path) -> None:
        stem = fasta.stem
        faa = out / f"{stem}.faa"
        gff = out / f"{stem}.gff"
        cmd = [
            prodigal,
            "-i",
            str(fasta),
            "-a",
            str(faa),
            "-o",
            str(gff),
            "-f",
            "gff",
            "-p",
            "meta",
        ]
        cmd.extend(str(x) for x in (extra or []))
        _run(cmd)

    if len(files) <= 1 or workers <= 1:
        for fasta in files:
            _one(fasta)
    else:
        with ThreadPoolExecutor(max_workers=min(workers, len(files))) as pool:
            list(pool.map(_one, files))
    return out


def run_gene_caller(
    contigs: str,
    dest: str,
    threads: int = 1,
    name: str = "prodigal",
    extra: Optional[Sequence[str]] = None,
) -> Path:
    key = str(name or "prodigal").lower().replace("-", "_")
    cand = as_path(name) if name else None
    if cand and cand.is_file():
        out = as_path(dest)
        out.mkdir(parents=True, exist_ok=True)
        exe = str(cand)
        cmd = [exe, "-c", str(contigs), "-o", str(out), "-t", str(int(threads))]
        if exe.endswith(".py"):
            cmd = [sys.executable, *cmd]
        cmd.extend(str(x) for x in (extra or []))
        _run(cmd)
        return out
    if key in {"identity", "translate", "naive_translate", "translate_orfs"}:
        from samovar.baselines.translate_orfs import main as _main

        out = as_path(dest)
        out.mkdir(parents=True, exist_ok=True)
        _main(["-c", str(contigs), "-o", str(out), "-t", str(int(threads))])
        return out
    if key in {"prodigal", "gene_caller", "gene_annotation", ""}:
        return run_prodigal(contigs, dest, threads=threads, extra=extra)
    exe = which_tool(name)
    out = as_path(dest)
    out.mkdir(parents=True, exist_ok=True)
    cmd = [exe, "-c", str(contigs), "-o", str(out), "-t", str(int(threads))]
    cmd.extend(str(x) for x in (extra or []))
    _run(cmd)
    return out


def _write_contig2bin(mag_dir: Path, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for fasta in _iter_mag_fastas(mag_dir):
        mag_id = fasta.stem
        header = ""
        with fasta.open() as handle:
            for line in handle:
                if line.startswith(">"):
                    header = line[1:].split()[0].strip()
                    if header:
                        rows.append((header, mag_id))
    dest.write_text("".join(f"{c}\t{b}\n" for c, b in rows), encoding="utf-8")
    return dest


def _write_identity_mag(contigs_fa: Path, mag_dir: Path) -> Path:
    """One MAG = the assembly (used when clustering is skipped)."""
    mag_dir.mkdir(parents=True, exist_ok=True)
    _copy_fasta(as_path(contigs_fa), mag_dir / "mag1.fa")
    return mag_dir


def run_anvio_binner(
    contigs: str,
    dest: str,
    r1: str = "",
    r2: str = "",
    threads: int = 1,
    extra: Optional[Sequence[str]] = None,
    additional_reads: Optional[Sequence[Tuple[str, str]]] = None,
    skip_clustering: Optional[bool] = None,
) -> Path:
    """Bin contigs with anvi'o; clustering is optional for a single sample.

    Internal contig mapping still runs. ``anvi-cluster-contigs`` needs a merged
    profile (two or more samples). With one sample, clustering is skipped and the
    assembly is written as ``mag1.fa``. Extra FASTQ pairs in ``additional_reads``
    are profiled, merged, and clustered. FASTA headers are simplified only inside
    anvi'o; exported MAGs retain the assembler's identifiers.
    """
    threads = _job_threads("anvio", threads)
    mag_dir = as_path(dest)
    mag_dir.mkdir(parents=True, exist_ok=True)
    work = mag_dir / ".anvio"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True, exist_ok=True)
    simple = work / "contigs.fa"
    original_names = {}
    i = 0
    lines = []
    for line in as_path(contigs).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(">"):
            i += 1
            original_names[f"c{i}"] = line[1:].split()[0]
            lines.append(f">c{i}")
        else:
            lines.append(line)
    simple.write_text("\n".join(lines) + "\n", encoding="utf-8")
    if not _fasta_has_records(simple):
        return _write_identity_mag(as_path(contigs), mag_dir)
    db = work / "CONTIGS.db"
    gen = which_tool("anvi-gen-contigs-database")
    gen_cmd = [
        gen,
        "-f",
        str(simple),
        "-o",
        str(db),
        "-n",
        "samovar",
        "-T",
        str(int(threads)),
    ]
    env = os.environ.copy()
    try:
        prodigal = which_tool("prodigal")
        env["PATH"] = str(Path(prodigal).parent) + os.pathsep + env.get("PATH", "")
        _run(gen_cmd, env=env)
    except (FileNotFoundError, subprocess.CalledProcessError):
        if db.exists():
            db.unlink()
        try:
            _run(gen_cmd + ["--skip-gene-calling"])
        except (FileNotFoundError, subprocess.CalledProcessError, OSError):
            return _write_identity_mag(as_path(contigs), mag_dir)
    bam = work / "contigs.bam"
    pairs: List[Tuple[str, str]] = []
    if r1 and as_path(r1).is_file():
        pairs.append((str(r1), str(r2 or "")))
    for extra_pair in additional_reads or []:
        if extra_pair and extra_pair[0] and as_path(extra_pair[0]).is_file():
            pairs.append((str(extra_pair[0]), str(extra_pair[1] if len(extra_pair) > 1 else "")))
    extra_list = [str(x) for x in (extra or []) if str(x) not in {"--skip-clustering", "--no-cluster"}]
    want_cluster = skip_clustering is False or (
        skip_clustering is None
        and not any(str(x) in {"--skip-clustering", "--no-cluster"} for x in (extra or []))
    )
    need_profiles = want_cluster and len(pairs) >= 2
    anvio_env = _anvio_env()
    profile_dbs: List[Path] = []
    for i, (pr1, pr2) in enumerate(pairs, start=1):
        sample_bam = work / f"sample{i}.bam" if len(pairs) > 1 else bam
        try:
            run_minimap2(pr1, pr2, str(simple), str(sample_bam), threads=threads)
        except FileNotFoundError:
            if need_profiles:
                raise
            continue
        except subprocess.CalledProcessError:
            if need_profiles:
                raise
            continue
        if not sample_bam.is_file() or sample_bam.stat().st_size <= 0:
            if need_profiles:
                raise RuntimeError(f"anvi'o profiling needs a BAM for sample {i}")
            continue
        pdir = work / (f"profile_{i}" if len(pairs) > 1 else "profile")
        try:
            _run(
                [
                    which_tool("anvi-profile"),
                    "-i",
                    str(sample_bam),
                    "-c",
                    str(db),
                    "-o",
                    str(pdir),
                    "-S",
                    f"S{i}",
                    "-T",
                    str(int(threads)),
                    "--skip-hierarchical-clustering",
                    "--min-contig-length",
                    "100",
                    "--skip-SNV-profiling",
                ],
                env=anvio_env,
            )
        except (FileNotFoundError, subprocess.CalledProcessError):
            if need_profiles:
                raise
            continue
        pdb = pdir / "PROFILE.db"
        if pdb.is_file():
            profile_dbs.append(pdb)
        elif need_profiles:
            raise RuntimeError(f"anvi-profile did not write {pdb}")
    clustered = False
    profile = profile_dbs[0] if profile_dbs else work / "profile" / "PROFILE.db"
    if want_cluster and len(profile_dbs) >= 2:
        merge_dir = work / "merged"
        try:
            merge_cmd = [which_tool("anvi-merge"), "-i"]
            merge_cmd.extend(str(p) for p in profile_dbs)
            merge_cmd.extend(
                [
                    "-o",
                    str(merge_dir),
                    "-c",
                    str(db),
                    "--skip-hierarchical-clustering",
                ]
            )
            _run(merge_cmd, env=anvio_env)
            merged = merge_dir / "PROFILE.db"
            if merged.is_file():
                profile = merged
                cluster = which_tool("anvi-cluster-contigs")
                cmd = [
                    cluster,
                    "-c",
                    str(db),
                    "-p",
                    str(profile),
                    "--driver",
                    "concoct",
                    "-C",
                    "BINS",
                    "-T",
                    str(int(threads)),
                    "--just-do-it",
                ]
                cmd.extend(extra_list)
                _run(cmd, env=anvio_env)
                clustered = True
        except (FileNotFoundError, subprocess.CalledProcessError):
            clustered = False
            if skip_clustering is False and not (work / "merged" / "PROFILE.db").is_file():
                raise
    elif want_cluster and len(profile_dbs) == 1:
        clustered = False
    if not clustered:
        return _write_identity_mag(as_path(contigs), mag_dir)
    summary = work / "summary"
    try:
        _run(
            [
                which_tool("anvi-summarize"),
                "-c",
                str(db),
                "-p",
                str(profile),
                "-C",
                "BINS",
                "-o",
                str(summary),
            ]
        )
    except Exception:
        pass
    bins_fasta = []
    if summary.is_dir():
        bins_fasta = [p for p in summary.rglob("*") if p.is_file() and _is_mag_fasta(p)]
    if not bins_fasta:
        return _write_identity_mag(as_path(contigs), mag_dir)
    for i, fasta in enumerate(bins_fasta, start=1):
        # anvi-summarize keeps local names, optionally adding _partial_START_END.
        # Restore assembly IDs so other binners and DAS Tool see the same contigs.
        restored = []
        for line in fasta.read_text(encoding="utf-8").splitlines():
            if line.startswith(">"):
                name, separator, suffix = line[1:].split()[0].partition("_partial_")
                line = f">{original_names[name]}{separator}{suffix}"
            restored.append(line)
        (mag_dir / f"mag{i}.fa").write_text("\n".join(restored) + "\n", encoding="utf-8")
    return mag_dir


def run_binner(
    contigs: str,
    dest: str,
    r1: str = "",
    r2: str = "",
    threads: int = 1,
    name: str = "anvio",
    extra: Optional[Sequence[str]] = None,
    additional_reads: Optional[Sequence[Tuple[str, str]]] = None,
) -> Path:
    key = str(name or "anvio").lower().replace("-", "_")
    if key in {"identity", "copy", "one"}:
        from samovar.baselines.identity_binner import main as _main

        mag_dir = as_path(dest)
        mag_dir.mkdir(parents=True, exist_ok=True)
        _main(
            [
                "-c",
                str(contigs),
                "-i",
                str(r1 or ""),
                "-I",
                str(r2 or ""),
                "-o",
                str(mag_dir),
                "-t",
                str(int(threads)),
            ]
        )
        return mag_dir
    if key in {"anvio", "anvi", "anvio_binner"}:
        return run_anvio_binner(
            contigs,
            dest,
            r1=r1,
            r2=r2,
            threads=threads,
            extra=extra,
            additional_reads=additional_reads,
        )
    if key in {"metabat2", "metabat"}:
        threads = _job_threads("metabat2", threads)
        exe = which_tool("metabat2")
        mag_dir = as_path(dest)
        mag_dir.mkdir(parents=True, exist_ok=True)
        prefix = mag_dir / "bin"
        cmd = [exe, "-i", str(contigs), "-o", str(prefix), "-t", str(int(threads))]
        cmd.extend(str(x) for x in (extra or []))
        _run(cmd)
        return mag_dir
    exe = which_tool(name)
    mag_dir = as_path(dest)
    mag_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        exe,
        "-c",
        str(contigs),
        "-i",
        str(r1 or ""),
        "-I",
        str(r2 or ""),
        "-o",
        str(mag_dir),
        "-t",
        str(int(threads)),
    ]
    cmd.extend(str(x) for x in (extra or []))
    _run(cmd)
    return mag_dir


def _checkm2_dmnd(db: str) -> str:
    """Diamond file for CheckM2. The assembly ``-d`` path is GTDB, not this DB."""

    def from_path(raw: str) -> str:
        if not raw:
            return ""
        path = Path(raw).expanduser()
        if path.is_file() and path.suffix == ".dmnd":
            return str(path)
        if path.is_dir():
            hits = sorted(path.rglob("*.dmnd"))
            if hits:
                return str(hits[0])
        return ""

    found = from_path(db) or from_path(os.environ.get("CHECKM2DB", ""))
    if found:
        return found
    try:
        from samovar.paths import load_config

        group = (load_config().get("databases") or {}).get("checkm2") or {}
    except Exception:
        return ""
    if isinstance(group, dict):
        for item in group.values():
            if isinstance(item, dict):
                found = from_path(str(item.get("path") or ""))
                if found:
                    return found
    return ""


def run_checkm2(
    mag_dir: str,
    dest: str,
    db: str = "",
    threads: int = 1,
    extra: Optional[Sequence[str]] = None,
) -> Path:
    threads = _job_threads("checkm2", threads)
    out = as_path(dest)
    fastas = _iter_mag_fastas(as_path(mag_dir))
    if not fastas:
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("mag_id\tcompleteness\tcontamination\tscore\n", encoding="utf-8")
        return out
    work = out.parent / (out.stem + ".checkm2")
    work.mkdir(parents=True, exist_ok=True)
    cmd = [
        which_tool("checkm2"),
        "predict",
        "--input",
        str(mag_dir),
        "--output-directory",
        str(work),
        "--threads",
        str(int(threads)),
        "--force",
    ]
    extras = [str(x) for x in (extra or [])]
    if "-x" not in extras and "--extension" not in extras:
        extras = ["-x", fastas[0].suffix] + extras
    diamond = _checkm2_dmnd(db)
    if diamond and "--database_path" not in extras:
        extras.extend(["--database_path", diamond])
    cmd.extend(extras)
    try:
        _run(cmd)
    except subprocess.CalledProcessError:
        log = work / "checkm2.log"
        text = log.read_text(encoding="utf-8", errors="replace") if log.is_file() else ""
        if "No DIAMOND annotation was generated" not in text:
            raise
        # A short smoke assembly can call genes and still have no KO hit.
        # CheckM2 treats that as fatal; the catalog only needs a score row.
        rows = ["mag_id\tcompleteness\tcontamination\tscore"]
        rows.extend(f"{fasta.stem}\t0\t0\t0" for fasta in fastas)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("\n".join(rows) + "\n", encoding="utf-8")
        return out
    report = work / "quality_report.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = ["mag_id\tcompleteness\tcontamination\tscore"]
    if report.is_file():
        with report.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for rec in reader:
                name = rec.get("Name") or rec.get("name") or rec.get("Bin Id") or ""
                comp = rec.get("Completeness") or rec.get("completeness") or "0"
                cont = rec.get("Contamination") or rec.get("contamination") or "0"
                try:
                    score = float(comp) - 5.0 * float(cont)
                except ValueError:
                    score = 0.0
                rows.append(f"{name}\t{comp}\t{cont}\t{score}")
    elif _iter_mag_fastas(as_path(mag_dir)):
        for fasta in _iter_mag_fastas(as_path(mag_dir)):
            rows.append(f"{fasta.stem}\t0\t0\t0")
    out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return out


def run_binner_qc(
    mag_dir: str,
    dest: str,
    db: str = "",
    threads: int = 1,
    name: str = "checkm2",
    extra: Optional[Sequence[str]] = None,
) -> Path:
    key = str(name or "checkm2").lower().replace("-", "_")
    if key in {"identity", "passthrough", "baseline", "dummy", "passthrough_binner_qc"}:
        from samovar.baselines.passthrough_binner_qc import main as _main

        dest_path = as_path(dest)
        dest_path.parent.mkdir(parents=True, exist_ok=True)
        _main(
            [
                "-c",
                str(mag_dir),
                "-d",
                str(db or ""),
                "-o",
                str(dest_path),
                "-t",
                str(int(threads)),
            ]
        )
        return dest_path
    if key in {"checkm2", "binner_qc", ""}:
        return run_checkm2(mag_dir, dest, db=db, threads=threads, extra=extra)
    exe = which_tool(name)
    out = as_path(dest)
    cmd = [exe, "-c", str(mag_dir), "-d", str(db or ""), "-o", str(out), "-t", str(int(threads))]
    cmd.extend(str(x) for x in (extra or []))
    _run(cmd)
    return out


def run_dastool_combine(
    mag_dirs: Sequence[str],
    dest: str,
    contigs: str = "",
    threads: int = 1,
    extra: Optional[Sequence[str]] = None,
) -> Path:
    threads = _job_threads("dastool", threads)
    mag_dir = as_path(dest)
    mag_dir.mkdir(parents=True, exist_ok=True)
    dirs = [as_path(d) for d in mag_dirs if as_path(d).exists()]
    if not dirs:
        return mag_dir
    if len(dirs) == 1:
        for fasta in _iter_mag_fastas(dirs[0]):
            _copy_fasta(fasta, mag_dir / fasta.name)
        return mag_dir
    work = mag_dir / ".dastool"
    work.mkdir(parents=True, exist_ok=True)
    tables = []
    labels = []
    for i, folder in enumerate(dirs):
        table = work / f"bins{i}.tsv"
        _write_contig2bin(folder, table)
        tables.append(str(table))
        labels.append(folder.name or f"binner{i}")
    contig_fa = contigs
    if not contig_fa:
        fasta = _iter_mag_fastas(dirs[0])
        contig_fa = str(fasta[0]) if fasta else ""
    cmd = [
        which_tool("DAS_Tool", "dastool"),
        "-i",
        ",".join(tables),
        "-l",
        ",".join(labels),
        "-c",
        str(contig_fa),
        "-o",
        str(work / "das"),
        "--write_bins",
        "-t",
        str(int(threads)),
    ]
    cmd.extend(str(x) for x in (extra or []))
    _run(cmd)
    bins_out = work / "das_DASTool_bins"
    if not bins_out.is_dir():
        bins_out = work
    found = list(work.rglob("*.fa")) + list(work.rglob("*.fna"))
    if not found:
        for folder in dirs:
            for fasta in _iter_mag_fastas(folder):
                _copy_fasta(fasta, mag_dir / f"{folder.name}_{fasta.name}")
        return mag_dir
    for fasta in found:
        if ".dastool" in str(fasta) and "bins" not in fasta.name.lower() and "bin" not in str(fasta.parent):
            continue
        _copy_fasta(fasta, mag_dir / fasta.name)
    return mag_dir


def run_binner_combine(
    mag_dirs: Sequence[str],
    dest: str,
    qc_table: str = "",
    contigs: str = "",
    threads: int = 1,
    name: str = "dastool",
    extra: Optional[Sequence[str]] = None,
) -> Path:
    key = str(name or "dastool").lower().replace("-", "_")
    if key in {"dastool", "das_tool", "binner_combine", ""}:
        return run_dastool_combine(mag_dirs, dest, contigs=contigs, threads=threads, extra=extra)
    if key in {"identity", "copy", "one"}:
        mag_dir = as_path(dest)
        mag_dir.mkdir(parents=True, exist_ok=True)
        src = as_path(mag_dirs[0]) if mag_dirs else mag_dir
        for fasta in _iter_mag_fastas(src):
            _copy_fasta(fasta, mag_dir / fasta.name)
        return mag_dir
    exe = which_tool(name)
    out = as_path(dest)
    cmd = [
        exe,
        "-c",
        ",".join(str(d) for d in mag_dirs),
        "-q",
        str(qc_table or ""),
        "-o",
        str(out),
        "-t",
        str(int(threads)),
    ]
    cmd.extend(str(x) for x in (extra or []))
    _run(cmd)
    return out


def _gtdb_taxid_from_lineage(lineage: str) -> str:
    from samovar.taxonomy import ncbi_taxid_from_gtdb_lineage

    return ncbi_taxid_from_gtdb_lineage(lineage)


def run_gtdbtk(
    mag_dir: str,
    dest: str,
    db: str = "",
    threads: int = 1,
    extra: Optional[Sequence[str]] = None,
    require_markers: bool = False,
) -> Path:
    threads = _job_threads("gtdbtk", threads)
    out = as_path(dest)
    work = out.parent / (out.stem + ".gtdbtk")
    env = os.environ.copy()
    data = gtdbtk_data_path(db)
    if data:
        env["GTDBTK_DATA_PATH"] = str(data)
    if db and gtdbtk_db_ready(db):
        env["GTDBTK_DATA_PATH"] = str(db)
    if not env.get("GTDBTK_DATA_PATH") or not gtdbtk_db_ready(env["GTDBTK_DATA_PATH"]):
        raise FileNotFoundError(
            "GTDB-Tk data is not ready. Extract the package under "
            "/mnt/tank/scratch/partition-metagenomics/databases/GTDB "
            "or set GTDBTK_DATA_PATH."
        )
    try:
        prodigal = which_tool("prodigal")
        env["PATH"] = str(Path(prodigal).parent) + os.pathsep + env.get("PATH", "")
    except FileNotFoundError:
        pass
    if work.exists():
        shutil.rmtree(work)
    cmd = [
        which_tool("gtdbtk"),
        "classify_wf",
        "--genome_dir",
        str(mag_dir),
        "--out_dir",
        str(work),
        "--cpus",
        str(int(threads)),
        "--force",
        "--extension",
        "fa",
    ]
    cmd.extend(str(x) for x in (extra or []))
    if require_markers and "--keep_intermediates" not in cmd:
        cmd.append("--keep_intermediates")
    _run(cmd, env=env)
    # ANI can classify all MAGs without identifying genes. We need its valid
    # classification plus marker evidence, not an unnecessary pplacer rerun.
    if require_markers and not any(work.rglob("*markers_summary.tsv")):
        _run([which_tool("gtdbtk"), "identify", "--genome_dir", str(mag_dir),
              "--out_dir", str(work), "--cpus", str(int(threads)),
              "--extension", "fa"], env=env)
    rows = ["mag_id\ttaxid\tlineage"]
    for summary in work.rglob("*summary.tsv"):
        with summary.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for rec in reader:
                mag = rec.get("user_genome") or rec.get("Name") or ""
                lineage = rec.get("classification") or rec.get("fastani_taxonomy") or ""
                taxid = _gtdb_taxid_from_lineage(lineage)
                rows.append(f"{mag}\t{taxid}\t{lineage}")
    # GTDB-Tk exposes summaries through both root links and subdirectories;
    # an empty auxiliary/other-domain row must not overwrite a classification.
    merged = {}
    for row in rows[1:]:
        mag, taxid, lineage = row.split("\t", 2)
        if not mag:
            continue
        rank = (taxid != "0", bool(lineage), len(lineage))
        if mag not in merged or rank > merged[mag][0]:
            merged[mag] = (rank, row)
    rows = [rows[0]] + [merged[mag][1] for mag in sorted(merged)]
    if len(rows) == 1:
        for fasta in _iter_mag_fastas(as_path(mag_dir)):
            rows.append(f"{fasta.stem}\t0\t")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return out


def run_mag_taxonomy(
    mag_dir: str,
    dest: str,
    db: str = "",
    threads: int = 1,
    name: str = "gtdbtk",
    extra: Optional[Sequence[str]] = None,
    require_markers: bool = False,
) -> Path:
    key = str(name or "gtdbtk").lower().replace("-", "_")
    if key in {"identity", "constant", "baseline", "dummy", "constant_mag_taxonomy"}:
        from samovar.baselines.constant_mag_taxonomy import main as _main

        dest_path = as_path(dest)
        dest_path.parent.mkdir(parents=True, exist_ok=True)
        _main(
            [
                "-c",
                str(mag_dir),
                "-d",
                str(db or ""),
                "-o",
                str(dest_path),
                "-t",
                str(int(threads)),
            ]
        )
        return dest_path
    if key in {"gtdbtk", "gtdb", "mag_taxonomy", ""}:
        return run_gtdbtk(mag_dir, dest, db=db, threads=threads, extra=extra, require_markers=require_markers)
    exe = which_tool(name)
    out = as_path(dest)
    cmd = [exe, "-c", str(mag_dir), "-d", str(db or ""), "-o", str(out), "-t", str(int(threads))]
    cmd.extend(str(x) for x in (extra or []))
    _run(cmd)
    return out


def contig_to_mag_map(mag_dir: Path) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for fasta in _iter_mag_fastas(mag_dir):
        mag = fasta.stem
        try:
            handle = fasta.open("r", encoding="utf-8", errors="replace")
        except OSError:
            continue
        with handle:
            for line in handle:
                if line.startswith(">"):
                    contig = line[1:].split()[0]
                    out[contig] = mag
                    out[f"{mag}~{contig}"] = mag
    return out


def _concat_mag_fasta(mag_dir: Path, dest: Path) -> Path:
    """Stream MAG FASTAs into one reference. Do not hold the assemblies in RAM."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("w", encoding="utf-8") as out:
        for fasta in _iter_mag_fastas(mag_dir):
            if not _fasta_has_records(fasta):
                continue
            mag = fasta.stem
            header = ""
            seq: list[str] = []

            def flush() -> None:
                if header and any(piece.strip() for piece in seq):
                    out.write(header + "\n")
                    out.write("\n".join(seq) + "\n")

            try:
                handle = fasta.open("r", encoding="utf-8", errors="replace")
            except OSError:
                continue
            with handle:
                for line in handle:
                    line = line.rstrip("\n")
                    if line.startswith(">"):
                        flush()
                        contig = line[1:].split()[0]
                        if contig.startswith(f"{mag}~"):
                            header = f">{contig}"
                        else:
                            header = f">{mag}~{contig}"
                        seq = []
                    else:
                        seq.append(line)
                flush()
    return dest


def run_minimap2(r1, r2, reference, dest, threads=1, preset="sr", extra=None):
    """Map each technology with its preset, then combine the alignments."""
    threads = _job_threads("minimap2", threads)
    with assembly_read_libraries(r1, r2) as (short, mate, ont, typed):
        if not ont:
            if typed and not short:
                raise ValueError("No non-empty read libraries to map")
            return _run_minimap2(short, mate, reference, dest, threads, preset, extra)
        if not short:
            return _run_minimap2(ont, "", reference, dest, threads, "map-ont", extra)
        out = as_path(dest)
        short_bam = out.with_suffix(".short.bam")
        long_bam = out.with_suffix(".ont.bam")
        _run_minimap2(short, mate, reference, str(short_bam), threads, preset, extra)
        _run_minimap2(ont, "", reference, str(long_bam), threads, "map-ont", extra)
        samtools = which_tool("samtools")
        _run([samtools, "merge", "-f", "-@", str(int(threads)), str(out), str(short_bam), str(long_bam)])
        _run([samtools, "index", str(out)])
        short_bam.unlink(missing_ok=True)
        long_bam.unlink(missing_ok=True)
        short_bam.with_suffix(".bam.bai").unlink(missing_ok=True)
        long_bam.with_suffix(".bam.bai").unlink(missing_ok=True)
        return out


def _run_minimap2(
    r1: str,
    r2: str,
    reference: str,
    dest: str,
    threads: int = 1,
    preset: str = "sr",
    extra: Optional[Sequence[str]] = None,
) -> Path:
    threads = _job_threads("minimap2", threads)
    out = as_path(dest)
    out.parent.mkdir(parents=True, exist_ok=True)
    ref = as_path(reference)
    if ref.is_dir():
        ref = _concat_mag_fasta(ref, out.parent / (out.stem + ".mags.fa"))
    mm = which_tool("minimap2")
    samtools = which_tool("samtools")
    cmd = [mm, "-ax", preset, "-t", str(int(threads)), str(ref), str(r1)]
    if r2 and as_path(r2).is_file() and as_path(r2).stat().st_size > 0:
        cmd.append(str(r2))
    cmd.extend(str(x) for x in (extra or []))
    err_path = out.with_suffix(".minimap2.log")
    with err_path.open("w", encoding="utf-8") as err:
        gen = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err)
        sort = subprocess.Popen(
            [samtools, "sort", "-@", str(int(threads)), "-o", str(out)],
            stdin=gen.stdout,
        )
        if gen.stdout:
            gen.stdout.close()
        sort_code = sort.wait()
        gen_code = gen.wait()
    if sort_code != 0 or gen_code != 0:
        tail = ""
        try:
            lines = err_path.read_text(encoding="utf-8", errors="replace").splitlines()
            tail = "\n".join(lines[-20:])
        except OSError:
            tail = ""
        raise subprocess.CalledProcessError(
            sort_code or gen_code, cmd, output=tail
        )
    try:
        _run([samtools, "index", str(out)])
    except Exception:
        pass
    return out


def run_aligner(
    r1: str,
    r2: str,
    reference: str,
    dest: str,
    threads: int = 1,
    name: str = "minimap2",
    extra: Optional[Sequence[str]] = None,
) -> Path:
    key = str(name or "minimap2").lower()
    if key in {"identity", "baseline", "dummy"}:
        from samovar.baselines.identity_aligner import main as _main

        dest_path = as_path(dest)
        dest_path.parent.mkdir(parents=True, exist_ok=True)
        _main(
            [
                "-i",
                str(r1),
                "-I",
                str(r2 or ""),
                "-r",
                str(reference),
                "-o",
                str(dest_path),
                "-t",
                str(int(threads)),
            ]
        )
        return dest_path
    if key in {"minimap2", "aligner", ""}:
        return run_minimap2(r1, r2, reference, dest, threads=threads, extra=extra)
    exe = which_tool(name)
    out = as_path(dest)
    cmd = [
        exe,
        "-i",
        str(r1),
        "-I",
        str(r2 or ""),
        "-r",
        str(reference),
        "-o",
        str(out),
        "-t",
        str(int(threads)),
    ]
    cmd.extend(str(x) for x in (extra or []))
    _run(cmd)
    return out


def run_coverm(
    bam: str,
    mag_dir: str,
    dest: str,
    extra: Optional[Sequence[str]] = None,
) -> Path:
    out = as_path(dest)
    out.parent.mkdir(parents=True, exist_ok=True)
    unique_dir = out.parent / (out.stem + ".coverm_genomes")
    if unique_dir.exists():
        shutil.rmtree(unique_dir)
    unique_dir.mkdir(parents=True, exist_ok=True)
    fastas = [
        _prefix_fasta_headers(src, unique_dir / src.name, src.stem)
        for src in _iter_mag_fastas(as_path(mag_dir))
        if _fasta_has_records(src)
    ]
    cmd = [
        which_tool("coverm"),
        "genome",
        "--bam-files",
        str(bam),
        "--methods",
        "count",
        "--min-covered-fraction",
        "0",
    ]
    if fastas:
        cmd.extend(["--genome-fasta-files", *[str(p) for p in fastas]])
    else:
        cmd.extend(
            [
                "--genome-fasta-directory",
                str(unique_dir if unique_dir.is_dir() else mag_dir),
                "--genome-fasta-extension",
                "fa",
            ]
        )
    cmd.extend(str(x) for x in (extra or []))
    text = subprocess.check_output(cmd, text=True)
    lines = [ln for ln in text.splitlines() if ln.strip()]
    rows = ["mag_id\tN"]
    if lines:
        header = lines[0].split("\t")
        mag_i = 0
        n_i = 1 if len(header) > 1 else 1
        for i, name in enumerate(header):
            low = name.lower()
            if "genome" in low or name == "mag_id":
                mag_i = i
            if "count" in low or name == "N":
                n_i = i
        for line in lines[1:]:
            parts = line.split("\t")
            if "unmapped" in parts[0].lower():
                continue
            rows.append(f"{parts[mag_i]}\t{parts[n_i] if n_i < len(parts) else 0}")
    out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return out


def run_samtools_idxstats(bam: str, mag_dir: str, dest: str) -> Path:
    out = as_path(dest)
    out.parent.mkdir(parents=True, exist_ok=True)
    text = subprocess.check_output([which_tool("samtools"), "idxstats", str(bam)], text=True)
    mapping = contig_to_mag_map(as_path(mag_dir))
    counts: Dict[str, int] = defaultdict(int)
    for line in text.splitlines():
        parts = line.split("\t")
        if len(parts) < 3 or parts[0] == "*":
            continue
        mag = mapping.get(parts[0], parts[0].split("~", 1)[0])
        counts[mag] += int(parts[2])
    if not counts:
        for fasta in _iter_mag_fastas(as_path(mag_dir)):
            counts[fasta.stem] = 0
    rows = ["mag_id\tN"] + [f"{k}\t{v}" for k, v in sorted(counts.items())]
    out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return out


def run_mag_quantifier(
    bam: str,
    mag_dir: str,
    dest: str,
    name: str = "coverm",
    extra: Optional[Sequence[str]] = None,
) -> Path:
    key = str(name or "coverm").lower()
    if key in {"identity", "constant", "baseline", "dummy", "constant_mag_quantifier"}:
        from samovar.baselines.constant_mag_quantifier import main as _main

        dest_path = as_path(dest)
        dest_path.parent.mkdir(parents=True, exist_ok=True)
        _main(["-b", str(bam), "-r", str(mag_dir), "-o", str(dest_path)])
        return dest_path
    if key in {"coverm", "mag_quantifier", ""}:
        try:
            return run_coverm(bam, mag_dir, dest, extra=extra)
        except (FileNotFoundError, subprocess.CalledProcessError):
            return run_samtools_idxstats(bam, mag_dir, dest)
    if key in {"samtools", "idxstats"}:
        return run_samtools_idxstats(bam, mag_dir, dest)
    exe = which_tool(name)
    out = as_path(dest)
    cmd = [exe, "-b", str(bam), "-r", str(mag_dir), "-o", str(out)]
    cmd.extend(str(x) for x in (extra or []))
    _run(cmd)
    return out


def load_mag_taxonomy(path: Path) -> Dict[str, str]:
    out: Dict[str, str] = {}
    if not path.is_file():
        return out
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for rec in reader:
            mag = rec.get("mag_id") or rec.get("user_genome") or rec.get("Name") or ""
            mag = str(mag).strip()
            taxid = rec.get("taxid") or rec.get("taxID") or "0"
            if mag:
                tid = str(taxid).split(".")[0] or "0"
                prev = out.get(mag)
                if prev and prev != "0" and tid == "0":
                    continue
                out[mag] = tid
    return out


def rewrite_mag_taxonomy_ncbi(path: Any) -> Path:
    """Fill NCBI taxids from GTDB-Tk lineage strings already on disk."""
    src = as_path(path)
    if not src.is_file():
        raise FileNotFoundError(src)
    rows: List[Dict[str, str]] = []
    with src.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = list(reader.fieldnames or ["mag_id", "taxid", "lineage"])
        if "taxid" not in fieldnames:
            fieldnames.insert(1, "taxid")
        for rec in reader:
            mag = rec.get("mag_id") or rec.get("user_genome") or rec.get("Name") or ""
            mag = str(mag).strip()
            if not mag:
                continue
            lineage = rec.get("lineage") or rec.get("classification") or ""
            rec["mag_id"] = mag
            rec["lineage"] = str(lineage)
            rec["taxid"] = _gtdb_taxid_from_lineage(str(lineage))
            if rec["taxid"] == "0" and not str(lineage).strip():
                continue
            rows.append(rec)
    with src.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)
    return src


def run_taxon_quantifier(mag_abundance: str, taxonomy: str, dest: str) -> Path:
    tax = load_mag_taxonomy(as_path(taxonomy))
    counts: Dict[str, int] = defaultdict(int)
    abund = as_path(mag_abundance)
    if abund.is_file():
        with abund.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            field = "N"
            if reader.fieldnames:
                for name in reader.fieldnames:
                    if name == "N" or str(name).startswith("N_"):
                        field = name
                        break
            for rec in reader:
                mag = rec.get("mag_id") or rec.get("Genome") or rec.get("genome") or ""
                n = rec.get(field) or "0"
                try:
                    val = int(float(n))
                except ValueError:
                    val = 0
                counts[tax.get(str(mag), "0")] += val
    out = as_path(dest)
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = ["taxid\tN_1"]
    if not counts:
        rows.append("0\t0")
    else:
        for taxid, n in sorted(counts.items()):
            rows.append(f"{taxid}\t{n}")
    out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return out


def _alignment_needs_samtools(path: Path) -> bool:
    """True for BAM/CRAM. BGZF BAM starts with gzip magic, not ``BAM\\x01``.

    A ``.bam`` suffix is not enough: tests and some pipelines write SAM text
    under that name, and sending it to ``samtools view`` fails.
    """
    if not path.is_file():
        return False
    with path.open("rb") as handle:
        head = handle.read(4)
    if head == b"BAM\x01" or head[:4] == b"CRAM" or head[:2] == b"\x1f\x8b":
        return True
    return path.suffix.lower() == ".cram"


def _iter_sam_alignments(bam: Path) -> Iterable[Tuple[str, str]]:
    if not bam.is_file():
        return
    if _alignment_needs_samtools(bam):
        view = subprocess.check_output(
            [which_tool("samtools"), "view", "-F", "2308", str(bam)],
            text=True,
            errors="replace",
        )
        lines = view.splitlines()
    else:
        lines = bam.read_text(encoding="utf-8", errors="replace").splitlines()
    for line in lines:
        if not line or line.startswith("@"):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        yield parts[0], parts[2]


def run_read_assigner(
    bam: str,
    taxonomy: str,
    dest: str,
    mag_dir: str = "",
    feature: str = "MAG_ID",
) -> Path:
    """Write Annotation + Feature table: ``seq``, ``taxID``, ``MAG_ID``.

    Headered TSV so the combine step labels tax as ``taxID_<tool>_<n>`` and
    MAG identity as ``feat_<tool>_<n>_MAG_ID`` (Feature sub-contract).
    """
    tax = load_mag_taxonomy(as_path(taxonomy))
    mapping = contig_to_mag_map(as_path(mag_dir)) if mag_dir else {}
    from .seqio import strip_mate_suffix

    dest_path = as_path(dest)
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    assignments = {}
    for seq, rname in _iter_sam_alignments(as_path(bam)):
        if rname in {"*", ""}:
            continue
        mag = mapping.get(rname, rname.split("~", 1)[0])
        taxid = tax.get(mag, tax.get(rname, "0"))
        seq = strip_mate_suffix(seq)
        if seq in assignments:
            previous_taxid, previous_mag = assignments[seq]
            # Mates form one fragment; conflicting MAGs remain unresolved.
            taxid = taxid if previous_taxid == taxid else "0"
            mag = mag if previous_mag == mag else ""
        assignments[seq] = (taxid, mag)
    rows = [f"seq\ttaxID\t{feature}"]
    rows.extend(f"{seq}\t{taxid}\t{mag}" for seq, (taxid, mag) in sorted(assignments.items()))
    dest_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return dest_path


def _assign_libraries(r1, r2, work, out, mapping_manifest, assign):
    if not mapping_manifest:
        return assign(r1, r2, work, out)
    from samovar.config import load_reads_manifest
    from samovar.seqio import _library_scope

    libraries = {}
    for row in load_reads_manifest(mapping_manifest):
        libraries.setdefault((row["sample_id"], row["library_id"]), {})[row["mate"] or "R1"] = row["path"]
    with out.open("w", encoding="utf-8") as combined:
        combined.write("seq\ttaxID\tMAG_ID\n")
        for (sample, library), mates in sorted(libraries.items()):
            folder = work / "mapping" / _library_scope(sample, library)
            target = assign(mates["R1"], mates.get("R2", ""), folder, folder / "reads.tsv")
            with target.open(encoding="utf-8") as handle:
                next(handle)
                shutil.copyfileobj(handle, combined)
    return out


def run_assembly_annotator(
    r1: str,
    r2: str,
    dest: str,
    db: str = "",
    threads: int = 1,
    *,
    assembler: str = "megahit",
    gene_caller: str = "prodigal",
    binners: Optional[Sequence[str]] = None,
    binner_qc: str = "checkm2",
    binner_combine: str = "dastool",
    mag_taxonomy: str = "gtdbtk",
    aligner: str = "minimap2",
    mag_quantifier: str = "coverm",
    work_dir: str = "",
    mag_mode: str = "",
    mag_homology="tetra", mag_min_ani=None, mag_min_af=None,
    keep_candidate_vector: bool = False,
    mapping_manifest: str = "",
) -> Path:
    """Full nested pipeline; writes headered seq/taxID/MAG_ID TSV at dest."""
    out = as_path(dest)
    work = as_path(work_dir) if work_dir else out.with_suffix("")
    if str(work) == str(out):
        work = out.parent / (out.name + ".assembly")
    work.mkdir(parents=True, exist_ok=True)
    slots = parse_slot_extra(os.environ.get("SAMOVAR_ASSEMBLY_EXTRA", ""))
    if slots.get("assembler"):
        assembler = str(slots["assembler"])
    if slots.get("gene_caller"):
        gene_caller = str(slots["gene_caller"])
    names = list(binners or ["anvio"])
    if slots.get("binners"):
        names = list(slots["binners"])
    if slots.get("binner_qc"):
        binner_qc = str(slots["binner_qc"])
    if slots.get("binner_combine"):
        binner_combine = str(slots["binner_combine"])
    if slots.get("mag_taxonomy"):
        mag_taxonomy = str(slots["mag_taxonomy"])
    if slots.get("aligner"):
        aligner = str(slots["aligner"])
    if slots.get("mag_quantifier"):
        mag_quantifier = str(slots["mag_quantifier"])
    contigs = work / "contigs.fa"
    from samovar.MAG.homology import catalog_fasta_dir as _catalog_fasta_dir

    mode_early = str(
        slots.get("mag_mode") or mag_mode or os.environ.get("SAMOVAR_MAG_MODE") or "homology"
    ).lower().replace("_", "-")
    from samovar.MAG.ani import validate_backend, write_evidence
    mag_homology = slots.get("mag_homology", mag_homology)
    mag_min_ani = slots.get("mag_min_ani", mag_min_ani)
    mag_min_af = slots.get("mag_min_af", mag_min_af)
    validate_backend(mag_homology, mag_min_ani, mag_min_af, mode_early)
    catalog_early = Path(os.environ.get("SAMOVAR_MAG_CATALOG") or (work / "mag_catalog.tsv"))
    phase = os.environ.get("SAMOVAR_MAG_PHASE", "map")
    if mode_early == "map-initial" and phase != "build":
        from samovar.MAG.homology import validate_mapping_catalog
        from samovar.MAG.mapping import write_mapping_table

        validate_mapping_catalog(catalog_early)
        def assign(one, two, folder, target):
            folder.mkdir(parents=True, exist_ok=True)
            return write_mapping_table(one, two, str(_catalog_fasta_dir(catalog_early)),
                                       str(catalog_early.parent / "taxonomy.tsv"), str(target),
                                       threads=threads, markers=str(catalog_early.parent / "markers.tsv"),
                                       keep_vector=bool(keep_candidate_vector or slots.get("keep_candidate_vector")))
        return _assign_libraries(r1, r2, work, out, mapping_manifest, assign)
    selected = work / "bins_selected"
    run_assembler(r1, r2, str(contigs), threads=threads, name=assembler)
    if not _fasta_has_records(contigs):
        feature = "MAG_ID"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(f"seq\ttaxID\t{feature}\n", encoding="utf-8")
        return out
    genes = work / "genes"
    try:
        run_gene_caller(str(contigs), str(genes), threads=threads, name=gene_caller)
    except (FileNotFoundError, subprocess.CalledProcessError, OSError):
        if mode_early == "map-initial":
            raise
        genes.mkdir(parents=True, exist_ok=True)
    bin_dirs = []
    for name in names:
        folder = work / "bins" / name
        try:
            run_binner(str(contigs), str(folder), r1=r1, r2=r2, threads=threads, name=name)
        except (FileNotFoundError, subprocess.CalledProcessError, OSError):
            if mode_early == "map-initial":
                raise
            _write_identity_mag(contigs, folder)
        bin_dirs.append(str(folder))
        qc_path = work / "bins_qc" / f"{name}.tsv"
        try:
            run_binner_qc(str(folder), str(qc_path), db="", threads=threads, name=binner_qc)
        except (FileNotFoundError, subprocess.CalledProcessError):
            if mode_early == "map-initial":
                raise
            dummy_qc = as_path(qc_path)
            dummy_qc.parent.mkdir(parents=True, exist_ok=True)
            dummy_qc.write_text("mag_id\tcompleteness\tcontamination\tscore\n", encoding="utf-8")
    try:
        run_binner_combine(
            bin_dirs,
            str(selected),
            contigs=str(contigs),
            threads=threads,
            name=binner_combine,
        )
    except (FileNotFoundError, subprocess.CalledProcessError):
        if mode_early == "map-initial":
            raise
        run_binner_combine(bin_dirs, str(selected), name="identity")
    if mode_early == "map-initial" and phase == "build":
        from samovar.MAG.homology import stabilize_mags

        stabilize_mags(selected, catalog_early, work / "bins_stable", preserve_contigs=True)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("seq\ttaxID\tMAG_ID\n")
        return out
    mag_genes = work / "mag_genes"
    try:
        run_gene_caller(str(selected), str(mag_genes), threads=threads, name=gene_caller)
    except (FileNotFoundError, subprocess.CalledProcessError, OSError):
        mag_genes.mkdir(parents=True, exist_ok=True)
    dest_path = as_path(out)
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    from samovar.MAG.homology import stabilize_mags

    catalog = Path(os.environ.get("SAMOVAR_MAG_CATALOG") or (work / "mag_catalog.tsv"))
    feature = "MAG_ID"
    stable = work / "bins_stable"
    assignments = stabilize_mags(selected, catalog, stable, backend=mag_homology, min_ani=mag_min_ani,
                                 min_af=mag_min_af, threads=threads)
    if mag_homology == "skani":
        from samovar.MAG.homology import write_assignment_table
        write_assignment_table(assignments, work / "assignments.tsv")
        write_evidence(assignments, work / "assignments.tsv.ani.tsv")
    reference_mags = stable
    if not any(_fasta_has_records(p) for p in _iter_mag_fastas(reference_mags)):
        dest_path.write_text(f"seq\ttaxID\t{feature}\n", encoding="utf-8")
        return dest_path
    selected = reference_mags
    tax_table = work / "mag_taxonomy.tsv"
    try:
        run_mag_taxonomy(str(selected), str(tax_table), db=db, threads=threads, name=mag_taxonomy)
    except (FileNotFoundError, subprocess.CalledProcessError):
        rows = ["mag_id\ttaxid\tlineage"]
        for fasta in _iter_mag_fastas(selected):
            rows.append(f"{fasta.stem}\t0\t")
        tax_table.write_text("\n".join(rows) + "\n", encoding="utf-8")
    def assign(one, two, folder, target):
        folder.mkdir(parents=True, exist_ok=True)
        bam = folder / "reads_to_mag.bam"
        run_aligner(one, two, str(selected), str(bam), threads=threads, name=aligner)
        mag_abund = folder / "mag_abundance.tsv"
        run_mag_quantifier(str(bam), str(selected), str(mag_abund), name=mag_quantifier)
        run_taxon_quantifier(str(mag_abund), str(tax_table), str(folder / "taxon_abundance.tsv"))
        return run_read_assigner(str(bam), str(tax_table), str(target), mag_dir=str(selected), feature=feature)

    return _assign_libraries(r1, r2, work, out, mapping_manifest, assign)


def _stage_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m samovar.assembly_profiling")
    parser.add_argument("stage", nargs="?", default="annotator", choices=STAGE_NAMES)
    parser.add_argument("-i", dest="r1", default="")
    parser.add_argument("-I", dest="r2", default="")
    parser.add_argument("-c", dest="contigs", default="")
    parser.add_argument("-r", dest="reference", default="")
    parser.add_argument("-b", dest="bam", default="")
    parser.add_argument("-a", dest="abundance", default="")
    parser.add_argument("-x", dest="taxonomy", default="")
    parser.add_argument("-q", dest="qc", default="")
    parser.add_argument("-d", dest="db", default="")
    parser.add_argument("-o", dest="output", default="")
    parser.add_argument("-t", dest="threads", default="1")
    parser.add_argument("--assembler", default="megahit")
    parser.add_argument("--gene-caller", dest="gene_caller", default="prodigal")
    parser.add_argument("--binner", action="append", dest="binners")
    parser.add_argument("--binner-qc", dest="binner_qc", default="checkm2")
    parser.add_argument("--binner-combine", dest="binner_combine", default="dastool")
    parser.add_argument("--mag-taxonomy", dest="mag_taxonomy", default="gtdbtk")
    parser.add_argument("--aligner", default="minimap2")
    parser.add_argument("--mag-quantifier", dest="mag_quantifier", default="coverm")
    parser.add_argument("--mag-mode", dest="mag_mode", default="")
    from samovar.MAG.ani import add_options
    add_options(parser)
    parser.add_argument("--keep-candidate-vector", dest="keep_candidate_vector", action="store_true")
    parser.add_argument("--work-dir", dest="work_dir", default="")
    parser.add_argument("--mapping-manifest", default="")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _stage_parser().parse_args(list(argv) if argv is not None else None)
    threads = int(args.threads or 1)
    stage = args.stage
    if stage == "assembler":
        run_assembler(args.r1, args.r2, args.output, threads=threads, name=args.assembler)
    elif stage == "gene_caller":
        run_gene_caller(
            args.contigs or args.r1,
            args.output,
            threads=threads,
            name=args.gene_caller,
        )
    elif stage == "binner":
        names = args.binners or ["anvio"]
        run_binner(args.contigs, args.output, r1=args.r1, r2=args.r2, threads=threads, name=names[0])
    elif stage == "binner_qc":
        run_binner_qc(args.contigs, args.output, db=args.db, threads=threads, name=args.binner_qc)
    elif stage == "binner_combine":
        dirs = [p for p in str(args.contigs).split(",") if p]
        run_binner_combine(dirs, args.output, qc_table=args.qc, threads=threads, name=args.binner_combine)
    elif stage == "mag_taxonomy":
        run_mag_taxonomy(args.contigs, args.output, db=args.db, threads=threads, name=args.mag_taxonomy)
    elif stage == "aligner":
        run_aligner(args.r1, args.r2, args.reference, args.output, threads=threads, name=args.aligner)
    elif stage == "mag_quantifier":
        run_mag_quantifier(args.bam, args.reference, args.output, name=args.mag_quantifier)
    elif stage == "taxon_quantifier":
        run_taxon_quantifier(args.abundance, args.taxonomy, args.output)
    elif stage == "read_assigner":
        run_read_assigner(args.bam, args.taxonomy, args.output, mag_dir=args.reference)
    else:
        run_assembly_annotator(
            args.r1,
            args.r2,
            args.output,
            db=args.db,
            threads=threads,
            assembler=args.assembler,
            gene_caller=args.gene_caller,
            binners=args.binners,
            binner_qc=args.binner_qc,
            binner_combine=args.binner_combine,
            mag_taxonomy=args.mag_taxonomy,
            aligner=args.aligner,
            mag_quantifier=args.mag_quantifier,
            work_dir=args.work_dir,
            mag_mode=args.mag_mode,
            mag_homology=args.mag_homology, mag_min_ani=args.mag_min_ani, mag_min_af=args.mag_min_af,
            keep_candidate_vector=args.keep_candidate_vector,
            mapping_manifest=args.mapping_manifest,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
