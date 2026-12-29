"""Read simulators: builtins (ISS, ART, wgsim, NanoSim/CAMISIM) plus imported tools.

Analog of ``table_regenerators``. A generator takes either an abundance table
or generate-style genome dirs + host/community fractions and writes FASTQ
(``.fastq`` / ``.fastq.gz``) whose headers keep ``taxid:`` (true label) and,
for hybrid runs, ``read_type:``. Filenames are ``{sample}_full_R*`` on generate
and ``{sample}_{annotator}_R*`` on prepare; extra ids (``sequence_type``,
``illumina``, ``ont``, …) may appear between sample and mate.
"""

from __future__ import annotations

import importlib.util
import logging
import shlex
import shutil
import subprocess
import sys
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import pandas as pd

from samovar.main_config import (
    flags_target_matches,
    imported_flags_for_names,
    iter_tools,
    merge_flag_strings,
    parse_tool_entry,
    tool_flags,
    tool_path,
)
from samovar.paths import load_config
from samovar.seqio import concat_fastq_files, fastq_pair_paths, find_fastq_mate, is_fastq_name, open_text
from samovar.table_regenerators import extra_flags_argv

READS_GENERATOR_GROUPS = ("reads_generator", "metagenome_generator")

# Canonical builtin names → generate backend.
_BUILTIN_ALIASES = {
    "iss": "iss",
    "insilicoseq": "iss",
    "insilico": "iss",
    "art": "art",
    "art_illumina": "art",
    "illumina": "art",
    "hiseq": "art",
    "miseq": "art",
    "novaseq": "art",
    "wgsim": "wgsim",
    "nanosim": "nanosim",
    "nanosim3": "nanosim",
    "ont": "nanosim",
    "nanopore": "nanosim",
    "simulator.py": "nanosim",
    "camisim": "camisim",
    "hybrid": "hybrid",
}

_CAMISIM_MODE = {
    "art": "illumina",
    "wgsim": "wgsim",
    "nanosim": "ont",
    "hybrid": "hybrid",
    "camisim": "table",
}

_READ_TYPE_FOR = {
    "art": "illumina",
    "wgsim": "wgsim",
    "nanosim": "ont",
    "iss": "",
    "camisim": "",
    "hybrid": "hybrid",
}

# Tokens allowed between sample id and ``_R1`` / ``_full``.
FILENAME_EXTRA_IDS = (
    "illumina",
    "bgi",
    "mgi",
    "ont",
    "wgsim",
    "nanosim3",
    "art",
    "sequence_type",
    "read_type",
)


logger = logging.getLogger(__name__)


class MissingReadsGeneratorError(ValueError):
    """``tools.<name>`` is missing or is not a reads/metagenome generator."""


def resolve_reads_generator(name: Optional[str]) -> Tuple[str, str]:
    """Return ``("builtin"|"custom", canonical_name)``."""
    key = str(name or "iss").strip() or "iss"
    low = key.lower().replace("-", "_")
    if low in _BUILTIN_ALIASES:
        return "builtin", _BUILTIN_ALIASES[low]
    return "custom", key


def require_known_reads_generator(name: Optional[str]) -> str:
    kind, canon = resolve_reads_generator(name)
    if kind == "custom":
        lookup_reads_generator(canon)
    return canon


def flags_apply_to_reads_generator(target: str, name: Optional[str]) -> bool:
    kind, canon = resolve_reads_generator(name)
    names = [canon, name, _READ_TYPE_FOR.get(canon, "")]
    if kind == "builtin":
        if canon == "art":
            names.extend(["art_illumina", "illumina"])
        if canon == "nanosim":
            names.extend(["nanosim3", "ont", "simulator.py"])
        if canon == "hybrid":
            names.extend(["camisim"])
    return flags_target_matches(
        target,
        *names,
        groups=("reads_generator", "reads", "read", "metagenome_generator", "meta"),
    )


def extra_ids_for_generator(name: Optional[str], config: Optional[Dict[str, Any]] = None) -> List[str]:
    cfg = dict(config or {})
    raw = cfg.get("filename_ids") or cfg.get("extra_ids") or cfg.get("read_types")
    if raw:
        if isinstance(raw, str):
            parts = [p.strip() for p in raw.replace(",", " ").split() if p.strip()]
        else:
            parts = [str(p).strip() for p in raw if str(p).strip()]
        return [p for p in parts if p and p.lower() != "full"]
    kind, canon = resolve_reads_generator(name)
    if kind != "builtin":
        return []
    if canon == "art":
        return ["illumina"]
    if canon == "wgsim":
        return ["wgsim"]
    if canon == "nanosim":
        return ["ont"]
    if canon == "hybrid":
        return ["illumina", "ont"]
    return []


def reads_output_stems(
    sample: str,
    *,
    annotator: Optional[str] = None,
    extra_ids: Sequence[str] = (),
    stage: str = "generate",
) -> List[str]:
    """FASTQ prefixes (no ``_R1``). Primary stem is last (``_full`` or ``_{annotator}``)."""
    sample = str(sample)
    extras = [str(x).strip() for x in extra_ids if str(x).strip() and str(x).strip().lower() != "full"]
    if str(stage).lower() == "regenerate":
        base = f"{sample}_{annotator}" if annotator else sample
        return [f"{base}_{eid}" for eid in extras] + [base]
    return [f"{sample}_{eid}" for eid in extras] + [f"{sample}_full"]


def attach_reads_flags(name: Optional[str], config: Dict[str, Any]) -> Dict[str, Any]:
    """Merge ``tools.*[4]`` with YAML / prepare ``--flags``."""
    cfg = dict(config or {})
    kind, canon = resolve_reads_generator(name or cfg.get("reads_generator"))
    tools = iter_tools(load_config())
    lookup_names = [canon, name, cfg.get("reads_generator")]
    if kind == "builtin":
        if canon == "art":
            lookup_names.extend(["art_illumina", "illumina"])
        if canon == "nanosim":
            lookup_names.extend(["nanosim3", "ont", "simulator.py"])
        if canon == "iss":
            lookup_names.append("iss")
    imported = imported_flags_for_names(tools, *[str(n) for n in lookup_names if n])
    if kind == "custom":
        try:
            spec = lookup_reads_generator(canon)
            imported = merge_flag_strings(tool_flags(spec, canon), imported)
        except MissingReadsGeneratorError:
            pass
    cfg["extra_flags"] = merge_flag_strings(
        imported,
        cfg.get("extra_flags"),
        cfg.get("reads_generator_flags"),
        cfg.get("metagenome_generator_flags"),
    )
    cfg["extra_argv"] = extra_flags_argv(cfg.get("extra_flags"))
    from samovar.tool_spec import seed_from_argv

    seed = seed_from_argv(cfg["extra_argv"], cfg.get("seed"))
    if seed is not None:
        cfg["seed"] = seed
    cfg["reads_generator"] = canon
    return cfg


def lookup_reads_generator(name: str) -> list:
    key = str(name or "").strip()
    if not key:
        raise MissingReadsGeneratorError(
            "Empty reads_generator name. Import a tool with "
            "`samovar tools import -n NAME --type reads`."
        )
    tools = iter_tools(load_config())
    spec = tools.get(key)
    matched = key
    if spec is None:
        low = key.lower()
        for stored, value in tools.items():
            if stored.lower() == low:
                spec = value
                matched = stored
                break
    if spec is None:
        raise MissingReadsGeneratorError(
            f"reads_generator {key!r} is not in the main install config. "
            "Register it with `samovar tools import -n "
            f"{key} --exec-path /path/to/script.py --type reads` "
            "before generate / prepare."
        )
    parsed = parse_tool_entry(spec, matched)
    group = str(parsed[3] or "").strip()
    if group not in READS_GENERATOR_GROUPS:
        raise MissingReadsGeneratorError(
            f"tools.{matched} has group {group!r}, expected one of "
            f"{READS_GENERATOR_GROUPS}. Re-import with --type reads or --type meta."
        )
    path = tool_path(parsed, matched)
    if not path:
        raise MissingReadsGeneratorError(
            f"tools.{matched} has an empty path. Re-import with --exec-path."
        )
    return parsed


def camisim_mode_for_reads_generator(name: Optional[str], fallback: Optional[str] = None) -> Optional[str]:
    kind, canon = resolve_reads_generator(name)
    if kind != "builtin":
        return None
    if canon == "iss":
        return None
    if canon == "camisim":
        return str(fallback or "table")
    return _CAMISIM_MODE.get(canon)


class ReadsGenerator(ABC):
    """One abundance table or generate-style dirs in; FASTQ paths out."""

    @abstractmethod
    def generate(self, metadata: Optional[pd.DataFrame], config: Dict[str, Any]) -> List[str]:
        raise NotImplementedError


class IssReadsGenerator(ReadsGenerator):
    def generate(self, metadata, config):
        from samovar.table2iss import generate_iss_test_samples

        cfg = attach_reads_flags("iss", dict(config or {}))
        _ = metadata
        return generate_iss_test_samples(
            genome_dir=str(cfg.get("genome_dir") or ""),
            host_genome=str(cfg.get("host_genome") or ""),
            output_dir=str(cfg["output_dir"]),
            n_samples=int(cfg.get("n_samples") or 10),
            total_reads=int(cfg.get("total_reads") or cfg.get("N_reads") or 2000),
            host_fraction=cfg.get("host_fraction", "RANDOM"),
            seed=int(42 if cfg.get("seed") is None else cfg["seed"]),
            model=str(cfg.get("model") or "hiseq"),
            genomes=cfg.get("genomes"),
            cpus=int(cfg.get("cores") or cfg.get("cpus") or 2),
            extra_flags=cfg.get("extra_argv") or extra_flags_argv(cfg.get("extra_flags")),
            abundance_table=cfg.get("abundance_table") or cfg.get("abundance"),
            max_genomes=cfg.get("max_genomes"),
        )


class CamisimReadsGenerator(ReadsGenerator):
    """ART / wgsim / NanoSim / hybrid / generic CAMISIM generate backend."""

    def __init__(self, name: str):
        self.name = name

    def generate(self, metadata, config):
        from samovar.camisim import run_from_config, setup_camisim_generate

        _ = metadata
        cfg = attach_reads_flags(self.name, dict(config or {}))
        mode = camisim_mode_for_reads_generator(self.name, cfg.get("camisim_mode"))
        args = type(
            "Args",
            (),
            {
                "genome_dir": cfg.get("genome_dir"),
                "output_dir": str(Path(cfg["output_dir"]).parent)
                if Path(cfg["output_dir"]).name == "initial"
                else cfg.get("output_root") or str(Path(cfg["output_dir"]).parent),
                "host_genome": cfg.get("host_genome") or "",
                "n_samples": int(cfg.get("n_samples") or 10),
                "total_reads": int(cfg.get("total_reads") or 2000),
                "host_fraction": cfg.get("host_fraction", "RANDOM"),
                "seed": int(42 if cfg.get("seed") is None else cfg["seed"]),
                "model": str(cfg.get("model") or "hiseq"),
                "cores": int(cfg.get("cores") or 1),
                "camisim_mode": mode,
                "camisim_config": cfg.get("camisim_config"),
                "size_gbp": cfg.get("size_gbp"),
                "max_genomes": cfg.get("max_genomes"),
                "abundance_table": cfg.get("abundance_table") or cfg.get("abundance") or "",
            },
        )()
        # Prefer writing YAML then running when this is invoked in-process.
        paths = setup_camisim_generate(args)
        yaml_path = paths.get("config") or paths.get("yaml")
        if yaml_path:
            import yaml

            mapped = yaml.safe_load(Path(yaml_path).read_text(encoding="utf-8")) or {}
            extra = cfg.get("extra_flags") or ""
            if extra:
                mapped["extra_flags"] = extra
                mapped["reads_generator_flags"] = extra
            if cfg.get("max_genomes") is not None:
                mapped["max_genomes"] = cfg.get("max_genomes")
            if cfg.get("abundance_table"):
                mapped["abundance_table"] = cfg.get("abundance_table")
            if extra or cfg.get("abundance_table") or cfg.get("max_genomes") is not None:
                Path(yaml_path).write_text(yaml.dump(mapped), encoding="utf-8")
        if cfg.get("run", True) and yaml_path:
            result = run_from_config(yaml_path)
            return [str(p) for p in (result.get("reads") or [])]
        return [paths.get("pipeline") or ""]


class CustomReadsGenerator(ReadsGenerator):
    def __init__(self, name: str):
        self.name = str(name).strip()

    def generate(self, metadata, config):
        spec = lookup_reads_generator(self.name)
        path = Path(tool_path(spec, self.name)).expanduser()
        cfg = attach_reads_flags(self.name, dict(config or {}))
        py_fn = _try_python_callable(path, self.name)
        if py_fn is not None:
            out = py_fn(_job_spec(cfg), metadata, cfg)
            if not isinstance(out, (list, tuple)):
                raise TypeError(
                    f"{path} generate() must return list[str] of FASTQ paths, "
                    f"got {type(out).__name__}"
                )
            return [str(p) for p in out]
        return _run_cli_generator(path, metadata, cfg)


def _job_spec(cfg: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "abundance_table": cfg.get("abundance_table") or cfg.get("abundance"),
        "genome_dir": cfg.get("genome_dir"),
        "host_genome": cfg.get("host_genome"),
        "host_fraction": cfg.get("host_fraction"),
        "n_samples": cfg.get("n_samples"),
        "total_reads": cfg.get("total_reads") or cfg.get("N_reads"),
        "output_dir": cfg.get("output_dir"),
        "stage": cfg.get("stage") or "generate",
        "annotator": cfg.get("annotator_name") or cfg.get("annotator"),
        "extra_ids": extra_ids_for_generator(cfg.get("reads_generator"), cfg),
        "gzip_reads": bool(cfg.get("gzip_reads")),
        "max_genomes": cfg.get("max_genomes"),
    }


def _try_python_callable(path: Path, name: str) -> Optional[Callable]:
    if path.suffix.lower() != ".py" or not path.is_file():
        return None
    try:
        spec = importlib.util.spec_from_file_location(
            f"samovar_custom_reads_{name}", path
        )
        if spec is None or spec.loader is None:
            return None
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
    except Exception:
        return None
    fn = getattr(module, "generate", None)
    if callable(fn):
        return fn
    cls = getattr(module, "ReadsGenerator", None)
    if cls is None:
        return None
    try:
        inst = cls()
    except Exception:
        return None
    run = getattr(inst, "generate", None) or getattr(inst, "run", None)
    return run if callable(run) else None


def _run_cli_generator(
    path: Path,
    metadata: Optional[pd.DataFrame],
    config: Dict[str, Any],
) -> List[str]:
    output_dir = config.get("output_dir")
    if not output_dir:
        raise ValueError(
            f"CLI reads_generator {path} needs output_dir in config "
            "(or define generate() in a Python module)."
        )
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    cmd: List[str] = [str(path), "-o", str(out)]
    abundance = config.get("abundance_table") or config.get("abundance")
    if abundance:
        cmd.extend(["-i", str(abundance)])
    if config.get("genome_dir"):
        cmd.extend(["--genome-dir", str(config["genome_dir"])])
    if config.get("host_genome"):
        cmd.extend(["--host-genome", str(config["host_genome"])])
    if config.get("host_fraction") not in (None, ""):
        cmd.extend(["--host-fraction", str(config["host_fraction"])])
    if config.get("n_samples") not in (None, ""):
        cmd.extend(["--n-samples", str(int(config["n_samples"]))])
    total = config.get("total_reads") or config.get("N_reads")
    if total not in (None, ""):
        cmd.extend(["--total-reads", str(int(total))])
    if config.get("seed") is not None:
        cmd.extend(["--seed", str(config["seed"])])
    from samovar.regenerate import finite_max_genomes

    limit = finite_max_genomes(config.get("max_genomes"), default_from_env=False)
    if limit is not None:
        cmd.extend(["--max-genomes", str(limit)])
    if config.get("model"):
        cmd.extend(["--model", str(config["model"])])
    if config.get("gzip_reads"):
        cmd.append("--gzip-reads")
    stage = str(config.get("stage") or "generate")
    cmd.extend(["--stage", stage])
    annot = config.get("annotator_name") or config.get("annotator")
    if annot:
        cmd.extend(["--annotator", str(annot)])
    for eid in extra_ids_for_generator(config.get("reads_generator"), config):
        cmd.extend(["--read-type", eid])
    meta_tmp = None
    try:
        if metadata is not None:
            import tempfile

            handle = tempfile.NamedTemporaryFile(
                mode="w", suffix=".csv", delete=False, encoding="utf-8"
            )
            metadata.to_csv(handle.name, index=False)
            handle.close()
            meta_tmp = handle.name
            cmd.extend(["-m", meta_tmp])
        extra = list(config.get("extra_argv") or extra_flags_argv(config.get("extra_flags")))
        cmd.extend(extra)
        if path.suffix.lower() == ".py":
            cmd = [sys.executable, *cmd]
        subprocess.run(cmd, check=True)
    finally:
        if meta_tmp:
            Path(meta_tmp).unlink(missing_ok=True)
    return _collect_fastq(out)


def _collect_fastq(output_dir: Path) -> List[str]:
    found: List[str] = []
    if not output_dir.is_dir():
        return found
    for path in sorted(output_dir.rglob("*")):
        if path.is_file() and is_fastq_name(path.name):
            found.append(str(path))
    if not found:
        raise ValueError(f"Custom reads_generator wrote no FASTQ under {output_dir}")
    return found


def get_reads_generator(name: Optional[str]) -> ReadsGenerator:
    kind, canon = resolve_reads_generator(name)
    if kind == "builtin":
        if canon == "iss":
            return IssReadsGenerator()
        return CamisimReadsGenerator(canon)
    lookup_reads_generator(canon)
    return CustomReadsGenerator(canon)


def alias_fastq_with_extra_ids(
    primary_r1: Union[str, Path],
    primary_r2: Union[str, Path],
    extra_ids: Sequence[str],
    *,
    gzip_reads: bool = False,
    read_type: str = "",
) -> List[str]:
    """Copy ``{stem}_R*`` to ``{stem}_{id}_R*`` and optionally tag ``read_type:``."""
    from samovar.camisim import tag_fastq_file

    written = [str(primary_r1), str(primary_r2)]
    r1 = Path(primary_r1)
    r2 = Path(primary_r2)
    if read_type:
        if r1.is_file():
            tag_fastq_file(r1, r1, read_type, "")
        if r2.is_file():
            tag_fastq_file(r2, r2, read_type, "")
    from samovar.seqio import sample_name_from_r1

    prefix = str(r1.parent / sample_name_from_r1(r1))
    for eid in extra_ids:
        dest_r1, dest_r2 = fastq_pair_paths(f"{prefix}_{eid}", gzip_reads=gzip_reads)
        if not r2.is_file():
            dest_r1 = f"{prefix}_{eid}.fastq" + (".gz" if gzip_reads else "")
        if Path(primary_r1).is_file() and dest_r1 != str(primary_r1):
            shutil.copy2(primary_r1, dest_r1)
            written.append(dest_r1)
        if Path(primary_r2).is_file() and dest_r2 != str(primary_r2):
            shutil.copy2(primary_r2, dest_r2)
            written.append(dest_r2)
        tag = eid if not read_type else read_type
        if tag and Path(dest_r1).is_file():
            tag_fastq_file(dest_r1, dest_r1, tag, "")
        if tag and Path(dest_r2).is_file():
            tag_fastq_file(dest_r2, dest_r2, tag, "")
    return written


def has_hybrid_reads(path: Union[str, Path]) -> bool:
    """Recognize explicitly tagged short + ONT reads in one canonical FASTQ."""
    from samovar.camisim import extract_read_type
    from samovar.seqio import iter_fastq_records

    kinds = set()
    if not Path(path).is_file():
        return False
    for header, *_ in iter_fastq_records(path):
        tech = extract_read_type(header)
        if not tech:
            return False  # Untagged input needs an explicit generator selection.
        if tech in {"ont", "nanosim3"}:
            kinds.add("long")
        elif tech in {"illumina", "art", "wgsim", "bgi", "mgi"}:
            kinds.add("short")
        if len(kinds) == 2:
            return True
    return False


def _simulate_camisim_sample(
    name, counts, available_genomes, output_dir, sample, annotator, *,
    model, cpus, seed, gzip_reads, flags, ids, config,
):
    """Sequence the regenerated community with the selected CAMISIM backend."""
    import yaml

    from samovar.camisim import default_generate_config, run_from_config
    from samovar.seqio import FASTQ_R1_SUFFIXES, list_r1_files, sample_name_from_r1

    work = Path(output_dir).resolve() / ".camisim" / annotator / sample
    work.mkdir(parents=True, exist_ok=True)
    cfg = default_generate_config(
        genome_dir=str(work), output_dir=str(work), host_genome="",
        n_samples=1, total_reads=sum(counts.values()), host_fraction="0",
        seed=seed, model=model, cores=cpus,
        mode=camisim_mode_for_reads_generator(name, config.get("camisim_mode")),
    )
    cfg["genome_rows"] = [
        {"genome_ID": taxid, "NCBI_ID": taxid, "OTU": taxid,
         "path": str(Path(available_genomes[taxid]).resolve()),
         "novelty_category": "known_strain", "host": "0"}
        for taxid in counts
    ]
    total = sum(counts.values())
    cfg["communities"] = [{taxid: amount / total for taxid, amount in counts.items()}]
    if cfg["mode"] != "table":
        # Canonical regeneration tables contain read counts. CAMISIM accepts
        # organism abundance and applies genome lengths itself.
        from samovar.profiles import change_basis, metadata
        from samovar.seqio import fasta_handle
        lengths = {}
        for taxid in counts:
            with fasta_handle(available_genomes[taxid]) as handle:
                lengths[taxid] = sum(len(line.strip()) for line in handle if not line.startswith(">"))
        community = pd.DataFrame({"taxid": list(counts), "N_sample": list(counts.values())})
        organisms, conversion = change_basis(community, metadata(), "organisms", lengths)
        cfg["communities"] = [dict(zip(organisms.taxid, organisms.N_sample))]
        cfg["abundance_conversion"] = conversion
    cfg["extra_flags"] = shlex.join(flags)
    config_path = work / "camisim.yaml"
    config_path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
    run_from_config(str(config_path))
    r1 = find_fastq_mate(work / "initial", "1_full")
    if r1 is None or not r1.stat().st_size:
        raise RuntimeError(f"{name} produced no regenerated reads for {sample}/{annotator}")
    if name == "hybrid" and not has_hybrid_reads(r1):
        raise RuntimeError(f"hybrid regeneration needs both short and ONT reads for {sample}/{annotator}")
    p1, p2 = fastq_pair_paths(
        str(Path(output_dir) / f"{sample}_{annotator}"), gzip_reads=gzip_reads
    )
    previous = find_fastq_mate(output_dir, f"{sample}_{annotator}")
    if previous is not None and not previous.name.endswith(FASTQ_R1_SUFFIXES):
        p1 = str(previous)
    for mate, dest in zip(("R1", "R2"), (Path(p1), Path(p2))):
        src = find_fastq_mate(work / "initial", "1_full", mate)
        if src is not None:
            with open_text(src) as source, open_text(dest, "wt") as target:
                shutil.copyfileobj(source, target)
        else:
            dest.unlink(missing_ok=True)
    # A stale short-only cache may have used the other compression format.
    for alternate in fastq_pair_paths(
        str(Path(output_dir) / f"{sample}_{annotator}"), gzip_reads=not gzip_reads
    ):
        if alternate not in (p1, p2):
            Path(alternate).unlink(missing_ok=True)
    # Preserve the original libraries alongside the classifier's merged R1.
    if cfg.get("mode") == "hybrid":
        for library in list_r1_files(work / "initial", include_libraries=True):
            stem = sample_name_from_r1(library)
            if stem == "1_full":
                continue
            for mate in ("R1", "R2"):
                src = find_fastq_mate(work / "initial", stem, mate)
                if src is None:
                    continue
                dest = Path(output_dir) / (f"{sample}_{annotator}_" + src.name[2:] + (".gz" if gzip_reads else ""))
                previous = find_fastq_mate(output_dir, f"{sample}_{annotator}_{stem[2:]}", mate)
                with open_text(src) as source, open_text(dest, "wt") as target:
                    shutil.copyfileobj(source, target)
                if previous is not None and previous != dest:
                    previous.unlink()
                alternate = dest.with_suffix("") if gzip_reads else Path(str(dest) + ".gz")
                alternate.unlink(missing_ok=True)
    if ids:
        alias_fastq_with_extra_ids(p1, p2, ids, gzip_reads=gzip_reads)


def _simulate_library_templates(sample_tables, available_genomes, output_dir, *, annotator_cols,
                                total_amount, model, read_length, cpus, seed, gzip_reads,
                                reads_generator, metadata, config, genome_dir):
    """Apply one mode-aware library plan through the ordinary simulator adapters."""
    import json
    import tempfile
    from collections import Counter
    from samovar.config import write_reads_manifest
    from samovar.regenerate import library_templates, community_libraries, _allocate_community_total, rng_for
    from samovar.seqio import _library_scope, iter_fastq_records
    from samovar.parse_annotators import extract_true_taxid
    from samovar.genome_index import resolve_reference_taxid, numeric_taxid_stem
    from samovar.camisim import tag_read_id

    templates = config.get('_library_templates') or library_templates(config)
    if not templates:
        return False
    communities = {}
    for sample, table in sample_tables.items():
        for source in annotator_cols:
            if 'N_' + source not in table:
                continue
            name = f'{sample}_{source}'
            identity = (sample, source)
            if name in communities and communities[name] != identity:
                raise ValueError(f'Regenerated sample name {name!r} is ambiguous for {communities[name]!r} and {identity!r}')
            communities[name] = identity
    output = Path(output_dir)
    scratch = output / '.tmp'
    scratch.mkdir(parents=True, exist_ok=True)
    references = {}
    from samovar.genome_index import _file_sha256
    for requested, path in available_genomes.items():
        actual = (config.get('_marker_truth') or {}).get(str(requested))
        if not actual:
            actual = numeric_taxid_stem(resolve_reference_taxid(path))
        if not actual:
            raise ValueError(f'Cannot establish actual taxonomy of selected reference {path}')
        stat = Path(path).stat()
        references[str(requested)] = {'path': str(Path(path).resolve()), 'actual_taxid': actual,
                                      'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns,
                                      'fasta_sha256': _file_sha256(Path(path), decompress=True)}
    plan = {'schema_version': 1, 'mode': config.get('regeneration_mode', 'direct'),
            'source_tools': config.get('source_tools') or [], 'communities': [],
            'source_profiles': {path.stem: str(path.resolve()) for path in Path(config['observed_abundance_dir']).glob('*.csv')}
                               if config.get('observed_abundance_dir') else {},
            'references': references,
            'configuration': {'regeneration': config.get('regeneration') or {}, 'N_reads': config.get('N_reads'),
                              'seed': seed, 'mode': config.get('regeneration_mode', 'direct')}}
    if config.get('_selected_regeneration_modes'):
        plan['configuration']['selected_modes'] = config['_selected_regeneration_modes']
    settings = config.get('regeneration') or {}
    if 'silva_16s' in settings:
        plan['mapping_sha256'] = _file_sha256(Path(settings['silva_16s']['mapping']))
        plan['truth_basis'] = 'mapped_16s_marker'
    manifest = []
    with tempfile.TemporaryDirectory(prefix='regeneration_', dir=scratch) as folder:
        if 'ani' in settings:
            from samovar.regeneration_reference import simulate_reference
            simulated = {}
            for i, (taxid, path) in enumerate(available_genomes.items()):
                dest = Path(folder) / f'reference_{i}.fa'
                references[str(taxid)]['ani'] = simulate_reference(
                    path, dest, str(taxid), settings['ani'], seed)
                simulated[taxid] = str(dest)
            available_genomes = simulated
        for sample, table in sample_tables.items():
            for source in annotator_cols:
                column = 'N_' + source if 'N_' + source in table else None
                if column is None:
                    continue
                libraries, lineage = community_libraries(config, templates, sample, source)
                community = f'{sample}_{source}'
                requested_depth = total_amount if total_amount is not None else config.get('N_reads')
                depth = int(requested_depth if requested_depth is not None else round(table[column].sum())) if table[column].sum() > 0 else 0
                if depth < 0:
                    raise ValueError('Regenerated community depth must be nonnegative')
                allocations = _allocate_community_total(pd.Series({lib['library_id']: lib['weight'] for lib in libraries}), depth)
                entry = {'sample_id': community, 'table_sample': sample, 'source_tool': source,
                         'lineage': lineage, 'requested_fragments': depth, 'libraries': [],
                         'requested_abundance': {str(taxid): float(value) for taxid, value in zip(table.taxid, table[column]) if value > 0}}
                for lib in libraries:
                    requested_length = lib.get('read_length') or read_length
                    pool = (_library_scope(lib['pool'], source) if lineage['kind'] == 'direct' and lib['pool']
                            else 'synthetic_' + community if lineage['kind'] != 'direct' else '')
                    count = int(allocations[lib['library_id']])
                    effective_seed = int(rng_for(seed, community, lib['library_id']).integers(0, 2**31-1))
                    backend = Path(folder) / _library_scope(community, lib['library_id'])
                    local = dict(config)
                    local.pop('initial_reads_manifest', None)
                    local.pop('regeneration', None)
                    local.pop('metagenome_generator', None)
                    local['reads_generator'] = lib['reads_generator']
                    flags = shlex.join(extra_flags_argv(lib.get('extra_flags', '')) + extra_flags_argv(config.get('reads_generator_flags') or ''))
                    local['reads_generator_flags'] = flags
                    local['extra_flags'] = flags
                    from samovar.tool_spec import seed_from_argv
                    effective_seed = seed_from_argv(attach_reads_flags(lib['reads_generator'], local)['extra_argv'], effective_seed)
                    local['filename_ids'] = []
                    local['N_reads'] = local['total_reads'] = count
                    observed = table[['taxid', column]].rename(columns={column: 'N_simulation'})
                    from samovar.table2iss import _scale_amounts
                    observed['N_simulation'] = _scale_amounts(observed['N_simulation'].tolist(), count)
                    simulate_from_sample_tables({community: observed}, available_genomes, str(backend),
                                                annotator_cols={'simulation': 'N_simulation'}, total_amount=count,
                                                model=lib.get('model') or model, read_length=requested_length,
                                                cpus=cpus, seed=effective_seed, gzip_reads=gzip_reads,
                                                reads_generator=lib['reads_generator'], extra_ids=[],
                                                metadata=metadata, config=local, genome_dir=genome_dir)
                    one = find_fastq_mate(backend, f'{community}_simulation')
                    two = find_fastq_mate(backend, f'{community}_simulation', 'R2')
                    if one is None or (lib['layout'] == 'pe' and two is None):
                        raise RuntimeError(f"Generator {lib['reads_generator']} did not produce {lib['layout']} library {community}/{lib['library_id']}")
                    truth = Counter()
                    if lib['layout'] == 'pe':
                        from itertools import zip_longest
                        from samovar.seqio import fastq_record_id
                        for left, right in zip_longest(iter_fastq_records(one), iter_fastq_records(two)):
                            if left is None or right is None or fastq_record_id(left[0]) != fastq_record_id(right[0]):
                                raise ValueError(f'Generated paired IDs/order differ for {community}/{lib["library_id"]}')
                    suffix = '.fastq.gz' if gzip_reads else '.fastq'
                    stem = _library_scope(community, lib['library_id'])
                    paths = [(one, 'R1'), (two, 'R2')] if lib['layout'] == 'pe' else [(one, '')]
                    lengths = {}
                    for path, mate in paths:
                        histogram = Counter()
                        dest = output / (stem + ('_' + mate if mate else '') + suffix)
                        pending = dest.with_name('.pending.' + dest.name)
                        with open_text(pending, 'wt') as handle:
                            for header, sequence, plus, quality in iter_fastq_records(path):
                                histogram[len(sequence.rstrip('\r\n'))] += 1
                                requested = extract_true_taxid(header)
                                if requested not in references:
                                    raise ValueError(f'Regenerated read has missing reference/truth: {header.strip()}')
                                actual = references[requested]['actual_taxid']
                                header = tag_read_id(header, lib['technology'], actual).replace('taxid:', f'requested:{requested}|taxid:', 1)
                                handle.write(header + '\n' + sequence + plus + quality)
                                if mate != 'R2':
                                    truth[actual] += 1
                        lengths[mate or 'SE'] = dict(histogram)
                        pending.replace(dest)
                        manifest.append({'sample_id': community, 'library_id': lib['library_id'],
                                         'path': str(dest.resolve()), 'technology': lib['technology'],
                                         'layout': lib['layout'], 'mate': mate, 'generation_id': source,
                                         'pool': pool, 'hybrid': lib['hybrid'],
                                         'settings': f"reads_generator={lib['reads_generator']};model={lib.get('model') or model};seed={effective_seed}"})
                    realized = sum(truth.values())
                    if count > 0 and not realized:
                        raise RuntimeError(f"Generator produced an empty positive-depth library {community}/{lib['library_id']}")
                    _, generator = resolve_reads_generator(lib['reads_generator'])
                    if generator in {'iss', 'art'} and any(
                            size != requested_length for counts in lengths.values() for size in counts):
                        logger.warning(
                            '%s/%s: %s simulator profile takes precedence over requested read_length=%s. '
                            'Observed lengths before QC (bp: reads) %s. Reads were not trimmed.',
                            community, lib['library_id'], generator, requested_length, lengths,
                        )
                    entry['libraries'].append({**lib, 'pool': pool, 'requested_fragments': count,
                                               'requested_read_length': requested_length,
                                               'read_length_counts': lengths,
                                               'realized_fragments': realized, 'seed': effective_seed,
                                               'actual_truth': dict(truth)})
                plan['communities'].append(entry)
    pending = output / '.regeneration.pending.json'
    pending.write_text(json.dumps(plan, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    pending.replace(output / '.regeneration.json')
    pending_manifest = write_reads_manifest(str(output / '.reads_manifest.pending.tsv'), manifest)
    Path(pending_manifest).replace(output / 'reads_manifest.tsv')
    return True


def simulate_from_sample_tables(
    sample_tables: Dict[str, pd.DataFrame],
    available_genomes: Dict[str, str],
    output_dir: str,
    *,
    annotator_cols: Dict[str, str],
    total_amount: Optional[int] = None,
    model: str = "hiseq",
    read_length: int = 150,
    cpus: int = 2,
    seed: int = 42,
    gzip_reads: bool = False,
    reads_generator: Optional[str] = None,
    extra_flags: Optional[Sequence[str]] = None,
    extra_ids: Optional[Sequence[str]] = None,
    metadata: Optional[pd.DataFrame] = None,
    config: Optional[Dict[str, Any]] = None,
    genome_dir: str = "",
) -> None:
    """Simulate per-sample abundance tables with the selected reads generator."""
    from samovar.table2iss import (
        _annotator_from_n_col,
        _emit_empty_for_annotators,
        _n_columns,
        generate_reads_metagenome,
        iss_cli_extra_flags,
        split_metagenome_to_samples,
    )

    cfg = dict(config or {})
    if cfg.get('initial_reads_manifest') or cfg.get('regeneration'):
        if _simulate_library_templates(sample_tables, available_genomes, output_dir,
                                       annotator_cols=annotator_cols, total_amount=total_amount,
                                       model=model, read_length=read_length, cpus=cpus, seed=seed,
                                       gzip_reads=gzip_reads, reads_generator=reads_generator,
                                       metadata=metadata, config=cfg, genome_dir=genome_dir):
            return
    if not cfg.get("metagenome_generator"):
        cfg = attach_reads_flags(reads_generator, cfg)
    from samovar.tool_spec import seed_from_argv
    seed = seed_from_argv(extra_flags or cfg.get("extra_argv") or [], seed)
    sample_names = list(sample_tables)
    annotators = list(annotator_cols.keys()) or ["any"]
    meta_name = cfg.get("metagenome_generator")
    if meta_name:
        from samovar.metagenome_generators import (
            attach_metagenome_flags,
            get_metagenome_generator,
            resolve_metagenome_generator,
        )

        cfg = attach_metagenome_flags(meta_name, cfg)
        mkind, mcanon = resolve_metagenome_generator(meta_name)
        seed = seed_from_argv(extra_flags or cfg.get("extra_argv") or [], seed)
        flags = list(
            extra_flags or cfg.get("extra_argv") or extra_flags_argv(cfg.get("extra_flags"))
        )
        if mkind == "custom":
            import tempfile

            gen = get_metagenome_generator(mcanon)
            for annotator_name in annotators:
                with tempfile.TemporaryDirectory() as tmp:
                    csv_path = Path(tmp) / f"{annotator_name}.csv"
                    _write_annotator_abundance_csv(
                        sample_tables, annotator_name, csv_path
                    )
                    job = dict(cfg)
                    job.update(
                        {
                            "abundance_table": str(csv_path),
                            "output_dir": output_dir,
                            "genome_dir": genome_dir or cfg.get("genome_dir"),
                            "stage": "regenerate",
                            "annotator_name": annotator_name,
                            "annotator": annotator_name,
                            "gzip_reads": gzip_reads,
                            "extra_argv": flags,
                            "seed": seed,
                            "model": model,
                        }
                    )
                    gen.generate(metadata, job)
            return
        reads_generator = mcanon

    kind, canon = resolve_reads_generator(reads_generator or cfg.get("reads_generator"))
    flags = list(extra_flags or cfg.get("extra_argv") or extra_flags_argv(cfg.get("extra_flags")))
    ids = list(extra_ids if extra_ids is not None else extra_ids_for_generator(canon, cfg))
    if kind == "builtin" and canon == "hybrid":
        ids = []
    os_makedirs = __import__("os").makedirs
    os_path = __import__("os").path
    rmtree = shutil.rmtree

    if kind == "custom":
        import tempfile

        gen = CustomReadsGenerator(canon)
        for annotator_name in annotators:
            with tempfile.TemporaryDirectory() as tmp:
                csv_path = Path(tmp) / f"{annotator_name}.csv"
                _write_annotator_abundance_csv(
                    sample_tables, annotator_name, csv_path
                )
                job = dict(cfg)
                job.update(
                    {
                        "abundance_table": str(csv_path),
                        "output_dir": output_dir,
                        "genome_dir": genome_dir or cfg.get("genome_dir"),
                        "stage": "regenerate",
                        "annotator_name": annotator_name,
                        "gzip_reads": gzip_reads,
                        "extra_argv": flags,
                        "seed": seed,
                        "model": model,
                    }
                )
                gen.generate(metadata, job)
        return

    os_makedirs(output_dir, exist_ok=True)
    pool_dir = os_path.join(output_dir, ".tmp", "iss")
    if canon == "iss":
        os_makedirs(pool_dir, exist_ok=True)
    read_type = _READ_TYPE_FOR.get(canon, "") if kind == "builtin" else ""
    with iss_cli_extra_flags(flags):
        for annotator_name in annotators:
            sample_source_counts: Dict[str, Dict[str, int]] = {}
            total_by_taxid: Dict[str, int] = {}
            for sample_name, table in sample_tables.items():
                counts: Dict[str, int] = {}
                n_col = next(
                    (
                        col
                        for col in _n_columns(table)
                        if _annotator_from_n_col(col) == annotator_name
                    ),
                    None,
                )
                if n_col is not None and not table.empty:
                    from samovar.table2iss import _scale_amounts

                    amounts = _scale_amounts(table[n_col].tolist(), total_amount)
                    taxids = table["taxid"].tolist()
                    for taxid, n_reads in zip(taxids, amounts):
                        taxid = str(taxid)
                        if taxid not in available_genomes or n_reads <= 0:
                            continue
                        counts[taxid] = counts.get(taxid, 0) + int(n_reads)
                        total_by_taxid[taxid] = total_by_taxid.get(taxid, 0) + int(
                            n_reads
                        )
                sample_source_counts[sample_name] = counts

            genome_ids = [taxid for taxid, n_reads in total_by_taxid.items() if n_reads > 0]
            if not genome_ids:
                _emit_empty_for_annotators(
                    output_dir, sample_names, [annotator_name], gzip_reads=gzip_reads
                )
                continue

            from samovar.add_annotator import annotator_fastqs_complete

            cached = annotator_fastqs_complete(
                output_dir, sample_names, annotator_name, gzip_reads=gzip_reads
            )
            if cached and canon == "hybrid":
                cached = all(has_hybrid_reads(
                    find_fastq_mate(output_dir, f"{sample}_{annotator_name}") or ""
                ) for sample in sample_names)
            if cached:
                logger.info(
                    "Skipping %s for %s: regenerated FASTQs already present",
                    canon,
                    annotator_name,
                )
                continue

            if canon != "iss":
                for sample_index, (sample_name, counts) in enumerate(sample_source_counts.items()):
                    if not counts:
                        _emit_empty_for_annotators(
                            output_dir, [sample_name], [annotator_name], gzip_reads=gzip_reads
                        )
                        continue
                    _simulate_camisim_sample(
                        canon, counts, available_genomes, output_dir, sample_name,
                        annotator_name, model=model, cpus=cpus,
                        seed=seed + annotators.index(annotator_name) + sample_index,
                        gzip_reads=gzip_reads, flags=flags, ids=ids, config=cfg,
                    )
                continue

            r1_full, r2_full = generate_reads_metagenome(
                genome_files=[available_genomes[taxid] for taxid in genome_ids],
                output_dir=pool_dir,
                amount=[total_by_taxid[taxid] for taxid in genome_ids],
                read_length=read_length,
                sample_name="full",
                annotator_name=annotator_name,
                model=model,
                genome_ids=genome_ids,
                cpus=cpus,
                seed=seed + annotators.index(annotator_name),
                gzip_reads=gzip_reads,
            )
            split_metagenome_to_samples(
                r1_full,
                r2_full,
                sample_source_counts,
                output_dir,
                annotator_name,
                gzip_reads=gzip_reads,
            )
            if ids or read_type:
                for sample_name in sample_names:
                    p1, p2 = fastq_pair_paths(
                        os_path.join(output_dir, f"{sample_name}_{annotator_name}"),
                        gzip_reads=gzip_reads,
                    )
                    alias_fastq_with_extra_ids(
                        p1,
                        p2,
                        ids,
                        gzip_reads=gzip_reads,
                        read_type=read_type if read_type != "hybrid" else "",
                    )
    if canon == "iss":
        rmtree(pool_dir, ignore_errors=True)


def _write_annotator_abundance_csv(
    sample_tables: Dict[str, pd.DataFrame],
    annotator_name: str,
    dest: Path,
) -> None:
    from samovar.table2iss import _annotator_from_n_col, _n_columns

    frames = []
    for sample, table in sample_tables.items():
        if table is None or table.empty or "taxid" not in table.columns:
            continue
        n_col = next(
            (
                col
                for col in _n_columns(table)
                if _annotator_from_n_col(col) == annotator_name
            ),
            None,
        )
        if n_col is None:
            continue
        piece = table[["taxid", n_col]].copy()
        piece = piece.rename(columns={n_col: f"N_{sample}"})
        frames.append(piece)
    if not frames:
        pd.DataFrame(columns=["taxid"]).to_csv(dest, index=False)
        return
    out = frames[0]
    for piece in frames[1:]:
        out = out.merge(piece, on="taxid", how="outer")
    out = out.fillna(0)
    dest.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(dest, index=False)


def apply_table_regenerator(config_path: str) -> str:
    """Regenerate the generate YAML's abundance table, then point the YAML at the result."""
    import yaml

    path = Path(config_path)
    cfg = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    mode = str(cfg.get("table_reads_generator") or "").strip()
    source = str(cfg.get("abundance_table") or "").strip()
    if not mode or not source:
        return source
    from samovar.regenerate import regenerate_annotation_tables

    dest = path.parent / "regenerated_abundance"
    tables = regenerate_annotation_tables(
        source,
        dest,
        {
            "regeneration_mode": mode,
            "table_reads_generator": mode,
            "N_reads": int(cfg.get("total_reads") or cfg.get("N_reads") or 1000),
            "seed": cfg.get("seed", 42),
            "N": cfg.get("n_samples"),
        },
        select_best=False,
    )
    written = sorted(item for item in dest.glob("*.csv") if item.is_file())
    if not written and tables:
        chosen = dest / "abundance.csv"
        next(iter(tables.values())).to_csv(chosen, index=False)
        written = [chosen]
    if not written:
        raise RuntimeError(f"table regenerator {mode} wrote no abundance table")
    cfg["abundance_table"] = str(written[0].resolve())
    cfg.pop("table_reads_generator", None)
    path.write_text(yaml.safe_dump(cfg), encoding="utf-8")
    return cfg["abundance_table"]


def run_generate_from_yaml(config_path: str) -> List[str]:
    import yaml

    apply_table_regenerator(config_path)
    cfg = yaml.safe_load(Path(config_path).read_text(encoding="utf-8")) or {}
    meta_name = cfg.get("metagenome_generator")
    if meta_name:
        from samovar.metagenome_generators import (
            attach_metagenome_flags,
            get_metagenome_generator,
        )

        cfg = attach_metagenome_flags(meta_name, cfg)
        gen = get_metagenome_generator(meta_name)
    else:
        name = cfg.get("reads_generator") or "iss"
        gen = get_reads_generator(name)
    meta = None
    raw = cfg.get("samples_metadata") or cfg.get("metadata")
    if raw:
        meta = pd.read_csv(raw)
    cfg.setdefault("stage", "generate")
    return gen.generate(meta, cfg)


def write_custom_generate_script(base_dir: str, config_path: str, cores: int = 1) -> str:
    from samovar.paths import (
        python_path,
        repo_root,
        runtime_path_prefix,
        shell_source_install_env_snippet,
        shell_outdir_override_snippet,
    )

    base = Path(base_dir)
    generate_dir = base / ".generate"
    generate_dir.mkdir(parents=True, exist_ok=True)
    pipeline_path = generate_dir / "generate.sh"
    root = repo_root()
    py = python_path()
    tool_path_s = runtime_path_prefix()
    env_snippet = shell_source_install_env_snippet()
    pipeline_content = f"""# Setup
set -e
export SAMOVAR_ROOT="{root}"
{env_snippet}export PATH="${{SAMOVAR_PATH:+$SAMOVAR_PATH:}}{tool_path_s}:{root}/bin:$PATH"
export PYTHONPATH="{root / 'src'}${{PYTHONPATH:+:$PYTHONPATH}}"
PYTHON_PATH="${{PYTHON_PATH:-{py}}}"
if [ -z "$PYTHON_PATH" ] || [ ! -x "$PYTHON_PATH" ]; then
  PYTHON_PATH="$(command -v python3 || command -v python || true)"
fi
PYTHON_PATH="${{PYTHON_PATH:-python3}}"

out_dir="{base}"
{shell_outdir_override_snippet()}
mkdir -p "$out_dir"

"$PYTHON_PATH" -c "from samovar.reads_generators import run_generate_from_yaml; run_generate_from_yaml(r'{config_path}')"
"$PYTHON_PATH" -c "import sys, yaml; from pathlib import Path; from samovar.config import write_generated_reads_manifest; data = yaml.safe_load(Path(r'{config_path}').read_text()) or {{}}; write_generated_reads_manifest(sys.argv[1], type('A', (), data)())" "$out_dir"
"""
    pipeline_path.write_text(pipeline_content, encoding="utf-8")
    _ = cores
    return str(pipeline_path)
