import json
import os
import shlex
import re
import shutil
import sys
import warnings
import yaml
import argparse
from typing import Any, Dict, List, Mapping, Optional, Union
from dataclasses import dataclass
from pathlib import Path

from samovar.exec_control import CHECKPOINT_STEPS, resolve_window
from samovar.tool_spec import scheduler_threads
from samovar.paths import (
    absolute_path,
    add_output_dir_argument,
    ncbi_email,
    python_path,
    repo_root,
    command_argv,
    shell_outdir_override_snippet,
)
from samovar.table_regenerators import (
    apply_concat_choose_best_policy,
    flags_apply_to_regenerator,
    canonical_regeneration_modes,
)
from samovar.table_scorers import flags_apply_to_table_scorer
from samovar.sample_scorers import (
    flags_apply_to_sample_scorer,
    ingest_sample_score_settings,
    sample_qc_configured,
)
from samovar.sample_filters import (
    filter_candidates_enabled,
    filter_final_enabled,
    ingest_sample_filter_settings,
    parse_param_tokens,
    parse_sample_filter_stage,
    sample_filter_configured,
    validate_pipeline_sample_filters,
)
from samovar.reads_generators import (
    flags_apply_to_reads_generator,
    require_known_reads_generator,
)
from samovar.metagenome_generators import (
    flags_apply_to_metagenome_generator,
    require_known_metagenome_generator,
)
from samovar.scorers import is_scoring_flag_target
from samovar.reprofilers import (
    REPROFILER_FLAG_GROUPS,
    is_reprofiler_flag_target,
    require_known_reprofiler,
)
from samovar.genome_resolve import normalize_reannotation_level
from samovar.genome_fetcher import (
    DEFAULT_MAX_GENOME_MB,
    UNLIMITED_GENOME_MB,
    parse_genome_skip_list,
    parse_max_genome_mb,
)
from samovar.regenerate import DEFAULT_MAX_GENOMES, UNLIMITED_MAX_GENOMES, parse_max_genomes
from samovar.ground_truth import (
    GROUND_TRUTH_TABLE,
    normalize_regenerated_mode,
)
from samovar.qc import (
    default_postfix_for_qc,
    flags_apply_to_qc,
    parse_qc_postfix,
    require_known_qc,
)
from samovar.abundance_correctors import (
    EXPORT_FLAG_GROUPS,
    is_export_flag_target,
    is_skipped_export,
    require_known_export,
)
from samovar.main_config import (
    flags_target_matches,
    imported_flags_for_names,
    iter_tools,
    merge_flag_strings,
)

DEFAULT_OUTPUT_DIR = "samovar_out"


def _default_email() -> str:
    return ncbi_email()


def _cmd_basename(cmd: str) -> str:
    if not cmd:
        return ""
    return Path(command_argv(cmd)[0]).name.split(".")[0]


def _merge_annotator_launch_flags(
    annotators: List["AnnotatorConfig"],
    tool_flag_pairs: Optional[List],
) -> None:
    """Import ``tools.*[4]`` plus prepare ``--flags`` into each annotator's extra."""
    from samovar.paths import load_config

    tools = iter_tools(load_config())
    pairs = tool_flag_pairs or []
    groups = ("annotator", "annotators", "a", "ann", "feature", "features")
    for ann in annotators:
        cmd_base = _cmd_basename(ann.cmd)
        imported = imported_flags_for_names(tools, ann.run_name, ann.type, cmd_base)
        launch = []
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if flags_target_matches(
                target, ann.run_name, ann.type, cmd_base, groups=groups
            ):
                launch.append(flags)
        merged = merge_flag_strings(imported, ann.extra, *launch)
        ann.extra = merged or None


def _apply_translated_cli_flags(config: "PipelineConfig", args: argparse.Namespace) -> None:
    """Push --threads/--cores (and custom-flags) through flags-translate into child extras."""
    from samovar.main_config import lookup_tool_record
    from samovar.paths import load_config
    from samovar.tool_spec import apply_translated_flags

    canonical = {
        "--threads": config.cores,
        "--cores": config.cores,
    }
    canonical.update(dict(getattr(args, "custom_cli_flags", None) or {}))
    cfg = load_config()
    for ann in config.annotators or []:
        name = ann.type or ann.run_name
        rec = lookup_tool_record(cfg, name) or lookup_tool_record(cfg, ann.run_name)
        # Every shell command already passes its own -t / -z from the rule's
        # threads. A second copy from flags-translate used to win and pin the
        # whole machine (custom.sh saw -t twice; the last value was used).
        extra_canon = {
            key: value
            for key, value in canonical.items()
            if key not in {"--threads", "--cores"}
        }
        ann.extra = apply_translated_flags(
            ann.extra or "",
            name=name,
            record=rec,
            canonical=extra_canon,
        ) or None
    config.reads_generator_flags = apply_translated_flags(
        config.reads_generator_flags or "",
        name=config.reads_generator or "iss",
        record=lookup_tool_record(cfg, config.reads_generator or "iss"),
        canonical=(
            {k: v for k, v in canonical.items() if k not in {"--threads", "--cores"}}
            if str(config.reads_generator or "iss").lower() in {"iss", "insilicoseq"}
            else canonical
        ),
    ) or None
    if config.metagenome_generator:
        config.metagenome_generator_flags = apply_translated_flags(
            config.metagenome_generator_flags or "",
            name=config.metagenome_generator,
            record=lookup_tool_record(cfg, config.metagenome_generator),
            canonical=canonical,
        ) or None
    config.regeneration_extra_flags = apply_translated_flags(
        config.regeneration_extra_flags or "",
        name=(config.regeneration_mode or "direct"),
        record=lookup_tool_record(cfg, str(config.regeneration_mode or "")),
        canonical=canonical,
    ) or None
    config.scoring_flags = apply_translated_flags(
        config.scoring_flags or "",
        name="scoring",
        canonical=canonical,
    ) or None
    named_s = dict(config.scoring_tool_flags or {})
    for sname in list(named_s) + list(config.scoring_tools or []):
        named_s[sname] = apply_translated_flags(
            named_s.get(sname) or "",
            name=sname,
            record=lookup_tool_record(cfg, sname),
            canonical=canonical,
        )
    config.scoring_tool_flags = named_s or {}
    config.reprofiler_flags = apply_translated_flags(
        config.reprofiler_flags or "",
        name=config.reprofiler or "rfc2",
        record=lookup_tool_record(cfg, str(config.reprofiler or "")),
        canonical=canonical,
    ) or None


def _indent_bash(text: str, spaces: int = 2) -> str:
    pad = " " * spaces
    lines = text.strip("\n").split("\n")
    return "\n".join(pad + line if line.strip() else line for line in lines)


def _annotation_combine_bash(
    batch: str,
    reports: str,
    annotations: str,
    truth_suffix: str,
    incremental: bool,
) -> str:
    """Keep the batch combiner, and finalize when incremental sentinels exist."""
    if not incremental:
        return batch
    final = (
        '"$PYTHON_PATH" -m samovar.combine_tables finalize \\\n'
        f'    --annotations "$out_dir/{annotations}"{truth_suffix}'
    )
    return (
        f"if find \"$out_dir/{reports}\" -name '*.ingested' -print -quit | grep -q .; then\n"
        f"{_indent_bash(final, 2)}\n"
        "else\n"
        f"{_indent_bash(batch, 2)}\n"
        "fi"
    )


_CHECKPOINT_HOOKS = r"""
ckpt_event() {
  if [ -n "${SAMOVAR_EXEC_EVENTS:-}" ]; then
    printf '%s\t%s\t%s\t%s\n' "$1" "$2" "${3:-}" "${4:-}" >> "$SAMOVAR_EXEC_EVENTS" ||
      printf 'Warning: could not write checkpoint telemetry to %s\n' "$SAMOVAR_EXEC_EVENTS" >&2 || :
  fi
}

_samovar_active_stage=
ckpt_on_exit() {
  if [ "$1" -ne 0 ] && [ -n "$_samovar_active_stage" ]; then
    ckpt_event failed "$_samovar_active_stage" "$1"
  fi
}
trap 'ckpt_on_exit "$?"' EXIT

ckpt_skip() {
  if ! "$PYTHON_PATH" -m samovar.exec_control active "$1"; then
    _samovar_skip_reason="outside window"
    return 0
  fi
  _samovar_skip_reason="checkpoint reused"
  "$PYTHON_PATH" -m samovar.exec_control skip "$out_dir" "$1"
}

ckpt_finish() {
  "$PYTHON_PATH" -m samovar.exec_control mark "$out_dir" "$1"
  echo "[checkpoint] done $1"
}
"""


def _checkpoint_block(name: str, body: str) -> str:
    """Wrap a bash snippet so it is skipped when the named checkpoint exists.

    A stage that runs records its own wall clock. A skipped stage does not
    write a zero over the previous measurement.
    """
    quoted = shlex.quote(name)
    return (
        f"if ckpt_skip {quoted}; then\n"
        f"  echo \"[checkpoint] skip {name}\"\n"
        f"  ckpt_event skipped {quoted} \"$_samovar_skip_reason\"\n"
        f"else\n"
        f"  _samovar_active_stage={quoted}\n"
        f"  ckpt_event started {quoted}\n"
        f"  echo \"[checkpoint] run {name}\"\n"
        f"  _samovar_rt0=$(date +%s.%N)\n"
        f"{_indent_bash(body, 2)}\n"
        f"  _samovar_rt1=$(date +%s.%N)\n"
        f"  \"$PYTHON_PATH\" -m samovar.runtime record-stage "
        f"\"$out_dir\" {quoted} \"$_samovar_rt0\" \"$_samovar_rt1\"\n"
        f"  ckpt_finish {quoted}\n"
        f"  _samovar_active_stage=\n"
        f"  ckpt_event succeeded {quoted}\n"
        f"fi\n"
    )


# Shipped as ``python -m samovar.*``. They are not PATH binaries.
_IN_TREE_ANNOTATOR_MODULES = {
    "assembly": "samovar.assembly_profiling",
    "assembly_profiling": "samovar.assembly_profiling",
    "gc": "samovar.gc",
    "kmer": "samovar.kmer2",
    "kmer2": "samovar.kmer2",
    "kmer_encoder": "samovar.kmer_encoder",
    "kmer_cluster": "samovar.kmer_cluster",
    "length": "samovar.length",
    "constant_taxid": "samovar.baselines.constant_taxid",
    "constant9606": "samovar.baselines.constant_taxid",
    "dummy": "samovar.baselines.constant_taxid",
    "dummy9606": "samovar.baselines.constant_taxid",
}


def _portable_annotator_cmd(cmd: str, *, allow_python_script: bool = False) -> str:
    """Keep PATH names in YAML; exec resolves via PATH / install config.

    Absolute binaries the user passed explicitly are stored as-is.
    In-tree modules are stored as ``python -m samovar.<module>``.
    Warns (does not fail) if some other token is not on PATH and not in config.
    """
    if not allow_python_script:
        from samovar.main_config import lookup_tool_record
        from samovar.paths import load_config
        token = (command_argv(cmd) or [''])[0]
        record = lookup_tool_record(load_config(), token) or {}
        allow_python_script = record.get('type') == 'profiler'
    from samovar.paths import resolve_executable

    text = (cmd or "").strip()
    if not text:
        return text
    parts = command_argv(text)
    if "samovar." in text and parts[0] in {"python", "python3", sys.executable, python_path()}:
        return shlex.join([python_path(), *parts[1:]])
    token = parts[0]
    module = _IN_TREE_ANNOTATOR_MODULES.get(Path(token).name)
    if module:
        rest = parts[1:]
        return shlex.join([python_path(), "-m", module, *rest])
    path = Path(token).expanduser()
    if path.is_file():
        from samovar.tools_import import refuse_nonexecutable_annotator

        refuse_nonexecutable_annotator(text, allow_python_script=allow_python_script)
        return text
    resolved = (command_argv(resolve_executable(token, allow_python_script=True)) or [""])[0]
    if resolved and Path(resolved).expanduser().is_file():
        from samovar.tools_import import refuse_nonexecutable_annotator

        refuse_nonexecutable_annotator(resolved, allow_python_script=allow_python_script)
        return text
    if shutil.which(token):
        return text
    if path.is_absolute():
        print(
            f"Warning: annotator binary {token!r} was not found. "
            "Fix the path, or use the command name and set tools / tool_envs "
            "in ~/.config/samovar/config.json so exec can find it.",
            file=sys.stderr,
        )
    else:
        print(
            f"Warning: annotator {token!r} is not on PATH. "
            "Install it, or add its environment in ~/.config/samovar/config.json "
            f"(path, tools.{token}, or tool_envs.{token}) before exec.",
            file=sys.stderr,
        )
    return text


def _expand_indexed_database(cmd: str, db_path: str, extra: Optional[str]) -> tuple:
    """If ``db_path`` is a registered database name, substitute path and stored flags."""
    from samovar.db_spec import annotator_flags_for_db, lookup_database_record
    from samovar.paths import load_config

    token = (db_path or "").strip()
    if not token or token == ".":
        return db_path, extra
    as_path = Path(token).expanduser()
    if as_path.exists():
        return db_path, extra
    tool = Path(cmd).name.split(".")[0]
    rec = lookup_database_record(load_config(), tool, token)
    if rec is None:
        return db_path, extra
    resolved = str(rec.get("path") or "").strip() or db_path
    stored = annotator_flags_for_db(tool, resolved, str(rec.get("flags") or ""))
    merged = " ".join(p for p in (stored, extra or "") if p).strip() or None
    return resolved, merged


def _absolute_db_path(db_path: str) -> str:
    if not db_path or db_path == ".":
        return db_path or "."
    return absolute_path(db_path)


def _flag_database_label(token: str) -> str:
    """Database token as the user typed it in the annotator flag.

    A filesystem path contributes its final component. An indexed name such as
    ``standard_8GB`` is kept as written, even after it is resolved to a directory.
    """
    text = (token or "").strip()
    if not text or text == ".":
        return ""
    if "/" in text or text.startswith("~"):
        return Path(text.rstrip("/")).name
    return text


READS_MANIFEST_COLUMNS = (
    "sample_id",
    "path",
    "library_id",
    "technology",
    "layout",
    "mate",
    "generation_id",
    "repeat_id",
)
READS_MANIFEST_OPTIONAL = ("pool", "hybrid", "settings")
_READS_LAYOUTS = {"se", "pe", "interleaved"}
_READS_HYBRID = {"illumina", "ont", "pacbio", "bgi", "mgi", "1", "na", "selected"}


def load_reads_manifest(path: str) -> List[Dict[str, str]]:
    """Read schema version 1: one file per row. Filenames do not fill the fields."""
    import csv

    manifest = Path(path)
    if not manifest.is_file():
        raise ValueError(f"reads_manifest not found: {manifest}")
    with manifest.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = list(reader.fieldnames or [])
        required = list(READS_MANIFEST_COLUMNS)
        if header[: len(required)] != required:
            raise ValueError(
                "reads manifest version 1 requires columns " + ", ".join(required)
            )
        extra = header[len(required) :]
        allowed = [name for name in READS_MANIFEST_OPTIONAL if name in extra]
        if extra != allowed:
            raise ValueError(
                "reads manifest version 1 optional columns are pool, hybrid, settings"
            )
        rows: List[Dict[str, str]] = []
        seen: Dict[str, int] = {}
        for line_no, raw in enumerate(reader, start=2):
            row = {key: (raw.get(key) or "").strip() for key in header}
            for key in required:
                if key in {"mate", "generation_id", "repeat_id"}:
                    continue
                if not row[key]:
                    raise ValueError(f"reads manifest line {line_no}: {key} is required")
            layout = row["layout"].lower()
            if layout not in _READS_LAYOUTS:
                raise ValueError(f"reads manifest line {line_no}: unknown layout {row['layout']!r}")
            row["layout"] = layout
            if layout == "pe" and row["mate"] not in {"R1", "R2"}:
                raise ValueError(f"reads manifest line {line_no}: pe mate must be R1 or R2")
            hybrid = row.get("hybrid", "")
            if hybrid and hybrid.lower() not in _READS_HYBRID:
                raise ValueError(f"reads manifest line {line_no}: unknown hybrid {hybrid!r}")
            if hybrid:
                row["hybrid"] = hybrid.lower()
            file_path = Path(row["path"])
            if not file_path.is_absolute():
                file_path = manifest.parent / file_path
            file_path = file_path.resolve()
            if not file_path.is_file():
                raise ValueError(f"reads manifest line {line_no}: file not found: {file_path}")
            key = str(file_path)
            if key in seen:
                raise ValueError(
                    f"reads manifest duplicate path {file_path} (lines {seen[key]} and {line_no})"
                )
            seen[key] = line_no
            row["path"] = key
            rows.append(row)
    pairs: Dict[tuple, set] = {}
    for row in rows:
        if row["layout"] != "pe":
            continue
        pairs.setdefault((row["sample_id"], row["library_id"]), set()).add(row["mate"])
    for (sample_id, library_id), mates in pairs.items():
        if mates != {"R1", "R2"}:
            raise ValueError(
                f"reads manifest pe library {library_id!r} of sample {sample_id!r} needs both R1 and R2"
            )
    return rows


def write_reads_manifest(path: str, rows: List[Dict[str, str]]) -> str:
    """Write schema version 1. Empty pool, hybrid, and settings cells are kept."""
    import csv

    dest = Path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    header = list(READS_MANIFEST_COLUMNS) + list(READS_MANIFEST_OPTIONAL)
    with dest.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in header})
    return str(dest)


DEFAULT_GENERATION = "default"
_FASTQ_READY = (".fastq", ".fastq.gz", ".fq", ".fq.gz")


def generation_name_of(args: Any) -> str:
    name = str(getattr(args, "generation", None) or "").strip() or DEFAULT_GENERATION
    if name in {".", ".."} or "/" in name or "\\" in name:
        raise ValueError(f"generation name {name!r} must be a single path segment")
    return name


def _generation_folder(root: Path) -> Path:
    return root / ".generate" / "generations"


def generation_record_path(root: Path, name: str) -> Path:
    return _generation_folder(root) / f"{name}.json"


def generation_record(root: Path, name: str) -> Optional[Dict[str, Any]]:
    path = generation_record_path(root, name)
    if not path.is_file():
        return None
    try:
        loaded = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return None
    return loaded if isinstance(loaded, dict) else None


def iter_generations(root: Path) -> List[Dict[str, Any]]:
    folder = _generation_folder(root)
    if not folder.is_dir():
        return []
    records = []
    for path in sorted(folder.glob("*.json")):
        record = generation_record(root, path.stem)
        if record:
            records.append(record)
    return records


def effective_generation(args: Any) -> Dict[str, Any]:
    """Configuration a later generate must match. This is not the raw CLI string."""
    from samovar.metagenome_generators import library_template
    from samovar.paths import absolute_path

    name = generation_name_of(args)
    reads = str(getattr(args, "reads_generator", None) or "").strip().lower()
    meta = str(getattr(args, "metagenome_generator", None) or "").strip().lower()
    simulator = str(getattr(args, "simulator", None) or "iss").strip().lower()
    generator = meta or reads or simulator or "iss"
    abundance = str(getattr(args, "abundance_table", None) or "").strip()
    abundance_text = str(Path(abundance).resolve()) if abundance else ""
    n_samples = getattr(args, "n_samples", None)
    if abundance_text:
        from samovar.abundance import generation_sample_names

        samples = [str(sample) for sample in generation_sample_names(abundance_text, n_samples)]
        n_samples = len(samples)
    else:
        n_samples = 10 if n_samples is None else int(n_samples)
        samples = [str(index) for index in range(1, n_samples + 1)]
    genome = str(getattr(args, "genome_dir", None) or "").strip()
    host = str(getattr(args, "host_genome", None) or "").strip()
    accessions = sorted(str(item) for item in (getattr(args, "accessions", None) or []))
    locked = getattr(args, "genomes", None) or []
    if isinstance(locked, str):
        locked = [locked]

    def _num(value: Any) -> Optional[float]:
        if value in (None, ""):
            return None
        return float(value)

    return {
        "name": name,
        "reads_generator": reads or ("" if meta else "iss"),
        "metagenome_generator": meta,
        "simulator": simulator,
        "model": str(getattr(args, "model", None) or "hiseq"),
        "seed": int(42 if getattr(args, "seed", None) is None else args.seed),
        "n_samples": int(n_samples),
        "samples": samples,
        "total_reads": int(2000 if getattr(args, "total_reads", None) is None else args.total_reads),
        "host_fraction": str(
            "RANDOM" if getattr(args, "host_fraction", None) is None else args.host_fraction
        ),
        "abundance_table": abundance_text,
        "table_reads_generator": str(getattr(args, "table_reads_generator", None) or ""),
        "extra_flags": str(getattr(args, "extra_flags", None) or "").strip(),
        "genome_dir": absolute_path(genome) if genome else "",
        "accessions": accessions,
        "host_genome": absolute_path(host) if host else "",
        "locked_genomes": sorted(str(Path(item).resolve()) if str(item) else "" for item in locked),
        "max_genomes": _num(getattr(args, "max_genomes", None)),
        "max_genome_mb": _num(getattr(args, "max_genome_mb", None)),
        "genome_skip_list": str(getattr(args, "genome_skip_list", None) or ""),
        "library": library_template(generator),
    }


def generation_reads_dir(identity: Mapping[str, Any]) -> str:
    name = str(identity["name"])
    if name == DEFAULT_GENERATION:
        return "initial"
    return str(Path("generations") / name)


def _expected_fastq(identity: Mapping[str, Any]) -> List[str]:
    layout = str((identity.get("library") or {}).get("layout") or "pe")
    names = []
    for sample in identity.get("samples") or []:
        if layout == "pe":
            names.extend((f"{sample}_full_R1.fastq", f"{sample}_full_R2.fastq"))
        else:
            names.append(f"{sample}_full_R1.fastq")
    return names


def _fastq_ready(path: Path) -> bool:
    if path.is_file() and path.stat().st_size > 0:
        return True
    gzipped = Path(str(path) + ".gz")
    return gzipped.is_file() and gzipped.stat().st_size > 0


def generation_complete(output_dir, name: str) -> bool:
    root = Path(output_dir)
    record = generation_record(root, name)
    if not record:
        return False
    directory = root / str(record.get("reads_dir") or "")
    expected = list(record.get("expected") or [])
    return bool(expected) and all(_fastq_ready(directory / filename) for filename in expected)


def admit_generation(output_dir, identity: Mapping[str, Any]) -> str:
    """Return ``add`` or ``resume``. A conflicting name raises before any write."""
    root = Path(output_dir)
    name = str(identity["name"])
    stored = generation_record(root, name)
    if not stored:
        if name != DEFAULT_GENERATION:
            _generated_manifest_settings(root)
        return "add"
    if stored.get("identity") != dict(identity):
        raise ValueError(
            f"generation {name!r} already exists with a different configuration; "
            "refusing to overwrite"
        )
    return "resume"


def commit_generation(output_dir, identity: Mapping[str, Any], config_path: str = "") -> Path:
    root = Path(output_dir)
    name = str(identity["name"])
    destination = generation_record_path(root, name)
    destination.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "identity": dict(identity),
        "reads_dir": generation_reads_dir(identity),
        "config": config_path,
        "expected": _expected_fastq(identity),
    }
    destination.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return destination


def _manifest_rows(path: Path) -> List[Dict[str, str]]:
    import csv

    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [{key: value or "" for key, value in row.items()} for row in reader]


def _generated_manifest_settings(root: Path):
    """Return whether the prepared run uses the generated TSV and its pool mapping."""
    config = root / '.log' / 'configs' / 'config_init.yaml'
    if not config.is_file():
        return True, None
    saved = yaml.safe_load(config.read_text()) or {}
    selected = saved.get('pool_source_manifest') or saved.get('reads_manifest')
    active = bool(selected and Path(selected).resolve() == (root / 'reads_manifest.tsv').resolve())
    if (saved.get('pool_groups') and not saved.get('pool_source_manifest')) or (
            active and 'pool_source_manifest' not in saved):
        raise ValueError('Run samovar prepare again before appending to this older generated run')
    return active, saved.get('pool_groups')


def recover_named_manifests(output_dir: str) -> None:
    """Finished FASTQ may outlive an interrupted manifest publication."""
    root = Path(output_dir)
    for record in iter_generations(root):
        identity = record['identity']
        name = identity['name']
        if name != DEFAULT_GENERATION and generation_complete(root, name):
            write_generated_reads_manifest(output_dir, argparse.Namespace(generation=name, **identity))


def write_generated_reads_manifest(output_dir: str, args: Any) -> Optional[str]:
    """Append FASTQ this generate has already produced. Skip unfinished files."""
    from samovar.seqio import (
        FASTQ_R1_SUFFIXES,
        _CAMISIM_TECH_TAIL,
        find_fastq_mate,
        list_r1_files,
        sample_name_from_r1,
        _library_scope,
    )

    root = Path(output_dir)
    dest = root / "reads_manifest.tsv"
    try:
        name = generation_name_of(args)
    except ValueError:
        name = DEFAULT_GENERATION
    record = generation_record(root, name)
    if record and record.get("reads_dir"):
        directory = root / str(record["reads_dir"])
    elif name != DEFAULT_GENERATION:
        directory = root / "generations" / name
    else:
        directory = root / "initial"
        if not directory.is_dir() or not list_r1_files(directory):
            directory = root
    if not directory.is_dir():
        return None
    generator = str(
        getattr(args, "reads_generator", None)
        or getattr(args, "simulator", None)
        or "iss"
    ).strip().lower()
    default_tech = {
        "ont": "ont",
        "nanosim": "ont",
        "nanosim3": "ont",
        "pacbio": "pacbio",
        "bgi": "bgi",
        "mgi": "mgi",
    }.get(generator, "illumina")
    parts = []
    seed = getattr(args, "seed", None)
    if seed not in (None, ""):
        parts.append(f"base_seed={seed}")
    model = getattr(args, "model", None)
    if model not in (None, ""):
        parts.append(f"model={model}")
    settings = ";".join(parts)
    previous = _manifest_rows(dest)
    staged_names = {
        f"{_library_scope(row['sample_id'], row['library_id'])}{suffix}"
        for row in previous
        for suffix in ("_R1.fastq", "_R1.fastq.gz", ".fastq", ".fastq.gz")
    }
    rows: List[Dict[str, str]] = []
    for path in list_r1_files(directory):
        if path.name in staged_names:
            continue  # QC may replace staged symlinks with ordinary working copies.
        sample = sample_name_from_r1(path)
        technology = default_tech
        library = default_tech
        tail = _CAMISIM_TECH_TAIL.search(sample)
        if tail and tail.group(1).lower() in _READS_HYBRID:
            technology = tail.group(1).lower()
            library = technology
            sample = sample[: tail.start()]
        stem = sample_name_from_r1(path)
        layout = str((record or {}).get("identity", {}).get("library", {}).get("layout") or "")
        mate = find_fastq_mate(directory, stem, "R2")
        paired = layout != "se" and path.name.endswith(FASTQ_R1_SUFFIXES)
        if paired and (mate is None or not _fastq_ready(mate)):
            continue
        if not _fastq_ready(path):
            continue
        if stem.endswith("_full"):
            sample = stem[: -len("_full")]
        if name != DEFAULT_GENERATION:
            library = name
            technology = str((record or {}).get("identity", {}).get("library", {}).get("technology") or technology)
            generation_id = name
        else:
            generation_id = generator or "iss"
        common = {
            "sample_id": sample,
            "library_id": library,
            "technology": technology,
            "generation_id": generation_id,
            "repeat_id": "",
            "pool": "",
            "hybrid": technology if technology in _READS_HYBRID and technology != default_tech else "",
            "settings": settings,
        }
        if paired:
            for label, src in (("R1", path), ("R2", mate)):
                rows.append({**common, "path": str(src.resolve()), "layout": "pe", "mate": label})
        else:
            rows.append({
                **common,
                "path": str(path.resolve()),
                "layout": "se",
                "mate": "",
            })
    if not rows:
        return None
    known = {str(Path(row["path"]).resolve()) for row in previous if row.get("path")}
    added = [row for row in rows if row["path"] not in known]
    if not added:
        return None
    rows = previous + added
    if name == DEFAULT_GENERATION:
        return write_reads_manifest(str(dest), rows)
    active, groups = _generated_manifest_settings(root)
    # Publish the source TSV last. On interruption exec can rediscover the
    # missing rows and finish staging without generating FASTQ again.
    pending = root / '.reads_manifest.tsv.pending'
    write_reads_manifest(str(pending), rows)
    if active:
        from samovar.seqio import stage_manifest_rows, stage_pool_groups

        if groups:
            stage_pool_groups(str(pending), str(root), groups)
        else:
            stage_manifest_rows(added, root / 'initial')
            record_reads_manifest(str(root), str(pending), rows)
    pending.replace(dest)
    return str(dest)


def record_reads_manifest(output_dir: str, manifest_path: str, rows: List[Dict[str, str]]) -> List[str]:
    """Store a copy and schema stamp. A changed hash clears read checkpoints.

    A run without a previous stamp keeps its checkpoints.
    """
    import hashlib
    import json

    log = Path(output_dir) / ".log"
    log.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256(
        json.dumps(rows, sort_keys=True, ensure_ascii=False).encode()
    ).hexdigest()
    stamp_path = log / "artifact_schemas.json"
    previous: Dict[str, Any] = {}
    old_hash = ""
    if stamp_path.is_file():
        try:
            loaded = json.loads(stamp_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            loaded = {}
        if isinstance(loaded, dict):
            previous = loaded
            old_hash = str((loaded.get("reads_manifest") or {}).get("sha256") or "")
    cleared: List[str] = []
    files = {}
    for row in rows:
        path = Path(row['path'])
        if path.is_file():
            stat = path.stat()
            files[str(path)] = [stat.st_size, stat.st_mtime_ns]
    old_files = (previous.get('reads_manifest') or {}).get('files')
    if old_hash == digest and old_files is not None and old_files != files:
        raise ValueError('Manifest source files changed; use a fresh run or branch instead of stale read checkpoints')
    if old_hash and old_hash != digest:
        from samovar.exec_control import CHECKPOINT_STEPS, clear_checkpoints

        for name in CHECKPOINT_STEPS:
            for marker in clear_checkpoints(output_dir, name):
                cleared.append(marker.stem)
            if name == "viz_reprofiled":
                break
    shutil.copy2(manifest_path, log / "reads_manifest.tsv")
    previous["reads_manifest"] = {"schema_version": 1, "sha256": digest, 'files': files}
    stamp_path.write_text(json.dumps(previous, indent=2) + "\n", encoding="utf-8")
    return cleared


@dataclass
class AnnotatorConfig:
    run_name: str
    type: str
    db_path: str
    cmd: str
    db_name: Optional[str] = None
    db_label: Optional[str] = None
    extra: Optional[str] = None
    output_level: str = "read"

@dataclass
class PipelineConfig:
    input_config: Optional[str] = None
    input_dir: Optional[str] = None
    reads_manifest: Optional[str] = None
    reads_rows: Optional[List[Dict[str, str]]] = None
    routing: Optional[Dict] = None
    pool_groups: Optional[Dict] = None
    pool_source_manifest: Optional[str] = None
    regeneration: Optional[Dict] = None
    output_dir: str = DEFAULT_OUTPUT_DIR
    annotators: List[AnnotatorConfig] = None
    profile_inputs: Optional[Dict] = None
    profile_truth: Optional[Dict] = None
    profile_references: Optional[Dict] = None
    profile_corrector: str = "profile_ratio"
    read_length: int = 150
    coverage: int = 30
    email: str = None
    cores: int = 1
    mem_mb: Optional[int] = None
    max_genomes: float = DEFAULT_MAX_GENOMES
    regeneration_mode: str = "concat_weighted"
    regeneration_modes: Optional[List[str]] = None
    table_score: str = "shannon_ks"
    concordance: str = "mantel"
    multiqc: Optional[Dict] = None
    sample_score: str = ""
    sample_score_by_annotator: Optional[Dict[str, str]] = None
    sample_score_by_method: Optional[Dict[str, str]] = None
    sample_score_flags: Optional[str] = None
    sample_score_tool_flags: Optional[Dict[str, str]] = None
    sample_filter: str = ""
    sample_filter_by_method: Optional[Dict[str, str]] = None
    sample_filter_n: Optional[float] = None
    sample_filter_frac: Optional[float] = None
    sample_filter_sd: Optional[float] = None
    sample_filter_n_by_method: Optional[Dict[str, float]] = None
    sample_filter_frac_by_method: Optional[Dict[str, float]] = None
    sample_filter_sd_by_method: Optional[Dict[str, float]] = None
    sample_filter_stage: str = "final"
    regeneration_n: Optional[int] = None
    regeneration_n_reads: int = 1_000_000
    regeneration_seed: int = 42
    reannotation_level: str = "taxid"
    rescale_abundance: bool = False
    samples_metadata: Optional[str] = None
    regeneration_extra_flags: Optional[str] = None
    reads_generator: str = "iss"
    reads_generator_flags: Optional[str] = None
    metagenome_generator: Optional[str] = None
    metagenome_generator_flags: Optional[str] = None
    gzip_genomes: bool = True
    gzip_reads: bool = False
    reuse_genomes: bool = True
    use_test_genomes: bool = False
    genome_dirs: Optional[List[str]] = None
    max_genome_mb: float = DEFAULT_MAX_GENOME_MB
    genome_skip_list: Optional[List[str]] = None
    run_multiqc: Optional[bool] = None
    incremental_annotations: bool = True
    initial_ground_truth_table: Optional[str] = None
    regenerated_metagenomes: str = "parse-genome"
    scoring_flags: Optional[str] = None
    scoring_tools: Optional[List[str]] = None
    scoring_tool_flags: Optional[Dict[str, str]] = None
    viz: Optional[Dict] = None
    consensus: Optional[Dict] = None
    reprofiler: str = "rfc2"
    gpu: bool = False
    no_gpu: bool = False
    reprofiler_flags: Optional[str] = None
    reprofiler_tool_flags: Optional[Dict[str, str]] = None
    resampling: Optional[Dict[str, Any]] = None
    feature_importance: str = "builtin"
    feature_importance_all: bool = False
    feature_importance_flags: Optional[str] = None
    feature_importance_tool_flags: Optional[Dict[str, str]] = None
    qc: str = ""
    qc_initial: str = ""
    qc_generated: str = ""
    qc_postfix: Optional[Dict[str, str]] = None
    interleaved: Optional[List[str]] = None
    qc_flags: Optional[str] = None
    qc_tool_flags: Optional[Dict[str, str]] = None
    startpoint: str = "setup_reads"
    endpoint: str = "viz_reprofiled"
    mode: str = "full"
    repeat: Optional[int] = None
    export_formats: Optional[List[str]] = None
    export_taxdump: Optional[str] = None
    export_taxonomy: Optional[str] = None
    export_corrector: str = "logistic"
    export_flags: Optional[str] = None
    export_tool_flags: Optional[Dict[str, str]] = None

    def __post_init__(self):
        from samovar.viz_annotation import normalize_viz_config

        self.viz = normalize_viz_config(self.viz)
        from samovar.scores import normalize_consensus_config
        self.consensus = normalize_consensus_config(self.consensus)
        if self.annotators is None:
            self.annotators = []
        if self.genome_dirs is None:
            self.genome_dirs = []
        if self.genome_skip_list is None:
            self.genome_skip_list = []
        if self.scoring_tool_flags is None:
            self.scoring_tool_flags = {}
        if self.reprofiler_tool_flags is None:
            self.reprofiler_tool_flags = {}
        if self.resampling is None:
            self.resampling = {}
        if self.feature_importance_tool_flags is None:
            self.feature_importance_tool_flags = {}
        if self.qc_postfix is None:
            self.qc_postfix = {}
        if self.interleaved is None:
            self.interleaved = []
        if self.qc_tool_flags is None:
            self.qc_tool_flags = {}
        if self.export_tool_flags is None:
            self.export_tool_flags = {}
        if self.sample_score_by_annotator is None:
            self.sample_score_by_annotator = {}
        if self.sample_score_by_method is None:
            self.sample_score_by_method = {}
        if self.sample_score_tool_flags is None:
            self.sample_score_tool_flags = {}
        if self.sample_filter_by_method is None:
            self.sample_filter_by_method = {}
        if self.sample_filter_n_by_method is None:
            self.sample_filter_n_by_method = {}
        if self.sample_filter_frac_by_method is None:
            self.sample_filter_frac_by_method = {}
        if self.sample_filter_sd_by_method is None:
            self.sample_filter_sd_by_method = {}
        if not self.regeneration_modes:
            self.regeneration_modes = [self.regeneration_mode]
        if self.export_formats is None:
            self.export_formats = []
        if not self.email:
            self.email = _default_email()
        if self.reprofiler == "rfc2" and not self.no_gpu and not self.gpu:
            from samovar.reprofiling import gpu_training_support

            self.gpu = gpu_training_support("RandomForest") is None

    @classmethod
    def from_args(cls, args: argparse.Namespace) -> 'PipelineConfig':
        config = cls()
        input_config = {}
        config.cores = getattr(args, 'cores', 1) or 1
        config.gpu = bool(getattr(args, "gpu", False))
        requested_mem = getattr(args, "mem_mb", None)
        if requested_mem is not None and requested_mem is not False:
            from samovar.memory import parse_mem

            config.mem_mb = parse_mem(requested_mem)
        threads = getattr(args, "threads", None)
        if threads:
            config.cores = int(threads)
        custom_cli = dict(getattr(args, "custom_cli_flags", None) or {})
        if custom_cli.get("--threads"):
            try:
                config.cores = int(custom_cli["--threads"])
            except (TypeError, ValueError):
                pass
        if custom_cli.get("--cores"):
            try:
                config.cores = int(custom_cli["--cores"])
            except (TypeError, ValueError):
                pass
        # The request is stored here. exec lowers SAMOVAR_CORES to the CPUs
        # visible on that machine and does not raise it.
        config.cores = max(1, int(config.cores or 1))
        config.max_genomes = parse_max_genomes(
            getattr(args, "max_genomes", None),
            default_from_env=getattr(args, "max_genomes", None) is None,
        )
        n_reads = getattr(args, 'N_reads', None)
        if n_reads is None:
            n_reads = getattr(args, 'n_reads', None)
        if n_reads is not None:
            config.regeneration_n_reads = int(n_reads)
        
        # Handle input source
        if args.input_config:
            with open(args.input_config, 'r') as f:
                input_config = yaml.safe_load(f)
                if getattr(args, "_offer_imports", False):
                    from samovar.prepare_import import offer_prepare_imports

                    refs = dict(input_config)
                    refs.update({key: value for key, value in vars(args).items() if value is not None})
                    offer_prepare_imports(argparse.Namespace(**refs))
                config.input_dir = input_config.get('input_dir')
                config.routing = input_config.get('routing') or {}
                config.pool_groups = input_config.get('pool_groups')
                config.regeneration = input_config.get('regeneration')
                if isinstance(config.regeneration, dict) and 'silva_16s' in config.regeneration:
                    from samovar.regeneration_reference import validate_settings
                    validate_settings(config.regeneration)
                    source = config.regeneration['silva_16s']
                    source['mapping'] = str((Path(args.input_config).parent / source['mapping']).resolve())
                    if not Path(source['mapping']).is_file():
                        raise ValueError(f"Missing 16S mapping: {source['mapping']}")
                raw_manifest = str(input_config.get("reads_manifest") or "").strip()
                if raw_manifest:
                    manifest_path = Path(raw_manifest)
                    if not manifest_path.is_absolute():
                        manifest_path = Path(args.input_config).resolve().parent / manifest_path
                    config.reads_manifest = str(manifest_path)
                cli_out = getattr(args, "output_dir", None)
                config.output_dir = cli_out or input_config.get("output_dir") or DEFAULT_OUTPUT_DIR
                config.read_length = input_config.get('read_length', config.read_length)
                config.coverage = input_config.get('coverage', config.coverage)
                config.email = input_config.get('email', config.email)
                yaml_mode = (
                    input_config.get("table_reads_generators")
                    or input_config.get("table_reads_generator")
                    or input_config.get("regeneration_mode")
                    or config.regeneration_mode
                )
                yaml_modes = canonical_regeneration_modes(yaml_mode) or ["direct"]
                config.regeneration_modes = yaml_modes
                config.regeneration_mode = yaml_modes[0]
                yaml_score = (
                    input_config.get("table_score")
                    or input_config.get("table_reads_scorer")
                    or input_config.get("table-score")
                )
                if yaml_score:
                    config.table_score = str(yaml_score)
                yaml_concordance = input_config.get("concordance")
                if yaml_concordance:
                    config.concordance = str(yaml_concordance)
                if "multiqc" in input_config:
                    from samovar.multiqc_report import DEFAULT_SETTINGS, parse_multiqc_block
                    config.multiqc = {**DEFAULT_SETTINGS, **parse_multiqc_block(input_config["multiqc"])}
                yaml_sample, yaml_sample_by, yaml_sample_method = ingest_sample_score_settings(
                    input_config.get("sample_score")
                    or input_config.get("sample-score")
                    or input_config.get("sample_qc")
                    or input_config.get("sample-qc"),
                    input_config.get("sample_score_by_annotator")
                    or input_config.get("sample-score-by-annotator")
                    or input_config.get("sample_qc_by_annotator"),
                    input_config.get("sample_score_by_method")
                    or input_config.get("sample-score-by-method"),
                    table_methods=config.regeneration_modes,
                )
                if yaml_sample:
                    config.sample_score = yaml_sample
                if yaml_sample_by:
                    config.sample_score_by_annotator = dict(yaml_sample_by)
                if yaml_sample_method:
                    config.sample_score_by_method = dict(yaml_sample_method)
                yaml_sflags = input_config.get("sample_score_flags") or input_config.get(
                    "sample-score-flags"
                )
                if yaml_sflags:
                    config.sample_score_flags = str(yaml_sflags)
                yaml_stf = input_config.get("sample_score_tool_flags")
                if isinstance(yaml_stf, dict):
                    config.sample_score_tool_flags = {str(k): str(v) for k, v in yaml_stf.items()}
                yaml_filt, yaml_filt_by = ingest_sample_filter_settings(
                    input_config.get("sample_filter")
                    or input_config.get("sample-filter")
                    or input_config.get("sample_qc_filter"),
                    input_config.get("sample_filter_by_method")
                    or input_config.get("sample-filter-by-method"),
                    table_methods=config.regeneration_modes,
                )
                if yaml_filt:
                    config.sample_filter = yaml_filt
                if yaml_filt_by:
                    config.sample_filter_by_method = dict(yaml_filt_by)
                if input_config.get("sample_filter_n") not in (None, ""):
                    config.sample_filter_n = float(input_config.get("sample_filter_n"))
                if input_config.get("sample_filter_frac") not in (None, ""):
                    config.sample_filter_frac = float(
                        input_config.get("sample_filter_frac")
                        or input_config.get("sample_filter_percent")
                    )
                if input_config.get("sample_filter_sd") not in (None, ""):
                    config.sample_filter_sd = float(input_config.get("sample_filter_sd"))
                yaml_stage = input_config.get("sample_filter_stage") or input_config.get(
                    "sample-filter-stage"
                )
                if yaml_stage:
                    config.sample_filter_stage = parse_sample_filter_stage(yaml_stage)
                for kind, dest in (
                    ("sample_filter_n_by_method", "sample_filter_n_by_method"),
                    ("sample_filter_frac_by_method", "sample_filter_frac_by_method"),
                    ("sample_filter_sd_by_method", "sample_filter_sd_by_method"),
                ):
                    raw_map = input_config.get(kind) or input_config.get(kind.replace("_", "-"))
                    if isinstance(raw_map, dict):
                        setattr(
                            config,
                            dest,
                            {str(k): float(v) for k, v in raw_map.items()},
                        )
                meta = input_config.get("samples_metadata") or input_config.get(
                    "metadata"
                )
                if meta not in (None, "", False):
                    config.samples_metadata = absolute_path(str(meta))
                yaml_flags = input_config.get("table_reads_generator_flags") or input_config.get(
                    "extra_flags"
                )
                if yaml_flags:
                    config.regeneration_extra_flags = str(yaml_flags)
                yaml_reads = (
                    input_config.get("reads_generator")
                    or input_config.get("reads-generator")
                    or config.reads_generator
                )
                config.reads_generator = require_known_reads_generator(yaml_reads)
                yaml_rflags = input_config.get("reads_generator_flags")
                if yaml_rflags:
                    config.reads_generator_flags = str(yaml_rflags)
                yaml_meta = input_config.get("metagenome_generator")
                if yaml_meta:
                    config.metagenome_generator = require_known_metagenome_generator(
                        yaml_meta
                    )
                yaml_mflags = input_config.get("metagenome_generator_flags")
                if yaml_mflags:
                    config.metagenome_generator_flags = str(yaml_mflags)
                yaml_sflags = input_config.get("scoring_flags")
                if yaml_sflags:
                    config.scoring_flags = str(yaml_sflags)
                yaml_stools = input_config.get("scoring_tools")
                if yaml_stools not in (None, "", False):
                    if isinstance(yaml_stools, (list, tuple)):
                        config.scoring_tools = [str(x) for x in yaml_stools]
                    else:
                        config.scoring_tools = [
                            p.strip()
                            for p in str(yaml_stools).replace(",", " ").split()
                            if p.strip()
                        ]
                yaml_stf = input_config.get("scoring_tool_flags")
                if isinstance(yaml_stf, dict):
                    config.scoring_tool_flags = {
                        str(k): str(v) for k, v in yaml_stf.items()
                    }
                yaml_reprofiler = (
                    input_config.get("reprofiler")
                    or input_config.get("ml")
                    or input_config.get("reprofiling")
                )
                if yaml_reprofiler:
                    config.reprofiler = require_known_reprofiler(yaml_reprofiler)
                yaml_rfl = input_config.get("reprofiler_flags") or input_config.get(
                    "ml_flags"
                )
                if yaml_rfl:
                    config.reprofiler_flags = str(yaml_rfl)
                yaml_rtf = input_config.get("reprofiler_tool_flags")
                if isinstance(yaml_rtf, dict):
                    config.reprofiler_tool_flags = {
                        str(k): str(v) for k, v in yaml_rtf.items()
                    }
                yaml_resampling = input_config.get("resampling")
                if yaml_resampling not in (None, "", False):
                    if not isinstance(yaml_resampling, dict):
                        raise ValueError("resampling must be a mapping")
                    config.resampling = dict(yaml_resampling)
                    from samovar.resample import validate_resampling_block

                    validate_resampling_block(config.resampling, config.output_dir)
                yaml_fi = (
                    input_config.get("feature_importance")
                    or input_config.get("feature-importance")
                )
                if yaml_fi not in (None, "", False):
                    config.feature_importance = str(yaml_fi)
                yaml_fi_all = input_config.get("feature_importance_all") or input_config.get(
                    "feature-importance-all"
                )
                if yaml_fi_all not in (None, ""):
                    config.feature_importance_all = bool(yaml_fi_all)
                yaml_fif = input_config.get("feature_importance_flags")
                if yaml_fif:
                    config.feature_importance_flags = str(yaml_fif)
                yaml_fitf = input_config.get("feature_importance_tool_flags")
                if isinstance(yaml_fitf, dict):
                    config.feature_importance_tool_flags = {
                        str(k): str(v) for k, v in yaml_fitf.items()
                    }
                yaml_qc = input_config.get("qc")
                yaml_qc_i = input_config.get("qc_initial") or input_config.get("qc-initial")
                yaml_qc_g = (
                    input_config.get("qc_generated") or input_config.get("qc-generated")
                )
                if yaml_qc not in (None, "", False):
                    config.qc = require_known_qc(yaml_qc)
                if yaml_qc_i not in (None, "", False):
                    config.qc_initial = require_known_qc(yaml_qc_i)
                elif config.qc:
                    config.qc_initial = config.qc
                if yaml_qc_g not in (None, "", False):
                    config.qc_generated = require_known_qc(yaml_qc_g)
                elif config.qc:
                    config.qc_generated = config.qc
                yaml_qc_pf = (
                    input_config.get("qc_postfix")
                    or input_config.get("qc-postfix")
                    or input_config.get("qc_by_postfix")
                )
                if yaml_qc_pf not in (None, "", False):
                    parsed_pf = parse_qc_postfix(yaml_qc_pf)
                    config.qc_postfix = {
                        key: require_known_qc(val) if val else ""
                        for key, val in parsed_pf.items()
                    }
                from samovar.seqio import normalize_interleaved_groups

                yaml_interleaved = input_config.get("interleaved")
                if yaml_interleaved not in (None, "", False):
                    config.interleaved = normalize_interleaved_groups(yaml_interleaved)
                yaml_qc_flags = input_config.get("qc_flags")
                if yaml_qc_flags:
                    config.qc_flags = str(yaml_qc_flags)
                yaml_qtf = input_config.get("qc_tool_flags")
                if isinstance(yaml_qtf, dict):
                    config.qc_tool_flags = {str(k): str(v) for k, v in yaml_qtf.items()}
                config.reannotation_level = normalize_reannotation_level(
                    input_config.get(
                        "reannotation_level",
                        input_config.get("reannotation-level", config.reannotation_level),
                    )
                )
                config.regeneration_n = input_config.get('N', config.regeneration_n)
                config.regeneration_n_reads = input_config.get(
                    'N_reads', config.regeneration_n_reads
                )
                config.regeneration_seed = input_config.get('seed', config.regeneration_seed)
                config.rescale_abundance = bool(
                    input_config.get('rescale_abundance', config.rescale_abundance)
                )
                if 'gzip_genomes' in input_config:
                    config.gzip_genomes = bool(input_config.get('gzip_genomes'))
                if 'gzip_reads' in input_config:
                    config.gzip_reads = bool(input_config.get('gzip_reads'))
                if 'incremental_annotations' in input_config:
                    config.incremental_annotations = bool(input_config.get('incremental_annotations'))
                yaml_max_g = input_config.get("max_genomes", input_config.get("max-genomes"))
                if yaml_max_g is not None:
                    config.max_genomes = parse_max_genomes(
                        yaml_max_g, default_from_env=False
                    )
                yaml_max_mb = input_config.get("max_genome_mb", input_config.get("max-genome-mb"))
                if yaml_max_mb is not None:
                    config.max_genome_mb = parse_max_genome_mb(
                        yaml_max_mb, default_from_env=False
                    )
                yaml_skip = input_config.get("genome_skip_list", input_config.get("genome-skip-list"))
                if yaml_skip is not None:
                    config.genome_skip_list = sorted(
                        parse_genome_skip_list(yaml_skip, default_from_env=False)
                    )
                yaml_start = (
                    input_config.get("startpoint")
                    or input_config.get("start_point")
                    or input_config.get("start")
                )
                if yaml_start:
                    config.startpoint = str(yaml_start)
                yaml_end = (
                    input_config.get("endpoint")
                    or input_config.get("end_point")
                    or input_config.get("end")
                )
                if yaml_end:
                    config.endpoint = str(yaml_end)
                yaml_mode = input_config.get("mode")
                if yaml_mode:
                    from samovar.exec_control import normalize_mode

                    config.mode = normalize_mode(str(yaml_mode))
                if "repeat" in input_config and not getattr(args, "_repeat_child", False):
                    from samovar.repeats import parse_repeat

                    config.repeat = parse_repeat(input_config.get("repeat"))
                yaml_gt = (
                    input_config.get("initial_ground_truth_table")
                    or input_config.get("initial-ground-truth-table")
                    or input_config.get("ground_truth_table")
                )
                if yaml_gt:
                    config.initial_ground_truth_table = str(yaml_gt)
                yaml_regen = (
                    input_config.get("regenerated_metagenomes")
                    or input_config.get("regenerated-metagenomes")
                )
                if yaml_regen:
                    config.regenerated_metagenomes = normalize_regenerated_mode(yaml_regen)
                yaml_export = (
                    input_config.get("export_formats")
                    or input_config.get("export-formats")
                    or input_config.get("to")
                )
                if yaml_export:
                    from samovar.annotation_convert import parse_export_formats

                    config.export_formats = parse_export_formats(yaml_export)
                yaml_taxdump = (
                    input_config.get("export_taxdump")
                    or input_config.get("taxdump")
                )
                if yaml_taxdump:
                    config.export_taxdump = str(yaml_taxdump)
                yaml_taxonomy = (
                    input_config.get("export_taxonomy")
                    or input_config.get("taxonomy")
                )
                if yaml_taxonomy:
                    from samovar.taxonomy import normalize_taxonomy

                    config.export_taxonomy = normalize_taxonomy(yaml_taxonomy)
                yaml_export_c = (
                    input_config.get("export")
                    or input_config.get("export_corrector")
                    or input_config.get("abundance_corrector")
                )
                if isinstance(yaml_export_c, (list, tuple)):
                    from samovar.annotation_convert import parse_export_formats as _pe

                    config.export_formats = _pe(yaml_export_c)
                elif yaml_export_c not in (None, "", False):
                    config.export_corrector = require_known_export(yaml_export_c)
                yaml_export_flags = (
                    input_config.get("export_flags")
                    or input_config.get("export-flags")
                )
                if yaml_export_flags:
                    config.export_flags = str(yaml_export_flags)
                
                # Handle annotators from config
                if 'annotators' in input_config:
                    from samovar.main_config import lookup_tool_record
                    from samovar.paths import load_config

                    installed = load_config()
                    for ann in input_config['annotators']:
                        payload = dict(ann)
                        if payload.get("cmd"):
                            registered = lookup_tool_record(
                                installed,
                                str(payload.get("type") or payload.get("cmd") or ""),
                            )
                            profiler = str((registered or {}).get("type") or "").lower() == "profiler"
                            profiler = profiler or str(payload.get("output_level") or "").lower() == "profile"
                            payload["cmd"] = _portable_annotator_cmd(
                                payload["cmd"], allow_python_script=profiler,
                            )
                        if "db_path" in payload:
                            raw_db = str(payload["db_path"])
                            if not payload.get("db_label"):
                                label = _flag_database_label(raw_db)
                                if label:
                                    payload["db_label"] = label
                            payload["db_path"] = _absolute_db_path(raw_db)
                        config.annotators.append(AnnotatorConfig(**payload))
        elif args.input_dir:
            config.input_dir = args.input_dir
            config.output_dir = getattr(args, "output_dir", None) or DEFAULT_OUTPUT_DIR
        elif getattr(args, "output_dir", None):
            config.output_dir = args.output_dir

        if config.input_dir:
            config.input_dir = absolute_path(config.input_dir)
        config.output_dir = absolute_path(config.output_dir or DEFAULT_OUTPUT_DIR)
        if getattr(args, "_repeat_child", False):
            from samovar.repeats import load_manifest

            parent = Path(config.output_dir).parent
            manifest = load_manifest(parent)
            if manifest and (manifest.get("input") or {}).get("kind") == "fastq-bootstrap":
                config.input_dir = str(Path(config.output_dir) / "initial")
                child_manifest = Path(config.output_dir) / 'reads_manifest.tsv'
                if child_manifest.is_file():
                    config.reads_manifest = str(child_manifest)
                rewritten = Path(config.output_dir) / ".log" / "bootstrap_truth.tsv"
                if rewritten.is_file():
                    config.initial_ground_truth_table = str(rewritten)
        from samovar.profiles import validate_profile_settings
        (
            config.profile_inputs,
            config.profile_truth,
            config.profile_corrector,
            config.profile_references,
        ) = validate_profile_settings(input_config)
        if not config.profile_references:
            from samovar.profiles import references_from_generate

            found = references_from_generate(config.output_dir)
            if found:
                config.profile_references = found
        if getattr(args, "_use_branch_initial", False):
            config.input_dir = str((Path(config.output_dir) / "initial").resolve())
        if not config.reads_manifest:
            generated = Path(config.output_dir) / "reads_manifest.tsv"
            if generated.is_file():
                config.reads_manifest = str(generated)
        if config.reads_manifest:
            config.reads_rows = load_reads_manifest(config.reads_manifest)
        from samovar.seqio import configure_pool_groups, validate_annotation_routing, validate_routing_resume

        validate_annotation_routing(config.routing)
        validate_routing_resume(config)
        if config.pool_groups:
            # configure_pool_groups replaces reads_manifest with its derived table.
            config.pool_source_manifest = config.reads_manifest or str(Path(config.output_dir).resolve() / 'reads_manifest.tsv')
        configure_pool_groups(config, input_config.get('pool_groups'))
        if config.input_dir and not config.reads_rows:
            from samovar.seqio import link_or_copy_reads

            link_or_copy_reads(config.input_dir, Path(config.output_dir) / "initial", validate_only=True)

        # Handle command line annotators
        # Get all attributes that start with 'cmd_'
        cmd_attrs = [attr for attr in dir(args) if attr.startswith('cmd_')]
        
        for attr in cmd_attrs:
            if getattr(args, attr):
                for cmd_config in getattr(args, attr):
                    # Split the command string into parts (db is optional for dummy/custom tools)
                    parts = shlex.split(cmd_config[0])
                    if len(parts) < 1:
                        raise ValueError(f"Invalid command format for {attr}: {cmd_config[0]}")
                    
                    # First part is the command path
                    cmd = parts[0]
                    # Second part is the database path or indexed name
                    db_path = parts[1] if len(parts) > 1 else "."
                    db_label = _flag_database_label(db_path)
                    extra = shlex.join(parts[2:]) if len(parts) > 2 else None
                    db_path, extra = _expand_indexed_database(cmd, db_path, extra)
                    
                    # Extract type from command basename
                    cmd_basename = os.path.basename(cmd)
                    type_name = cmd_basename.split('.')[0]
                    
                    # Extract run name from attribute name (remove 'cmd_' prefix)
                    run_name = attr[4:]
                    constant_aliases = {
                        "dummy",
                        "dummy9606",
                        "constant9606",
                        "constant_taxid",
                        "constant",
                        "random",
                    }
                    if run_name.lower() in constant_aliases or type_name.lower() in constant_aliases:
                        type_name = "constant_taxid"
                    kmer2_aliases = {"kmer2", "kmer_counter", "dinuc", "dinucleotide"}
                    gc_aliases = {"gc", "gc_content", "gc-content", "gcfrac", "gc_fraction"}
                    cmd_join = " ".join(parts).lower()
                    if (
                        run_name.lower() in kmer2_aliases
                        or type_name.lower() in kmer2_aliases
                        or "samovar.kmer2" in cmd_join
                    ):
                        type_name = "kmer2"
                        cmd = f"{shlex.quote(python_path())} -m samovar.kmer2"
                    if (
                        run_name.lower().replace("-", "_") in gc_aliases
                        or type_name.lower().replace("-", "_") in gc_aliases
                        or "samovar.gc" in cmd_join
                    ):
                        type_name = "gc"
                        cmd = f"{shlex.quote(python_path())} -m samovar.gc"
                    length_aliases = {"length", "read_length", "readlen", "read-length"}
                    if (
                        run_name.lower().replace("-", "_") in length_aliases
                        or type_name.lower().replace("-", "_") in length_aliases
                        or "samovar.length" in cmd_join
                    ):
                        type_name = "length"
                        cmd = f"{shlex.quote(python_path())} -m samovar.length"
                    enc_aliases = {
                        "kmer_encoder",
                        "kmer-encoder",
                        "kmerenc",
                        "encoder",
                        "kmerencoder",
                    }
                    if (
                        run_name.lower() in enc_aliases
                        or type_name.lower() in enc_aliases
                        or "samovar.kmer_encoder" in cmd_join
                    ):
                        type_name = "kmer_encoder"
                        cmd = f"{shlex.quote(python_path())} -m samovar.kmer_encoder"
                    if (run_name.lower().replace("-", "_") == "kmer_cluster"
                        or type_name.lower().replace("-", "_") == "kmer_cluster"
                        or "samovar.kmer_cluster" in cmd_join
                        or cmd == str(Path(__file__).with_name("kmer_cluster.py"))):
                        type_name = "kmer_cluster"
                        cmd = f"{shlex.quote(python_path())} -m samovar.kmer_cluster"
                    # Konstantaza CLI: --custom-test "metauto /path/to/db"
                    if run_name.lower() in {"custom", "custom-test", "custom_test"}:
                        run_name = type_name
                    
                    config.annotators.append(AnnotatorConfig(
                        run_name=run_name,
                        type=type_name,
                        cmd=_portable_annotator_cmd(cmd),
                        db_path=_absolute_db_path(db_path),
                        db_label=db_label or None,
                        extra=extra
                    ))

        # Handle legacy command line annotators
        for attr in dir(args):
            if attr in ['kraken2', 'kaiju', 'dummy'] and getattr(args, attr):
                for cmd_config in getattr(args, attr):
                    # Split the command string into parts (db is optional for dummy)
                    parts = shlex.split(cmd_config[0])
                    if len(parts) < 1:
                        raise ValueError(f"Invalid command format for {attr}: {cmd_config[0]}")
                    
                    # First part is the command path
                    cmd = parts[0]
                    # Second part is the database path or indexed name
                    db_path = parts[1] if len(parts) > 1 else "."
                    db_label = _flag_database_label(db_path)
                    extra = shlex.join(parts[2:]) if len(parts) > 2 else None
                    db_path, extra = _expand_indexed_database(cmd, db_path, extra)
                    
                    # Extract type from command basename
                    cmd_basename = os.path.basename(cmd)
                    type_name = cmd_basename.split('.')[0]
                    constant_aliases = {
                        "dummy",
                        "dummy9606",
                        "constant9606",
                        "constant_taxid",
                        "constant",
                        "random",
                    }
                    if attr == "dummy" or type_name.lower() in constant_aliases:
                        type_name = "constant_taxid"
                    
                    config.annotators.append(AnnotatorConfig(
                        run_name=type_name if attr != "dummy" else "dummy",
                        type=type_name,
                        cmd=_portable_annotator_cmd(cmd),
                        db_path=_absolute_db_path(db_path),
                        db_label=db_label or None,
                        extra=extra
                    ))

        if getattr(args, "gzip_genomes", None) is not None:
            config.gzip_genomes = bool(args.gzip_genomes)
        if getattr(args, "gzip_reads", None) is not None:
            config.gzip_reads = bool(args.gzip_reads)
        if getattr(args, "reuse_genomes", None) is not None:
            config.reuse_genomes = bool(args.reuse_genomes)
        if getattr(args, "use_test_genomes", False):
            config.use_test_genomes = True
        cli_gt = getattr(args, "initial_ground_truth_table", None)
        if cli_gt:
            config.initial_ground_truth_table = absolute_path(cli_gt)
        cli_regen = getattr(args, "regenerated_metagenomes", None)
        if cli_regen:
            config.regenerated_metagenomes = normalize_regenerated_mode(cli_regen)
        if config.initial_ground_truth_table:
            config.initial_ground_truth_table = absolute_path(
                config.initial_ground_truth_table
            )
        config.regenerated_metagenomes = normalize_regenerated_mode(
            config.regenerated_metagenomes
        )
        if getattr(args, "run_multiqc", None) is not None:
            config.run_multiqc = bool(args.run_multiqc)
        if getattr(args, "incremental_annotations", None) is not None:
            config.incremental_annotations = bool(args.incremental_annotations)
        extra_dirs = getattr(args, "genome_dirs", None)
        if extra_dirs:
            if isinstance(extra_dirs, str):
                config.genome_dirs = [
                    piece.strip()
                    for piece in extra_dirs.replace(";", ":").split(":")
                    if piece.strip()
                ]
            else:
                config.genome_dirs = [str(p) for p in extra_dirs if str(p).strip()]
        if getattr(args, "max_genomes", None) is not None:
            config.max_genomes = parse_max_genomes(
                args.max_genomes, default_from_env=False
            )
        if getattr(args, "max_genome_mb", None) is not None:
            config.max_genome_mb = parse_max_genome_mb(
                args.max_genome_mb, default_from_env=False
            )
        if getattr(args, "genome_skip_list", None) is not None:
            config.genome_skip_list = sorted(
                parse_genome_skip_list(args.genome_skip_list, default_from_env=False)
            )

        # CLI regeneration depth overrides YAML when both are present.
        n_reads = getattr(args, "N_reads", None)
        if n_reads is None:
            n_reads = getattr(args, "n_reads", None)
        if n_reads is not None:
            config.regeneration_n_reads = int(n_reads)
        if getattr(args, "seed", None) is not None:
            config.regeneration_seed = int(args.seed)
        regen_n = getattr(args, "regeneration_n", None)
        if regen_n is not None:
            config.regeneration_n = int(regen_n)

        level = getattr(args, "reannotation_level", None)
        if level:
            config.reannotation_level = normalize_reannotation_level(level)

        cli_mode = getattr(args, "table_reads_generator", None) or getattr(
            args, "regeneration_mode", None
        )
        if cli_mode:
            cli_modes = canonical_regeneration_modes(cli_mode)
            if cli_modes:
                config.regeneration_modes = cli_modes
                config.regeneration_mode = cli_modes[0]
        cli_score = getattr(args, "table_score", None)
        if cli_score:
            config.table_score = str(cli_score)
        cli_sample = getattr(args, "sample_score", None)
        if cli_sample:
            from samovar.sample_scorers import NONE_TOKENS, parse_sample_score_tokens

            tokens = [str(x) for x in cli_sample if str(x).strip()]
            g_name, by_ann, by_method = parse_sample_score_tokens(
                tokens, table_methods=config.regeneration_modes
            )
            if any(str(t).strip().lower() in NONE_TOKENS for t in tokens):
                config.sample_score = g_name
                config.sample_score_by_annotator = dict(by_ann)
                config.sample_score_by_method = dict(by_method)
            else:
                if g_name:
                    config.sample_score = g_name
                merged_by = dict(config.sample_score_by_annotator or {})
                merged_by.update(by_ann)
                config.sample_score_by_annotator = merged_by
                merged_m = dict(config.sample_score_by_method or {})
                merged_m.update(by_method)
                config.sample_score_by_method = merged_m
        cli_filt = getattr(args, "sample_filter", None)
        if cli_filt:
            from samovar.sample_scorers import NONE_TOKENS as _NONE

            tokens = [str(x) for x in cli_filt if str(x).strip()]
            g_filt, by_filt = ingest_sample_filter_settings(
                tokens, table_methods=config.regeneration_modes
            )
            if any(str(t).strip().lower() in _NONE for t in tokens):
                config.sample_filter = g_filt
                config.sample_filter_by_method = dict(by_filt)
            else:
                if g_filt:
                    config.sample_filter = g_filt
                merged_f = dict(config.sample_filter_by_method or {})
                merged_f.update(by_filt)
                config.sample_filter_by_method = merged_f
        cli_filt_stage = getattr(args, "sample_filter_stage", None)
        if cli_filt_stage:
            config.sample_filter_stage = parse_sample_filter_stage(cli_filt_stage)
        for kind, attr, by_attr in (
            ("sample_filter_n", "sample_filter_n", "sample_filter_n_by_method"),
            ("sample_filter_frac", "sample_filter_frac", "sample_filter_frac_by_method"),
            ("sample_filter_sd", "sample_filter_sd", "sample_filter_sd_by_method"),
        ):
            cli_tok = getattr(args, kind, None)
            if not cli_tok:
                continue
            g_val, by_val = parse_param_tokens(cli_tok)
            if g_val is not None:
                setattr(config, attr, g_val)
            merged_p = dict(getattr(config, by_attr) or {})
            merged_p.update(by_val)
            setattr(config, by_attr, merged_p)
        # Explicit prepare settings win over the generator recorded by generate.
        selected_generator = (
            getattr(args, "reads_generator", None) or getattr(args, "metagenome_generator", None)
            or input_config.get("reads_generator") or input_config.get("reads-generator")
            or input_config.get("metagenome_generator")
        )
        if not selected_generator:
            from samovar.reads_generators import has_hybrid_reads
            from samovar.seqio import list_r1_files
            from samovar.repro import snapshot_path

            initial = Path(config.input_dir or (Path(config.output_dir) / "initial")).resolve()
            generated_args = {}
            if initial.name == "initial":
                source_run = initial.parent
                snapshot = snapshot_path(source_run)
                if snapshot.is_file():
                    recorded = yaml.safe_load(snapshot.read_text()) or {}
                    generated_args = (recorded.get("generate") or {}).get("args") or {}
                # Older runs may only have the editable CAMISIM configuration.
                generated = source_run / ".generate" / "configs" / "camisim.yaml"
                if not generated_args.get("reads_generator") and not generated_args.get("metagenome_generator") and generated.is_file():
                    generated_args = yaml.safe_load(generated.read_text()) or {}
                    if not generated_args.get("reads_generator") and not generated_args.get("metagenome_generator"):
                        generated_args["reads_generator"] = "camisim"
            # Generic CAMISIM can select its actual simulator through --camisim-mode.
            generator_field = "metagenome_generator" if generated_args.get("metagenome_generator") else "reads_generator"
            generated_mode = generated_args.get("camisim_mode") or generated_args.get("mode")
            if generated_args.get(generator_field) == "camisim" and generated_mode:
                from samovar.camisim import normalize_camisim_mode

                mode = normalize_camisim_mode(generated_mode)
                if generator_field == "metagenome_generator" and mode in {"illumina", "wgsim"}:
                    generated_args["metagenome_generator"] = None
                    generator_field = "reads_generator"
                generated_args[generator_field] = "camisim" if mode == "table" else mode
            if generated_args.get("metagenome_generator"):
                config.metagenome_generator = require_known_metagenome_generator(
                    generated_args["metagenome_generator"]
                )
            elif generated_args.get("reads_generator"):
                config.reads_generator = require_known_reads_generator(generated_args["reads_generator"])
            elif config.input_dir and any(has_hybrid_reads(p) for p in list_r1_files(config.input_dir)):
                config.reads_generator = "hybrid"
        cli_reads = getattr(args, "reads_generator", None)
        if cli_reads:
            config.reads_generator = require_known_reads_generator(cli_reads)
        cli_meta_gen = getattr(args, "metagenome_generator", None)
        if cli_meta_gen:
            config.metagenome_generator = require_known_metagenome_generator(
                cli_meta_gen
            )
        cli_scoring = getattr(args, "scoring", None)
        if cli_scoring:
            tokens = [str(x).strip() for x in cli_scoring if str(x).strip()]
            if any(t.lower() in {"none", "off", "false", "0"} for t in tokens):
                config.scoring_tools = []
            else:
                config.scoring_tools = tokens
        cli_reprofiler = (
            getattr(args, "reprofiler", None)
            or getattr(args, "ml", None)
        )
        if cli_reprofiler:
            config.reprofiler = require_known_reprofiler(cli_reprofiler)
        resampling_config = getattr(args, "resampling_config", None)
        if resampling_config:
            with open(resampling_config, "r", encoding="utf-8") as stream:
                block = yaml.safe_load(stream) or {}
            if not isinstance(block, dict):
                raise ValueError("--resampling-config must contain a YAML mapping")
            config.resampling = dict(block.get("resampling", block))
            from samovar.resample import validate_resampling_block

            validate_resampling_block(config.resampling, config.output_dir)
        if getattr(args, "no_gpu", False):
            config.gpu = False
            config.no_gpu = True
        elif config.reprofiler == "rfc2" and not getattr(args, "gpu", False):
            from samovar.reprofiling import gpu_training_support

            config.gpu = gpu_training_support("RandomForest") is None
        elif config.reprofiler == "rfc2":
            config.gpu = True
        cli_fi = getattr(args, "feature_importance", None)
        if cli_fi not in (None, ""):
            config.feature_importance = str(cli_fi)
        if getattr(args, "feature_importance_all", None):
            config.feature_importance_all = True
        if getattr(args, "no_feature_importance", None):
            config.feature_importance = "none"
        cli_meta = getattr(args, "samples_metadata", None)
        if cli_meta:
            config.samples_metadata = absolute_path(str(cli_meta))
        pairs = getattr(args, "tool_flags", None) or []
        _merge_annotator_launch_flags(config.annotators, pairs)
        flag_parts = [config.regeneration_extra_flags]
        regen_targets = list(config.regeneration_modes or [config.regeneration_mode])
        sd2_score = str(config.table_score or "").lower().replace("-", "_") in {
            "sparsedossa2_cv",
            "sparsedossa2",
            "sd2_cv",
            "fitcv",
        }
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if any(flags_apply_to_regenerator(target, mode) for mode in regen_targets):
                flag_parts.append(flags)
                continue
            if flags_apply_to_table_scorer(target, config.table_score):
                flag_parts.append(flags)
                continue
            if flags_apply_to_sample_scorer(target, config.sample_score):
                continue
            low = str(target).lower().replace("-", "_")
            if "sparsedossa2" in low or low in {"sd2", "sd2_cv", "sd2_fit"}:
                if any(str(m).startswith("sparsedossa2") for m in regen_targets) or sd2_score:
                    flag_parts.append(flags)
        merged = merge_flag_strings(*flag_parts)
        config.regeneration_extra_flags = merged or None
        rflag_parts = [config.reads_generator_flags]
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if flags_apply_to_reads_generator(target, config.reads_generator):
                rflag_parts.append(flags)
        config.reads_generator_flags = merge_flag_strings(*rflag_parts) or None
        mflag_parts = [config.metagenome_generator_flags]
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if config.metagenome_generator and flags_apply_to_metagenome_generator(
                target, config.metagenome_generator
            ):
                mflag_parts.append(flags)
        config.metagenome_generator_flags = merge_flag_strings(*mflag_parts) or None
        sflag_parts = [config.scoring_flags]
        named_sflags = dict(config.scoring_tool_flags or {})
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if not is_scoring_flag_target(str(target)):
                continue
            if flags_target_matches(
                str(target),
                groups=(
                    "scoring",
                    "score",
                    "viz",
                    "visualization",
                    "visualisation",
                    "visualizations",
                    "visualisations",
                    "plots",
                ),
            ):
                sflag_parts.append(flags)
            else:
                named_sflags[str(target)] = merge_flag_strings(
                    named_sflags.get(str(target)), flags
                )
        config.scoring_flags = merge_flag_strings(*sflag_parts) or None
        config.scoring_tool_flags = named_sflags or {}
        rprof_parts = [config.reprofiler_flags]
        named_rprof = dict(config.reprofiler_tool_flags or {})
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if not is_reprofiler_flag_target(str(target)):
                continue
            if flags_target_matches(str(target), groups=REPROFILER_FLAG_GROUPS):
                rprof_parts.append(flags)
            else:
                named_rprof[str(target)] = merge_flag_strings(
                    named_rprof.get(str(target)), flags
                )
        config.reprofiler_flags = merge_flag_strings(*rprof_parts) or None
        config.reprofiler_tool_flags = named_rprof or {}
        from samovar.feature_importance import (
            flags_apply_to_feature_importance,
            is_feature_importance_flag_target,
        )

        fif_parts = [config.feature_importance_flags]
        named_fif = dict(config.feature_importance_tool_flags or {})
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if not is_feature_importance_flag_target(str(target)):
                continue
            if flags_apply_to_feature_importance(str(target), config.feature_importance):
                if flags_target_matches(
                    str(target), groups=("feature_importance", "feature-importance", "fi", "importance")
                ):
                    fif_parts.append(flags)
                else:
                    named_fif[str(target)] = merge_flag_strings(
                        named_fif.get(str(target)), flags
                    )
        config.feature_importance_flags = merge_flag_strings(*fif_parts) or None
        config.feature_importance_tool_flags = named_fif or {}

        shared_qc = getattr(args, "qc", None)
        cli_qc_i = getattr(args, "qc_initial", None)
        cli_qc_g = getattr(args, "qc_generated", None)
        if shared_qc not in (None, "", False):
            config.qc = require_known_qc(shared_qc)
        if cli_qc_i not in (None, "", False):
            config.qc_initial = require_known_qc(cli_qc_i)
        elif config.qc and not config.qc_initial:
            config.qc_initial = config.qc
        if cli_qc_g not in (None, "", False):
            config.qc_generated = require_known_qc(cli_qc_g)
        elif config.qc and not config.qc_generated:
            config.qc_generated = config.qc
        cli_interleaved = getattr(args, "interleaved", None)
        if cli_interleaved:
            from samovar.seqio import normalize_interleaved_groups

            config.interleaved = normalize_interleaved_groups(cli_interleaved)
        cli_qc_pf = getattr(args, "qc_postfix", None)
        if cli_qc_pf:
            parsed_pf = parse_qc_postfix(cli_qc_pf)
            config.qc_postfix = {
                key: require_known_qc(val) if val else ""
                for key, val in parsed_pf.items()
            }
        qflag_parts = [config.qc_flags]
        named_qflags = dict(config.qc_tool_flags or {})
        qc_names = [
            config.qc,
            config.qc_initial,
            config.qc_generated,
            *list((config.qc_postfix or {}).values()),
        ]
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if not flags_apply_to_qc(str(target), *qc_names):
                continue
            if flags_target_matches(str(target), groups=("qc", "quality", "trim", "trimming")):
                qflag_parts.append(flags)
            else:
                named_qflags[str(target)] = merge_flag_strings(
                    named_qflags.get(str(target)), flags
                )
        config.qc_flags = merge_flag_strings(*qflag_parts) or None
        config.qc_tool_flags = named_qflags or {}
        merged_pf: dict = {}
        for qc_name in (config.qc, config.qc_initial, config.qc_generated):
            for key, val in default_postfix_for_qc(qc_name).items():
                merged_pf.setdefault(key, val)
        merged_pf.update(config.qc_postfix or {})
        config.qc_postfix = merged_pf

        sample_names = [
            config.sample_score,
            *list((config.sample_score_by_annotator or {}).values()),
        ]
        sscore_parts = [config.sample_score_flags]
        named_sscore = dict(config.sample_score_tool_flags or {})
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if not flags_apply_to_sample_scorer(str(target), *sample_names):
                # Still allow --flags kaiju "..." when kaiju is an annotator key
                # in sample_score_by_annotator (scorer attached to that annotator).
                ann_keys = {
                    str(k).strip().lower()
                    for k in (config.sample_score_by_annotator or {})
                }
                if str(target).strip().lower() not in ann_keys:
                    continue
                named_sscore[str(target)] = merge_flag_strings(
                    named_sscore.get(str(target)), flags
                )
                continue
            if flags_target_matches(
                str(target),
                groups=(
                    "sample_scoring",
                    "sample-scoring",
                    "sample_score",
                    "sample-score",
                    "sample_qc",
                    "sample-qc",
                ),
            ):
                sscore_parts.append(flags)
            else:
                named_sscore[str(target)] = merge_flag_strings(
                    named_sscore.get(str(target)), flags
                )
        config.sample_score_flags = merge_flag_strings(*sscore_parts) or None
        config.sample_score_tool_flags = named_sscore or {}

        if getattr(args, "skip_export", False):
            config.export_corrector = "off"
        cli_export_c = getattr(args, "export_corrector", None)
        if cli_export_c not in (None, "", False):
            config.export_corrector = require_known_export(cli_export_c)
        eflag_parts = [config.export_flags]
        named_eflags = dict(config.export_tool_flags or {})
        for item in pairs:
            if not item or len(item) < 2:
                continue
            target, flags = item[0], item[1]
            if not is_export_flag_target(str(target)):
                continue
            if flags_target_matches(str(target), groups=EXPORT_FLAG_GROUPS):
                eflag_parts.append(flags)
            else:
                named_eflags[str(target)] = merge_flag_strings(
                    named_eflags.get(str(target)), flags
                )
        config.export_flags = merge_flag_strings(*eflag_parts) or None
        config.export_tool_flags = named_eflags or {}

        from samovar.viz_annotation import normalize_viz_config

        viz = input_config.get("viz", {})
        if not isinstance(viz, dict):
            raise ValueError("viz must be a mapping")
        viz = dict(viz)
        for key in ("full", "opal", "metrics_sample", "metrics", "style"):
            value = getattr(args, f"viz_{key}", None)
            if value is not None:
                viz[key] = value
        config.viz = normalize_viz_config(viz)
        from samovar.scores import normalize_consensus_config
        config.consensus = normalize_consensus_config(input_config.get('consensus'))

        cli_start = getattr(args, "startpoint", None)
        if cli_start:
            config.startpoint = str(cli_start)
        cli_end = getattr(args, "endpoint", None)
        if cli_end:
            config.endpoint = str(cli_end)
        cli_mode = getattr(args, "mode", None)
        if cli_mode:
            from samovar.exec_control import normalize_mode

            config.mode = normalize_mode(str(cli_mode))
        if getattr(args, "_repeat_child", False):
            config.repeat = None
            config._repeat_child = True
        elif getattr(args, "repeat", None) is not None:
            from samovar.repeats import parse_repeat

            config.repeat = parse_repeat(args.repeat)
        if config.mode == "benchmark":
            from samovar.exec_control import benchmark_window

            config.startpoint, config.endpoint = benchmark_window(
                config.startpoint,
                config.endpoint,
                endpoint_explicit=bool(cli_end) or bool(
                    input_config.get("endpoint")
                    or input_config.get("end_point")
                    or input_config.get("end")
                ),
            )
        else:
            config.startpoint, config.endpoint = resolve_window(
                config.startpoint, config.endpoint
            )
        from samovar.annotation_convert import formats_from_prepare_args, parse_export_formats

        cli_export = formats_from_prepare_args(args)
        if cli_export:
            config.export_formats = parse_export_formats(
                config.export_formats, cli_export
            )
        cli_taxdump = getattr(args, "export_taxdump", None) or getattr(args, "taxdump", None)
        if cli_taxdump:
            config.export_taxdump = str(cli_taxdump)
        cli_taxonomy = getattr(args, "export_taxonomy", None) or getattr(
            args, "taxonomy", None
        )
        if cli_taxonomy:
            from samovar.taxonomy import normalize_taxonomy

            config.export_taxonomy = normalize_taxonomy(cli_taxonomy)
        if is_skipped_export(config.export_corrector):
            pass
        elif not config.export_formats:
            config.export_formats = ["abundance"]
        from samovar.assembly_profiling import assembly_slot_extra

        slot = assembly_slot_extra(
            assembler=getattr(args, "assembly_assembler", None) or "",
            gene_caller=getattr(args, "assembly_gene_caller", None) or "",
            binners=getattr(args, "assembly_binners", None),
            binner_qc=getattr(args, "assembly_binner_qc", None) or "",
            binner_combine=getattr(args, "assembly_binner_combine", None) or "",
            mag_taxonomy=getattr(args, "assembly_mag_taxonomy", None) or "",
            aligner=getattr(args, "assembly_aligner", None) or "",
            mag_quantifier=getattr(args, "assembly_mag_quantifier", None) or "",
            mag_mode=getattr(args, "assembly_mag_mode", None) or "",
            mag_homology=getattr(args, "mag_homology", "tetra"),
            mag_min_ani=getattr(args, "mag_min_ani", None),
            mag_min_af=getattr(args, "mag_min_af", None),
        )
        if slot:
            for ann in config.annotators or []:
                if str(ann.type or "").lower() in {"assembly", "assembly_profiling"}:
                    ann.extra = " ".join(
                        p for p in (ann.extra, slot) if p
                    ) or None
        _apply_translated_cli_flags(config, args)
        from samovar.main_config import lookup_tool_record
        from samovar.paths import load_config
        install = load_config()
        for ann in config.annotators:
            rec = lookup_tool_record(install, ann.type) or {}
            if rec.get("type") == "profiler":
                ann.output_level = "profile"
            if ann.output_level not in {"read", "profile"}:
                raise ValueError(f"Unknown output_level: {ann.output_level}")
        if len({a.run_name for a in config.annotators}) != len(config.annotators):
            raise ValueError("Tool run_name identities must be unique")
        from samovar.tool_spec import check_external_flags

        for ann in config.annotators or []:
            check_external_flags(ann.cmd, ann.extra)
        params = {}
        if config.sample_filter_n is not None:
            params["n"] = config.sample_filter_n
        if config.sample_filter_frac is not None:
            params["frac"] = config.sample_filter_frac
        if config.sample_filter_sd is not None:
            params["sd"] = config.sample_filter_sd
        per_params: Dict[str, Dict[str, float]] = {}
        for method, value in (config.sample_filter_n_by_method or {}).items():
            per_params.setdefault(method, {})["n"] = value
        for method, value in (config.sample_filter_frac_by_method or {}).items():
            per_params.setdefault(method, {})["frac"] = value
        for method, value in (config.sample_filter_sd_by_method or {}).items():
            per_params.setdefault(method, {})["sd"] = value
        validate_pipeline_sample_filters(
            sample_filter=config.sample_filter,
            sample_filter_by_method=config.sample_filter_by_method,
            params=params,
            params_by_method=per_params,
            table_methods=config.regeneration_modes,
            n_generated=config.regeneration_n,
            sample_score=config.sample_score,
            sample_score_by_annotator=config.sample_score_by_annotator,
            sample_score_by_method=config.sample_score_by_method,
        )
        modes = list(config.regeneration_modes or [config.regeneration_mode])
        if len(modes) > 1:
            filtered, concat_warning = apply_concat_choose_best_policy(modes)
            if concat_warning:
                warnings.warn(concat_warning, UserWarning, stacklevel=2)
            if filtered:
                config.regeneration_modes = filtered
                config.regeneration_mode = filtered[0]
        config._reject_unused_initial_ground_truth()
        from samovar.regenerate import validate_regeneration_resume
        validate_regeneration_resume(config)
        from samovar.regeneration_reference import validate_settings
        validate_settings(config.regeneration if config.regeneration is not None else {})
        from samovar.exec_control import step_in_window
        if step_in_window('regenerate_reads', config.startpoint, config.endpoint):
            from samovar.regenerate import validate_legacy_hybrid_template
            rows = config.reads_rows
            if rows is None:
                rows = [{'sample_id': sample, 'technology': record['identity'].get('library', {}).get('technology', '')}
                        for record in iter_generations(Path(config.output_dir))
                        for sample in record['identity'].get('samples', [])]
            validate_legacy_hybrid_template(rows, config.regeneration)
        if config.routing:
            known = {"annotator"} | {ann.run_name for ann in config.annotators} | {ann.type for ann in config.annotators}
            for stage, routes in config.routing.items():
                unknown = set(routes) - known
                if unknown:
                    raise ValueError(f"routing {stage} refers to unknown tools: {', '.join(sorted(unknown))}")
                for ann in config.annotators:
                    if ann.output_level == "profile" and routes:
                        raise ValueError("native profiler depooling is not supported in a routed per-read stage; run native profiles separately")
        return config

    def _fastq_for_ground_truth(self) -> bool:
        from samovar.seqio import list_fastq_samples

        raw = str(self.input_dir or "").strip()
        return bool(raw and list_fastq_samples(raw))

    def _reject_unused_initial_ground_truth(self) -> None:
        """A seq→taxid table needs a per-read combine or FASTQ sample assignment."""
        raw = str(self.initial_ground_truth_table or "").strip()
        if not raw:
            return
        path = Path(absolute_path(raw))
        if not path.is_file():
            raise ValueError(
                f"--initial-ground-truth-table: file does not exist: {path}"
            )
        from samovar.ground_truth import iter_truth_pairs

        if not any(iter_truth_pairs(path)):
            raise ValueError(
                f"--initial-ground-truth-table {path} is not a seq→taxid table"
            )
        has_read = any(a.output_level == "read" for a in self.annotators)
        if has_read or self._fastq_for_ground_truth():
            return
        raise ValueError(
            f"--initial-ground-truth-table {path} is a per-read seq→taxid table. "
            "This run has no per-read combine and no FASTQ, so read ids cannot "
            "be assigned to samples. Genome-based per-read truth comes from read "
            "headers. The sample-level gold standard is profile_truth."
        )

    def generate_configs(self, base_dir: str) -> Dict[str, str]:
        """Generate all necessary config files and return their paths"""
        from samovar.genome_cache import run_genome_view
        from samovar.taxdump import require_metax_taxdump

        require_metax_taxdump(self.annotators)
        from samovar.regenerate import require_concat_community_count

        for mode in self.regeneration_modes or []:
            require_concat_community_count(mode, self.regeneration_n)
        base_path = Path(absolute_path(base_dir))
        configs_dir = base_path / '.log' / 'configs'
        configs_dir.mkdir(parents=True, exist_ok=True)
        configs = {}

        init_trimmed = str(base_path / "initial_trimmed")
        regen_trimmed = str(base_path / "regenerated_trimmed")
        generated_manifest = str(base_path / 'reads_manifest.tsv') if (base_path / '.generate' / 'generate.sh').is_file() else ''
        inherited_init = configs_dir / 'config_init.yaml'
        if not self.reads_manifest and generated_manifest and not Path(generated_manifest).is_file() and inherited_init.is_file():
            recorded = str((yaml.safe_load(inherited_init.read_text()) or {}).get('reads_manifest') or '')
            if recorded and Path(recorded).is_file():
                generated_manifest = recorded
        manifest_annotations = bool(self.reads_manifest or generated_manifest)
        from samovar.branch import is_branch_dir
        if is_branch_dir(base_path) and (base_path / 'initial_annotations' / 'combined_annotation_table.csv').is_file() and inherited_init.is_file():
            previous = yaml.safe_load(inherited_init.read_text()) or {}
            manifest_annotations = bool(previous.get('manifest_annotations', False))

        # Generate initial annotator config
        init_annotator_config = {
            'pool_groups': self.pool_groups,
            'pool_source_manifest': self.pool_source_manifest,
            'reads_manifest': str(base_path / '.log' / 'inputs' / 'pooled_reads_manifest.tsv') if self.pool_groups else (self.reads_manifest or generated_manifest),
            'manifest_annotations': manifest_annotations,
            'routing': (self.routing or {}).get('initial', {}),
            'mag_catalog_root': str(base_path / 'MAG'),
            'mag_catalog_phase': 'initial',
            'r1_dir': init_trimmed,
            'r2_dir': init_trimmed,
            'output_dir': str(base_path / 'initial_reports'),
            'cores': int(self.cores),
            'mem_mb': int(self.mem_mb or 0),
            'incremental_annotations': bool(self.incremental_annotations),
            'annotation_dir': str(base_path / 'initial_annotations'),
            'split_sample_name': 1,
            'truth_table': str(self.initial_ground_truth_table or ''),
            'profile_inputs': self.profile_inputs or {},
            'run_config': [
                {
                    'run_name': ann.run_name,
                    'type': ann.type,
                    'cmd': ann.cmd,
                    'output_level': ann.output_level,
                    'db_path': ann.db_path,
                    'threads': scheduler_threads(ann.type or ann.run_name, self.cores),
                    **({'db_name': ann.db_name} if ann.db_name else {}),
                    **({'db_label': ann.db_label} if ann.db_label else {}),
                    **({'extra': ann.extra} if ann.extra else {})
                }
                for ann in self.annotators
            ]
        }
        init_config_path = configs_dir / 'config_init.yaml'
        with open(init_config_path, 'w') as f:
            yaml.dump(init_annotator_config, f)
        configs['init_annotator'] = str(init_config_path)

        # Generate annotation2iss config
        annotation2iss_config = {
            "viz": self.viz,
            'run_dir': str(base_path),
            'initial_reads_manifest': init_annotator_config['reads_manifest'] or str(base_path / 'reads_manifest.tsv'),
            'regeneration': self.regeneration or {},
            'source_tools': init_annotator_config['run_config'],
            'annotation_dir': str(base_path / 'initial_annotations'),
            'observed_abundance_dir': str(base_path / 'initial_abundance'),
            'abundance_dir': str(base_path / 'regenerated' / '.regenerated_abundance'),
            'genome_dir': str(run_genome_view(base_path)),
            'output_dir': str(base_path / 'regenerated'),
            'email': self.email,
            'read_length': self.read_length,
            'coverage': self.coverage,
            'max_genomes': float(getattr(self, 'max_genomes', UNLIMITED_MAX_GENOMES)),
            'cores': self.cores,
            'regeneration_mode': self.regeneration_mode,
            'table_reads_generator': self.regeneration_mode,
            'table_score': self.table_score,
            'concordance': self.concordance,
            'sample_score': self.sample_score or "",
            'sample_score_by_annotator': dict(self.sample_score_by_annotator or {}),
            'sample_score_by_method': dict(self.sample_score_by_method or {}),
            'sample_score_flags': self.sample_score_flags or "",
            'sample_score_tool_flags': dict(self.sample_score_tool_flags or {}),
            'sample_filter': self.sample_filter or "",
            'sample_filter_by_method': dict(self.sample_filter_by_method or {}),
            'sample_filter_stage': self.sample_filter_stage or "final",
            'sample_filter_n_by_method': dict(self.sample_filter_n_by_method or {}),
            'sample_filter_frac_by_method': dict(self.sample_filter_frac_by_method or {}),
            'sample_filter_sd_by_method': dict(self.sample_filter_sd_by_method or {}),
            'reannotation_level': self.reannotation_level,
            'N_reads': self.regeneration_n_reads,
            'seed': self.regeneration_seed,
            'rescale_abundance': self.rescale_abundance,
            'gzip_genomes': self.gzip_genomes,
            'gzip_reads': self.gzip_reads,
            'regenerated_metagenomes': normalize_regenerated_mode(self.regenerated_metagenomes),
            'max_genome_mb': float(getattr(self, "max_genome_mb", UNLIMITED_GENOME_MB)),
            'genome_skip_list': list(getattr(self, "genome_skip_list", None) or []),
            'reads_generator': self.reads_generator,
            'profile_references': self.profile_references or {},
        }
        modes = list(self.regeneration_modes or [self.regeneration_mode])
        annotation2iss_config["table_reads_generators"] = modes
        if len(modes) > 1:
            annotation2iss_config["table_reads_generator"] = modes
        if self.metagenome_generator:
            annotation2iss_config['metagenome_generator'] = self.metagenome_generator
        if self.regeneration_n:
            annotation2iss_config['N'] = self.regeneration_n
        if self.sample_filter_n is not None:
            annotation2iss_config['n'] = self.sample_filter_n
        if self.sample_filter_frac is not None:
            annotation2iss_config['frac'] = self.sample_filter_frac
        if self.sample_filter_sd is not None:
            annotation2iss_config['sd'] = self.sample_filter_sd
        if self.samples_metadata:
            annotation2iss_config['samples_metadata'] = self.samples_metadata
        if self.regeneration_extra_flags:
            annotation2iss_config['table_reads_generator_flags'] = self.regeneration_extra_flags
        if self.reads_generator_flags:
            annotation2iss_config['reads_generator_flags'] = self.reads_generator_flags
        if self.metagenome_generator_flags:
            annotation2iss_config['metagenome_generator_flags'] = (
                self.metagenome_generator_flags
            )
        annotation2iss_path = configs_dir / 'config_annotation2iss.yaml'
        with open(annotation2iss_path, 'w') as f:
            yaml.dump(annotation2iss_config, f)
        configs['annotation2iss'] = str(annotation2iss_path)
        configs['abundance2iss'] = str(annotation2iss_path)

        scoring_config = {
            'output_dir': str(base_path),
            'viz': self.viz,
            'consensus': self.consensus,
            'seed': self.regeneration_seed,
            'cores': int(self.cores),
            'profile_truth': self.profile_truth,
            'initial_ground_truth_table': str(self.initial_ground_truth_table or ''),
            'profile_corrector': self.profile_corrector,
            'profile_inputs': self.profile_inputs or {},
            'profile_references': self.profile_references or {},
            'profile_settings': annotation2iss_config,
            'scoring_flags': self.scoring_flags or "",
            'scoring_tool_flags': self.scoring_tool_flags or {},
        }
        if self.scoring_tools is not None:
            scoring_config['scoring_tools'] = self.scoring_tools
        scoring_path = configs_dir / 'config_scoring.yaml'
        if scoring_path.is_file():
            from samovar.scores import normalize_consensus_config
            previous = yaml.safe_load(scoring_path.read_text()) or {}
            if normalize_consensus_config(previous.get('consensus')) != self.consensus:
                from samovar.exec_control import clear_checkpoints
                for stage in ('viz_initial', 'viz_regenerated', 'viz_reprofiled'):
                    clear_checkpoints(str(base_path), stage)
            elif (previous.get('viz') or {}).get('style') != self.viz.get('style'):
                from samovar.score_views import redraw_stage

                from samovar.stage_report import table_selection_paths

                for stage in ('initial', 'regenerated', 'reprofiled'):
                    table_only = stage == 'regenerated' and any(p.is_file() for p in table_selection_paths(base_path))
                    if table_only or (base_path / '.log/checkpoints' / f'viz_{stage}.done').is_file():
                        redraw_stage(base_path / f'{stage}_annotations_plots', self.viz.get('style'))
        with open(scoring_path, 'w') as f:
            yaml.dump(scoring_config, f)
        configs['scoring'] = str(scoring_path)

        qc_config = {
            "output_dir": str(base_path),
            "qc": self.qc or "",
            "qc_initial": self.qc_initial or self.qc or "",
            "qc_generated": self.qc_generated or self.qc or "",
            "qc_postfix": dict(self.qc_postfix or {}),
            "qc_flags": self.qc_flags or "",
            "qc_tool_flags": self.qc_tool_flags or {},
        }
        qc_path = configs_dir / "config_qc.yaml"
        with open(qc_path, "w") as f:
            yaml.dump(qc_config, f)
        configs["qc"] = str(qc_path)

        reprofiling_config = {
            'output_dir': str(base_path / 'reprofiled_annotations'),
            'initial_dir': str(base_path / 'initial_annotations'),
            'regenerated_path': str(
                base_path / 'regenerated_annotations' / 'combined_annotation_table.csv'
            ),
            'ground_truth_dir': str(base_path / 'regenerated' / '.regenerated_abundance'),
            'reprofiler': self.reprofiler,
            'reprofiler_flags': self.reprofiler_flags or "",
            'reprofiler_tool_flags': self.reprofiler_tool_flags or {},
            'resampling': self.resampling or {},
            'mode': self.mode,
            'cores': int(self.cores),
            'mem_mb': int(self.mem_mb or 0),
            'gpu': bool(self.gpu),
            'no_gpu': bool(self.no_gpu),
            'feature_importance': self.feature_importance or "builtin",
            'feature_importance_all': bool(self.feature_importance_all),
            'feature_importance_flags': self.feature_importance_flags or "",
            'feature_importance_tool_flags': self.feature_importance_tool_flags or {},
            'seed': self.regeneration_seed,
        }
        reprofiling_path = configs_dir / 'config_reprofiling.yaml'
        with open(reprofiling_path, 'w') as f:
            yaml.dump(reprofiling_config, f)
        configs['reprofiling'] = str(reprofiling_path)

        export_config = {
            "output_dir": str(base_path),
            "export": self.export_corrector or "logistic",
            "export_flags": self.export_flags or "",
            "export_tool_flags": self.export_tool_flags or {},
            "export_formats": list(self.export_formats or []),
            "export_taxdump": self.export_taxdump or "",
            "export_taxonomy": self.export_taxonomy or "",
            "cores": int(self.cores),
            "gpu": bool(self.gpu),
        }
        export_path = configs_dir / "config_export.yaml"
        with open(export_path, "w") as f:
            yaml.dump(export_config, f)
        configs["export"] = str(export_path)

        # Generate reannotate config
        reannotate_config = {
            'reads_manifest': str(base_path / 'regenerated' / 'reads_manifest.tsv'),
            'manifest_annotations': True,
            'routing': (self.routing or {}).get('regenerated', (self.routing or {}).get('initial', {})),
            'mag_catalog_root': str(base_path / 'MAG'),
            'mag_catalog_phase': 'regenerated',
            'r1_dir': regen_trimmed,
            'r2_dir': regen_trimmed,
            'output_dir': str(base_path / 'regenerated_reports'),
            'cores': int(self.cores),
            'mem_mb': int(self.mem_mb or 0),
            'incremental_annotations': bool(self.incremental_annotations),
            'annotation_dir': str(base_path / 'regenerated_annotations'),
            'split_sample_name': 2,
            'truth_table': '',
            'run_config': [
                {
                    'run_name': ann.run_name,
                    'type': ann.type,
                    'cmd': ann.cmd,
                    'output_level': ann.output_level,
                    'db_path': ann.db_path,
                    'threads': scheduler_threads(ann.type or ann.run_name, self.cores),
                    **({'db_name': ann.db_name} if ann.db_name else {}),
                    **({'db_label': ann.db_label} if ann.db_label else {}),
                    **({'extra': ann.extra} if ann.extra else {})
                }
                for ann in self.annotators
            ]
        }
        reannotate_path = configs_dir / 'config_reannotate.yaml'
        with open(reannotate_path, 'w') as f:
            yaml.dump(reannotate_config, f)
        configs['reannotate'] = str(reannotate_path)

        start_s, end_s = resolve_window(self.startpoint, self.endpoint)
        if self.profile_inputs and CHECKPOINT_STEPS.index(end_s) >= CHECKPOINT_STEPS.index("annotate_regenerated"):
            missing = set(self.profile_inputs) - {a.run_name for a in self.annotators if a.output_level == "profile"}
            if missing:
                raise ValueError(f"Regenerated profiles need profilers with matching run_name identities: {sorted(missing)}; use endpoint viz_initial for benchmark-only inputs")
        window_path = base_path / ".log" / "window.env"
        window_path.write_text(
            f"export SAMOVAR_START={start_s}\nexport SAMOVAR_END={end_s}\nexport SAMOVAR_MODE={self.mode}\n",
            encoding="utf-8",
        )
        configs["window"] = str(window_path)

        try:
            from samovar.citations import write_used_citations
            from samovar.methods import write_methods

            cite_path = write_used_citations(self, base_path)
            configs["used_citations"] = str(cite_path)
            method_paths = write_methods(base_path)
            configs["methods"] = method_paths.get("methods.md", "")
        except Exception as exc:
            print(f"Warning: could not write used_citations.bib / methods.md: {exc}", file=sys.stderr)

        return configs

    def _annotation_export_bash(self, src_rel: str, stage: str, method: Optional[str] = None) -> str:
        """Corrected Annotation → abundance-like tables after combine/reprofile."""
        from samovar.abundance_correctors import is_identity_export

        chosen = method or self.export_corrector
        if (
            method is None
            and self.mode == "benchmark"
            and stage == "initial"
            and not is_skipped_export(chosen)
            and not is_identity_export(chosen)
        ):
            notice = (
                f'\necho "benchmark: export corrector {chosen} needs a regenerated '
                f'reference and a trained model; writing uncorrected initial tables" '
                f'| tee "$out_dir/.log/benchmark_export.txt"\n'
            )
            return notice + self._annotation_export_bash(src_rel, stage, method="identity")
        if (self.profile_inputs or any(a.output_level == "profile" for a in self.annotators)) and not any(a.output_level == "read" for a in self.annotators):
            return ""  # profile exports are already materialized without a read table
        if is_skipped_export(chosen):
            return ""
        formats = list(self.export_formats or [])
        if not formats:
            return ""
        import shlex

        tos = " ".join("--to " + shlex.quote(fmt) for fmt in formats)
        tax = ""
        if self.export_taxdump:
            tax = " --taxdump " + shlex.quote(str(self.export_taxdump))
        if self.export_taxonomy:
            tax += " --taxonomy " + shlex.quote(str(self.export_taxonomy))
        method = shlex.quote(str(chosen or "logistic"))
        stage_q = shlex.quote(str(stage))
        trained = ""
        if not is_identity_export(chosen):
            trained = (
                '    --reference "$out_dir/regenerated_annotations" \\\n'
                '    --model "$out_dir/reprofiled_annotations/trained_model.joblib" \\\n'
            )
        return (
            f"\n\"$PYTHON_PATH\" -m samovar.abundance_correctors \\\n"
            f'    -i "$out_dir/{src_rel}" -o "$out_dir/exports/{stage}" \\\n'
            f"{trained}"
            f'    --config "$out_dir/.log/configs/config_export.yaml" \\\n'
            f'    --output_dir "$out_dir" --stage {stage_q} \\\n'
            f"    --export {method}{tax} \\\n"
            f"    {tos}"
        )

    def _stage_reads_line(self) -> str:
        if self.pool_groups:
            import json

            source = shlex.quote(self.pool_source_manifest) if self.pool_source_manifest else '"$out_dir/reads_manifest.tsv"'
            groups = shlex.quote(json.dumps(self.pool_groups))
            return (
                '"$PYTHON_PATH" -c \'import sys,json; from samovar.seqio import stage_pool_groups; '
                'stage_pool_groups(sys.argv[1],sys.argv[2],json.loads(sys.argv[3]))\' '
                f'{source} "$out_dir" {groups}\n'
            )
        if self.reads_rows and self.reads_manifest:
            quoted = shlex.quote(str(self.reads_manifest))
            return (
                "\"$PYTHON_PATH\" -c 'import sys; from samovar.config import load_reads_manifest; "
                "from samovar.seqio import stage_manifest_rows; "
                "stage_manifest_rows(load_reads_manifest(sys.argv[1]), sys.argv[2])' "
                f"{quoted} \"$out_dir/initial\"\n"
            )
        return """if [ -n "$SAMOVAR_INPUT_DIR" ] && [ -d "$SAMOVAR_INPUT_DIR" ]; then
    src_dir=$(readlink -f "$SAMOVAR_INPUT_DIR" || realpath "$SAMOVAR_INPUT_DIR")
    dst_dir=$(readlink -f "$out_dir/initial" || realpath "$out_dir/initial")
    if [ "$src_dir" != "$dst_dir" ]; then
        "$PYTHON_PATH" -c 'import sys; from samovar.seqio import link_or_copy_reads; link_or_copy_reads(sys.argv[1], sys.argv[2])' "$src_dir" "$dst_dir"
    fi
fi
"""

    def _deinterleave_line(self) -> str:
        line = (
            "\"$PYTHON_PATH\" -c 'import sys; from samovar.seqio import deinterleave_unmarked; "
            "deinterleave_unmarked(sys.argv[1])' \"$out_dir/initial\"\n"
        )
        groups = list(self.interleaved or [])
        if not groups:
            return line
        quoted = " ".join(shlex.quote(group) for group in groups)
        return line + (
            "\"$PYTHON_PATH\" -c 'import sys; from samovar.seqio import deinterleave_marked_groups; "
            f"deinterleave_marked_groups(sys.argv[1], sys.argv[2:])' \"$out_dir/initial\" {quoted}\n"
        )

    def generate_pipeline(self, base_dir: str, script_name: str = "samovar.sh") -> str:
        """Generate the pipeline script and return its path"""
        base_dir = absolute_path(base_dir)
        base_path = Path(base_dir)
        log_dir = base_path / '.log'
        log_dir.mkdir(parents=True, exist_ok=True)
        name = Path(script_name or "samovar.sh").name
        if name != "samovar.sh" and not re.match(r"^samovar_v\d+\.sh$", name):
            raise ValueError(f"pipeline script must be samovar.sh or samovar_vN.sh, not {name}")
        pipeline_path = log_dir / name
        start_s, end_s = resolve_window(self.startpoint, self.endpoint)
        (log_dir / "window.env").write_text(
            f"export SAMOVAR_START={start_s}\nexport SAMOVAR_END={end_s}\nexport SAMOVAR_MODE={self.mode}\n",
            encoding="utf-8",
        )
        
        # Get config paths
        configs = {key: shlex.quote(value) for key, value in self.generate_configs(base_dir).items()}
        profile_mode = bool(self.profile_inputs or self.profile_truth or any(a.output_level == "profile" for a in self.annotators))
        has_read_tools = any(a.output_level == "read" for a in self.annotators)
        def collect_profiles(stage):
            if not profile_mode:
                return ""
            return (f'\n"$PYTHON_PATH" -m samovar.profiles collect --output-dir "$out_dir" '
                    f'--stage {stage} --config {configs["scoring"]}\n')
        root = repo_root()
        wf = root / "workflow"
        src = root / "src"
        email = self.email or ncbi_email()
        sample_qc_on = sample_qc_configured(
            self.sample_score,
            self.sample_score_by_annotator,
            self.sample_score_by_method,
        )
        filter_on = sample_filter_configured(
            self.sample_filter, self.sample_filter_by_method
        )
        if filter_on:
            sample_qc_on = True
        filter_full_on = filter_on and filter_candidates_enabled(self.sample_filter_stage)
        filter_final_on = filter_on and filter_final_enabled(self.sample_filter_stage)
        listed_steps = [
            name
            for name in CHECKPOINT_STEPS
            if (sample_qc_on or name not in {"score_sample_qc_full", "score_sample_qc_final"})
            and (filter_full_on or name != "filter_sample_qc_full")
            and (filter_final_on or name != "filter_sample_qc_final")
            and (self.mode != "benchmark" or CHECKPOINT_STEPS.index(name) <= CHECKPOINT_STEPS.index("viz_initial"))
        ]
        step_names = " ".join(listed_steps)
        extra_genome_dirs = ":".join(self.genome_dirs or [])
        reuse_flag = "1" if self.reuse_genomes else "0"
        test_flag = "1" if self.use_test_genomes else "0"
        from samovar.paths import discover_multiqc, shell_source_install_env_snippet

        if self.run_multiqc is None:
            multiqc_flag = "1" if discover_multiqc() else "0"
        else:
            multiqc_flag = "1" if self.run_multiqc else "0"

        from samovar.paths import shell_runtime_snippet

        env_snippet = shell_source_install_env_snippet()
        runtime_snippet = shell_runtime_snippet()
        input_dir_export = self.input_dir or ""
        regen_mode = normalize_regenerated_mode(self.regenerated_metagenomes)
        inject_taxid = "0" if regen_mode == GROUND_TRUTH_TABLE else "1"
        gt_initial = ""
        if self.initial_ground_truth_table:
            gt_path = absolute_path(self.initial_ground_truth_table)
            gt_initial = f' \\\n    --truth-table "{gt_path}"'
        regen_truth = Path(base_dir) / ".log" / "regenerated_ground_truth.tsv"
        if regen_mode == GROUND_TRUTH_TABLE:
            gt_regen = f' \\\n    --truth-table "{regen_truth}"'
            regen_prefix = f""""$PYTHON_PATH" -m samovar.ground_truth from-genomes \\
    --genome-dir "$SAMOVAR_RUN_GENOMES" --output "{regen_truth}" --overwrite
"""
            regen_batch = f""""$PYTHON_PATH" {shlex.quote(str(wf / 'combine_annotation_tables.py'))} \\
    -i "$out_dir/regenerated_reports" \\
    -o "$out_dir/regenerated_annotations" \\
    -s 2 \\
    --truth-table "{regen_truth}" """
        else:
            gt_regen = ""
            regen_prefix = ""
            regen_batch = f""""$PYTHON_PATH" {shlex.quote(str(wf / 'combine_annotation_tables.py'))} \\
    -i "$out_dir/regenerated_reports" \\
    -o "$out_dir/regenerated_annotations" \\
    -s 2"""
        combine_regen_body = regen_prefix + _annotation_combine_bash(
            regen_batch,
            "regenerated_reports",
            "regenerated_annotations",
            gt_regen,
            self.incremental_annotations,
        )
        combine_regen_body = combine_regen_body + self._annotation_export_bash(
            "regenerated_annotations", "regenerated"
        )
        if profile_mode:
            combine_regen_body = (combine_regen_body if has_read_tools else "") + collect_profiles("regenerated")
        
        # Generate pipeline script (absolute paths so exec works from any cwd).
        # Completed steps write $out_dir/.log/checkpoints/<name>.done and are
        # skipped on the next exec unless SAMOVAR_REDO=1 / --redo. A profile
        # run reruns combine_initial / viz_initial when their outputs are gone.
        # SAMOVAR_START / SAMOVAR_END select a slice; exec may override them.
        header = f"""# Setup
set -e
{_CHECKPOINT_HOOKS}
export SAMOVAR_ROOT="{root}"
export NCBI_EMAIL="${{NCBI_EMAIL:-{email}}}"
# Prefer the current install env (other-HPC reinstall) when present.
{env_snippet}{runtime_snippet}export PYTHONPATH="{src}${{PYTHONPATH:+:$PYTHONPATH}}"
export SAMOVAR_CORES="{int(self.cores)}"
DETECTED_CORES="$("$PYTHON_PATH" -c 'from samovar.memory import available_cores; print(available_cores())')"
if [ "$DETECTED_CORES" -lt "$SAMOVAR_CORES" ]; then
  export SAMOVAR_CORES="$DETECTED_CORES"
fi
# --mem from prepare (SLURM --mem, MiB). SAMOVAR_MEM_MB still overrides it.
PREPARED_MEM="{int(self.mem_mb or 0)}"
if [ -n "${{SAMOVAR_MEM_MB:-}}" ]; then
  MEM_MB="$SAMOVAR_MEM_MB"
elif [ "$PREPARED_MEM" != "0" ]; then
  MEM_MB="$PREPARED_MEM"
else
  MEM_MB="$("$PYTHON_PATH" -c 'from samovar.memory import memory_limit_mb; print(memory_limit_mb())')"
fi
export SAMOVAR_MEM_MB="$MEM_MB"

out_dir="{base_dir}"
{shell_outdir_override_snippet()}
CKPT="$out_dir/.log/checkpoints"
mkdir -p "$CKPT"
# Checkpoint names: {step_names}
export SAMOVAR_START="${{SAMOVAR_START:-{start_s}}}"
export SAMOVAR_END="${{SAMOVAR_END:-{end_s}}}"
ckpt_event configuration {shlex.quote(self.mode)} {shlex.quote(step_names)}
if [ -z "${{SAMOVAR_INPUT_DIR:-}}" ]; then
  SAMOVAR_INPUT_DIR={shlex.quote(input_dir_export)}
fi
export SAMOVAR_INPUT_DIR
export SAMOVAR_MAG_CATALOG="$out_dir/MAG/catalog.tsv"
export SAMOVAR_MAG_MODE="${{SAMOVAR_MAG_MODE:-homology}}"

cleanup_tmp_if_requested() {{
  if [ "${{SAMOVAR_CLEANUP_TMP:-0}}" != "0" ]; then
    echo "[cleanup] removing temporary directories under $out_dir"
    "$PYTHON_PATH" -m samovar.exec_control cleanup "$out_dir" || true
  fi
}}

mkdir -p "$out_dir"
mkdir -p "$out_dir/initial" "$out_dir/initial_trimmed" "$out_dir/initial_reports" "$out_dir/initial_abundance" "$out_dir/regenerated" "$out_dir/regenerated_trimmed" "$out_dir/regenerated_reports" "$out_dir/exports"
"$PYTHON_PATH" -m samovar.exec_control require "$out_dir"
# NCBI genome cache reuse (truncated data/test_genomes is not a library).
export SAMOVAR_REUSE_GENOMES="${{SAMOVAR_REUSE_GENOMES:-{reuse_flag}}}"
export SAMOVAR_ALLOW_TEST_GENOMES="${{SAMOVAR_ALLOW_TEST_GENOMES:-{test_flag}}}"
export SAMOVAR_MULTIQC="${{SAMOVAR_MULTIQC:-{multiqc_flag}}}"
export SAMOVAR_GENOME_DIRS="${{SAMOVAR_GENOME_DIRS:+$SAMOVAR_GENOME_DIRS:}}{extra_genome_dirs}"
export SAMOVAR_RUN_DIR="$out_dir"
export SAMOVAR_REGENERATED_METAGENOMES="{regen_mode}"
export SAMOVAR_INJECT_TAXID="${{SAMOVAR_INJECT_TAXID:-{inject_taxid}}}"
# Ordinary $out_dir/genomes is not created. An old run that already has files
# there remains the view; otherwise this is $out_dir/.genomes, created later
# only when a selected genome is linked.
export SAMOVAR_RUN_GENOMES="$("$PYTHON_PATH" -c 'from samovar.genome_cache import run_genome_view; import sys; print(run_genome_view(sys.argv[1]))' "$out_dir")"
# Non-genome caches stay under the run dir. Genome downloads use the install
# library (SAMOVAR_DATABASE / genomes.samovar_database) unless the caller
# already exported SAMOVAR_GENOMES or SAMOVAR_PROCESSED_GENOMES.
export XDG_CACHE_HOME="${{XDG_CACHE_HOME:-$out_dir/.cache}}"
mkdir -p "$XDG_CACHE_HOME"
"""

        setup_reads = _checkpoint_block(
            "setup_reads",
            f"""# Link/copy source reads into output initial/ when input_dir is provided
# and is not already the destination (generate→preprocess sets input_dir=initial).
{self._stage_reads_line()}
{self._deinterleave_line()}
"$PYTHON_PATH" -c 'import sys; from samovar.seqio import normalize_single_end_read_ids; normalize_single_end_read_ids(sys.argv[1])' "$out_dir/initial"
"$PYTHON_PATH" -c 'import sys; from samovar.seqio import validate_fastq_directory; validate_fastq_directory(sys.argv[1])' "$out_dir/initial"
""",
        )

        qc_initial = _checkpoint_block(
            "qc_initial",
            f""""$PYTHON_PATH" -m samovar.qc trim --output_dir "$out_dir" --stage initial \\
    --config {configs["qc"]}""",
        )

        annotate_initial = _checkpoint_block(
            "annotate_initial",
            f""""$SNAKEMAKE" -s {shlex.quote(str(wf / 'annotators' / 'Snakefile'))} \\
    --configfile {configs['init_annotator']} \\
    --directory "$out_dir" \\
    --cores "$SAMOVAR_CORES" \\
    --resources mem_mb=$MEM_MB""",
        )

        combine_body = (
            _annotation_combine_bash(
                f""""$PYTHON_PATH" {shlex.quote(str(wf / 'combine_annotation_tables.py'))} \\
    -i "$out_dir/initial_reports" \\
    -o "$out_dir/initial_annotations"{gt_initial}""",
                "initial_reports",
                "initial_annotations",
                gt_initial,
                self.incremental_annotations,
            )
            if has_read_tools or not profile_mode
            else ""
        )
        combine_initial = _checkpoint_block(
            "combine_initial",
            combine_body
            + self._annotation_export_bash("initial_annotations", "initial")
            + collect_profiles("initial"),
        )

        score_bin = shlex.quote(str(root / "bin" / "samovar"))

        def _viz_body(stage: str) -> str:
            lines = []
            if has_read_tools:
                lines.append(
                    f"{score_bin} score annotators --pipeline-stage \\\n"
                    f'    --annotation-dir "$out_dir/{stage}_annotations" \\\n'
                    f'    --output-dir "$out_dir/{stage}_annotations_plots" \\\n'
                    f"    --show-top 0 --config {configs['scoring']}"
                )
            lines.append(
                f"{score_bin} score profiles --pipeline-stage \\\n"
                f'    --output-dir "$out_dir" --stage {stage} \\\n'
                f"    --config {configs['scoring']}"
            )
            lines.append(
                f'"$PYTHON_PATH" -m samovar.scorers run --output_dir "$out_dir" --stage viz_{stage} \\\n'
                f"    --config {configs['scoring']}"
            )
            return "\n".join(lines)

        viz_initial = _checkpoint_block("viz_initial", _viz_body("initial"))

        if profile_mode:
            materialize = f'"$PYTHON_PATH" -m samovar.profiles materialize --output-dir "$out_dir" --config {configs["annotation2iss"]}'
        else:
            materialize = '"$PYTHON_PATH" -m samovar.abundance materialize --output_dir "$out_dir"'
            generated = base_path / "reads_manifest.tsv"
            source = self.pool_source_manifest or self.reads_manifest
            if "cat-bootstrap" in (self.regeneration_modes or [self.regeneration_mode]):
                materialize += " --from-cat"
            elif (has_read_tools and (base_path / '.generate' / 'generate.sh').is_file()
                    and (not source or Path(source).resolve() == generated.resolve())):
                materialize += " --from-annotations"
        abundance_tables = _checkpoint_block("abundance_tables", materialize)

        regenerate_tables = _checkpoint_block(
            "regenerate_tables",
            f""""$PYTHON_PATH" -m samovar.regenerate tables \\
    --output_dir "$out_dir" \\
    --config {configs['annotation2iss']}""",
        )

        score_sample_qc_full = ""
        score_sample_qc_final = ""
        filter_sample_qc_full = ""
        filter_sample_qc_final = ""
        if sample_qc_on:
            score_sample_qc_full = _checkpoint_block(
                "score_sample_qc_full",
                f""""$PYTHON_PATH" -m samovar.sample_scorers stage \\
    --output_dir "$out_dir" \\
    --config {configs['annotation2iss']} \\
    --phase full""",
            )
            score_sample_qc_final = _checkpoint_block(
                "score_sample_qc_final",
                f""""$PYTHON_PATH" -m samovar.sample_scorers stage \\
    --output_dir "$out_dir" \\
    --config {configs['annotation2iss']} \\
    --phase final""",
            )
        if filter_full_on:
            filter_sample_qc_full = _checkpoint_block(
                "filter_sample_qc_full",
                f""""$PYTHON_PATH" -m samovar.sample_filters stage \\
    --output_dir "$out_dir" \\
    --config {configs['annotation2iss']} \\
    --phase full""",
            )
        if filter_final_on:
            filter_sample_qc_final = _checkpoint_block(
                "filter_sample_qc_final",
                f""""$PYTHON_PATH" -m samovar.sample_filters stage \\
    --output_dir "$out_dir" \\
    --config {configs['annotation2iss']} \\
    --phase final""",
            )

        score_regenerated_tables = _checkpoint_block(
            "score_regenerated_tables",
            f""""$PYTHON_PATH" -m samovar.table_scorers stage \\
    --output_dir "$out_dir" \\
    --config {configs['annotation2iss']}""",
        )

        seed_genomes = _checkpoint_block(
            "seed_genomes",
            """# Reuse NCBI/user genome libraries (never the truncated data/test_genomes
# stubs, unless this run's ISS/CAMISIM generate YAML pointed at them or
# SAMOVAR_ALLOW_TEST_GENOMES / --test-genomes is set).
"$PYTHON_PATH" -m samovar.genome_cache seed --dest "$SAMOVAR_RUN_GENOMES" --generate-dir "$out_dir" --genome-dirs "$SAMOVAR_GENOME_DIRS"
""",
        )

        regenerate_reads = _checkpoint_block(
            "regenerate_reads",
            f""""$SNAKEMAKE" -s {shlex.quote(str(wf / 'abundance2iss' / 'Snakefile'))} \\
    --configfile {configs['abundance2iss']} \\
    --directory "$out_dir" \\
    --cores "$SAMOVAR_CORES" \\
    --resources mem_mb=$MEM_MB
"$PYTHON_PATH" -m samovar.exec_control cleanup "$out_dir" || true""",
        )

        first_tail_step = CHECKPOINT_STEPS.index("regenerate_reads") + 1
        tail_steps = " ".join(name for name in CHECKPOINT_STEPS[first_tail_step:] if name in listed_steps)
        early_exit = f"""if "$PYTHON_PATH" -m samovar.exec_control needs-regen; then
  if "$PYTHON_PATH" -m samovar.exec_control regen-reads "$out_dir"; then
    :
  else
    rc=$?
    if [ "$rc" -eq 3 ]; then
      echo "No regenerated reads were produced; skipping re-annotation and reprofiling."
      if [ -n "${{SAMOVAR_EXEC_EVENTS:-}}" ]; then
        for _samovar_step in {tail_steps}; do
          if "$PYTHON_PATH" -m samovar.exec_control active "$_samovar_step"; then
            ckpt_event skipped "$_samovar_step" "no regenerated reads"
          else
            ckpt_event skipped "$_samovar_step" "outside window"
          fi
        done
      fi
      cleanup_tmp_if_requested
      exit 0
    fi
    ckpt_event gate_failed regenerate_reads "$rc" "regenerated reads check failed"
    exit "$rc"
  fi
fi
"""

        sort_reads = _checkpoint_block(
            "sort_reads",
            f"""{shlex.quote(str(root / 'bin' / 'samovar'))} tools --sort --output_dir "$out_dir\"""",
        )

        qc_generated = _checkpoint_block(
            "qc_generated",
            f""""$PYTHON_PATH" -m samovar.qc trim --output_dir "$out_dir" --stage generated \\
    --config {configs["qc"]}""",
        )

        annotate_regenerated = _checkpoint_block(
            "annotate_regenerated",
            f""""$SNAKEMAKE" -s {shlex.quote(str(wf / 'annotators' / 'Snakefile'))} \\
    --configfile {configs['reannotate']} \\
    --directory "$out_dir" \\
    --cores "$SAMOVAR_CORES" \\
    --resources mem_mb=$MEM_MB""",
        )

        combine_regenerated = _checkpoint_block(
            "combine_regenerated",
            combine_regen_body,
        )

        viz_regenerated = _checkpoint_block("viz_regenerated", _viz_body("regenerated"))

        if self.no_gpu:
            gpu_line = " \\\n    --no-gpu"
        elif self.gpu:
            gpu_line = " \\\n    --gpu"
        else:
            gpu_line = ""
        reprofile_body = f"""if [ "${{SAMOVAR_ML_FEATURES:-0}}" != "0" ]; then
    echo "[INFO] Extracting per-read features for ML ensemble..."
    "$PYTHON_PATH" {shlex.quote(str(src / 'annotators' / 'fastq_annotator.py'))} "$out_dir/initial_trimmed" -o "$out_dir/features.tsv" --chunk_size 50000 --seed {self.regeneration_seed}
    FEATURE_ARG=(--features "$out_dir/features.tsv")
else
    FEATURE_ARG=()
fi
"$PYTHON_PATH" {shlex.quote(str(wf / 'ML.py'))} \\
    --reprofiling_dir "$out_dir/initial_annotations" \\
    --validation_file "$out_dir/regenerated_annotations/combined_annotation_table.csv" \\
    --ground-truth "$out_dir/regenerated/.regenerated_abundance" \\
    --output_dir "$out_dir/reprofiled_annotations" \\
    --reprofiler {self.reprofiler} \\
    --config {configs['reprofiling']} \\
    --cores "$SAMOVAR_CORES" --mem-mb "$MEM_MB"{gpu_line} \\
    --seed {self.regeneration_seed} \\
    "${{FEATURE_ARG[@]}}"
"""
        reprofile_body += self._annotation_export_bash("reprofiled_annotations", "reprofiled")
        if profile_mode:
            reprofile_body = (reprofile_body if has_read_tools else "") + (
                f'\n"$PYTHON_PATH" -m samovar.profiles correct --output-dir "$out_dir" --config {configs["scoring"]}\n')
        reprofile = _checkpoint_block("reprofile", reprofile_body)

        viz_reprofiled = _checkpoint_block("viz_reprofiled", _viz_body("reprofiled"))

        footer = """"$PYTHON_PATH" -m samovar.stage_report overview "$out_dir" || true
"$PYTHON_PATH" -m samovar.stage_report bundle "$out_dir" || true
if [ "${SAMOVAR_MULTIQC:-0}" != "0" ]; then
  echo "[multiqc] running MultiQC CLI (--interactive)"
  "$PYTHON_PATH" -m samovar.stage_report multiqc "$out_dir" -- --interactive || true
fi
cleanup_tmp_if_requested
"""

        if self.profile_inputs and not self.input_dir and not (base_path / ".generate" / "generate.sh").is_file():
            from samovar.seqio import has_r1_reads
            if not has_r1_reads(base_path / "initial"):
                if has_read_tools:
                    raise ValueError("Per-read tools require initial FASTQ; supplied profiles do not provide read assignments")
                for_stage = 'echo "Using supplied sample profiles; no initial per-read inputs"'
                setup_reads = _checkpoint_block("setup_reads", for_stage)
                qc_initial = _checkpoint_block("qc_initial", for_stage)
                annotate_initial = _checkpoint_block("annotate_initial", for_stage)

        stages = [
            header,
            setup_reads,
            qc_initial,
            annotate_initial,
            combine_initial,
            viz_initial,
        ]
        if self.mode != "benchmark":
            stages.extend([
                abundance_tables,
                regenerate_tables,
                score_sample_qc_full,
                filter_sample_qc_full,
                score_regenerated_tables,
                score_sample_qc_final,
                filter_sample_qc_final,
                seed_genomes,
                regenerate_reads,
                early_exit,
                sort_reads,
                qc_generated,
                annotate_regenerated,
                combine_regenerated,
                viz_regenerated,
                reprofile,
                viz_reprofiled,
            ])
        stages.append(footer)
        pipeline_content = "\n".join(part for part in stages if part)

        with open(pipeline_path, 'w') as f:
            f.write(pipeline_content)
        
        return str(pipeline_path)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description='SamovaR Pipeline Configuration')
    
    # Input source (mutually exclusive)
    input_group = parser.add_mutually_exclusive_group(required=False)
    input_group.add_argument('--input_config', help='Path to input configuration file', required=False)
    input_group.add_argument(
        '--input_dir', '-i', '--input-dir',
        help='Directory containing input FASTQ files',
        required=False,
    )
    
    # Output
    add_output_dir_argument(
        parser,
        default=None,
        help='Output directory (default: samovar_out, or from --input_config)',
    )
    
    # Add a dynamic command argument group
    cmd_group = parser.add_argument_group('Command Arguments')
    cmd_group.add_argument('--cmd_*', action='append', nargs=1, metavar='CMD',
                          help='Command specification in format: "cmd_path db_path [extra_args...]"')
    
    args = parser.parse_args()
    
    # Process command arguments
    cmd_args = {}
    for arg, value in vars(args).items():
        if arg.startswith('cmd_'):
            cmd_args[arg] = value
    
    # Remove the original cmd_* argument
    if hasattr(args, 'cmd_*'):
        delattr(args, 'cmd_*')
    
    # Add processed command arguments
    for arg, value in cmd_args.items():
        setattr(args, arg, value)
    
    return args

def setup_pipeline(args: Optional[argparse.Namespace] = None) -> Dict[str, str]:
    """Main function to set up the pipeline configuration"""
    if args is None:
        args = parse_args()
    script_name = "samovar.sh"
    added: List[str] = []
    branched = False
    if getattr(args, "add_annotator", False):
        from samovar.add_annotator import (
            invalidate_add_annotator,
            merge_add_annotator_namespace,
            next_pipeline_version,
            write_active_pipeline,
        )

        try:
            args, added = merge_add_annotator_namespace(args)
        except ValueError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            sys.exit(1)
        script_name = f"samovar_v{next_pipeline_version(args.output_dir)}.sh"
    else:
        from samovar.branch import maybe_merge_branch_prepare

        try:
            args, branched = maybe_merge_branch_prepare(args)
        except ValueError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            sys.exit(1)

    try:
        config = PipelineConfig.from_args(args)
        from samovar.repeats import prepare_package

        repeat_manifest = prepare_package(config)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)
    if repeat_manifest is not None:
        from samovar.repeats import load_manifest

        manifest = load_manifest(config.output_dir)
        root = Path(config.output_dir)
        if (manifest.get("input") or {}).get("kind") == "fastq-bootstrap":
            from samovar.repeats import write_fastq_bootstrap

            write_fastq_bootstrap(
                root,
                args.input_dir or config.input_dir,
                getattr(config, "initial_ground_truth_table", None),
                rows=config.reads_rows,
            )
            manifest = load_manifest(root)
        for row in manifest["repeats"]:
            child_args = argparse.Namespace(**vars(args))
            child_args.output_dir = str(root / row["out_dir"])
            child_args.repeat = None
            child_args._repeat_child = True
            child_initial = root / row["out_dir"] / "initial"
            if (manifest.get("input") or {}).get("kind") == "fastq-bootstrap":
                child_args.input_dir = str(child_initial)
                rewritten = child_initial.parent / ".log" / "bootstrap_truth.tsv"
                if rewritten.is_file():
                    child_args.initial_ground_truth_table = str(rewritten)
            elif not getattr(child_args, "input_dir", None) and child_initial.is_dir():
                child_args.input_dir = str(child_initial)
            setup_pipeline(child_args)
        print(f"Repeat package: {repeat_manifest}")
        return {"repeats": str(repeat_manifest)}
    if config.reads_rows:
        record_reads_manifest(config.output_dir, config.reads_manifest, config.reads_rows)
        from samovar.seqio import stage_manifest_rows
        from samovar.exec_control import should_skip
        if not should_skip(config.output_dir, 'setup_reads'):
            stage_manifest_rows(config.reads_rows, Path(config.output_dir) / 'initial')
    try:
        from samovar.genome_cache import remember_prepare_genome_paths

        remember_prepare_genome_paths(extra_dirs=config.genome_dirs)
    except OSError as exc:
        print(f"Warning: could not update genome cache config: {exc}", file=sys.stderr)
    if getattr(args, "_offer_imports", False):
        from samovar.prepare_import import offer_prepare_imports

        refs = dict(vars(config), autoimport=getattr(args, "autoimport", None),
                    _offered_tools=getattr(args, "_offered_tools", set()),
                    table_reads_generator=config.regeneration_modes, workflow="snakemake")
        offer_prepare_imports(argparse.Namespace(**refs))
    configs = config.generate_configs(config.output_dir)
    pipeline_path = config.generate_pipeline(config.output_dir, script_name=script_name)
    if added:
        from samovar.add_annotator import invalidate_add_annotator, write_active_pipeline

        write_active_pipeline(config.output_dir, script_name)
        invalidate_add_annotator(config.output_dir)
        print(
            f"add-annotator: {', '.join(added)}; pipeline {pipeline_path}; "
            "cleared annotate_initial…viz_reprofiled (kept setup_reads, qc_initial, seed_genomes)"
        )
    elif branched:
        from samovar.branch import finish_branch_prepare

        finish_branch_prepare(config.output_dir, args)
        print(
            f"branch prepare: kept files before {getattr(args, 'startpoint', None)}; "
            f"pipeline {pipeline_path}"
        )
    elif script_name == "samovar.sh":
        from samovar.add_annotator import write_active_pipeline

        write_active_pipeline(config.output_dir, "samovar.sh")
    try:
        from samovar.repro import record_stage, _argv_from_args, _ns_to_dict

        record_argv = sys.argv[1:]
        if added or branched:
            record_argv = _argv_from_args("prepare", _ns_to_dict(args))
        elif getattr(args, '_repeat_child', False):
            from samovar.repro import drop_argv_options, rewrite_output_dir_argv
            record_argv = drop_argv_options(record_argv, {'--repeat'})
            record_argv = rewrite_output_dir_argv(record_argv, config.output_dir)
        from samovar.table_regenerators import attach_regenerator_flags
        from samovar.reads_generators import attach_reads_flags
        from samovar.reprofilers import attach_reprofiler_flags

        stage_configs = {name: yaml.safe_load(Path(path).read_text()) or {} for name, path in configs.items()
                         if Path(path).suffix in {".yaml", ".yml"}}
        effective_seeds = {"shared": config.regeneration_seed,
                           "table_generators": {mode: attach_regenerator_flags(mode, stage_configs['annotation2iss']).get('seed')
                                                for mode in config.regeneration_modes},
                           "reads_generator": attach_reads_flags(config.reads_generator, stage_configs['annotation2iss']).get('seed'),
                           "reprofiler": attach_reprofiler_flags(config.reprofiler, stage_configs['reprofiling']).get('seed')}
        record_stage(
            "prepare",
            config.output_dir,
            args=args,
            argv=record_argv,
            extra={
                "effective_seeds": effective_seeds,
                "stage_configs": stage_configs,
                "viz": config.viz,
                "consensus": config.consensus,
                "multiqc": config.multiqc,
                "reads_manifest": config.reads_manifest,
                "routing": config.routing or {},
                "pool_groups": config.pool_groups,
                "regeneration": config.regeneration or {},
            },
        )
    except Exception as exc:
        print(f"Warning: could not write Hydra snapshot: {exc}", file=sys.stderr)

    return {
        'configs': configs,
        'pipeline': pipeline_path
    }
