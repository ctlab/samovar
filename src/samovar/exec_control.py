"""Checkpoint markers and optional temporary-directory cleanup for ``samovar exec``.

Completed steps write ``$output_dir/.log/checkpoints/<name>.done``. A later
``samovar exec`` skips those steps unless ``--redo`` (or ``SAMOVAR_REDO=1``).
A profile run also reruns ``annotate_initial`` when a per-sample
``initial_reports/<sample>_<run>.profile.csv`` is gone, and then reruns
``combine_initial`` and ``viz_initial``. Those later steps also rerun when
``initial_profiles`` or ``initial_annotations_plots/profile_quality_scores.csv``
is gone. A per-read binner does the same for its expected report: a missing
file reruns ``annotate_initial`` and clears the two later markers. In
incremental mode the per-sample tables are deleted at finalize, so a missing
``combined_annotation_table.csv`` or a missing ``*.ingested`` sentinel drops
every sentinel and reruns annotation for every sample that has reads.
``--redo`` drops those sentinels too. A missing
``initial_annotations_plots/quality_scores.csv`` reruns ``viz_initial``.
An empty FASTQ does not count as a missing binner file.
Header-only truth is included. ``--cleanup-tmp`` removes scratch dirs such as ``.tmp`` and ``.iss_full``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import List, Optional, Sequence, Union

PathLike = Union[str, os.PathLike]

CHECKPOINT_STEPS = (
    "setup_reads",
    "qc_initial",
    "annotate_initial",
    "combine_initial",
    "viz_initial",
    "abundance_tables",
    "regenerate_tables",
    "score_sample_qc_full",
    "filter_sample_qc_full",
    "score_regenerated_tables",
    "score_sample_qc_final",
    "filter_sample_qc_final",
    "seed_genomes",
    "regenerate_reads",
    "sort_reads",
    "qc_generated",
    "annotate_regenerated",
    "combine_regenerated",
    "viz_regenerated",
    "reprofile",
    "viz_reprofiled",
)

# User-facing aliases for ``samovar prepare --startpoint/--endpoint``.
STEP_ALIASES = {
    "start": "setup_reads",
    "setup": "setup_reads",
    "reads": "setup_reads",
    "initial": "setup_reads",
    "qc": "qc_initial",
    "qc_initial": "qc_initial",
    "trim": "qc_initial",
    "annotate": "annotate_initial",
    "annotation": "annotate_initial",
    "combine": "combine_initial",
    "tables": "combine_initial",
    "table": "combine_initial",
    "generate_tables": "combine_initial",
    "annotation_tables": "combine_initial",
    "viz": "viz_initial",
    "plots": "viz_initial",
    "abundance": "abundance_tables",
    "abundance_tables": "abundance_tables",
    "otu": "abundance_tables",
    "otu_tables": "abundance_tables",
    "observed_abundance": "abundance_tables",
    "regenerate_tables": "regenerate_tables",
    "regen_tables": "regenerate_tables",
    "regenerated_tables": "regenerate_tables",
    "table_regen": "regenerate_tables",
    "score_tables": "score_regenerated_tables",
    "table_score": "score_regenerated_tables",
    "table_scoring": "score_regenerated_tables",
    "regenerated_tables_scoring": "score_regenerated_tables",
    "score_regenerated_tables": "score_regenerated_tables",
    "sample_qc": "score_sample_qc_full",
    "sample-qc": "score_sample_qc_full",
    "sample_qc_full": "score_sample_qc_full",
    "sample-qc-full": "score_sample_qc_full",
    "score_sample_qc_full": "score_sample_qc_full",
    "filter_sample_qc_full": "filter_sample_qc_full",
    "sample_filter_full": "filter_sample_qc_full",
    "sample-filter-full": "filter_sample_qc_full",
    "sample_qc_final": "score_sample_qc_final",
    "sample-qc-final": "score_sample_qc_final",
    "score_sample_qc_final": "score_sample_qc_final",
    "filter_sample_qc_final": "filter_sample_qc_final",
    "sample_filter_final": "filter_sample_qc_final",
    "sample-filter-final": "filter_sample_qc_final",
    "genomes": "seed_genomes",
    "seed": "seed_genomes",
    "regenerate": "regenerate_reads",
    "iss": "regenerate_reads",
    "simulation": "regenerate_reads",
    "sort": "sort_reads",
    "qc_generated": "qc_generated",
    "qc_regen": "qc_generated",
    "reannotate": "annotate_regenerated",
    "tables_regen": "combine_regenerated",
    "combine_regen": "combine_regenerated",
    "ml": "reprofile",
    "ensemble": "reprofile",
    "end": "viz_reprofiled",
}

CHECKPOINT_SUBDIR = Path(".log") / "checkpoints"
ISS_DONE = Path("regenerated") / ".process_annotations.done"
PROTECTED_TOPLEVEL = {".log", ".generate", ".hydra"}
TMP_DIR_NAMES = {".tmp", ".iss_full", ".combine_tmp"}


def as_path(path: PathLike) -> Path:
    return Path(path)


def checkpoint_dir(output_dir: PathLike) -> Path:
    return as_path(output_dir) / CHECKPOINT_SUBDIR


def redo_requested(explicit: Optional[bool] = None) -> bool:
    if explicit is not None:
        return bool(explicit)
    return os.environ.get("SAMOVAR_REDO", "0") not in {"", "0", "false", "False", "no"}


def _load_yaml(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        import yaml

        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}
    return data if isinstance(data, dict) else {}


def _profile_run_names(root: Path) -> List[str]:
    init = _load_yaml(root / ".log" / "configs" / "config_init.yaml")
    names = []
    for run in init.get("run_config") or []:
        if isinstance(run, dict) and run.get("output_level") == "profile" and run.get("run_name"):
            names.append(str(run["run_name"]))
    return names


def _init_config(root: Path) -> dict:
    return _load_yaml(root / ".log" / "configs" / "config_init.yaml")


def _sample_folder(root: Path) -> Path:
    folder = Path(str(_init_config(root).get("r1_dir") or ""))
    if not folder.is_dir():
        folder = root / "initial_trimmed"
    if not folder.is_dir():
        folder = root / "initial"
    return folder


def _profile_samples(root: Path) -> List[str]:
    from samovar.config import load_reads_manifest
    from samovar.seqio import list_fastq_samples

    config = _init_config(root)
    manifest = Path(config.get('reads_manifest') or '')
    if config.get('manifest_annotations') and manifest.is_file():
        return sorted({row['sample_id'] for row in load_reads_manifest(str(manifest))})
    folder = _sample_folder(root)
    if not folder.is_dir():
        return []
    return list_fastq_samples(folder)


def _samples_with_reads(root: Path) -> List[str]:
    from samovar.seqio import fastq_has_reads, find_fastq_mate, list_fastq_samples

    folder = _sample_folder(root)
    found = []
    for sample in list_fastq_samples(folder):
        path = find_fastq_mate(folder, sample)
        if path is not None and fastq_has_reads(path):
            found.append(sample)
    return found


def _read_runs(root: Path) -> List[dict]:
    runs = []
    for run in _init_config(root).get("run_config") or []:
        if not isinstance(run, dict) or not run.get("run_name"):
            continue
        if run.get("output_level") == "profile":
            continue
        runs.append(run)
    return runs


def _incremental_annotations(root: Path) -> bool:
    flag = str(_init_config(root).get("incremental_annotations", True)).strip().lower()
    return flag not in {"0", "false", "no", "off"}


def _reports_dir(root: Path) -> Path:
    raw_reports = str(_init_config(root).get("output_dir") or "").strip()
    return Path(raw_reports) if raw_reports else root / "initial_reports"


def _expected_read_outputs(root: Path) -> List[Path]:
    """Per-read targets for samples that contain reads."""
    from samovar.annotators_wrapper import get_annotator_instance
    from samovar.seqio import annotation_pool_rows, _manifest_role

    init = _init_config(root)
    reports = _reports_dir(root)
    incremental = _incremental_annotations(root)
    expected = []
    for run in _read_runs(root):
        ann = get_annotator_instance(str(run.get("type") or ""), run, init)
        groups = annotation_pool_rows(init, run)
        if groups:
            marker = reports / f"{run['run_name']}.routed.ingested"
            expected.append(marker)
            provenance = Path(init.get("annotation_dir") or root / "initial_annotations") / ".membership" / marker.stem
            count = sum(2 if any(row["mate"] == "R2" for row in group) else 1 for group in groups)
            if type(ann).__name__ == "AssemblyAnnotator":
                count = sum(len({(_manifest_role(row), row['layout'], row['mate'] or 'R1') for row in group}) for group in groups)
            expected.extend(provenance / f"{index}.tsv" for index in range(count))
            if not incremental:
                kind = next(Path(path).name.split('.')[-2] for path in ann.get_expected_outputs("pool", str(reports)) if path.endswith('.out'))
                samples = {row['sample_id'] for group in groups for row in group}
                expected.extend(reports / f"{sample}_routed_{run['run_name']}.{kind}.out" for sample in sorted(samples))
            for index in range(len(groups)):
                expected.extend(Path(path) for path in ann.get_expected_outputs("pool", str(reports / "pools" / run['run_name'] / str(index)))
                                if not path.endswith(".out"))
            continue
        for sample in _samples_with_reads(root):
            for raw in ann.get_expected_outputs(sample, str(reports)):
                path = Path(raw)
                if incremental and path.name.endswith(".out"):
                    path = path.with_name(path.name[:-4] + ".ingested")
                expected.append(path)
    return expected


def _drop_read_ingested(root: Path) -> None:
    """Remove incremental sentinels so every read sample is annotated again."""
    reports = _reports_dir(root)
    if not reports.is_dir():
        return
    for path in reports.glob("*.ingested"):
        path.unlink()


def _missing_binner_outputs(root: Path) -> List[str]:
    """Expected per-read reports for samples that actually contain reads.

    Incremental finalize deletes the per-sample CSVs. Rebuild only when no
    combined table or partial per-sample data remains.
    """
    expected = _expected_read_outputs(root)
    missing_paths = [path for path in expected if not path.is_file()]
    if _incremental_annotations(root) and expected:
        reports = _reports_dir(root)
        survivors = reports.is_dir() and any(reports.glob("*.ingested"))
        table = root / "initial_annotations" / "combined_annotation_table.csv"
        if survivors and not table.is_file():
            annotations = root / 'initial_annotations'
            parts = list(annotations.glob('*.annotation.csv')) if annotations.is_dir() else []
            if not parts:
                _drop_read_ingested(root)
                missing_paths = [path for path in expected if not path.is_file()]
            else:
                sentinels = list(reports.glob('*.ingested'))
                routed = any(path.name.endswith('.routed.ingested') for path in sentinels)
                missing_parts = [sample for sample in _profile_samples(root)
                                 if (routed or any(path.name.startswith(sample + '_') and path.read_text().strip() != 'empty'
                                                   for path in sentinels))
                                 if not (annotations / f'{sample}.annotation.csv').is_file()
                                 or not (annotations / f'{sample}.annotation.csv.tools').is_file()]
                if missing_parts:
                    raise ValueError('Incomplete incremental annotation tables for samples: '
                                     + ', '.join(missing_parts) + '; restore the missing tables or start a fresh run')
    table = root / "initial_annotations/combined_annotation_table.csv"
    cleaned = _cleaned_paths(root, "initial") if table.is_file() and table.stat().st_size else set()
    missing = []
    for path in missing_paths:
        if cleaned and os.path.relpath(path, root) in cleaned:
            continue
        try:
            missing.append(str(path.resolve().relative_to(root.resolve())))
        except ValueError:
            missing.append(str(path))
    return missing


def missing_read_checkpoint_outputs(output_dir: PathLike, name: str) -> List[str]:
    """Per-read artifacts this step must leave behind, when they are absent."""
    if name not in {"annotate_initial", "combine_initial", "viz_initial"}:
        return []
    root = as_path(output_dir)
    if not _read_runs(root) or not _samples_with_reads(root):
        return []
    if name == "annotate_initial":
        return _missing_binner_outputs(root)
    rel = (
        "initial_annotations/combined_annotation_table.csv"
        if name == "combine_initial"
        else "initial_annotations_plots/quality_scores.csv"
    )
    if (root / rel).is_file():
        return []
    return [rel]


def expects_profile_artifacts(output_dir: PathLike) -> bool:
    """True when this run writes sample profiles that later stages must rebuild."""
    root = as_path(output_dir)
    scoring = _load_yaml(root / ".log" / "configs" / "config_scoring.yaml")
    if scoring.get("profile_inputs") or scoring.get("profile_truth"):
        return True
    return bool(_profile_run_names(root))


def missing_profiler_reports(output_dir: PathLike) -> List[str]:
    """Per-sample profiler csvs named in config_init that are not on disk."""
    root = as_path(output_dir)
    missing = []
    for sample in _profile_samples(root):
        for run in _profile_run_names(root):
            rel = f"initial_reports/{sample}_{run}.profile.csv"
            if not (root / rel).is_file():
                missing.append(rel)
    return missing


def missing_profile_checkpoint_outputs(output_dir: PathLike, name: str) -> List[str]:
    """Profile artifacts this step must leave behind, when they are absent.

    A profiler run counts even when the only gold standard is read-header taxids.
    A missing per-sample csv also invalidates the combined profile and its scores.
    """
    if name not in {"annotate_initial", "combine_initial", "viz_initial"}:
        return []
    root = as_path(output_dir)
    if not expects_profile_artifacts(root):
        return []
    missing = missing_profiler_reports(root)
    if name == "annotate_initial":
        return missing
    rel = (
        "initial_profiles"
        if name == "combine_initial"
        else "initial_annotations_plots/profile_quality_scores.csv"
    )
    if not (root / rel).exists():
        missing.append(rel)
    return missing


def should_skip(output_dir: PathLike, name: str, redo: Optional[bool] = None) -> bool:
    if redo_requested(redo):
        return False
    if not (checkpoint_dir(output_dir) / f"{name}.done").is_file():
        return False
    if name == 'reprofile':
        signature = checkpoint_dir(output_dir) / 'reprofile.signature.json'
        if signature.is_file():
            saved = json.loads(signature.read_text())
            version = saved.get('version')
            if version not in (1, 2, 3):
                raise ValueError('Unsupported model checkpoint schema; rerun reprofile with --redo')
            # Legacy hashes cannot reveal the old report settings. Keep v1
            # strict until a real fit writes the new dependency signature.
            try:
                current = _model_signature(as_path(output_dir), version=version)
                _prediction_signature(as_path(output_dir))
            except ValueError as exc:
                print(f'Invalid reprofile checkpoint: {exc}', file=sys.stderr)
                current = None
            if saved != current:
                clear_checkpoints(output_dir, 'reprofile')
                clear_checkpoints(output_dir, 'viz_reprofiled')
                return False
    return not (
        missing_profile_checkpoint_outputs(output_dir, name)
        or missing_read_checkpoint_outputs(output_dir, name)
    )


def _prediction_signature(root: Path) -> dict:
    """Trust completed writer row counts only while CSV schema/stamps still match."""
    import pandas as pd
    from samovar.annotation_io import annotation_csv_paths, validate_prediction_artifact

    folder = root / 'reprofiled_annotations'
    paths = annotation_csv_paths(folder)
    if not paths and any(folder.glob('*.joblib')) and any((root / 'initial_annotations').glob('*.csv')):
        raise ValueError('Missing prediction CAT; rerun reprofile')
    result = {}
    for path in paths:
        marker = path.with_suffix('.artifact.json')
        if not marker.is_file():
            raise ValueError(f'Prediction CAT lacks a completed row manifest: {path}; rerun reprofile')
        info = json.loads(marker.read_text())
        header = list(pd.read_csv(path, nrows=0).columns)
        validate_prediction_artifact(path, info, header)
        result[str(path.relative_to(root))] = info
    return result


def _model_signature(root: Path, *, version: int = 3) -> dict:
    """Fast model/config lineage check; never hash large CAT or model files."""
    configs = {}
    for filename in ('config_reprofiling.yaml', 'config_scoring.yaml'):
        path = root / '.log' / 'configs' / filename
        if path.is_file():
            body = path.read_bytes()
            if version >= 2 and filename == 'config_scoring.yaml':
                import yaml
                settings = yaml.safe_load(body) or {}
                # These policies only read annotations to produce reports.
                # Truth, profile correction and all other dependencies stay.
                for key in ('consensus', 'viz'):
                    settings.pop(key, None)
                body = yaml.safe_dump(settings, sort_keys=True).encode()
            configs[filename] = hashlib.sha256(body).hexdigest()
    files = []
    for stage in ('initial', 'regenerated'):
        files += list((root / (stage + '_annotations')).glob('combined_annotation_table*.csv'))
        files += list((root / (stage + '_profiles')).glob('*.json'))
        files += list((root / (stage + '_profiles')).glob('*.csv'))
    files += list((root / 'reprofiled_annotations').glob('*.joblib'))
    files += list((root / 'reprofiled_profiles').glob('*.json'))
    result = {'version': version, 'configs': configs,
              'files': {str(path.relative_to(root)): [path.stat().st_size, path.stat().st_mtime_ns] for path in files}}
    if version >= 3:
        result['predictions'] = _prediction_signature(root)
    return result


def mark_done(output_dir: PathLike, name: str) -> Path:
    dest = checkpoint_dir(output_dir)
    dest.mkdir(parents=True, exist_ok=True)
    if name == 'reprofile':
        signature = dest / 'reprofile.signature.json'
        pending = signature.with_suffix('.pending.json')
        pending.write_text(json.dumps(_model_signature(as_path(output_dir)), sort_keys=True))
        pending.replace(signature)
    marker = dest / f"{name}.done"
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{name}.done.", suffix=".tmp", dir=str(dest)
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(stamp + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_name, marker)
    except Exception:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise
    if name in {"seed_genomes", "regenerate_reads"}:
        try:
            from samovar.genome_index import harvest_run_genomes

            harvest_run_genomes(output_dir)
        except Exception:
            pass
    try:
        from samovar.stage_report import write_stage_report

        write_stage_report(output_dir, name)
    except Exception:
        pass
    return marker


def clear_checkpoints(output_dir: PathLike, name: Optional[str] = None) -> List[Path]:
    dest = checkpoint_dir(output_dir)
    removed: List[Path] = []
    if name:
        marker = dest / f"{name}.done"
        if marker.is_file():
            marker.unlink()
            removed.append(marker)
        return removed
    for marker in dest.glob("*.done"):
        marker.unlink()
        removed.append(marker)
    # Snakemake tracks this output, not the FASTQs removed by aggressive cleanup.
    iss_done = as_path(output_dir) / ISS_DONE
    if not iss_done.parent.is_symlink() and not iss_done.is_symlink() and iss_done.is_file():
        iss_done.unlink()
        removed.append(iss_done)
    return removed


def listed_done(output_dir: PathLike) -> List[str]:
    dest = checkpoint_dir(output_dir)
    if not dest.is_dir():
        return []
    names = sorted(p.stem for p in dest.glob("*.done"))
    return names


def canonicalize_step(name: str) -> str:
    raw = str(name).strip()
    if not raw:
        raise ValueError("empty pipeline step name")
    key = raw.lower().replace("-", "_").replace(" ", "_")
    if key in CHECKPOINT_STEPS:
        return key
    alias = STEP_ALIASES.get(key)
    if alias:
        return alias
    known = ", ".join(CHECKPOINT_STEPS)
    extra = ", ".join(sorted(k for k in STEP_ALIASES if k not in CHECKPOINT_STEPS))
    raise ValueError(
        f"Unknown pipeline step {raw!r}. Canonical names: {known}. Aliases: {extra}."
    )


PIPELINE_MODES = ("full", "benchmark")
BENCHMARK_END = "viz_initial"


def normalize_mode(raw: Optional[str]) -> str:
    """``full`` is the current pipeline. ``benchmark`` is not a MultiQC section."""
    key = str(raw or "full").strip().lower()
    if key not in PIPELINE_MODES:
        raise ValueError(f"Unknown pipeline mode {raw!r}. Use full or benchmark.")
    return key


def benchmark_window(
    start: Optional[str],
    end: Optional[str],
    *,
    endpoint_explicit: bool,
) -> tuple:
    """Initial stages only. An omitted endpoint stops at ``viz_initial``."""
    if not endpoint_explicit:
        end = BENCHMARK_END
    start_s, end_s = resolve_window(start, end)
    limit = CHECKPOINT_STEPS.index(BENCHMARK_END)
    if CHECKPOINT_STEPS.index(start_s) > limit or CHECKPOINT_STEPS.index(end_s) > limit:
        raise ValueError(
            f"benchmark mode stays on initial stages through {BENCHMARK_END}; "
            f"got startpoint {start_s}, endpoint {end_s}"
        )
    return start_s, end_s


def resolve_window(
    start: Optional[str] = None,
    end: Optional[str] = None,
) -> tuple:
    start_raw = start if start not in (None, "") else os.environ.get("SAMOVAR_START")
    end_raw = end if end not in (None, "") else os.environ.get("SAMOVAR_END")
    start_s = canonicalize_step(start_raw or CHECKPOINT_STEPS[0])
    end_s = canonicalize_step(end_raw or CHECKPOINT_STEPS[-1])
    if CHECKPOINT_STEPS.index(start_s) > CHECKPOINT_STEPS.index(end_s):
        raise ValueError(f"startpoint {start_s} is after endpoint {end_s}")
    return start_s, end_s


def step_in_window(
    name: str,
    start: Optional[str] = None,
    end: Optional[str] = None,
) -> bool:
    start_s, end_s = resolve_window(start, end)
    idx = CHECKPOINT_STEPS.index(canonicalize_step(name))
    return CHECKPOINT_STEPS.index(start_s) <= idx <= CHECKPOINT_STEPS.index(end_s)


def _abundance_requests_reads(directory: Path) -> bool:
    """True when a CSV under ``directory`` asks for a positive number of reads.

    ``N_*`` columns count even if the rest of the table looks like an annotation.
    Other numeric columns count only after the abundance normalizer accepts them.
    """
    from samovar.abundance import (
        abundance_csv_paths,
        is_abundance_table,
        n_sample_columns,
        normalize_abundance_table,
    )
    import pandas as pd

    if not directory.is_dir():
        return False
    for path in abundance_csv_paths(directory):
        try:
            frame = pd.read_csv(path)
        except Exception:
            continue
        frame = frame.rename(columns=lambda name: str(name).strip().rstrip("\r"))
        cols = n_sample_columns(frame)
        if not cols and is_abundance_table(frame):
            frame = normalize_abundance_table(frame)
            cols = n_sample_columns(frame)
        if not cols:
            continue
        total = float(pd.to_numeric(frame[cols].stack(), errors="coerce").fillna(0).sum())
        if total > 0:
            return True
    return False


def _cleaned_paths(root: Path, stage: str, *, require_marker=True) -> set:
    """Only trust receipts belonging to the current combine checkpoint."""
    history = root / ".log/cleanup.jsonl"
    marker = checkpoint_dir(root) / f"combine_{stage}.done"
    if not history.is_file() or (require_marker and not marker.is_file()):
        return set()
    stamp = marker.stat().st_mtime_ns if marker.is_file() else None
    paths = set()
    with history.open(encoding="utf-8") as stream:
        for line in stream:
            if not line.strip():
                continue
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue  # Ignore interrupted writes, never infer cleanup from them.
            if not isinstance(record, dict) or not isinstance(record.get("removed"), list):
                continue
            stamps = record.get("checkpoints")
            if isinstance(stamps, dict) and stage in stamps and (stamp is None or stamps[stage] == stamp):
                paths.update(record["removed"])
    return paths


def _cleaned_regeneration_complete(root: Path) -> bool:
    table = root / "regenerated_annotations/combined_annotation_table.csv"
    checkpoints = checkpoint_dir(root)
    combined = checkpoints / "combine_regenerated.done"
    generated = checkpoints / "regenerate_reads.done"
    if redo_requested() or not (table.is_file() and table.stat().st_size
                                and combined.is_file() and generated.is_file()):
        return False
    for step in ("sort_reads", "qc_generated", "annotate_regenerated"):
        if step_in_window(step) and not (checkpoints / f"{step}.done").is_file():
            return False
    return (generated.stat().st_mtime_ns <= combined.stat().st_mtime_ns and
            any(p.startswith("regenerated/") and p.endswith(".fastq")
                for p in _cleaned_paths(root, "regenerated")))


def regen_reads_status(output_dir: PathLike) -> int:
    """0 when regenerated FASTQ exists or its completed result survived cleanup.

    3 when it does not and the abundance table is empty or all zero (later
    stages may be skipped). 1 when the table requests reads and the FASTQ is
    empty: that is a failed simulation, not a successful pipeline.
    """
    from samovar.seqio import has_r1_reads

    root = as_path(output_dir)
    if (root / "regenerated").is_dir():
        reads_dir = root / "regenerated"
        abund_dir = reads_dir / ".regenerated_abundance"
    else:
        reads_dir = root
        abund_dir = root / ".regenerated_abundance"
    if has_r1_reads(reads_dir) or _cleaned_regeneration_complete(root):
        return 0
    if _abundance_requests_reads(abund_dir) or (
        reads_dir != abund_dir and _abundance_requests_reads(reads_dir)
    ):
        print(
            f"Error: abundance under {abund_dir} requests reads but {reads_dir} has no FASTQ.",
            file=sys.stderr,
        )
        return 1
    return 3


def needs_regen_early_exit(
    start: Optional[str] = None,
    end: Optional[str] = None,
) -> bool:
    """True when this run simulated reads and still has later regen stages."""
    if not step_in_window("regenerate_reads", start, end):
        return False
    later = CHECKPOINT_STEPS[CHECKPOINT_STEPS.index("regenerate_reads") + 1 :]
    return any(step_in_window(step, start, end) for step in later)


def _has_out_reports(directory: Path) -> bool:
    if not directory.is_dir():
        return False
    for pattern in ("*.out", "*.ingested", "*.profile.csv"):
        if any(path.is_file() for path in directory.rglob(pattern)):
            return True
    return False


def _has_csv_tables(directory: Path) -> bool:
    if directory.name.endswith("_annotations"):
        from samovar.profiles import read_profiles
        profiles = directory.with_name(directory.name.removesuffix("_annotations") + "_profiles")
        if read_profiles(profiles)[0]:
            return True
    if not directory.is_dir():
        return False
    return any(path.is_file() and path.suffix == ".csv" for path in directory.glob("*.csv"))


def generate_pending(output_dir: PathLike) -> bool:
    """True when exec should run generate.sh.

    A run with no named-generation record keeps the old rule: skip once
    ``initial/`` already has reads. A recorded generation that is missing a
    FASTQ still runs, even if another library is already on disk.
    """
    from samovar.config import generation_complete, iter_generations
    from samovar.seqio import has_r1_reads

    root = as_path(output_dir)
    records = iter_generations(root)
    if not records:
        return not has_r1_reads(root / "initial")
    return any(
        not generation_complete(root, str((record.get("identity") or {}).get("name") or ""))
        for record in records
    )


def _read_source(root: Path, input_dir=None):
    src = input_dir if input_dir not in (None, "") else os.environ.get("SAMOVAR_INPUT_DIR")
    if not src:
        prepared = _load_yaml(root / ".hydra" / "config.yaml").get("prepare") or {}
        src = (prepared.get("args") or prepared).get("input_dir")
        script = root / ".log" / "samovar.sh"
        if (not src or not Path(src).is_absolute()) and script.is_file():
            import shlex

            for line in script.read_text(encoding="utf-8").splitlines():
                if line.strip().startswith("SAMOVAR_INPUT_DIR="):
                    values = shlex.split(line.partition("=")[2])
                    src = values[0] if values else src
                    break
    return src


def startpoint_gaps(
    output_dir: PathLike,
    start: Optional[str] = None,
    input_dir: Optional[str] = None,
) -> List[str]:
    """Describe missing on-disk inputs for ``start`` (empty list if ready)."""
    start_s, _ = resolve_window(start, CHECKPOINT_STEPS[-1])
    root = as_path(output_dir)
    from samovar.seqio import has_r1_reads

    src = _read_source(root, input_dir)
    gaps: List[str] = []
    initial_config = root / ".log" / "configs" / "config_init.yaml"
    if start_s in {"setup_reads", "qc_initial", "annotate_initial", "combine_initial"} and initial_config.is_file():
        import yaml
        settings = yaml.safe_load(initial_config.read_text()) or {}
        supplied = settings.get("profile_inputs") or {}
        if supplied:
            from samovar.profiles import load_profile
            for info in supplied.values():
                load_profile(info["path"], info)
            if not any(run.get("output_level", "read") == "read" for run in settings.get("run_config", [])):
                return []
    if start_s == "setup_reads":
        generate_sh = root / ".generate" / "generate.sh"
        if not (
            (src and has_r1_reads(src))
            or has_r1_reads(root / "initial")
            or generate_sh.is_file()
        ):
            gaps.append(
                "FASTQ under outdir/initial or --input_dir, or .generate/generate.sh"
            )
        return gaps
    if start_s == "qc_initial":
        if not has_r1_reads(root / "initial"):
            gaps.append("FASTQ samples under outdir/initial")
        return gaps
    if start_s == "annotate_initial":
        if not (
            has_r1_reads(root / "initial_trimmed") or has_r1_reads(root / "initial")
        ):
            gaps.append("FASTQ samples under outdir/initial_trimmed (or outdir/initial)")
        return gaps
    if start_s == "combine_initial":
        if not _has_out_reports(root / "initial_reports"):
            gaps.append("annotator *.out files under outdir/initial_reports")
        return gaps
    if start_s == "viz_initial":
        if not _has_csv_tables(root / "initial_annotations"):
            gaps.append("annotation CSVs under outdir/initial_annotations")
        return gaps
    if start_s == "abundance_tables":
        from samovar.abundance import collect_observed_abundance

        if not collect_observed_abundance(root):
            gaps.append(
                "abundance/OTU CSVs in outdir/initial_abundance (or outdir/*.csv / "
                "initial_annotations that convert to taxid + N_<sample>)"
            )
        return gaps
    if start_s == "regenerate_tables":
        from samovar.abundance import has_abundance_tables, observed_abundance_dir

        if not has_abundance_tables(observed_abundance_dir(root)):
            from samovar.abundance import collect_observed_abundance

            if not collect_observed_abundance(root):
                gaps.append(
                    "observed abundance CSVs under outdir/initial_abundance "
                    "(run abundance_tables, or drop OTU tables there)"
                )
        return gaps
    if start_s in {"score_sample_qc_full", "filter_sample_qc_full"}:
        from samovar.abundance import (
            collect_observed_abundance,
            has_abundance_tables,
            observed_abundance_dir,
            regenerated_abundance_dir,
        )
        from samovar.table_scorers import load_tables_by_mode_from_run

        if not has_abundance_tables(observed_abundance_dir(root)) and not collect_observed_abundance(
            root
        ):
            gaps.append("observed abundance under outdir/initial_abundance")
        modes = load_tables_by_mode_from_run(root)
        if not modes and not has_abundance_tables(regenerated_abundance_dir(root)):
            gaps.append(
                "regenerated abundance CSVs under "
                "outdir/regenerated/.regenerated_abundance"
            )
        return gaps
    if start_s == "score_regenerated_tables":
        from samovar.abundance import (
            collect_observed_abundance,
            has_abundance_tables,
            observed_abundance_dir,
            regenerated_abundance_dir,
        )
        from samovar.table_scorers import load_tables_by_mode_from_run

        if not has_abundance_tables(observed_abundance_dir(root)) and not collect_observed_abundance(
            root
        ):
            gaps.append("observed abundance under outdir/initial_abundance")
        modes = load_tables_by_mode_from_run(root)
        if not modes and not has_abundance_tables(regenerated_abundance_dir(root)):
            gaps.append(
                "regenerated abundance CSVs under "
                "outdir/regenerated/.regenerated_abundance"
            )
        return gaps
    if start_s in {"score_sample_qc_final", "filter_sample_qc_final"}:
        from samovar.abundance import (
            collect_observed_abundance,
            has_abundance_tables,
            observed_abundance_dir,
            regenerated_abundance_dir,
        )

        if not has_abundance_tables(observed_abundance_dir(root)) and not collect_observed_abundance(
            root
        ):
            gaps.append("observed abundance under outdir/initial_abundance")
        if not has_abundance_tables(regenerated_abundance_dir(root)):
            gaps.append(
                "selected regenerated abundance CSVs under "
                "outdir/regenerated/.regenerated_abundance"
            )
        return gaps
    if start_s == "seed_genomes":
        return gaps
    if start_s == "regenerate_reads":
        from samovar.abundance import has_abundance_tables, regenerated_abundance_dir

        if not has_abundance_tables(regenerated_abundance_dir(root)):
            gaps.append(
                "regenerated abundance CSVs under "
                "outdir/regenerated/.regenerated_abundance "
                "(run regenerate_tables, or start earlier)"
            )
        return gaps
    if start_s == "sort_reads":
        if not has_r1_reads(root / "regenerated"):
            gaps.append("regenerated FASTQ under outdir/regenerated")
        return gaps
    if start_s == "qc_generated":
        if not has_r1_reads(root / "regenerated"):
            gaps.append("regenerated FASTQ under outdir/regenerated")
        return gaps
    if start_s == "annotate_regenerated":
        if not (
            has_r1_reads(root / "regenerated_trimmed")
            or has_r1_reads(root / "regenerated")
        ):
            gaps.append(
                "regenerated FASTQ under outdir/regenerated_trimmed (or outdir/regenerated)"
            )
        return gaps
    if start_s == "combine_regenerated":
        if not _has_out_reports(root / "regenerated_reports"):
            gaps.append("annotator *.out files under outdir/regenerated_reports")
        return gaps
    if start_s == "viz_regenerated":
        if not _has_csv_tables(root / "regenerated_annotations"):
            gaps.append("annotation CSVs under outdir/regenerated_annotations")
        return gaps
    if start_s == "reprofile":
        if not _has_csv_tables(root / "initial_annotations"):
            gaps.append("annotation CSVs under outdir/initial_annotations")
        regen_combined = root / "regenerated_annotations" / "combined_annotation_table.csv"
        if not regen_combined.is_file() and not _has_csv_tables(root / "regenerated_annotations"):
            gaps.append(
                "regenerated combined table "
                "(outdir/regenerated_annotations/combined_annotation_table.csv)"
            )
        if expects_profile_artifacts(root):
            from samovar.profiles import read_profiles

            if not read_profiles(root / "regenerated_profiles")[0]:
                gaps.append("typed profiles under outdir/regenerated_profiles")
        return gaps
    if start_s == "viz_reprofiled":
        if (checkpoint_dir(root) / 'reprofile.done').is_file() and not should_skip(root, 'reprofile'):
            gaps.append('valid reprofile outputs (rerun reprofile)')
            return gaps
        if not _has_csv_tables(root / "reprofiled_annotations"):
            gaps.append("annotation CSVs under outdir/reprofiled_annotations")
        return gaps
    return gaps


def check_startpoint(
    output_dir: PathLike,
    start: Optional[str] = None,
    end: Optional[str] = None,
    input_dir: Optional[str] = None,
) -> List[str]:
    """Validate the exec window and startpoint inputs. Returns error strings."""
    try:
        start_s, _end_s = resolve_window(start, end)
    except ValueError as exc:
        return [str(exc)]
    gaps = startpoint_gaps(output_dir, start_s, input_dir=input_dir)
    root = as_path(output_dir)
    # --redo clears markers before require. Never combine a partial set of raw dumps.
    if start_s in ("combine_initial", "combine_regenerated"):
        stage = start_s.removeprefix("combine_")
        if any(path.startswith(f"{stage}_reports/") and path.endswith(".out")
               and not (root / path).is_file()
               for path in _cleaned_paths(root, stage, require_marker=False)):
            gaps.append(f"raw {stage} reports removed by cleanup; rerun annotation first")
    if (checkpoint_dir(root) / "annotate_initial.done").is_file():
        settings = _init_config(root)
        for run in settings.get("run_config") or []:
            if str(run.get("type", "")).replace("-", "_") != "kmer_cluster":
                continue
            from samovar.kmer_cluster import validate_model
            from samovar.seqio import find_fastq_mate, list_fastq_samples
            raw_db = str(run.get("db_path") or "")
            model = Path(raw_db) if raw_db not in ("", ".") else root / "kmer_cluster_models" / run["run_name"] / "model.joblib"
            if not model.is_file():
                gaps.append(f"saved kmer-cluster model {model}; restore it or rebuild initial and dependent results")
                continue
            pairs = None
            reads = Path(str(settings.get("r1_dir") or root / "initial_trimmed"))
            if settings.get("mag_catalog_phase", "initial") == "initial" and reads.is_dir():
                pairs = [(str(find_fastq_mate(reads, sample, "R1")),
                          str(find_fastq_mate(settings.get("r2_dir") or reads, sample, "R2") or ""))
                         for sample in sorted(list_fastq_samples(reads))]
            try:
                validate_model(model, run.get("extra"), pairs if raw_db in ("", ".") else None)
            except Exception as exc:
                gaps.append(f"invalid kmer-cluster model {model}: {exc}")
    return gaps


def run_checkup(
    output_dir: PathLike,
    start: Optional[str] = None,
    end: Optional[str] = None,
    input_dir: Optional[str] = None,
) -> int:
    """CLI-facing startpoint check. Exit 0 if ready, 1 if gaps, 2 if bad names."""
    try:
        start_s, end_s = resolve_window(start, end)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    root = as_path(output_dir)
    from samovar.repeats import load_manifest

    try:
        manifest = load_manifest(root)
        if manifest is not None:
            rows = manifest.get("repeats")
            if not isinstance(rows, list) or not rows:
                raise ValueError(f"invalid repeat rows: {root}")
            children = []
            for row in rows:
                child = root / row["out_dir"]
                if child.resolve().parent != root.resolve():
                    raise ValueError(f"invalid repeat directory: {child}")
                children.append(child)
            return max(run_checkup(child, start_s, end_s, input_dir) for child in children)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    gaps = check_startpoint(output_dir, start_s, end_s, input_dir=input_dir)
    history = root / ".log/cleanup.jsonl"
    if history.is_file():
        print(f"Intentional cleanup recorded in {history}. Rerun from source if inputs are missing.")
        for stage in ("initial", "regenerated"):
            cleaned = _cleaned_paths(root, stage)
            if not cleaned:
                continue
            table = root / f"{stage}_annotations/combined_annotation_table.csv"
            if not table.is_file() or not table.stat().st_size:
                gaps.append(f"missing retained table {table}")
    print(f"outdir: {root}")
    print(f"window: {start_s} .. {end_s}")
    if gaps:
        print(f"MISSING inputs for --start-point {start_s}:")
        for gap in gaps:
            print(f"  - {gap}")
        return 1
    print(f"OK: enough inputs to start at {start_s}")
    return 0


def _is_tmp_dir(path: Path) -> bool:
    return path.name in TMP_DIR_NAMES


def _is_tmp_file(name: str) -> bool:
    return "iss.tmp" in name


def cleanup_tmp(output_dir: PathLike, level: str = "tmp") -> List[str]:
    """Clean scratch and, only on explicit request, disposable stage outputs."""
    root = as_path(output_dir).resolve()
    if level not in {"tmp", "intermediates", "aggressive"}:
        raise ValueError(f"Unknown cleanup level: {level}")
    if not root.is_dir():
        return []
    log = root / ".log"
    if log.is_symlink() or (log / "cleanup.jsonl").is_symlink():
        raise ValueError("Cleanup requires a local log")
    # Collect link targets before deleting anything, including links in metadata.
    protected = {root / name for name in PROTECTED_TOPLEVEL}
    source = _read_source(root)
    if source and Path(source).is_absolute():
        protected.add(Path(source).resolve())
    else:
        source = None
    scratch = []

    def scan_error(exc):
        raise exc

    for dirname, dirs, files in os.walk(root, onerror=scan_error):
        folder = Path(dirname)
        for name in dirs + files:
            path = folder / name
            if path.is_symlink():
                target = path.resolve()
                if target.is_relative_to(root):
                    protected.add(target)
            elif name.lower().endswith((".fastq.gz", ".fq.gz")) or (
                _is_tmp_file(name) and name.endswith((".csv", ".tsv", ".json", ".joblib", ".html", ".fastq", ".fq"))
            ):
                protected.add(path)
            elif (_is_tmp_dir(path) and path.is_dir()) or (_is_tmp_file(name) and path.is_file()):
                scratch.append(path)

    ancestors = {parent for p in protected for parent in p.parents}
    removed = []

    def discard(path, checkpoints=None):
        if path.resolve() != path or not path.exists():
            return
        if path in protected or path in ancestors or any(p in protected for p in path.parents):
            return
        # Journal intent before unlink. Readers only excuse paths that are actually missing.
        if log.is_dir():
            with (log / "cleanup.jsonl").open("a+b") as stream:
                if stream.tell():
                    stream.seek(-1, os.SEEK_END)
                    if stream.read(1) != b"\n":
                        stream.write(b"\n")
                record = {"time": datetime.now(timezone.utc).isoformat(), "level": level,
                          "checkpoints": checkpoints or {}, "removed": [str(path.relative_to(root))]}
                stream.write(json.dumps(record).encode() + b"\n")
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink()
        removed.append(str(path))

    for path in scratch:
        discard(path)
    if level != "tmp":
        for stage in ("initial", "regenerated"):
            annotations = root / f"{stage}_annotations"
            cat = annotations / "combined_annotation_table.csv"
            marker = checkpoint_dir(root) / f"combine_{stage}.done"
            if (not marker.is_file() or marker.resolve() != marker or cat.resolve() != cat
                    or not cat.is_file() or not cat.stat().st_size):
                continue
            reports = root / f"{stage}_reports"
            if reports.is_symlink() or annotations.is_symlink():
                continue
            completed = marker.stat().st_mtime_ns

            def discard_output(path):
                if path.is_file() and path.stat().st_mtime_ns <= completed:
                    discard(path, {stage: completed})

            for pattern in ("*.kraken2.out", "*.kaiju.out", "*.custom_*.out", "*.assembly.out",
                            "*.metaphlan4.out", "*.kmer2.out", "*.gc.out", "*.kmer_cluster.out",
                            "*.bowtie2.bz2", "*.metaphlan4.raw", "pools/*/*/pool_*.out",
                            "*.assembly/reads_to_mag.bam", "*.assembly/mapping/*/reads_to_mag.bam",
                            "*.assembly/*/.anvio/contigs.bam"):
                for path in reports.glob(pattern):
                    discard_output(path)
            for path in annotations.glob("*.annotation.csv"):
                discard_output(path)
            if level == "aggressive":
                if stage == "initial" and source and not (root / "initial").is_symlink():
                    import filecmp

                    for path in (root / "initial").glob("*_R[12].fastq"):
                        original = Path(source) / path.name
                        if (not path.is_symlink() and path.is_file() and original.is_file()
                                and not original.resolve().is_relative_to(root)
                                and filecmp.cmp(original, path, shallow=False)):
                            discard_output(path)
                folders = [reports / "pools"]
                # A fitted local cluster model fingerprints the QC inputs even at later startpoints.
                if stage != "initial" or not any(
                    str(run.get("type")).replace("-", "_") == "kmer_cluster"
                    and run.get("db_path") in (None, "", ".") for run in _read_runs(root)
                ):
                    folders.append(root / f"{stage}_trimmed")
                if stage == "regenerated":
                    folders.append(root / stage)
                for folder in folders:
                    if folder.resolve() != folder:
                        continue
                    for pattern in ("*_R[12].fastq", "*.fastq.sorted"):
                        for path in folder.rglob(pattern):
                            discard_output(path)
    return removed


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m samovar.exec_control",
        description="SamovaR exec checkpoints and temporary-directory cleanup",
    )
    sub = parser.add_subparsers(dest="command", required=True)
    skip = sub.add_parser("skip", help="Exit 0 if the named step should be skipped")
    skip.add_argument("output_dir")
    skip.add_argument("name")
    mark = sub.add_parser("mark", help="Record a completed checkpoint")
    mark.add_argument("output_dir")
    mark.add_argument("name")
    clear = sub.add_parser("clear", help="Remove checkpoint markers")
    clear.add_argument("output_dir")
    clear.add_argument("name", nargs="?")
    cleanup = sub.add_parser("cleanup", help="Remove .tmp / ISS scratch under output_dir")
    cleanup.add_argument("output_dir")
    cleanup.add_argument("--level", choices=("tmp", "intermediates", "aggressive"), default="tmp")
    listing = sub.add_parser("list", help="Print completed checkpoint names")
    listing.add_argument("output_dir")
    pipe = sub.add_parser("pipeline", help="Print the exec script path (samovar.sh or samovar_vN.sh)")
    pipe.add_argument("output_dir")
    active = sub.add_parser(
        "active", help="Exit 0 if the named step is inside SAMOVAR_START/END"
    )
    active.add_argument("name")
    active.add_argument("--start", default=None)
    active.add_argument("--end", default=None)
    require = sub.add_parser(
        "require",
        help="Exit 1 if outdir is missing inputs for the startpoint",
    )
    require.add_argument("output_dir")
    require.add_argument("--start", default=None)
    require.add_argument("--end", default=None)
    require.add_argument("--input-dir", default=None)
    check = sub.add_parser(
        "checkup",
        help="Print whether outdir has the inputs required for a startpoint",
    )
    check.add_argument("output_dir", nargs="?", default=None)
    from samovar.paths import add_output_dir_argument

    add_output_dir_argument(check, dest="outdir_flag", default=None, required=False)
    check.add_argument("--start", "--startpoint", "--start-point", dest="start", default=None)
    check.add_argument("--end", "--endpoint", "--end-point", dest="end", default=None)
    check.add_argument("--input-dir", "--input_dir", dest="input_dir", default=None)
    regen = sub.add_parser(
        "needs-regen",
        help="Exit 0 if missing regenerated FASTQ should stop later stages",
    )
    regen.add_argument("--start", default=None)
    regen.add_argument("--end", default=None)
    reads = sub.add_parser(
        "regen-reads",
        help="Exit 1 when abundance requests reads but regenerated FASTQ is empty",
    )
    reads.add_argument("output_dir")
    steps = sub.add_parser("steps", help="Print canonical checkpoint names")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parser().parse_args(list(argv) if argv is not None else None)
    if args.command == "skip":
        root = as_path(args.output_dir)
        if (
            args.name == "annotate_initial"
            and redo_requested()
            and _incremental_annotations(root)
            and _read_runs(root)
        ):
            _drop_read_ingested(root)
        missing = (
            missing_profile_checkpoint_outputs(args.output_dir, args.name)
            + missing_read_checkpoint_outputs(args.output_dir, args.name)
        )
        if should_skip(args.output_dir, args.name):
            return 0
        if missing and (checkpoint_dir(args.output_dir) / f"{args.name}.done").is_file():
            print(
                f"[checkpoint] {args.name} is marked done but missing "
                f"{', '.join(missing)}; rerunning",
                file=sys.stderr,
            )
            if args.name == "annotate_initial":
                clear_checkpoints(args.output_dir, "combine_initial")
                clear_checkpoints(args.output_dir, "viz_initial")
        return 1
    if args.command == "mark":
        mark_done(args.output_dir, args.name)
        return 0
    if args.command == "clear":
        clear_checkpoints(args.output_dir, args.name)
        return 0
    if args.command == "cleanup":
        removed = cleanup_tmp(args.output_dir, args.level)
        for path in removed:
            print(path)
        return 0
    if args.command == "list":
        for name in listed_done(args.output_dir):
            print(name)
        return 0
    if args.command == "pipeline":
        from samovar.add_annotator import active_pipeline_script

        print(active_pipeline_script(args.output_dir))
        return 0
    if args.command == "active":
        try:
            return 0 if step_in_window(args.name, args.start, args.end) else 1
        except ValueError as exc:
            print(exc, file=sys.stderr)
            return 2
    if args.command == "require":
        gaps = check_startpoint(
            args.output_dir,
            start=args.start,
            end=args.end,
            input_dir=args.input_dir,
        )
        if not gaps:
            return 0
        start_s = args.start or os.environ.get("SAMOVAR_START") or CHECKPOINT_STEPS[0]
        print(
            f"Error: startpoint {start_s!r} is missing required inputs in {args.output_dir}:",
            file=sys.stderr,
        )
        for gap in gaps:
            print(f"  - {gap}", file=sys.stderr)
        return 1
    if args.command == "checkup":
        return run_checkup(
            args.output_dir or args.outdir_flag or ".",
            start=args.start,
            end=args.end,
            input_dir=args.input_dir,
        )
    if args.command == "needs-regen":
        try:
            return 0 if needs_regen_early_exit(args.start, args.end) else 1
        except ValueError as exc:
            print(exc, file=sys.stderr)
            return 2
    if args.command == "regen-reads":
        return regen_reads_status(args.output_dir)
    if args.command == "steps":
        for name in CHECKPOINT_STEPS:
            print(name)
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
