"""FastQC/fastp-style JSON summaries plus MultiQC custom-content staging.

Each exec checkpoint writes ``<output>/.log/multiqc/<stage>.samovar.json``.
``bundle_multiqc`` copies native Plotly heatmaps/scatters/bars and score tables
into ``<output>/multiqc_samovar/`` as ``*_mqc.*`` files that stock MultiQC can render.
"""

from __future__ import annotations

import argparse
import csv
import html
import json
import os
import re
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Union

from samovar.exec_control import CHECKPOINT_STEPS
from samovar.paths import PACKAGE_VERSION
from samovar.scores import (
    ENSEMBLE_NAME,
    LEGACY_CLOSED_SET_F1,
    OPAL_DISPLAY,
    SCORE_DISPLAY,
    adapt_binning_scores,
    adapt_profile_scores,
    adapt_quality_scores,
    canonical_annotator_name,
    is_platform_read_type,
)

PathLike = Union[str, os.PathLike]

STAGE_INFO: Dict[str, Dict[str, str]] = {
    "setup_reads": {
        "title": "Read setup",
        "description": (
            "This is the first checkpoint: SAMOVAR puts the metagenome it will "
            "annotate into ``initial/`` as paired FASTQ. That may be real sequencing "
            "data you already had, or InSilicoSeq output from ``samovar generate``. "
            "Later stages never go back to the original genome folder; they only "
            "see these reads. Docs: https://github.com/ctlab/samovar/wiki"
        ),
    },
    "qc_initial": {
        "title": "QC initial reads",
        "description": (
            "Optional imported ``--type QC`` tool trims ``initial/`` into "
            "``initial_trimmed/``. When no QC is configured this step is identity "
            "(reads are already treated as trimmed). Hybrid files may use a "
            "different tool per postfix (``illumina``, ``ont``, …)."
        ),
    },
    "annotate_initial": {
        "title": "Initial annotation",
        "description": (
            "Each configured classifier (Kraken2, Kaiju, and any tools you imported) "
            "is run on the same ``initial_trimmed/`` FASTQ (identity of ``initial/`` "
            "when no QC tool is set). The raw per-tool reports "
            "(``.kreport``, Kaiju ``.out``, and so on) land in ``initial_reports/``. "
            "This is the “what did each database/tool call?” step before anything is merged."
        ),
    },
    "combine_initial": {
        "title": "Combine initial calls",
        "description": (
            "Tool outputs are joined into one long table per sample in "
            "``initial_annotations/``. Tax columns are ``taxID_<tool>``; feature "
            "extractors add ``feat_<tool>[_id]``. When ISS or CAMISIM "
            "headers contain ``taxid:<digits>`` (or a known assembly accession), a "
            "``true`` column is filled so F1 and scores can be computed. "
            "``exports/initial/`` is written here (identity if regenerated truth "
            "is not available yet) and overwritten after re-annotation."
        ),
    },
    "viz_initial": {
        "title": "Raw",
        "description": (
            "Quality of the original community: F1, completeness, and related scores "
            "comparing each annotator (and later SAMOVAR) to the ``true`` taxIDs when "
            "those exist. This is the baseline before regeneration. If ``true`` is "
            "missing, heatmaps of calls remain but F1 is undefined."
        ),
    },
    "abundance_tables": {
        "title": "Observed abundance",
        "description": (
            "Per-read annotations are counted into OTU-style tables "
            "(``taxid`` + ``N_<sample>``) in ``initial_abundance/``. Table regenerators "
            "and ISS community rebuild start from these counts, not from the FASTQ."
        ),
    },
    "regenerate_tables": {
        "title": "Regenerated abundance",
        "description": (
            "One or more ``table_reads_generator`` methods (direct copy, bootstrap, "
            "concat, GLM, SparseDOSSA2, …) write candidate synthetic communities under "
            "``regenerated/.regenerated_abundance/``. The goal is a table that is "
            "statistically close to the observed mix so re-annotation has known labels."
        ),
    },
    "score_regenerated_tables": {
        "title": "Table scoring",
        "description": (
            "When several candidate tables exist, ``--table-score`` (for example "
            "SparseDOSSA2 CV) ranks them against the observed community. The winner is "
            "stored in ``table_selection.json`` and is the only table used for ISS "
            "regeneration. This matters for custom annotators that emit tables rather than reads."
        ),
    },
    "seed_genomes": {
        "title": "Genome library",
        "description": (
            "Assemblies needed to simulate the regenerated community are resolved "
            "(NCBI, the SamovaR catalog, or ``--test-genomes``) into ``genomes/``. "
            "Without this step ISS has nothing to draw reads from."
        ),
    },
    "regenerate_reads": {
        "title": "Community regeneration",
        "description": (
            "ISS (or another configured generator) draws FASTQ from the chosen "
            "abundance table and the seeded genomes. Those reads have known composition, "
            "so the ensemble can train on labels that are not circular with the original sample."
        ),
    },
    "sort_reads": {
        "title": "Sort regenerated reads",
        "description": (
            "Regenerated FASTQ is ordered so re-annotation and the ML step see a "
            "stable read order across tools."
        ),
    },
    "qc_generated": {
        "title": "QC generated reads",
        "description": (
            "Same QC contract as ``qc_initial``, applied to regenerated FASTQ "
            "(``regenerated_trimmed/``). ``--qc-generated`` may differ from "
            "``--qc-initial``; hybrid postfix maps still apply."
        ),
    },
    "annotate_regenerated": {
        "title": "Re-annotation",
        "description": (
            "The same classifiers run on the regenerated FASTQ (``regenerated_reports/``). "
            "These calls, together with the known simulated mix, are the training set "
            "for reprofiling."
        ),
    },
    "combine_regenerated": {
        "title": "Combine re-annotation",
        "description": (
            "Regenerated tool calls are merged like the initial tables "
            "(``regenerated_annotations/``) so each read has a vote from every annotator "
            "plus a true taxID from the simulator. After this step the default "
            "``--export logistic`` corrector writes abundance-like tables under "
            "``exports/`` (raw counts divided by per-taxon recall fitted here)."
        ),
    },
    "viz_regenerated": {
        "title": "Regenerated",
        "description": (
            "The same metrics as Raw, but on the in-silico community. Composition is "
            "known, so F1 here measures how the tools behave when the mix is controlled. "
            "Compare this section to Raw to see domain shift between real/ISS input and "
            "the rebuilt community."
        ),
    },
    "reprofile": {
        "title": "SAMOVAR re-profiling",
        "description": (
            "A supervised model (default ensemble, or an imported ``--type ml`` tool) "
            "is trained on regenerated labels and applied to the original samples. "
            "The corrected column is ``taxid_SAMOVAR`` in ``reprofiled_annotations/``. "
            "Feature importance for the selected model is written to "
            "``feature_importance_plots/`` (MultiQC section before Reprofiled). "
            "The same logistic (or imported) export then corrects SAMOVAR and "
            "single-annotator abundances into ``exports/reprofiled/``."
        ),
    },
    "feature_importance": {
        "title": "Feature importance",
        "description": (
            "Which annotation and feature columns the selected reprofiler relies on "
            "(native ``feature_importances_`` / ``coef_`` when present, otherwise "
            "permutation importance). Shown before the Reprofiled scores so you can "
            "read the model before looking at its effect on the original samples."
        ),
    },
    "viz_reprofiled": {
        "title": "Reprofiled",
        "description": (
            "F1 and scores after the ensemble (or custom reprofiler) has updated the "
            "original samples. This is the main “did SAMOVAR help?” comparison against "
            "the single tools in Raw."
        ),
    },
}

STAGE_DIRS = {
    "setup_reads": ("initial",),
    "qc_initial": ("initial_trimmed",),
    "annotate_initial": ("initial_reports",),
    "combine_initial": ("initial_annotations", "initial_profiles", "exports"),
    "viz_initial": ("initial_annotations_plots",),
    "abundance_tables": ("initial_abundance",),
    "regenerate_tables": ("regenerated/.regenerated_abundance",),
    "score_regenerated_tables": ("regenerated/.regenerated_abundance",),
    "seed_genomes": ("genomes", ".genomes"),
    "regenerate_reads": ("regenerated",),
    "sort_reads": ("regenerated",),
    "qc_generated": ("regenerated_trimmed",),
    "annotate_regenerated": ("regenerated_reports",),
    "combine_regenerated": ("regenerated_annotations", "regenerated_profiles", "exports"),
    "viz_regenerated": ("regenerated_annotations_plots",),
    "reprofile": ("reprofiled_annotations", "reprofiled_profiles", "exports"),
    "feature_importance": ("feature_importance_plots",),
    "viz_reprofiled": ("reprofiled_annotations_plots",),
}

PLOT_SUFFIXES = {".png", ".html", ".svg", ".pdf"}
JSON_NAME = "{stage}.samovar.json"

REPORT_STAGES = ("viz_initial", "viz_regenerated", "feature_importance", "viz_reprofiled")
REPORT_SECTION = {
    "viz_initial": {
        "id": "samovar_raw",
        "title": "Raw",
        "description": STAGE_INFO["viz_initial"]["description"],
        "folder": "initial_annotations_plots",
    },
    "viz_regenerated": {
        "id": "samovar_regenerated",
        "title": "Regenerated",
        "description": STAGE_INFO["viz_regenerated"]["description"],
        "folder": "regenerated_annotations_plots",
    },
    "feature_importance": {
        "id": "samovar_feature_importance",
        "title": "Feature importance",
        "description": STAGE_INFO["feature_importance"]["description"],
        "folder": "feature_importance_plots",
    },
    "viz_reprofiled": {
        "id": "samovar_reprofiled",
        "title": "Reprofiled",
        "description": STAGE_INFO["viz_reprofiled"]["description"],
        "folder": "reprofiled_annotations_plots",
    },
}

HEATMAP_COLSTOPS = [
    [0.0, "#FFFFFF"],
    [0.1, "#FFFFE5"],
    [0.2, "#F7FCB9"],
    [0.3, "#E6E487"],
    [0.4, "#D9F0A3"],
    [0.5, "#ADDD8E"],
    [0.6, "#78C679"],
    [0.7, "#41AB5D"],
    [0.8, "#238443"],
    [0.9, "#006837"],
    [1.0, "#004529"],
]

ANNOTATOR_COLORS = {
    "kaiju": "#1B9E77",
    "kraken2": "#D95F02",
    "kraken": "#E6AB02",
    "krakenuniq": "#A6761D",
    "centrifuge": "#66A61E",
    "metaphlan": "#1F78B4",
    "metaphlan4": "#1F78B4",
    ENSEMBLE_NAME: "#7570B3",
    "samovar": "#7570B3",
}
ANNOTATOR_COLOR_FALLBACK = (
    "#1B9E77",
    "#D95F02",
    "#7570B3",
    "#E7298A",
    "#1F78B4",
    "#A6761D",
    "#666666",
)

BAR_METRIC_ORDER = (
    "accuracy",
    LEGACY_CLOSED_SET_F1,
    "f1_macro",
)

CONCLUSION_METRICS = (
    LEGACY_CLOSED_SET_F1,
    "accuracy",
    "f1_macro",
)


def as_path(path: PathLike) -> Path:
    return Path(path)


def report_dir(output_dir: PathLike) -> Path:
    return as_path(output_dir) / ".log" / "multiqc"


def multiqc_stage_dir(output_dir: PathLike) -> Path:
    return as_path(output_dir) / "multiqc_samovar"


def table_selection_paths(root: Path) -> tuple[Path, Path]:
    folder = root / "regenerated"
    return folder / ".regenerated_abundance" / "table_selection.json", folder / "table_selection.json"


def _now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _count_files(root: Path, patterns: Sequence[str]) -> int:
    if not root.is_dir():
        return 0
    n = 0
    for pattern in patterns:
        n += sum(1 for p in root.rglob(pattern) if p.is_file())
    return n


def _list_rel(root: Path, suffixes: Iterable[str], limit: int = 80) -> List[str]:
    if not root.is_dir():
        return []
    want = {s.lower() for s in suffixes}
    hits = []
    for path in sorted(root.rglob("*")):
        if path.is_file() and path.suffix.lower() in want:
            hits.append(str(path.relative_to(root)))
        if len(hits) >= limit:
            break
    return hits


def _safe_json(value: Any) -> Any:
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): _safe_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_safe_json(v) for v in value]
    try:
        import numpy as np

        if isinstance(value, np.generic):
            return value.item()
    except Exception:
        pass
    return str(value)


_SCORE_TABLES = {
    "quality_scores": ("quality_scores.csv", adapt_quality_scores),
    "profile_quality_scores": ("profile_quality_scores.csv", adapt_profile_scores),
    "binning_scores": ("binning_scores.csv", adapt_binning_scores),
}


def _table_records(table) -> List[Dict[str, Any]]:
    rows = []
    for _, row in table.iterrows():
        rec = {}
        for key, val in row.items():
            if hasattr(val, "item"):
                try:
                    val = val.item()
                except Exception:
                    pass
            if isinstance(val, float) and val != val:
                continue
            rec[str(key)] = val
        rows.append(rec)
    return rows


def _stale_score_table(path: Path) -> bool:
    # A malformed marker is not evidence of a successful publication.
    return any(marker.exists() or marker.is_symlink()
               for marker in (path.with_suffix('.csv.stale'), path.with_suffix('.csv.failed')))


def current_score_table(path: Path) -> bool:
    """Exclude a retained CSV after a scoring step produced no new rows."""
    if not path.is_file():
        return False
    return not _stale_score_table(path)


def _read_score_tables(plots: Path, families: Iterable[str] = _SCORE_TABLES) -> Dict[str, List[Dict[str, Any]]]:
    import pandas as pd

    result = {}
    for key in families:
        filename, adapter = _SCORE_TABLES[key]
        path = plots / filename
        if not current_score_table(path):
            continue
        try:
            # Sample labels such as 01, 1 and NA must survive both JSON and CSV summaries.
            table = pd.read_csv(path, converters={"sample": str, "sample_id": str})
            result[key] = _table_records(adapter(table))
        except Exception:
            continue
    return result


def _read_scores_table(plots: Path) -> List[Dict[str, Any]]:
    """Compatibility reader for the read-quality plots."""
    return _read_score_tables(plots).get("quality_scores", [])


def collect_stage_payload(output_dir: PathLike, stage: str) -> Dict[str, Any]:
    root = as_path(output_dir)
    info = STAGE_INFO.get(stage, {"title": stage, "description": ""})
    summary: Dict[str, Any] = {}
    files: Dict[str, Any] = {}
    for name in STAGE_DIRS.get(stage, ()):
        folder = root / name
        files[name] = {
            "exists": folder.is_dir(),
            "n_files": _count_files(folder, ("*",)) if folder.is_dir() else 0,
        }
        if name.endswith("_plots"):
            files[name]["plots"] = _list_rel(folder, PLOT_SUFFIXES)
            score_tables = _read_score_tables(folder)
            summary.update(score_tables)
            if score_tables.get("quality_scores"):
                summary["n_annotators"] = len(score_tables["quality_scores"])
            opal = folder / "opal"
            if opal.is_dir():
                files[name]["opal"] = _list_rel(opal, PLOT_SUFFIXES | {".html", ".csv"})
        if name in {"initial", "regenerated"}:
            summary[f"n_{name}_r1"] = _count_files(folder, ("*_R1.fastq", "*_R1.fastq.gz"))
        if name.endswith("_reports"):
            summary["n_reports"] = _count_files(folder, ("*.out", "*.csv", "*.tsv", "*.kreport"))
        if name.endswith("_annotations") and not name.endswith("_plots"):
            summary["n_tables"] = _count_files(folder, ("*.csv",))
        if name in {"genomes", ".genomes"}:
            summary["n_genomes"] = summary.get("n_genomes", 0) + _count_files(
                folder, ("*.fna", "*.fa", "*.fasta", "*.fna.gz", "*.fa.gz")
            )
    return {
        "id": "samovar",
        "schema_version": 2,
        "samovar_version": PACKAGE_VERSION,
        "stage": stage,
        "section_name": info["title"],
        "description": info["description"],
        "created": _now(),
        "output_dir": str(root.resolve()) if root.exists() else str(root),
        "summary": summary,
        "files": files,
    }


def write_stage_report(output_dir: PathLike, stage: str, extra: Optional[Dict[str, Any]] = None) -> Path:
    dest = report_dir(output_dir)
    dest.mkdir(parents=True, exist_ok=True)
    payload = collect_stage_payload(output_dir, stage)
    if extra:
        payload["extra"] = _safe_json(extra)
    path = dest / JSON_NAME.format(stage=stage)
    path.write_text(json.dumps(_safe_json(payload), indent=2) + "\n", encoding="utf-8")
    return path


def write_overview_report(output_dir: PathLike) -> Path:
    root = as_path(output_dir)
    dest = report_dir(root)
    dest.mkdir(parents=True, exist_ok=True)
    stages = []
    for name in CHECKPOINT_STEPS:
        path = dest / JSON_NAME.format(stage=name)
        if path.is_file():
            try:
                stages.append(json.loads(path.read_text(encoding="utf-8")))
            except json.JSONDecodeError:
                stages.append({"stage": name, "error": "invalid json"})
        else:
            stages.append({"stage": name, "missing": True})
    payload = {
        "id": "samovar",
        "schema_version": 1,
        "samovar_version": PACKAGE_VERSION,
        "stage": "overview",
        "section_name": "SAMOVAR report",
        "description": "Run options and quality plots for this SAMOVAR execution.",
        "created": _now(),
        "output_dir": str(root.resolve()) if root.exists() else str(root),
        "stages": stages,
    }
    path = dest / "overview.samovar.json"
    path.write_text(json.dumps(_safe_json(payload), indent=2) + "\n", encoding="utf-8")
    return path


def _html_comment(meta: Dict[str, str]) -> str:
    lines = ["<!--"]
    for key, value in meta.items():
        if value is None:
            continue
        lines.append(f"{key}: {json.dumps(value)}")
    lines.append("-->")
    return "\n".join(lines) + "\n"


def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_")


def _profile_slug(name: str) -> str:
    """Keep profile artifacts distinct from grouped/scorer/coordinate sidecars."""
    if _slug(name) == name and not name.startswith("grouped") and name != "concordance" and not name.endswith("_coordinates"):
        return name
    import hashlib
    return "_id_" + hashlib.sha256(name.encode()).hexdigest()[:20]


def plot_parent(out_dir: PathLike) -> tuple:
    name = as_path(out_dir).name
    for stage, spec in REPORT_SECTION.items():
        if name == spec["folder"]:
            return spec["id"], spec["title"], spec["description"]
    for stage, dirs in STAGE_DIRS.items():
        if name in dirs:
            info = STAGE_INFO[stage]
            return f"samovar_{stage}", info["title"], info["description"]
    return "samovar_plots", "Annotation plots", ""


def report_parent(stage: str, read_type: Optional[str] = None) -> tuple:
    spec = REPORT_SECTION.get(stage, {})
    base_id = spec.get("id") or f"samovar_{stage}"
    title = spec.get("title") or STAGE_INFO.get(stage, {}).get("title") or stage
    desc = spec.get("description") or STAGE_INFO.get(stage, {}).get("description") or ""
    if read_type and is_platform_read_type(read_type):
        label = str(read_type).strip()
        pretty = label.upper() if label in {"ont"} else label.capitalize()
        return (
            f"{base_id}_{_slug(label).lower()}",
            f"{title} — {pretty}",
            f"{desc} Restricted to {pretty} reads.",
            True,
        )
    return base_id, title, desc, False


def _metric_label(key: str) -> str:
    return SCORE_DISPLAY.get(key) or OPAL_DISPLAY.get(key) or key.replace("_", " ")


def _annotator_color(name: str, index: int = 0) -> str:
    key = canonical_annotator_name(name)
    if key in ANNOTATOR_COLORS:
        return ANNOTATOR_COLORS[key]
    low = str(name).strip().lower()
    if low in ANNOTATOR_COLORS:
        return ANNOTATOR_COLORS[low]
    return ANNOTATOR_COLOR_FALLBACK[index % len(ANNOTATOR_COLOR_FALLBACK)]


def _split_plot_stem(stem: str) -> tuple:
    text = stem.replace("_mqc", "")
    if "." in text:
        base, maybe_rt = text.rsplit(".", 1)
        if is_platform_read_type(maybe_rt):
            return base, maybe_rt.lower()
    return text, None


def _is_finite_number(val: Any) -> bool:
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        return False
    return val == val and abs(val) != float("inf")


def _heatmap_pconfig(
    plot_id: str,
    title: str,
    xlab: str,
    ylab: str,
    min_value: Optional[float] = 0,
    max_value: Optional[float] = None,
    colstops: Optional[Sequence] = None,
) -> Dict[str, Any]:
    # Keep FPC / true-vs-pred order; do not treat taxIDs as sample names.
    cfg: Dict[str, Any] = {
        "id": plot_id,
        "title": title,
        "xlab": xlab,
        "ylab": ylab,
        "square": False,
        "xcats_samples": False,
        "ycats_samples": False,
        "cluster_rows": False,
        "cluster_cols": False,
        "colstops": list(colstops) if colstops is not None else HEATMAP_COLSTOPS,
    }
    if min_value is not None:
        cfg["min"] = min_value
    if max_value is not None:
        cfg["max"] = max_value
    return cfg


_NATIVE_OUTPUT_SUFFIX = {
    "kraken2": "kraken2.out",
    "kaiju": "kaiju.out",
    "metaphlan": "metaphlan4.out",
    "metaphlan4": "metaphlan4.out",
    "mpa": "metaphlan4.out",
    "mp4": "metaphlan4.out",
    "kraken": "kraken.out",
    "kraken1": "kraken.out",
    "krakenuniq": "krakenuniq.out",
    "krakenu": "krakenuniq.out",
    "krakenunique": "krakenuniq.out",
    "assembly": "assembly.out",
    "assembly_profiling": "assembly.out",
    "gc": "gc.out",
    "gc_content": "gc.out",
    "gc-content": "gc.out",
    "gcfrac": "gc.out",
    "gc_fraction": "gc.out",
    "length": "length.out",
    "read_length": "length.out",
    "readlen": "length.out",
    "read-length": "length.out",
    "kmer2": "kmer2.out",
    "kmer_counter": "kmer2.out",
    "dinuc": "kmer2.out",
    "dinucleotide": "kmer2.out",
    "kmer_encoder": "kmer_encoder.out",
    "kmer-encoder": "kmer_encoder.out",
    "kmerenc": "kmer_encoder.out",
    "encoder": "kmer_encoder.out",
    "kmerencoder": "kmer_encoder.out",
}

_MQC_ID_KEYS = {"id", "section_id", "parent_id"}
_LABEL_CACHE: Dict[str, Any] = {}


def _annotator_output_suffix(tool_type: str) -> str:
    tool = (tool_type or "").lower()
    if tool in _NATIVE_OUTPUT_SUFFIX:
        return _NATIVE_OUTPUT_SUFFIX[tool]
    return f"custom_{tool_type}.out"


def _combine_tool_name(filename: str) -> str:
    """Same tool token the combiner writes into ``taxID_<tool>_<index>``."""
    if not filename.endswith(".out"):
        return ""
    last = filename.rfind(".")
    prev = filename.rfind(".", 0, last)
    if prev < 0:
        return ""
    arg = filename[prev + 1:last]
    if arg.startswith("custom_"):
        return arg[7:]
    if arg == "kraken1":
        return "kraken1"
    if arg in {"krakenuniq", "krakenu", "krakenunique"}:
        return "krakenuniq"
    if arg in {"metaphlan", "metaphlan4", "mpa", "mp4"}:
        return "metaphlan"
    return arg


def _clean_db_label(label: str) -> str:
    text = " ".join(str(label).split())
    if not text or text == ".":
        return ""
    if "/" in text or text.startswith("~"):
        text = Path(text.rstrip("/")).name
    return text.replace(" ", "_")


def read_annotator_labels(run_config: Sequence[Any]) -> Dict[str, str]:
    """Map combiner tokens ``kraken2_0`` / ``taxID_kraken2_0`` onto run names.

    The combiner sorts ``{sample}_{run}.{tool}.out`` by filename and numbers
    that list. Profile-level tools are not in it. A single read-level tool
    also matches the unsuffixed name left after viz strips a unique ``_0``.
    """
    rows = []
    for item in run_config or []:
        if not isinstance(item, dict):
            continue
        if str(item.get("output_level") or "read") == "profile":
            continue
        run_name = str(item.get("run_name") or item.get("type") or "").strip()
        tool_type = str(item.get("type") or run_name)
        if not run_name or not tool_type:
            continue
        filename = f"S_{run_name}.{_annotator_output_suffix(tool_type)}"
        tool = _combine_tool_name(filename).lower()
        if not tool:
            continue
        rows.append((filename, tool, run_name))
    rows.sort(key=lambda row: row[0])
    counts: Dict[str, int] = {}
    for _filename, tool, _run_name in rows:
        counts[tool] = counts.get(tool, 0) + 1
    labels: Dict[str, str] = {}
    for index, (_filename, tool, run_name) in enumerate(rows):
        for token in (f"{tool}_{index}", f"taxid_{tool}_{index}", f"taxID_{tool}_{index}"):
            labels[token] = run_name
        if counts[tool] == 1:
            for token in (tool, f"taxid_{tool}", f"taxID_{tool}"):
                labels[token] = run_name
    return labels


def run_config_near(path: Path) -> list:
    """``run_config`` from the nearest ``.log/configs/config_init.yaml``."""
    for parent in (Path(path), *Path(path).parents):
        cfg = parent / ".log" / "configs" / "config_init.yaml"
        if cfg.is_file():
            data = _load_yaml(cfg)
            rows = data.get("run_config") or []
            return rows if isinstance(rows, list) else []
    return []


def annotator_display_name(name: str, labels: Dict[str, str]) -> str:
    text = str(name)
    if text in labels:
        return labels[text]
    return labels.get(text.lower(), text)


def database_column_labels(run_config: Sequence[Any]) -> Any:
    """Map combiner ``(tool, index)`` onto the database token from the flag.

    The combiner numbers annotators in output-filename order, not config order.
    A tool with one database also maps the unsuffixed name (``taxid_kraken2``).
    """
    from samovar.methods import db_label

    rows = []
    for item in run_config or []:
        if not isinstance(item, dict):
            continue
        run_name = str(item.get("run_name") or item.get("type") or "annotator")
        tool_type = str(item.get("type") or run_name)
        filename = f"S_{run_name}.{_annotator_output_suffix(tool_type)}"
        label = str(item.get("db_label") or "").strip()
        if not label:
            label = db_label(item.get("db_path"), item.get("db_name"))
        rows.append((filename, _combine_tool_name(filename).lower(), label))
    rows.sort(key=lambda row: row[0])
    pairs: Dict[tuple, str] = {}
    per_tool: Dict[str, List[str]] = {}
    for index, (_filename, tool, label) in enumerate(rows):
        if not tool:
            continue
        per_tool.setdefault(tool, []).append(label)
        cleaned = _clean_db_label(label)
        if cleaned:
            pairs[(tool, str(index))] = cleaned
    singles = {
        tool: _clean_db_label(labels[0])
        for tool, labels in per_tool.items()
        if len(labels) == 1 and _clean_db_label(labels[0])
    }
    return pairs, singles


def apply_database_labels(text: str, pairs: Dict[tuple, str], singles: Dict[str, str]) -> str:
    """Swap a run index for the database token inside one MultiQC string."""
    if not text or (not pairs and not singles):
        return text
    indexed = sorted(pairs, key=lambda key: len(key[0]), reverse=True)
    if indexed:
        pattern = re.compile(
            r"(?i)(?<![A-Za-z0-9])("
            + "|".join(rf"{re.escape(tool)}_{idx}" for tool, idx in indexed)
            + r")(?!\d)"
        )

        def _swap_index(match: re.Match) -> str:
            tool, idx = match.group(1).rsplit("_", 1)
            name = pairs.get((tool.lower(), idx))
            if not name:
                return match.group(0)
            return f"{tool}_{name}"

        text = pattern.sub(_swap_index, text)
    for tool, name in sorted(singles.items(), key=lambda item: len(item[0]), reverse=True):
        text = re.sub(
            rf"(?i)(?<![A-Za-z0-9])({re.escape(tool)})(?![A-Za-z0-9_])",
            lambda match, name=name: f"{match.group(1)}_{name}",
            text,
        )
    return text


def _labels_for(path: Path) -> Any:
    for parent in (path, *path.parents):
        cfg = parent / ".log" / "configs" / "config_init.yaml"
        if not cfg.is_file():
            continue
        key = str(cfg.resolve())
        if key not in _LABEL_CACHE:
            _LABEL_CACHE[key] = database_column_labels(
                (_load_yaml(cfg).get("run_config") or [])
            )
        return _LABEL_CACHE[key]
    return {}, {}


def _label_mqc_payload(payload: Dict[str, Any], dest: Path) -> Dict[str, Any]:
    pairs, singles = _labels_for(dest)
    if not pairs and not singles:
        return payload

    def _walk(value: Any, key: Optional[str] = None) -> Any:
        if isinstance(value, str):
            if key in _MQC_ID_KEYS:
                return value
            return apply_database_labels(value, pairs, singles)
        if isinstance(value, dict):
            out = {}
            for item_key, item_value in value.items():
                new_key = item_key if item_key in _MQC_ID_KEYS else apply_database_labels(
                    str(item_key), pairs, singles
                )
                out[new_key] = _walk(item_value, item_key)
            return out
        if isinstance(value, list):
            return [_walk(item, key) for item in value]
        return value

    return _walk(payload)


def _emit_mqc(payload: Dict[str, Any], dest: Path) -> None:
    labeled = _label_mqc_payload(payload, dest)
    dest.write_text(json.dumps(_safe_json(labeled), indent=2) + "\n", encoding="utf-8")


def write_table_mqc(
    rows: Sequence[Dict[str, Any]],
    path: PathLike,
    *,
    section_name: str,
    description: str = "",
    col1_header: str = "Method",
    plot_id: Optional[str] = None,
    parent_id: Optional[str] = None,
    parent_name: Optional[str] = None,
    id_field: str = "mode",
    numeric_fields: Optional[Sequence[str]] = None,
) -> Path:
    """Native MultiQC table (same shape as quality_scores)."""
    dest = as_path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    pid, pname, pdesc = plot_parent(dest.parent)
    stem = dest.stem.replace("_mqc", "")
    cid = plot_id or f"{pid}_{stem}"
    data: Dict[str, Dict[str, Any]] = {}
    headers: Dict[str, Dict[str, str]] = {}
    skip = {id_field, "annotator", "scorer", "ok", "error", "details", "mode"}
    for row in rows:
        name = str(row.get(id_field) or row.get("mode") or "method")
        entry: Dict[str, Any] = {}
        keys = list(numeric_fields) if numeric_fields else [
            k for k, v in row.items() if k not in skip and _is_finite_number(v)
        ]
        for key in keys:
            val = row.get(key)
            if not _is_finite_number(val):
                continue
            entry[key] = round(float(val), 4)
            headers.setdefault(key, {"title": _metric_label(key), "format": "{:.3f}"})
        if entry:
            data[name] = entry
    payload = {
        "id": cid,
        "section_id": cid,
        "parent_id": parent_id or pid,
        "parent_name": parent_name or pname,
        "parent_description": pdesc,
        "section_name": section_name,
        "description": description,
        "plot_type": "table",
        "pconfig": {
            "id": f"{cid}_table",
            "title": section_name,
            "col1_header": col1_header,
        },
        "headers": headers,
        "data": data,
    }
    _emit_mqc(payload, dest)
    return dest


def write_bargraph_mqc(
    series: Dict[str, Dict[str, float]],
    path: PathLike,
    *,
    section_name: str,
    description: str = "",
    xlab: str = "Score",
    plot_id: Optional[str] = None,
    parent_id: Optional[str] = None,
    parent_name: Optional[str] = None,
    ymin: Optional[float] = None,
    ymax: Optional[float] = None,
) -> Path:
    """Native MultiQC bar graph (grouped, same defaults as score bars)."""
    dest = as_path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    pid, pname, pdesc = plot_parent(dest.parent)
    stem = dest.stem.replace("_mqc", "")
    cid = plot_id or f"{pid}_{stem}"
    names: List[str] = []
    seen = set()
    for metric_series in series.values():
        for name in metric_series:
            if name not in seen:
                seen.add(name)
                names.append(name)
    cats = {
        name: {"name": name, "color": _annotator_color(name, i)}
        for i, name in enumerate(names)
    }
    pconfig: Dict[str, Any] = {
        "id": f"{cid}_plot",
        "title": section_name,
        "xlab": xlab,
        "stacking": "group",
        "cpswitch": False,
        "sort_samples": False,
    }
    if ymin is not None:
        pconfig["ymin"] = ymin
    if ymax is not None:
        pconfig["ymax"] = ymax
    payload = {
        "id": cid,
        "section_id": cid,
        "parent_id": parent_id or pid,
        "parent_name": parent_name or pname,
        "parent_description": pdesc,
        "section_name": section_name,
        "description": description,
        "plot_type": "bargraph",
        "categories": cats,
        "pconfig": pconfig,
        "data": series,
    }
    _emit_mqc(payload, dest)
    return dest


def write_heatmap_mqc(
    matrix,
    path: PathLike,
    *,
    section_name: str,
    description: str,
    xlab: str,
    ylab: str,
    plot_id: Optional[str] = None,
    parent_id: Optional[str] = None,
    parent_name: Optional[str] = None,
    min_value: Optional[float] = 0,
    max_value: Optional[float] = None,
    colstops: Optional[Sequence] = None,
) -> Path:
    """Native MultiQC heatmap (selectable + ``--export``)."""
    dest = as_path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    pid, pname, pdesc = plot_parent(dest.parent)
    stem = dest.stem.replace("_mqc", "")
    cid = plot_id or f"{pid}_{stem}"
    values = []
    for row in matrix.to_numpy(dtype=float).tolist():
        values.append([None if not _is_finite_number(v) else v for v in row])
    payload = {
        "id": cid,
        "section_id": cid,
        "parent_id": parent_id or pid,
        "parent_name": parent_name or pname,
        "parent_description": pdesc,
        "section_name": section_name,
        "description": description,
        "plot_type": "heatmap",
        "xcats": [str(c) for c in matrix.columns],
        "ycats": [str(c) for c in matrix.index],
        "pconfig": _heatmap_pconfig(
            f"{cid}_plot",
            section_name,
            xlab,
            ylab,
            min_value=min_value,
            max_value=max_value,
            colstops=colstops,
        ),
        "data": values,
    }
    _emit_mqc(payload, dest)
    return dest


def write_scatter_mqc(
    table,
    path: PathLike,
    *,
    section_name: str,
    description: str,
    xlab: str,
    ylab: str,
    x: str = "pred_n",
    y: str = "true_n",
    label: str = "true",
    plot_id: Optional[str] = None,
    parent_id: Optional[str] = None,
    parent_name: Optional[str] = None,
) -> Path:
    """Native MultiQC scatter (selectable + ``--export``)."""
    dest = as_path(path)
    dest.parent.mkdir(parents=True, exist_ok=True)
    pid, pname, pdesc = plot_parent(dest.parent)
    stem = dest.stem.replace("_mqc", "")
    cid = plot_id or f"{pid}_{stem}"
    data = {}
    for _, row in table.iterrows():
        key = str(row.get(label, len(data)))
        data[key] = {"x": float(row[x]), "y": float(row[y])}
    payload = {
        "id": cid,
        "section_id": cid,
        "parent_id": parent_id or pid,
        "parent_name": parent_name or pname,
        "parent_description": pdesc,
        "section_name": section_name,
        "description": description,
        "plot_type": "scatter",
        "pconfig": {
            "id": f"{cid}_plot",
            "title": section_name,
            "xlab": xlab,
            "ylab": ylab,
        },
        "data": data,
    }
    _emit_mqc(payload, dest)
    return dest


def _normalize_mqc_json(
    payload: Dict[str, Any],
    *,
    parent_id: str,
    parent_name: str,
    parent_description: str,
    stem: str,
) -> Dict[str, Any]:
    """Make IDs unique per stage and fix Plotly defaults that break taxID heatmaps."""
    cid = f"{parent_id}_{stem}"
    payload["id"] = cid
    payload["section_id"] = cid
    payload["parent_id"] = parent_id
    payload["parent_name"] = parent_name
    payload["parent_description"] = parent_description
    section = str(payload.get("section_name") or stem).strip()
    if parent_name and not section.startswith(parent_name):
        payload["section_name"] = f"{parent_name} — {section}"
    pconfig = dict(payload.get("pconfig") or {})
    pconfig["id"] = f"{cid}_plot"
    if payload.get("plot_type") == "heatmap":
        pconfig.setdefault("xcats_samples", False)
        pconfig.setdefault("ycats_samples", False)
        pconfig.setdefault("cluster_rows", False)
        pconfig.setdefault("cluster_cols", False)
        pconfig.setdefault("square", False)
        pconfig.setdefault("colstops", HEATMAP_COLSTOPS)
    if payload.get("plot_type") == "bargraph":
        pconfig.setdefault("stacking", "group")
        pconfig.setdefault("cpswitch", False)
        pconfig.setdefault("sort_samples", False)
    payload["pconfig"] = pconfig
    return payload


def _load_yaml(path: Path) -> Dict[str, Any]:
    if not path.is_file():
        return {}
    try:
        import yaml

        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}
    return data if isinstance(data, dict) else {}


def _short_path(value: Any) -> str:
    text = str(value).strip()
    if not text:
        return ""
    if "/" in text or text.startswith("."):
        return Path(text).name or text
    return text


def collect_run_options(output_dir: PathLike) -> List[tuple]:
    """Flatten this run's generate / annotate / regenerate YAML into display rows."""
    root = as_path(output_dir)
    rows: List[tuple] = []
    seen = set()

    def _add(label: str, value: Any) -> None:
        if value is None or value == "" or value == []:
            return
        key = label.lower()
        if key in seen:
            return
        seen.add(key)
        if isinstance(value, (list, tuple)):
            text = ", ".join(_short_path(v) for v in value if str(v).strip())
        elif isinstance(value, dict):
            text = ", ".join(f"{k}={_short_path(v)}" for k, v in value.items())
        elif isinstance(value, bool):
            text = "yes" if value else "no"
        else:
            text = _short_path(value)
        if text:
            rows.append((label, text))

    generate = _load_yaml(root / ".generate" / "configs" / "camisim.yaml")
    if not generate:
        generate = _load_yaml(root / ".generate" / "configs" / "iss_config.yaml")
    init_cfg = _load_yaml(root / ".log" / "configs" / "config_init.yaml")
    regen_cfg = _load_yaml(root / ".log" / "configs" / "config_annotation2iss.yaml")

    _add("SAMOVAR", PACKAGE_VERSION)
    _add("Simulator", generate.get("simulator"))
    _add("Mode", generate.get("mode"))
    _add("Read types", generate.get("camisim_types"))
    _add("Samples", generate.get("n_samples"))
    _add("Total reads", generate.get("total_reads") or generate.get("n_reads"))
    _add("Size (Gbp)", generate.get("size_gbp"))
    _add("Host fraction", generate.get("host_fraction"))
    _add("ISS model", generate.get("iss_model") or generate.get("model"))
    _add("Read length", generate.get("read_length") or regen_cfg.get("read_length"))
    _add("Host genome", generate.get("host_genome"))
    _add("Generate seed", generate.get("seed"))
    _add("Cores", generate.get("cores") or regen_cfg.get("cores"))
    annotators = init_cfg.get("run_config") or []
    if isinstance(annotators, list) and annotators:
        names = []
        for item in annotators:
            if not isinstance(item, dict):
                continue
            tool = str(item.get("type") or item.get("run_name") or "annotator")
            label = str(item.get("db_label") or "").strip()
            if not label:
                from samovar.methods import db_label

                label = db_label(item.get("db_path"), item.get("db_name"))
            label = _clean_db_label(label)
            names.append(f"{tool}_{label}" if label else tool)
        _add("Annotators", names)
    _add("Regeneration mode", regen_cfg.get("regeneration_mode"))
    modes = regen_cfg.get("table_reads_generators")
    if isinstance(modes, list) and len(modes) > 1:
        _add("Table generators", modes)
        _add("Table score", regen_cfg.get("table_score") or "shannon_ks")
    selection = root / "regenerated" / ".regenerated_abundance" / "table_selection.json"
    if selection.is_file():
        try:
            payload = json.loads(selection.read_text(encoding="utf-8"))
        except Exception:
            payload = {}
        if payload.get("winner"):
            _add("Selected table generator", payload.get("winner"))
        failed = payload.get("failed") or list(payload.get("generate_errors") or {})
        if failed:
            _add("Failed table generators", failed)
    _add("Regenerated reads", regen_cfg.get("N_reads"))
    _add("Coverage", regen_cfg.get("coverage"))
    _add("Max genomes", regen_cfg.get("max_genomes"))
    _add("Max genome MB", regen_cfg.get("max_genome_mb"))
    skip = regen_cfg.get("genome_skip_list")
    if skip:
        _add("Genome skip list", skip)
    _add("Regeneration seed", regen_cfg.get("seed"))
    _add("Rescale abundance", regen_cfg.get("rescale_abundance"))
    repro_cfg = _load_yaml(root / ".log" / "configs" / "config_reprofiling.yaml")
    _add("Reprofiler", repro_cfg.get("reprofiler"))
    _add("Feature importance", repro_cfg.get("feature_importance") or "builtin")
    return rows


def _score_read_type(row: Dict[str, Any]) -> str:
    if "read_type" not in row:
        return "all"
    token = str(row.get("read_type", "all")).strip().lower()
    if token in {"", "nan", "none", "na"}:
        return "all"
    if is_platform_read_type(token):
        return token
    if token == "all":
        return "all"
    return ""


def _dedupe_score_rows(rows: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    by: Dict[str, Dict[str, Any]] = {}
    for row in rows:
        raw = str(row.get("annotator", "annotator"))
        name = canonical_annotator_name(raw)
        key = name.lower()
        incoming_vote = raw.strip().lower() == "consensus"
        if key in by:
            existing_vote = str(by[key].get("annotator", "")).strip().lower() == "consensus"
            if incoming_vote and not existing_vote:
                continue
        rec = dict(row)
        rec["annotator"] = name
        by[key] = rec
    return list(by.values())


def _rows_for_read_type(scores: Sequence[Dict[str, Any]], read_type: str) -> List[Dict[str, Any]]:
    want = (read_type or "all").strip().lower()
    picked = [row for row in scores if _score_read_type(row) == want]
    return _dedupe_score_rows(picked)


def _available_read_types(scores: Sequence[Dict[str, Any]]) -> List[str]:
    types = []
    seen = set()
    for row in scores:
        rt = _score_read_type(row)
        if rt and rt != "all" and rt not in seen:
            seen.add(rt)
            types.append(rt)
    return types


def _table_payload(rows: Sequence[Dict[str, Any]]) -> tuple:
    data: Dict[str, Dict[str, Any]] = {}
    headers: Dict[str, Dict[str, str]] = {}
    skip = {"annotator", "read_type"}
    for row in rows:
        name = str(row.get("annotator", "annotator"))
        entry: Dict[str, Any] = {}
        for key, val in row.items():
            if key in skip or not _is_finite_number(val):
                continue
            entry[key] = round(float(val), 4)
            headers.setdefault(key, {"title": _metric_label(key), "format": "{:.3f}"})
        if entry:
            data[name] = entry
    used = {k for rec in data.values() for k in rec}
    headers = {k: v for k, v in headers.items() if k in used}
    return data, headers


def _bars_by_metric(rows: Sequence[Dict[str, Any]]) -> tuple:
    metrics = [
        key
        for key in BAR_METRIC_ORDER
        if any(_is_finite_number(row.get(key)) for row in rows)
    ]
    data: Dict[str, Dict[str, float]] = {}
    annotators: List[str] = []
    seen = set()
    for row in rows:
        name = str(row.get("annotator", "annotator"))
        if name.lower() not in seen:
            seen.add(name.lower())
            annotators.append(name)
    for metric in metrics:
        series = {}
        for row in rows:
            val = row.get(metric)
            if _is_finite_number(val):
                series[str(row["annotator"])] = round(float(val), 4)
        if series:
            data[_metric_label(metric)] = series
    cats = {
        name: {"name": name, "color": _annotator_color(name, i)}
        for i, name in enumerate(annotators)
    }
    return data, cats


def _write_score_plots(
    dest: Path,
    *,
    prefix: str,
    parent_id: str,
    parent_name: str,
    parent_description: str,
    rows: Sequence[Dict[str, Any]],
) -> List[Path]:
    written: List[Path] = []
    if not rows:
        return written
    data, headers = _table_payload(rows)
    if data:
        warning = next((str(row.get("warning")) for row in rows if row.get("warning")), "")
        payload = {
            "id": f"{parent_id}_quality_scores",
            "section_id": f"{parent_id}_quality_scores",
            "parent_id": parent_id,
            "parent_name": parent_name,
            "parent_description": parent_description,
            "section_name": f"{parent_name} — quality scores",
            "description": warning,
            "plot_type": "table",
            "pconfig": {
                "id": f"{parent_id}_quality_scores_table",
                "title": f"{parent_name} quality scores",
                "col1_header": "Annotator",
            },
            "headers": headers,
            "data": data,
        }
        out = dest / f"{prefix}_quality_scores_mqc.json"
        _emit_mqc(payload, out)
        written.append(out)
    bars, cats = _bars_by_metric(rows)
    if bars:
        bar_payload = {
            "id": f"{parent_id}_score_bars",
            "section_id": f"{parent_id}_score_bars",
            "parent_id": parent_id,
            "parent_name": parent_name,
            "parent_description": parent_description,
            "section_name": f"{parent_name} — score bars",
            "description": "",
            "plot_type": "bargraph",
            "categories": cats,
            "pconfig": {
                "id": f"{parent_id}_score_bars_plot",
                "title": f"{parent_name} scores",
                "xlab": "Score",
                "ymin": 0,
                "ymax": 1,
                "stacking": "group",
                "cpswitch": False,
                "sort_samples": False,
            },
            "data": bars,
        }
        out = dest / f"{prefix}_score_bars_mqc.json"
        _emit_mqc(bar_payload, out)
        written.append(out)
    return written


def _write_contract_score_table(
    dest: Path,
    *,
    prefix: str,
    parent_id: str,
    parent_name: str,
    parent_description: str,
    family: str,
    rows: Sequence[Dict[str, Any]],
) -> Optional[Path]:
    if not rows:
        return None
    details = {
        "profile_quality_scores": (
            "profile_quality_scores",
            "Taxonomic profiles",
            "Sample-level profile metrics with an explicit truth source.",
        ),
        "binning_scores": (
            "binning_scores",
            "Taxonomic binning",
            "Rank-aware read/fragment scores; unknown truth is unscorable.",
        ),
    }
    stem, section, description = details[family]
    cid = f"{parent_id}_{stem}"
    payload = {
        "id": cid,
        "section_id": cid,
        "parent_id": parent_id,
        "parent_name": parent_name,
        "parent_description": parent_description,
        "section_name": f"{parent_name} — {section}",
        "description": description,
        "plot_type": "table",
        "data": {str(i): row for i, row in enumerate(rows)},
    }
    out = dest / f"{prefix}_{stem}_mqc.json"
    _emit_mqc(payload, out)
    return out


def _skip_duplicate_ensemble_plot(path: Path, names: Sequence[str]) -> bool:
    stem, _rt = _split_plot_stem(path.stem.replace("_mqc", ""))
    token = stem.split("_", 1)[-1] if "_" in stem else stem
    if token.lower() != "consensus":
        return False
    want = re.sub(r"consensus", ENSEMBLE_NAME, path.name, flags=re.I)
    return want.lower() in {n.lower() for n in names}


def _copy_plot_assets(plots: Path, dest: Path, stage: str, order: int) -> List[Path]:
    written: List[Path] = []
    if not plots.is_dir():
        return written
    score_json = {"profile_quality_scores_mqc.json", "binning_scores_mqc.json"}
    # Legacy standalone F1 assets need not have a CSV. A marked read table,
    # however, invalidates every read-type heatmap from that scoring pass.
    stale_reads = _stale_score_table(plots / 'quality_scores.csv')
    sources = [path for path in sorted(plots.glob("*_mqc.json"))
               if path.name not in score_json and not (stale_reads and path.name.startswith(('F1_', 'spearman_correlation')))]
    names = [p.name for p in sources]
    for src in sources:
        if _skip_duplicate_ensemble_plot(src, names):
            continue
        try:
            payload = json.loads(src.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            continue
        if not isinstance(payload, dict):
            continue
        stem, read_type = _split_plot_stem(src.stem.replace("_mqc", ""))
        parent_id, parent_name, parent_description, _hidden = report_parent(stage, read_type)
        if "consensus" in stem.lower():
            stem = re.sub(r"consensus", ENSEMBLE_NAME, stem, flags=re.I)
            section = str(payload.get("section_name") or "")
            payload["section_name"] = re.sub(r"consensus", ENSEMBLE_NAME, section, flags=re.I)
        payload = _normalize_mqc_json(
            payload,
            parent_id=parent_id,
            parent_name=parent_name,
            parent_description=parent_description,
            stem=_slug(stem),
        )
        prefix = f"{order:02d}_{_slug(parent_name)}"
        out = dest / f"{prefix}_{src.name}"
        _emit_mqc(payload, out)
        written.append(out)
    score_tables = _read_score_tables(plots)
    scores = score_tables.get("quality_scores", [])
    types = ["all"] + _available_read_types(scores)
    for read_type in types:
        rows = _rows_for_read_type(scores, read_type)
        if not rows:
            continue
        parent_id, parent_name, parent_description, _hidden = report_parent(
            stage, None if read_type == "all" else read_type
        )
        prefix = f"{order:02d}_{_slug(parent_name)}"
        written.extend(
            _write_score_plots(
                dest,
                prefix=prefix,
                parent_id=parent_id,
                parent_name=parent_name,
                parent_description=parent_description,
                rows=rows,
            )
        )
    parent_id, parent_name, parent_description, _hidden = report_parent(stage, None)
    prefix = f"{order:02d}_{_slug(parent_name)}"
    for family in ("profile_quality_scores", "binning_scores"):
        out = _write_contract_score_table(
            dest,
            prefix=prefix,
            parent_id=parent_id,
            parent_name=parent_name,
            parent_description=parent_description,
            family=family,
            rows=score_tables.get(family, []),
        )
        if out is not None:
            written.append(out)
    return written


def _run_options_html(output_dir: PathLike, hidden_ids: Sequence[str], settings: Optional[Dict[str, Any]] = None) -> str:
    wiki = "https://github.com/ctlab/samovar/wiki"
    rows = collect_run_options(output_dir)
    parts = [
        "<p>SAMOVAR takes a metagenome (simulated or real), annotates it with "
        "the tools you configured, rebuilds a community from those calls, and "
        "trains a reprofiler on the known mix. The sections below follow that "
        "order: <strong>Raw</strong> (input), <strong>Regenerated</strong> "
        "(simulated community), <strong>Reprofiled</strong> (ensemble on the original samples).</p>",
        f'<p>Documentation: <a href="{wiki}">{wiki}</a> '
        f'(pipeline overview, <a href="{wiki}/Home">Home</a>).</p>',
        "<p>Options used for this SAMOVAR run:</p>",
    ]
    if settings:
        from samovar.multiqc_report import settings_document

        document = settings_document(settings)
        parts.append(
            "<p>MultiQC sections: <strong>"
            + html.escape(", ".join(document["sections"]) or "(none)")
            + "</strong>. Stages: "
            + html.escape(", ".join(document["stages"]) or "(none)")
            + ". Annotators: "
            + html.escape(document["annotators"] if isinstance(document["annotators"], str) else ", ".join(document["annotators"]))
            + ". "
            + html.escape(document["priority"])
            + ".</p>"
        )
    if rows:
        parts.append('<dl class="dl-horizontal" style="margin-top:0.75em">')
        for label, value in rows:
            parts.append(
                f"<dt>{html.escape(label)}</dt><dd>{html.escape(value)}</dd>"
            )
        parts.append("</dl>")
    else:
        parts.append("<p><em>No run-config YAML was found under <code>.log/configs</code> or <code>.generate/configs</code>.</em></p>")
    if hidden_ids:
        parts.append(
            '<p><button type="button" class="btn btn-default btn-sm" id="samovar-toggle-platforms">'
            "Show per-platform plots</button> "
            '<span class="text-muted">Illumina / ONT / other read-type sections are hidden by default.</span></p>'
            "<script>\n"
            "(function(){var b=document.getElementById('samovar-toggle-platforms');"
            "if(!b)return;b.addEventListener('click',function(){"
            "document.body.classList.toggle('samovar-show-platforms');"
            "b.textContent=document.body.classList.contains('samovar-show-platforms')"
            "?'Hide per-platform plots':'Show per-platform plots';});})();"
            "</script>\n"
        )
    return "\n".join(parts)


def _improvement_pct(ensemble: float, baseline: float) -> Optional[float]:
    if not _is_finite_number(ensemble) or not _is_finite_number(baseline):
        return None
    if abs(baseline) < 1e-12:
        return None if abs(ensemble) < 1e-12 else None
    return 100.0 * (float(ensemble) - float(baseline)) / abs(float(baseline))


def _best_tool_row(rows: Sequence[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    tools = [r for r in rows if not str(r.get("annotator", "")).lower() == ENSEMBLE_NAME.lower()]
    if not tools:
        return None

    def _rank(row: Dict[str, Any]) -> tuple:
        vals = []
        for key in (LEGACY_CLOSED_SET_F1, "accuracy", "f1_macro"):
            val = row.get(key)
            vals.append(float(val) if _is_finite_number(val) else -1e9)
        return tuple(vals)

    return max(tools, key=_rank)


def _conclusion_html(output_dir: PathLike, settings=None) -> str:
    root = as_path(output_dir)
    chosen_rows: List[Dict[str, Any]] = []
    stage_title = ""
    for stage in ("viz_reprofiled", "viz_regenerated", "viz_initial"):
        if settings is not None and stage.removeprefix("viz_") not in settings["stages"]:
            continue
        folder = REPORT_SECTION[stage]["folder"]
        scores = _read_scores_table(root / folder)
        rows = _rows_for_read_type(scores, "all")
        if settings is not None and settings["annotators"] != "all":
            from samovar.multiqc_report import profile_selected
            rows = [row for row in rows if profile_selected(str(row.get("annotator", "")), {}, settings["annotators"])]
        if rows:
            chosen_rows = rows
            stage_title = REPORT_SECTION[stage]["title"]
            break
    if not chosen_rows:
        return "<p>No quality scores were available to summarise.</p>"
    by_name = {str(r["annotator"]): r for r in chosen_rows}
    ensemble = by_name.get(ENSEMBLE_NAME)
    best = _best_tool_row(chosen_rows)
    parts = [
        f"<p>Summary from the <strong>{html.escape(stage_title)}</strong> stage"
        " (all reads). Metrics that need ground truth are omitted when the "
        "starting metagenome has no usable <code>true</code> taxIDs.</p>"
    ]
    if best:
        parts.append(f"<h4>Best single tool: {html.escape(str(best['annotator']))}</h4><ul>")
        for key in CONCLUSION_METRICS:
            val = best.get(key)
            if _is_finite_number(val):
                parts.append(f"<li>{html.escape(_metric_label(key))}: {float(val):.3f}</li>")
        parts.append("</ul>")
        if not any(_is_finite_number(best.get(k)) for k in CONCLUSION_METRICS):
            n_taxa = best.get("n_taxa")
            n_reads = best.get("n_reads")
            extra = []
            if _is_finite_number(n_reads):
                extra.append(f"{int(n_reads)} reads")
            if _is_finite_number(n_taxa):
                extra.append(f"{int(n_taxa)} taxa")
            if extra:
                parts.append("<p>" + ", ".join(extra) + ".</p>")
    if ensemble and best:
        parts.append("<h4>SAMOVAR ensemble improvement</h4><ul>")
        any_metric = False
        for key in CONCLUSION_METRICS:
            ev = ensemble.get(key)
            bv = best.get(key)
            if not _is_finite_number(ev):
                continue
            any_metric = True
            pct = _improvement_pct(float(ev), float(bv)) if _is_finite_number(bv) else None
            if pct is None:
                parts.append(
                    f"<li>{html.escape(_metric_label(key))}: {float(ev):.3f}</li>"
                )
            else:
                sign = "+" if pct >= 0 else ""
                parts.append(
                    f"<li>{html.escape(_metric_label(key))}: {float(ev):.3f} "
                    f"({sign}{pct:.1f}% vs {html.escape(str(best['annotator']))})</li>"
                )
        if not any_metric:
            parts.append(
                "<li>Ground-truth read-quality metrics were not calculated for this run.</li>"
            )
        parts.append("</ul>")
    elif ensemble:
        parts.append("<h4>SAMOVAR ensemble</h4><ul>")
        for key in CONCLUSION_METRICS:
            val = ensemble.get(key)
            if _is_finite_number(val):
                parts.append(f"<li>{html.escape(_metric_label(key))}: {float(val):.3f}</li>")
        parts.append("</ul>")
    else:
        parts.append("<p>SAMOVAR ensemble scores were not present in this run.</p>")
    return "\n".join(parts)


def _hidden_parent_ids(dest: Path) -> List[str]:
    ids = []
    for path in dest.glob("*_mqc.json"):
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            continue
        parent = str(payload.get("parent_id") or "")
        if parent.count("_") >= 2 and parent not in ids:
            # samovar_raw_illumina has an extra token after the stage id
            base = parent.rsplit("_", 1)[0]
            if base in {spec["id"] for spec in REPORT_SECTION.values()}:
                ids.append(parent)
    return ids


def _write_multiqc_config(dest: Path, hidden_ids: Sequence[str]) -> Path:
    css_path = dest / "samovar_multiqc.css"
    css_rules = [
        "/* SAMOVAR: Dark2-like tool colours; YlGn heatmaps are set in plot JSON. */",
        ".mqc-module-section-first { border-top: 3px solid #1B9E77; }",
    ]
    for hid in hidden_ids:
        css_rules.append(
            f"body:not(.samovar-show-platforms) #mqc-module-section-{hid},"
            f"body:not(.samovar-show-platforms) a[href='#{hid}'] {{ display: none !important; }}"
        )
    css_path.write_text("\n".join(css_rules) + "\n", encoding="utf-8")
    order = ["samovar_run_options"]
    for stage in REPORT_STAGES:
        spec = REPORT_SECTION[stage]
        order.append(spec["id"])
        for hid in hidden_ids:
            if hid.startswith(spec["id"] + "_"):
                order.append(hid)
    order.append("samovar_correction")
    order.append("samovar_report_status")
    order.append("samovar_conclusion")
    lines = [
        f'title: "SAMOVAR"',
        f'subtitle: "Ensemble annotation report (v{PACKAGE_VERSION}). Wiki: https://github.com/ctlab/samovar/wiki"',
        "intro_text: SAMOVAR report",
        f'custom_css_files:',
        f'  - {json.dumps(str(css_path))}',
        "custom_content:",
        "  order:",
    ]
    for item in order:
        lines.append(f"    - {item}")
    cfg = dest / "multiqc_config.yaml"
    cfg.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return cfg


def _write_composition_plots(
    dest: Path,
    phase: str,
    tables: Dict[str, Any],
    metas: Dict[str, Any],
    *,
    parent_id: str,
    parent_name: str,
    parent_description: str,
    order: int,
) -> List[Path]:
    """Stacked composition for each profile, plus the full fraction table."""
    from samovar.abundance import n_sample_columns
    from samovar.profiles import (
        composition_color,
        composition_display,
        composition_fractions,
        composition_label,
    )

    written: List[Path] = []
    folder = dest / "composition" / phase
    for name, table in tables.items():
        info = dict(metas.get(name) or {})
        full = composition_fractions(table, info)
        slug = _profile_slug(str(name))
        stem = f"{order:02d}_{phase}_composition_{slug}"
        identity = str(info.get("identity") or name)
        method = info.get("method") or info.get("representation") or ""
        detail = (
            f"rank {info.get('rank', '')}; unit {info.get('unit', '')}; "
            f"basis {info.get('basis', '')}; normalization {info.get('normalization', '')}"
        )
        if method:
            detail += f"; method {method}"
        if info.get("database"):
            detail += f"; database {info.get('database')}"
        title = f"{parent_name} — {identity} composition"
        if full is None:
            payload = _normalize_mqc_json(
                {
                    "section_name": title,
                    "plot_type": "table",
                    "description": detail + ". Presence profiles have no quantitative composition.",
                    "data": {"0": {"profile": identity, "status": "presence"}},
                },
                parent_id=parent_id, parent_name=parent_name,
                parent_description=parent_description, stem=f"{stem}_table",
            )
            path = dest / f"{stem}_table_mqc.json"
            _emit_mqc(payload, path)
            written.append(path)
            continue
        columns = n_sample_columns(full)
        folder.mkdir(parents=True, exist_ok=True)
        full.to_csv(folder / f"{slug}.csv", index=False)
        shown = composition_display(full)
        labels = {str(tax): composition_label(str(tax)) for tax in shown.taxid.astype(str)}
        series: Dict[str, Dict[str, float]] = {}
        for column in columns:
            sample = column[2:]
            if float(full[column].sum()) <= 0:
                continue
            series[sample] = {
                labels[str(tax)]: round(float(value) * 100, 4)
                for tax, value in zip(shown.taxid.astype(str), shown[column])
                if float(value) > 0
            }
        if series:
            names: List[str] = []
            for sample_series in series.values():
                for label in sample_series:
                    if label not in names:
                        names.append(label)
            cats = {
                label: {"name": label, "color": composition_color(label.split(" (", 1)[0])}
                for label in names
            }
            payload = {
                "section_name": title,
                "description": detail + ". Bars are percent. Top 10 taxa plus Other; unclassified and unresolved stay separate. Full fractions are in the composition table.",
                "plot_type": "bargraph",
                "categories": cats,
                "pconfig": {
                    "title": title,
                    "xlab": "Sample",
                    "ylab": "Percent",
                    "ymin": 0,
                    "ymax": 100,
                    "stacking": "normal",
                    "cpswitch": False,
                    "sort_samples": False,
                },
                "data": series,
            }
            payload = _normalize_mqc_json(
                payload, parent_id=parent_id, parent_name=parent_name,
                parent_description=parent_description, stem=f"{stem}_bars",
            )
            path = dest / f"{stem}_bars_mqc.json"
            _emit_mqc(payload, path)
            written.append(path)
        rows = {}
        for index, (_, row) in enumerate(full.iterrows()):
            rows[str(index)] = {
                "taxid": str(row.taxid),
                "profile": identity,
                "tool": str(info.get("tool") or ""),
                "run_name": str(info.get("run_name") or ""),
                "database": str(info.get("database") or ""),
                **{column[2:]: round(float(row[column]), 6) for column in columns},
            }
        table_payload = _normalize_mqc_json(
            {
                "section_name": f"{title} fractions",
                "description": detail + ". Every taxon, not the top-10 display.",
                "plot_type": "table",
                "data": rows,
            },
            parent_id=parent_id, parent_name=parent_name,
            parent_description=parent_description, stem=f"{stem}_fractions",
        )
        path = dest / f"{stem}_fractions_mqc.json"
        _emit_mqc(table_payload, path)
        written.append(path)
    return written


def _write_alpha_tables(
    dest: Path,
    phase: str,
    tables: Dict[str, Any],
    metas: Dict[str, Any],
    *,
    parent_id: str,
    parent_name: str,
    parent_description: str,
    order: int,
) -> List[Path]:
    """Per-sample richness and Shannon for each saved profile."""
    import pandas as pd

    from samovar.profiles import alpha_metrics

    written: List[Path] = []
    folder = dest / "alpha" / phase
    for name, table in tables.items():
        info = dict(metas.get(name) or {})
        metrics = alpha_metrics(table, info)
        slug = _profile_slug(str(name))
        stem = f"{order:02d}_{phase}_alpha_{slug}"
        identity = str(info.get("identity") or name)
        detail = (
            f"rank {info.get('rank', '')}; unit {info.get('unit', '')}; "
            f"basis {info.get('basis', '')}; normalization {info.get('normalization', '')}"
        )
        if info.get("method") or info.get("representation"):
            detail += f"; method {info.get('method') or info.get('representation')}"
        if info.get("database"):
            detail += f"; database {info.get('database')}"
        title = f"{parent_name} — {identity} alpha diversity"
        formula = (
            " Observed richness counts biological taxa with positive mass. "
            "Shannon is nats (natural log) on those taxa only. "
            "Taxid 0 and unresolved taxa are separate shares, not taxa. "
            "No rarefaction, pseudocount, or group test."
        )
        if metrics is None:
            payload = _normalize_mqc_json(
                {
                    "section_name": title,
                    "plot_type": "table",
                    "description": detail + ". Presence profiles have no abundance alpha diversity.",
                    "data": {"0": {"profile": identity, "status": "presence"}},
                },
                parent_id=parent_id, parent_name=parent_name,
                parent_description=parent_description, stem=f"{stem}_table",
            )
            path = dest / f"{stem}_table_mqc.json"
            _emit_mqc(payload, path)
            written.append(path)
            continue
        folder.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(metrics).to_csv(folder / f"{slug}.csv", index=False)
        rows = {}
        for index, row in enumerate(metrics):
            rows[str(index)] = {
                "sample": row["sample"],
                "profile": identity,
                "tool": str(info.get("tool") or ""),
                "run_name": str(info.get("run_name") or ""),
                "database": str(info.get("database") or ""),
                "rank": str(info.get("rank") or ""),
                "basis": str(info.get("basis") or ""),
                "normalization": str(info.get("normalization") or ""),
                "richness": row["richness"],
                "shannon": round(float(row["shannon"]), 6),
                "unclassified": round(float(row["unclassified"]), 6) if row["unclassified"] is not None else None,
                "unresolved": round(float(row["unresolved"]), 6),
            }
        payload = _normalize_mqc_json(
            {
                "section_name": title,
                "description": detail + "." + formula,
                "plot_type": "table",
                "data": rows,
            },
            parent_id=parent_id, parent_name=parent_name,
            parent_description=parent_description, stem=f"{stem}_table",
        )
        path = dest / f"{stem}_table_mqc.json"
        _emit_mqc(payload, path)
        written.append(path)
    return written


def _write_beta_plots(
    dest: Path,
    phase: str,
    tables: Dict[str, Any],
    metas: Dict[str, Any],
    *,
    parent_id: str,
    parent_name: str,
    parent_description: str,
    order: int,
    config: Optional[Dict[str, Any]] = None,
) -> List[Path]:
    """Distance matrix and ordinary PCoA for each saved profile."""
    import pandas as pd

    from samovar.profiles import beta_diversity

    written: List[Path] = []
    folder = dest / "beta" / phase
    scored = []
    for name, table in tables.items():
        info = dict(metas.get(name) or {})
        result = beta_diversity(table, info)
        slug = _profile_slug(str(name))
        stem = f"{order:02d}_{phase}_beta_{slug}"
        identity = str(info.get("identity") or name)
        result["profile"] = identity
        result["tool"] = str(info.get("tool") or "")
        result["run_name"] = str(info.get("run_name") or "")
        result["database"] = str(info.get("database") or "")
        result["method"] = str(info.get("method") or info.get("representation") or "")
        scored.append((identity, info, result))
        folder.mkdir(parents=True, exist_ok=True)
        (folder / f"{slug}.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        if result["matrix"] is not None:
            pd.DataFrame(
                result["matrix"], index=result["sample_ids"], columns=result["sample_ids"]
            ).to_csv(folder / f"{slug}.csv")
        if result["coordinates"]:
            pd.DataFrame(result["coordinates"], index=result["sample_ids"]).to_csv(
                folder / f"{slug}_coordinates.csv"
            )
        detail = (
            f"rank {result['rank']}; unit {result['unit']}; basis {result['basis']}; "
            f"normalization {result['normalization']}; metric {result['metric']}; "
            f"preprocessing {result['preprocessing']}"
        )
        if result["method"]:
            detail += f"; method {result['method']}"
        variance = ", ".join(
            f"PC{index} {100 * share:.1f}%"
            for index, share in enumerate(result["explained_variance"], start=1)
        )
        if variance:
            detail += f". Explained variance: {variance}"
        if result["negative_eigenvalues"]:
            shown = ", ".join(f"{value:.6g}" for value in result["negative_eigenvalues"])
            detail += (
                f". Negative eigenvalues ({shown}) are not axes and are not replaced with zero. "
                "Bray–Curtis can be non-Euclidean; the map is then a projection."
            )
        title = f"{parent_name} — {identity} beta diversity"
        payload = _normalize_mqc_json(
            {
                "section_name": f"{title} summary",
                "plot_type": "table",
                "description": detail + (f". {result['status']}." if result["status"] else "."),
                "data": {"0": {
                    "profile": identity,
                    "tool": result["tool"],
                    "run_name": result["run_name"],
                    "database": result["database"],
                    "metric": result["metric"],
                    "status": result["status"] or "ok",
                    "sample_ids": ", ".join(result["sample_ids"]),
                    "omitted_sample_ids": ", ".join(result["omitted_sample_ids"]),
                    "explained_variance": variance,
                    "negative_eigenvalues": ", ".join(f"{value:.6g}" for value in result["negative_eigenvalues"]),
                }},
            },
            parent_id=parent_id, parent_name=parent_name,
            parent_description=parent_description, stem=f"{stem}_summary",
        )
        path = dest / f"{stem}_summary_mqc.json"
        _emit_mqc(payload, path)
        written.append(path)
        if result["status"] in {None, "one positive eigenvalue"} and result["matrix"] is not None:
            frame = pd.DataFrame(
                result["matrix"], index=result["sample_ids"], columns=result["sample_ids"]
            )
            path = dest / f"{stem}_heatmap_mqc.json"
            write_heatmap_mqc(
                frame, path,
                section_name=title,
                description=detail + ". Distances use the full profile."
                + (f" {result['status']}." if result["status"] else ""),
                xlab="Sample", ylab="Sample",
                parent_id=parent_id, parent_name=parent_name,
            )
            written.append(path)
            if len(result["explained_variance"]) >= 2:
                points = pd.DataFrame({
                    "sample": result["sample_ids"],
                    "x": result["coordinates"]["PC1"],
                    "y": result["coordinates"]["PC2"],
                })
                path = dest / f"{stem}_pcoa_mqc.json"
                write_scatter_mqc(
                    points, path,
                    section_name=f"{title} PCoA",
                    description=detail,
                    xlab="PC1", ylab="PC2", x="x", y="y", label="sample",
                    parent_id=parent_id, parent_name=parent_name,
                )
                written.append(path)
    written.extend(_write_grouped_beta(
        dest, phase, tables, metas, folder,
        parent_id=parent_id, parent_name=parent_name,
        parent_description=parent_description, order=order,
    ))
    written.extend(_write_concordance(
        dest, phase, scored, folder,
        parent_id=parent_id, parent_name=parent_name,
        parent_description=parent_description, order=order, config=config,
    ))
    return written


def _write_grouped_beta(
    dest, phase, tables, metas, folder, *,
    parent_id, parent_name, parent_description, order,
):
    """One PCoA for compatible profiles. Colour is the profile, not a metadata group."""
    import pandas as pd

    from samovar.profiles import grouped_beta

    written = []
    grouped = grouped_beta(tables, metas)
    spaces = grouped["spaces"] or [{
        "profiles": [],
        "excluded_profiles": grouped["excluded_profiles"],
        "omitted_samples": [],
        "points": [],
        "rank": "",
        "basis": "",
        "normalization": "",
        "taxonomy": "",
        "metric": "bray_curtis",
        "preprocessing": "",
        "matrix": None,
        "explained_variance": [],
        "negative_eigenvalues": [],
        "status": "no compatible abundance profiles",
        "eigenvalues": [],
        "coordinates": {},
    }]
    for index, space in enumerate(spaces):
        slug = "grouped" if len(spaces) == 1 else f"grouped_{index}"
        stem = f"{order:02d}_{phase}_beta_{slug}"
        names = ", ".join(space["profiles"]) or "none"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / f"{slug}.json").write_text(json.dumps(space, indent=2) + "\n", encoding="utf-8")
        if space["points"]:
            pd.DataFrame(space["points"]).to_csv(folder / f"{slug}_coordinates.csv", index=False)
        title = f"{parent_name} — grouped beta PCoA ({names})"
        variance = ", ".join(
            f"PC{number} {100 * share:.1f}%"
            for number, share in enumerate(space["explained_variance"], start=1)
        )
        detail = (
            f"rank {space['rank']}; basis {space['basis']}; normalization {space['normalization']}; "
            f"metric {space['metric']}. {space['preprocessing']}"
        )
        if variance:
            detail += f" Explained variance: {variance}."
        if space["negative_eigenvalues"]:
            shown = ", ".join(f"{value:.6g}" for value in space["negative_eigenvalues"])
            detail += f" Negative eigenvalues ({shown}) are not axes and are not replaced with zero."
        if space["status"]:
            detail += f" {space['status']}."
        rows = {}
        for point in space["points"]:
            rows[str(len(rows))] = {
                "sample": point["sample"],
                "profile": point["profile"],
                "tool": point.get("tool", ""),
                "run_name": point.get("run_name", ""),
                "database": point.get("database", ""),
                "status": space["status"] or "ok",
                **{axis: round(float(point[axis]), 6) for axis in ("PC1", "PC2") if axis in point},
            }
        for omitted in space["omitted_samples"]:
            rows[str(len(rows))] = {
                "sample": omitted["sample"],
                "profile": omitted["profile"],
                "tool": "",
                "run_name": "",
                "database": "",
                "status": omitted["reason"],
            }
        for excluded in space["excluded_profiles"]:
            rows[str(len(rows))] = {
                "sample": "",
                "profile": excluded["profile"],
                "tool": "",
                "run_name": "",
                "database": "",
                "status": excluded["reason"],
            }
        payload = _normalize_mqc_json(
            {
                "section_name": f"{title} summary",
                "plot_type": "table",
                "description": detail,
                "data": rows or {"0": {"profile": names, "status": space["status"] or "ok"}},
            },
            parent_id=parent_id, parent_name=parent_name,
            parent_description=parent_description, stem=f"{stem}_summary",
        )
        path = dest / f"{stem}_summary_mqc.json"
        _emit_mqc(payload, path)
        written.append(path)
        if space["status"] is None and "PC2" in space["coordinates"]:
            from samovar.profiles import composition_color
            series = {}
            for point in space["points"]:
                series[f"{len(series) + 1}: {point['sample']} | {point['profile']}"] = {
                    "x": point["PC1"],
                    "y": point["PC2"],
                    "group": point["profile"],
                    "color": composition_color(point["profile"]),
                    "name": " | ".join(
                        part for part in (point["sample"], point.get("tool", ""), point.get("run_name", ""), point.get("database", "")) if part
                    ),
                }
            payload = _normalize_mqc_json(
                {
                    "section_name": title,
                    "plot_type": "scatter",
                    "description": detail + " Colour is the profile.",
                    "pconfig": {
                        "title": title,
                        "xlab": "PC1",
                        "ylab": "PC2",
                    },
                    "data": series,
                },
                parent_id=parent_id, parent_name=parent_name,
                parent_description=parent_description, stem=f"{stem}_pcoa",
            )
            path = dest / f"{stem}_pcoa_mqc.json"
            _emit_mqc(payload, path)
            written.append(path)
    return written


def _write_concordance(
    dest, phase, scored, folder, *,
    parent_id, parent_name, parent_description, order, config=None,
):
    """Pairwise concordance for one stage. The scorer name comes from config."""
    import pandas as pd

    from samovar.concordance import score_concordance

    cfg = dict(config or {})
    names = [name for name, _, _ in scored]
    pairs = []
    for left in range(len(scored)):
        for right in range(left + 1, len(scored)):
            left_name, left_info, left_result = scored[left]
            right_name, right_info, right_result = scored[right]
            row = {
                "profile_a": left_name,
                "profile_b": right_name,
                "tool": " ".join(part for part in (str(left_info.get("tool") or ""), str(right_info.get("tool") or "")) if part),
                "run_name": " ".join(part for part in (str(left_info.get("run_name") or ""), str(right_info.get("run_name") or "")) if part),
                "database": " ".join(part for part in (str(left_info.get("database") or ""), str(right_info.get("database") or "")) if part),
                "stage": phase,
            }
            same = all(
                left_result.get(field) == right_result.get(field)
                for field in ("metric", "taxonomy", "rank", "basis", "normalization")
            )
            if not same or not left_result.get("matrix") or not right_result.get("matrix"):
                row.update(method=str(cfg.get("concordance") or "mantel"), statistic=None, pvalue=None,
                           status="incompatible profiles" if not same else "no distance matrix",
                           reason="taxonomy, rank, basis, normalization, or metric differ" if not same else "a profile has no distance matrix",
                           n_samples=0, omitted_samples="")
                pairs.append(row)
                continue
            left_frame = pd.DataFrame(left_result["matrix"], index=left_result["sample_ids"], columns=left_result["sample_ids"])
            right_frame = pd.DataFrame(right_result["matrix"], index=right_result["sample_ids"], columns=right_result["sample_ids"])
            context = {field: left_result[field] for field in ("metric", "taxonomy", "rank", "basis", "normalization")}
            scored_pair = score_concordance(left_frame, right_frame, {
                **cfg, **context, "stage": phase,
                "profile_a": {"identity": left_name, **left_info},
                "profile_b": {"identity": right_name, **right_info},
            })
            row.update(scored_pair)
            row["omitted_samples"] = ", ".join(scored_pair.get("omitted_samples") or [])
            pairs.append(row)
    folder.mkdir(parents=True, exist_ok=True)
    payload = {"scorer": str(cfg.get("concordance") or "mantel"), "stage": phase, "pairs": pairs}
    (folder / "concordance.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    stem = f"{order:02d}_{phase}_beta_concordance"
    title = f"{parent_name} — beta concordance"
    detail = (
        f"Scorer {payload['scorer']}. P-values are raw, one per annotator pair, "
        "and are not adjusted for the number of pairs. "
        "Shared samples only; a sample missing from one profile is omitted, not filled with zeros."
    )
    rows = {}
    for pair in pairs:
        rows[str(len(rows))] = {
            "profile": f"{pair['profile_a']} {pair['profile_b']}",
            "tool": pair.get("tool") or "",
            "run_name": pair.get("run_name") or "",
            "database": pair.get("database") or "",
            "method": pair.get("method") or "",
            "statistic": None if pair.get("statistic") is None else round(float(pair["statistic"]), 6),
            "pvalue": None if pair.get("pvalue") is None else round(float(pair["pvalue"]), 6),
            "n_samples": pair.get("n_samples") or 0,
            "seed": pair.get("seed"),
            "permutations": pair.get("permutations"),
            "status": pair.get("status") or "ok",
            "omitted_samples": pair.get("omitted_samples") or "",
            "pvalue_policy": "raw, not adjusted across pairs",
        }
    if not rows:
        rows = {"0": {"profile": "", "status": "fewer than two profiles", "method": payload["scorer"]}}
    written = []
    table = _normalize_mqc_json(
        {
            "section_name": f"{title} table",
            "plot_type": "table",
            "description": detail,
            "data": rows,
        },
        parent_id=parent_id, parent_name=parent_name,
        parent_description=parent_description, stem=f"{stem}_table",
    )
    path = dest / f"{stem}_table_mqc.json"
    _emit_mqc(table, path)
    written.append(path)
    labels = list(dict.fromkeys([*names, *[pair["profile_b"] for pair in pairs]]))
    grid = pd.DataFrame(index=labels, columns=labels, dtype=float)
    for pair in pairs:
        if pair.get("statistic") is None:
            continue
        grid.loc[pair["profile_a"], pair["profile_b"]] = float(pair["statistic"])
        grid.loc[pair["profile_b"], pair["profile_a"]] = float(pair["statistic"])
    if grid.notna().any().any():
        path = dest / f"{stem}_heatmap_mqc.json"
        write_heatmap_mqc(
            grid,
            path,
            section_name=title,
            description=detail,
            xlab="Profile", ylab="Profile",
            parent_id=parent_id, parent_name=parent_name,
            min_value=min(-1.0, float(grid.min().min())),
            max_value=max(1.0, float(grid.max().max())),
        )
        written.append(path)
    return written


def _csv_cell(value: Any) -> Any:
    return "" if value is None else value


_UNIT_METRICS = {
    "accuracy", "precision", "recall", "precision_macro", "recall_macro",
    "precision_micro", "recall_micro", "f1", "f1_micro", "f1_macro", "f1_weighted",
    "jaccard", "bray_curtis", "legacy_closed_set_f1_accuracy",
}
_METRIC_LABELS = {
    "accuracy": "Accuracy",
    "precision": "Precision",
    "recall": "Recall",
    "precision_macro": "Precision (macro)",
    "recall_macro": "Recall (macro)",
    "precision_micro": "Precision (micro)",
    "recall_micro": "Recall (micro)",
    "f1": "F1",
    "f1_micro": "F1 (micro)",
    "f1_macro": "F1 (macro)",
    "f1_weighted": "F1 (weighted)",
    "jaccard": "Jaccard",
    "bray_curtis": "Bray–Curtis similarity",
    "l1_norm": "L1 distance",
    "r2": "R²",
    "tp": "True positives",
    "fp": "False positives",
    "fn": "False negatives",
    "n_reads": "Reads",
    "n_sampled": "Sampled reads",
    "n_taxa": "Taxa",
    "n_files": "Files",
    "elapsed_s": "Seconds",
    "max_rss_mb": "Peak memory (MB)",
    "stage_elapsed_s": "Stage time (seconds)",
    "richness": "Richness",
    "shannon": "Shannon diversity",
    "legacy_closed_set_f1_accuracy": "Closed-set F1",
}
_FAMILY_TITLES = {
    "benchmark": "Read-level scores",
    "profilers": "Profile scores",
    "runtime": "Runtime",
    "alpha": "Alpha diversity",
    "beta": "Beta diversity",
    "composition": "Composition",
}
_BAR_COLORS = ("#4C78A8", "#F58518", "#54A24B", "#E45756", "#72B7B2", "#B279A2", "#FF9DA6", "#9D755D")


def _metric_label(metric: str) -> str:
    return _METRIC_LABELS.get(metric, metric.replace("_", " "))


def _family_title(family: str) -> str:
    return _FAMILY_TITLES.get(family, family.replace("_", " "))


def _requested(settings: Mapping[str, Any], name: str) -> bool:
    """True when a config layer named this section. The implicit default does not."""
    explicit = settings.get("explicit")
    return bool(explicit) and name in explicit


def _enough_samples(tables: Mapping[str, Any]) -> bool:
    for table in tables.values():
        columns = [column for column in getattr(table, "columns", []) if str(column).startswith("N_")]
        if len(columns) >= 2:
            return True
    return False


def _chart_category(row: Mapping[str, Any], keys: Sequence[str]) -> str:
    parts = [str(row.get(key) or "").strip() for key in keys]
    return " · ".join(part for part in parts if part) or "result"


def _varying_keys(rows: Sequence[Mapping[str, Any]]) -> List[str]:
    keys = ("run_name", "phase", "sample_id", "rank")
    varying = []
    for key in keys:
        values = {str(row.get(key) or "").strip() for row in rows}
        values.discard("")
        if len(values) > 1:
            varying.append(key)
    if varying:
        return varying
    for key in keys:
        if any(str(row.get(key) or "").strip() for row in rows):
            return [key]
    return ["run_name"]


def _score_axis(metric: str, values: Sequence[Optional[float]]) -> str:
    if metric in {"elapsed_s", "stage_elapsed_s"}:
        return "seconds"
    if metric == "max_rss_mb":
        return "memory"
    if metric in _UNIT_METRICS:
        return "unit"
    finite = [value for value in values if value is not None]
    if finite and all(0 <= value <= 1 for value in finite):
        return "unit"
    return "metric:" + metric


def _axis_copy(axis: str, family: str) -> tuple:
    title = _family_title(family)
    if axis == "unit":
        return (
            f"{title}: scores from 0 to 1",
            "Each bar is the mean across repeats. The whisker is the saved 95% interval. "
            "One repeat has a bar and no whisker. Tools are side by side.",
            "Score",
            1.0,
        )
    if axis == "seconds":
        return (
            f"{title}: time",
            "Each bar is the mean wall-clock seconds. The whisker runs from the lowest to the highest sample.",
            "Seconds",
            None,
        )
    if axis == "memory":
        return (
            f"{title}: peak memory",
            "Each bar is the mean peak RSS in megabytes. The whisker runs from the lowest to the highest sample.",
            "MB",
            None,
        )
    metric = axis.split(":", 1)[-1]
    return (
        f"{title}: {_metric_label(metric)}",
        "Each bar is the mean across repeats. The whisker is the saved 95% interval when more than one repeat is finite.",
        _metric_label(metric),
        None,
    )


def _errorbar_svg(items: Sequence[tuple], ylabel: str, ymax: Optional[float]) -> str:
    """One grouped bar chart. ``items`` are (category, series, mean, low, high)."""
    categories: List[str] = []
    series: List[str] = []
    for category, name, *_rest in items:
        if category not in categories:
            categories.append(category)
        if name not in series:
            series.append(name)
    highs = [high if high is not None else mean for _c, _n, mean, _low, high in items if mean is not None]
    top = ymax if ymax is not None else (max(highs) * 1.15 if highs else 1.0)
    if top <= 0:
        top = 1.0
    bar, gap, group = 16, 4, 18
    group_width = max(len(series), 1) * (bar + gap) + group
    left, right, head, foot = 48, 12, 28, 72
    width = left + right + group_width * max(len(categories), 1)
    height = head + 180 + foot
    plot_h = 180

    def y_of(value: float) -> float:
        return head + plot_h - (max(0.0, value) / top) * plot_h

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'role="img" aria-label="{html.escape(ylabel)}">',
        f'<text x="{left}" y="16" font-size="12">{html.escape(ylabel)}</text>',
    ]
    for index, name in enumerate(series):
        color = _BAR_COLORS[index % len(_BAR_COLORS)]
        x = left + index * 86
        parts.append(
            f'<rect x="{x}" y="{height - 18}" width="12" height="12" fill="{color}"/>'
            f'<text x="{x + 16}" y="{height - 8}" font-size="11">{html.escape(name)}</text>'
        )
    lookup = {(category, name): (mean, low, high) for category, name, mean, low, high in items}
    for cat_index, category in enumerate(categories):
        origin = left + cat_index * group_width
        parts.append(
            f'<text x="{origin}" y="{head + plot_h + 16}" font-size="11">{html.escape(category)}</text>'
        )
        for ser_index, name in enumerate(series):
            mean, low, high = lookup.get((category, name), (None, None, None))
            if mean is None:
                continue
            x = origin + ser_index * (bar + gap)
            y = y_of(mean)
            color = _BAR_COLORS[ser_index % len(_BAR_COLORS)]
            parts.append(
                f'<rect x="{x}" y="{y:.1f}" width="{bar}" height="{max(0.0, head + plot_h - y):.1f}" fill="{color}"/>'
            )
            if low is not None and high is not None and high > low:
                mid = x + bar / 2
                parts.append(
                    f'<line x1="{mid}" y1="{y_of(low):.1f}" x2="{mid}" y2="{y_of(high):.1f}" stroke="#222" stroke-width="1.2"/>'
                    f'<line x1="{mid - 4}" y1="{y_of(low):.1f}" x2="{mid + 4}" y2="{y_of(low):.1f}" stroke="#222"/>'
                    f'<line x1="{mid - 4}" y1="{y_of(high):.1f}" x2="{mid + 4}" y2="{y_of(high):.1f}" stroke="#222"/>'
                )
    parts.append("</svg>")
    return "".join(parts)


def _write_errorbar_chart(
    dest: Path,
    stem: str,
    *,
    section_name: str,
    description: str,
    ylabel: str,
    items: Sequence[tuple],
    ymax: Optional[float],
    parent_id: str = "samovar_plots",
    parent_name: str = "Repeat summary",
) -> None:
    if not items:
        return
    body = "<p>" + html.escape(description) + "</p>\n" + _errorbar_svg(items, ylabel, ymax) + "\n"
    (dest / f"{stem}_mqc.html").write_text(
        _html_comment({
            "id": f"samovar_plots_{stem}",
            "section_name": section_name,
            "description": description,
            "parent_id": parent_id,
            "parent_name": parent_name,
            "plot_type": "html",
        })
        + body,
        encoding="utf-8",
    )


def _write_runtime_section(root: Path, dest: Path, settings: Mapping[str, Any]) -> None:
    """Box plots of per-sample seconds and peak RSS, plus means and stage wall clocks."""
    import csv

    from samovar.multiqc_report import _matches
    from samovar.runtime import load_sample_runtimes, load_stage_runtimes, mean_per_run

    phases = settings["stages"]
    annotators = settings["annotators"]
    samples = [
        row for row in load_sample_runtimes(root)
        if row["phase"] in phases
        and (annotators == "all" or _matches(str(row["run_name"]), annotators))
    ]
    stages = [
        row for row in load_stage_runtimes(root)
        if phases >= {"initial", "regenerated", "reprofiled"}
        or any(token in row["stage"] for token in phases)
    ]
    if not samples and not stages:
        return
    folder = dest / "runtime"
    folder.mkdir(parents=True, exist_ok=True)
    sample_fields = ["phase", "run_name", "rule", "sample", "elapsed_s", "max_rss_mb"]
    with (folder / "samples.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=sample_fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows({key: _csv_cell(row.get(key)) for key in sample_fields} for row in samples)
    with (folder / "stages.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["stage", "elapsed_s"])
        writer.writeheader()
        writer.writerows(stages)
    means = mean_per_run(samples)
    mean_fields = ["phase", "run_name", "n", "mean_elapsed_s", "mean_max_rss_mb"]
    with (folder / "means.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=mean_fields)
        writer.writeheader()
        writer.writerows({key: _csv_cell(row.get(key)) for key in mean_fields} for row in means)
    if samples:
        def _range_items(field: str) -> List[tuple]:
            grouped: Dict[str, List[float]] = {}
            for row in samples:
                value = row.get(field)
                if value is None:
                    continue
                grouped.setdefault(f"{row['phase']}: {row['run_name']}", []).append(float(value))
            items = []
            for label, values in grouped.items():
                items.append((label, "Samples", sum(values) / len(values), min(values), max(values)))
            return items

        _write_errorbar_chart(
            dest, "runtime_time",
            section_name="Time per sample",
            description=(
                "Each bar is the mean wall-clock seconds of that tool. "
                "The whisker runs from the fastest sample to the slowest. "
                "Tools sit side by side. A tool that did not run is absent, not zero. "
                "Bracken includes the Kraken2 classification it depends on."
            ),
            ylabel="Seconds",
            items=_range_items("elapsed_s"),
            ymax=None,
            parent_id="samovar_runtime",
            parent_name="Runtime",
        )
        _write_errorbar_chart(
            dest, "runtime_memory",
            section_name="Peak memory per sample",
            description=(
                "Each bar is the mean peak RSS in megabytes. "
                "The whisker runs from the lowest sample to the highest. "
                "Tools sit side by side. A missing measurement is absent, not zero. "
                "Bracken includes the Kraken2 classification it depends on."
            ),
            ylabel="MB",
            items=_range_items("max_rss_mb"),
            ymax=None,
            parent_id="samovar_runtime",
            parent_name="Runtime",
        )
    rows: Dict[str, Dict[str, Any]] = {}
    for row in means:
        rss = row.get("mean_max_rss_mb")
        rows[str(len(rows))] = {
            "kind": "per_sample_mean",
            "stage": row["phase"],
            "name": row["run_name"],
            "n": row["n"],
            "elapsed_s": round(row["mean_elapsed_s"], 6),
            "max_rss_mb": "" if rss is None else round(rss, 6),
        }
    for row in stages:
        rows[str(len(rows))] = {
            "kind": "absolute",
            "stage": row["stage"],
            "name": row["stage"],
            "n": "",
            "elapsed_s": round(row["elapsed_s"], 6),
            "max_rss_mb": "",
        }
    if rows:
        payload = {
            "id": "samovar_runtime_table",
            "section_name": "Runtime summary",
            "description": (
                "per_sample_mean is the average sample elapsed and, when the benchmark "
                "recorded it, the average peak RSS in MB. absolute is the stage wall clock "
                "and has no peak memory."
            ),
            "plot_type": "table",
            "pconfig": {"id": "samovar_runtime_summary", "title": "Runtime", "col1_header": "Row"},
            "data": rows,
        }
        _emit_mqc(payload, dest / "runtime_summary_mqc.json")


_RUNTIME_METRICS = {"elapsed_s", "max_rss_mb", "stage_elapsed_s"}
_PHASES = ("initial", "regenerated", "reprofiled")


def _csv_dicts(path: Path) -> List[dict]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _optional_float(value: Any) -> Optional[float]:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number or abs(number) == float("inf"):
        return None
    return number


def _row_phase(row: Mapping[str, Any]) -> str:
    phase = str(row.get("phase") or "")
    if phase:
        return phase
    reason = str(row.get("reason") or "")
    for name in ("reprofiled", "regenerated", "initial"):
        if name in reason:
            return name
    return ""


def _selected_row(row: Mapping[str, Any], stages: set, annotators: Any) -> bool:
    phase = _row_phase(row)
    if phase and phase not in stages:
        return False
    if not phase and stages != set(_PHASES):
        return False
    name = str(row.get("run_name") or "")
    if annotators != "all" and name and name not in set(annotators):
        return False
    return True


def _repeat_state(row: Mapping[str, Any]) -> str:
    stages = row.get("stages") or {}
    pipeline = stages.get("pipeline") or ""
    if pipeline == "succeeded":
        return "succeeded"
    if pipeline == "failed" or stages.get("generate") in {"error", "failed"} or row.get("error"):
        return "failed"
    return pipeline or str(row.get("state") or "planned")


def _comparison_name(row: Mapping[str, Any]) -> str:
    return " | ".join(
        str(row.get(key) or "-")
        for key in ("sample_id", "phase", "run_name", "rank", "metric", "taxon", "truth_source")
    )


def _numeric_table(rows: Sequence[Mapping[str, Any]]) -> List[dict]:
    numeric = ("n_expected", "n_success", "n_valid", "mean", "sd", "ci_low", "ci_high")
    table = []
    for row in rows:
        item = {"comparison": _comparison_name(row)}
        for key in numeric:
            number = _optional_float(row.get(key))
            if number is not None:
                item[key] = number
        table.append(item)
    return table


def _profile_frames(rows: Sequence[Mapping[str, Any]]):
    import pandas as pd

    groups: Dict[tuple, List[Mapping[str, Any]]] = {}
    for row in rows:
        if row.get("kind") != "abundance":
            continue
        key = tuple(
            str(row.get(name) or "")
            for name in (
                "repeat_id", "phase", "run_name", "kind", "taxonomy", "rank",
                "unit", "basis", "normalization",
            )
        )
        groups.setdefault(key, []).append(row)
    for key, items in groups.items():
        taxa = sorted({str(item.get("taxon") or "") for item in items})
        samples = sorted({str(item.get("sample_id") or "") for item in items})
        lookup = {
            (str(item.get("taxon") or ""), str(item.get("sample_id") or "")): item.get("value")
            for item in items
        }
        frame = {"taxid": taxa}
        for sample in samples:
            frame[f"N_{sample}"] = [
                _optional_float(lookup.get((tax, sample))) or 0 for tax in taxa
            ]
        info = dict(
            kind=key[3], taxonomy=key[4], rank=key[5], unit=key[6],
            basis=key[7], normalization=key[8],
        )
        yield key, pd.DataFrame(frame), info


def bundle_package_report(root: Path, settings: Dict[str, Any]) -> Path:
    """Stage the package summary from saved long tables. Children are not rebuilt."""
    import pandas as pd

    from samovar.multiqc_report import apply_selection, missing_sections, settings_document
    from samovar.profiles import (
        alpha_metrics,
        beta_diversity,
        composition_color,
        composition_display,
        composition_fractions,
        composition_label,
    )
    from samovar.repeats import load_manifest, statistics_rows

    dest = root / "summary" / "multiqc_samovar"
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True, exist_ok=True)
    manifest = load_manifest(root) or {}
    enabled = set(settings["sections"])
    stages = set(settings["stages"])
    annotators = settings["annotators"]
    repeats = list(manifest.get("repeats") or [])
    status_path = root / "summary" / "status.json"
    status = json.loads(status_path.read_text(encoding="utf-8")) if status_path.is_file() else {}
    n_expected = len(repeats)
    n_success = sum(1 for row in repeats if _repeat_state(row) == "succeeded")
    if status.get("status"):
        headline = str(status["status"])
    elif n_success == 0:
        headline = "no data"
    elif n_success < n_expected:
        headline = "incomplete"
    else:
        headline = "complete"
    stats = [row for row in _csv_dicts(root / "summary" / "statistics.csv") if _selected_row(row, stages, annotators)]
    profiles = [row for row in _csv_dicts(root / "summary" / "profiles_long.csv") if _selected_row(row, stages, annotators)]
    results = [row for row in _csv_dicts(root / "summary" / "results_long.csv") if _selected_row(row, stages, annotators)]
    base_seed = int(manifest.get("base_seed") or 0)
    input_kind = str((manifest.get("input") or {}).get("kind") or "")
    fixed = any(row.get("abundance") or row.get("generator_namespace") == "reads" for row in repeats)

    lines = [
        f"<p>Package status: <strong>{html.escape(headline)}</strong>. "
        "This summary reads the saved long tables and does not rerun the children.</p>",
        "<table><thead><tr><th>Repeat</th><th>State</th><th>Seed</th><th>Error</th><th>Report</th></tr></thead><tbody>",
    ]
    for row in repeats:
        state = _repeat_state(row)
        repeat_id = str(row.get("repeat_id") or "")
        link = f"../../{row.get('out_dir')}/multiqc/SAMOVAR_multiqc_report.html"
        lines.append(
            "<tr><td>" + html.escape(repeat_id) + "</td><td>" + html.escape(state)
            + "</td><td>" + html.escape(str(row.get("seed") or ""))
            + "</td><td>" + html.escape(str(row.get("error") or ""))
            + "</td><td><a href=\"" + html.escape(link) + "\">individual report</a></td></tr>"
        )
    lines.append("</tbody></table>")
    lines.append(
        "<p>Raw tables: <a href=\"../statistics.csv\">statistics.csv</a>, "
        "<a href=\"../profiles_long.csv\">profiles_long.csv</a>, "
        "<a href=\"../results_long.csv\">results_long.csv</a>.</p>"
    )
    (dest / "status_repeats_mqc.html").write_text(
        _html_comment({
            "id": "samovar_repeat_status",
            "section_name": "Repeat status",
            "description": "Planned, successful and failed repeats. Incomplete and no-data stay visible.",
            "plot_type": "html",
        })
        + "\n".join(lines) + "\n",
        encoding="utf-8",
    )
    if stats:
        write_table_mqc(
            _numeric_table(stats),
            dest / "status_comparisons_mqc.json",
            section_name="Repeat comparisons",
            description=(
                "n_valid counts finite repeat values. n_valid=1 has a mean and no SD or CI. "
                "The same sample name in another tool or rank is a different row."
            ),
            col1_header="Comparison",
            id_field="comparison",
            numeric_fields=("n_expected", "n_success", "n_valid", "mean", "sd", "ci_low", "ci_high"),
        )

    def _points(family: str, metric_rows: Sequence[Mapping[str, Any]], observations: Sequence[Mapping[str, Any]]) -> None:
        del observations
        finite = [row for row in metric_rows if _optional_float(row.get("mean")) is not None and row.get("metric")]
        if not finite:
            return
        keys = _varying_keys(finite)
        by_axis: Dict[str, List[tuple]] = {}
        for row in finite:
            metric = str(row["metric"])
            mean, low, high = (_optional_float(row.get(name)) for name in ("mean", "ci_low", "ci_high"))
            if mean is None:
                continue
            axis = _score_axis(metric, (mean, low, high))
            by_axis.setdefault(axis, []).append((
                _chart_category(row, keys), _metric_label(metric), mean, low, high,
            ))
        for axis, items in sorted(by_axis.items()):
            section, description, ylabel, ymax = _axis_copy(axis, family)
            _write_errorbar_chart(
                dest, f"scores_{family}_{_slug(axis)}",
                section_name=section,
                description=description,
                ylabel=ylabel,
                items=items,
                ymax=ymax,
            )
        write_table_mqc(
            _numeric_table(metric_rows),
            dest / f"{family}_summary_mqc.json",
            section_name=f"{_family_title(family)}: mean and 95% interval",
            description=(
                "The chart uses these means. The interval is the saved percentile bootstrap "
                "over whole repeats. One finite repeat leaves the interval empty."
            ),
            col1_header="Comparison",
            id_field="comparison",
            numeric_fields=("n_valid", "mean", "sd", "ci_low", "ci_high"),
        )

    if "benchmark" in enabled:
        score_stats = [
            row for row in stats
            if row.get("metric") and row.get("metric") not in _RUNTIME_METRICS and not row.get("taxon")
        ]
        score_obs = [
            row for row in results
            if row.get("metric") and row.get("metric") not in _RUNTIME_METRICS
        ]
        def _profile_score(row: Mapping[str, Any]) -> bool:
            return bool(str(row.get("kind") or "").strip())

        _points(
            "benchmark",
            [row for row in score_stats if not _profile_score(row)],
            [row for row in score_obs if not _profile_score(row)],
        )
        _points(
            "profilers",
            [row for row in score_stats if _profile_score(row)],
            [row for row in score_obs if _profile_score(row)],
        )
    if "runtime" in enabled:
        _points(
            "runtime",
            [row for row in stats if row.get("metric") in _RUNTIME_METRICS],
            [row for row in results if row.get("metric") in _RUNTIME_METRICS],
        )
    sample_ids = {str(row.get("sample_id") or "") for row in profiles if str(row.get("sample_id") or "")}
    show_diversity = len(sample_ids) >= 2
    if "alpha" in enabled and (_requested(settings, "alpha") or show_diversity):
        alpha_obs = []
        for key, frame, info in _profile_frames(profiles):
            for item in alpha_metrics(frame, info) or []:
                for metric in ("richness", "shannon"):
                    alpha_obs.append({
                        "repeat_id": key[0], "sample_id": item["sample"], "phase": key[1],
                        "run_name": key[2], "rank": info["rank"], "metric": metric,
                        "value": item[metric], "truth_source": "", "taxon": "",
                    })
        alpha_stats = statistics_rows(
            [], alpha_obs, n_expected=n_expected, n_success=n_success, base_seed=base_seed,
            input_kind=input_kind, fixed_abundance=fixed,
        ) if alpha_obs else []
        _points("alpha", alpha_stats, alpha_obs)
    if "composition" in enabled:
        means: Dict[tuple, Dict[str, float]] = {}
        for row in stats:
            if row.get("metric") or not row.get("taxon") or row.get("kind") != "abundance":
                continue
            number = _optional_float(row.get("mean"))
            if number is None:
                continue
            key = tuple(
                str(row.get(name) or "")
                for name in ("sample_id", "phase", "run_name", "rank", "unit", "basis", "normalization", "taxonomy", "kind")
            )
            means.setdefault(key, {})[str(row["taxon"])] = number
        series: Dict[str, Dict[str, float]] = {}
        for key, taxon_means in means.items():
            sample, phase, run_name, rank, unit, basis, normalization, taxonomy, kind = key
            info = dict(
                kind=kind, taxonomy=taxonomy, rank=rank, unit=unit,
                basis=basis, normalization=normalization,
            )
            frame = pd.DataFrame({"taxid": list(taxon_means), f"N_{sample}": list(taxon_means.values())})
            fractions = composition_fractions(frame, info)
            if fractions is None:
                continue
            shown = composition_display(fractions)
            label = f"{sample} | {run_name} | {rank}"
            series[label] = {
                composition_label(str(tax)): round(float(value) * 100, 4)
                for tax, value in zip(shown.taxid.astype(str), shown[f"N_{sample}"])
                if float(value) > 0
            }
        if series:
            names = []
            for sample_series in series.values():
                for name in sample_series:
                    if name not in names:
                        names.append(name)
            payload = {
                "id": "samovar_repeat_composition",
                "section_id": "samovar_repeat_composition",
                "section_name": "Mean composition",
                "description": (
                    "Top taxa of the mean profile. These bars are shares of that mean, "
                    "not stacked CI bounds."
                ),
                "plot_type": "bargraph",
                "categories": {
                    name: {"name": name, "color": composition_color(name.split(" (", 1)[0])}
                    for name in names
                },
                "pconfig": {
                    "id": "samovar_repeat_composition_plot",
                    "title": "Mean composition",
                    "ylab": "Percent",
                    "stacking": "normal",
                    "cpswitch": False,
                    "sort_samples": False,
                    "ymax": 100,
                },
                "data": series,
            }
            _emit_mqc(payload, dest / "composition_mean_mqc.json")
    if "beta" in enabled and (_requested(settings, "beta") or show_diversity):
        status_rows = []
        pair_obs = []
        for key, frame, info in _profile_frames(profiles):
            result = beta_diversity(frame, info)
            repeat_id, phase, run_name = key[0], key[1], key[2]
            identity = f"{repeat_id} | {run_name} | {info['rank']}"
            status_rows.append({
                "comparison": identity,
                "status": result["status"] or "ok",
                "samples": ", ".join(result["sample_ids"]),
            })
            if result["matrix"] is None:
                continue
            matrix = pd.DataFrame(
                result["matrix"], index=result["sample_ids"], columns=result["sample_ids"]
            )
            write_heatmap_mqc(
                matrix,
                dest / f"beta_{repeat_id}_{_slug(run_name)}_{_slug(info['rank'])}_heatmap_mqc.json",
                section_name=f"Beta {identity}",
                description="Distance matrix of this repeat only. PCoA axes are not averaged across repeats.",
                xlab="Sample",
                ylab="Sample",
            )
            samples = result["sample_ids"]
            for left in range(len(samples)):
                for right in range(left + 1, len(samples)):
                    pair_obs.append({
                        "repeat_id": repeat_id, "sample_id": f"{samples[left]} | {samples[right]}",
                        "phase": phase, "run_name": run_name, "rank": info["rank"],
                        "metric": "bray_curtis", "value": result["matrix"][left][right],
                        "truth_source": "", "taxon": "",
                    })
            coords = result["coordinates"]
            if coords and result["explained_variance"]:
                points = []
                for sample, xy in coords.items():
                    if len(xy) < 2:
                        continue
                    points.append({"name": f"{repeat_id} | {sample}", "x": float(xy[0]), "y": float(xy[1])})
                if points:
                    write_scatter_mqc(
                        pd.DataFrame(points),
                        dest / f"beta_{repeat_id}_{_slug(run_name)}_{_slug(info['rank'])}_pcoa_mqc.json",
                        section_name=f"PCoA {identity}",
                        description="PCoA of this repeat. Axes from another repeat are not given an interval.",
                        xlab="PC1",
                        ylab="PC2",
                        x="x",
                        y="y",
                        label="name",
                    )
        if status_rows:
            payload = _normalize_mqc_json(
                {
                    "section_name": "Beta applicability",
                    "plot_type": "table",
                    "description": "No gold standard is required. One sample or a presence profile is not a distance.",
                    "data": {
                        str(index): row for index, row in enumerate(status_rows)
                    },
                },
                parent_id="samovar_plots", parent_name="Repeat summary",
                parent_description="", stem="beta_status",
            )
            _emit_mqc(payload, dest / "beta_status_mqc.json")
        if pair_obs:
            pair_stats = statistics_rows(
                [], pair_obs, n_expected=n_expected, n_success=n_success, base_seed=base_seed,
                input_kind=input_kind, fixed_abundance=fixed,
            )
            _points("beta", pair_stats, pair_obs)

    produced = apply_selection(dest, settings)
    missing = missing_sections(settings, produced)
    if missing:
        items = "".join(
            f"<li><strong>{html.escape(name)}</strong>: {html.escape(reason)}</li>"
            for name, reason in missing
        )
        (dest / "98_report_status_mqc.html").write_text(
            _html_comment({
                "id": "samovar_report_status",
                "section_name": "Report status",
                "description": "Selected sections with nothing to plot in this package.",
                "plot_type": "html",
            })
            + "<p>These selected sections have no saved summary data. Nothing was recomputed from reads.</p><ul>"
            + items + "</ul>\n",
            encoding="utf-8",
        )
    (dest / "report_settings.json").write_text(
        json.dumps(settings_document(settings), indent=2) + "\n", encoding="utf-8"
    )
    (dest / "00_run_options_mqc.html").write_text(
        _html_comment({
            "id": "samovar_run_options",
            "section_name": "Repeat summary",
            "description": "Package MultiQC reads saved summary tables.",
            "plot_type": "html",
        })
        + "<p>Individual MultiQC reports stay in each out_XXXX. This page does not merge those HTML files.</p>\n",
        encoding="utf-8",
    )
    _write_multiqc_config(dest, [])
    return dest


def bundle_multiqc(output_dir: PathLike, settings: Optional[Dict[str, Any]] = None) -> Path:
    """Materialize ``*_mqc.*`` custom content from plot folders and run options.

    ``settings`` selects sections, stages, and annotators. The staged directory
    is replaced, so a section that was turned off does not keep its previous plot.
    Annotation, regeneration, and training outputs are not rebuilt.
    """
    from samovar.multiqc_report import (
        apply_selection,
        correction_sources,
        missing_sections,
        qc_sources,
        resolve_settings,
        settings_document,
    )

    root = as_path(output_dir)
    from samovar.repeats import manifest_path

    if manifest_path(root).is_file():
        if settings is None:
            from samovar.multiqc_report import resolve_settings

            settings = resolve_settings(root)
        return bundle_package_report(root, settings)
    if settings is None:
        settings = resolve_settings(root)
    enabled = set(settings["sections"])
    stages = set(settings["stages"])
    write_overview_report(root)
    if "mag" in enabled:
        from samovar.MAG.report import write_mag_mapping_plots

        write_mag_mapping_plots(root)
    dest = multiqc_stage_dir(root)
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True, exist_ok=True)

    plots = root / REPORT_SECTION["viz_regenerated"]["folder"]
    if "table_scores" in enabled and "regenerated" in stages and (
        not plots.is_dir() or not any(plots.glob("TableScore_*_mqc.json"))
    ):
        for candidate in table_selection_paths(root):
            if candidate.is_file():
                from samovar.table_scorers import _table_panels

                # Report reconstruction only needs the numerical sections.
                _table_panels(json.loads(candidate.read_text(encoding='utf-8')), plots, set())
                break

    for i, stage in enumerate(REPORT_STAGES, start=1):
        spec = REPORT_SECTION[stage]
        if stage == "feature_importance":
            if "feature_importance" not in enabled:
                continue
        elif stage.removeprefix("viz_") not in stages:
            continue
        folder = root / spec["folder"]
        if stage == "feature_importance" and not (
            folder.is_dir() and any(folder.glob("*_mqc.json"))
        ):
            continue
        intro = dest / f"{i:02d}_{_slug(spec['title'])}_intro_mqc.html"
        intro.write_text(
            _html_comment(
                {
                    "id": f"{spec['id']}_intro",
                    "section_name": spec["title"],
                    "description": spec["description"],
                    "parent_id": spec["id"],
                    "parent_name": spec["title"],
                    "parent_description": spec["description"],
                    "plot_type": "html",
                }
            )
            + f"<p>{html.escape(spec['description'])}</p>\n",
            encoding="utf-8",
        )
        _copy_plot_assets(folder, dest, stage, i)
        if stage != "feature_importance" and ({"profiles", "composition", "alpha", "beta"} & enabled):
            from samovar.profile_pipeline import stage_annotation
            from samovar.profiles import read_profiles, report_profiles

            phase = stage.removeprefix("viz_")
            cfg_name = "config_reannotate.yaml" if phase == "regenerated" else "config_init.yaml"
            config = _load_yaml(root / ".log" / "configs" / cfg_name)
            inventory = report_profiles(stage_annotation(root, phase), dest / "profiles" / phase, phase, config,
                                        annotators=settings["annotators"])
            if "profiles" in enabled and inventory:
                payload = _normalize_mqc_json(
                    dict(section_name="Profile inventory", plot_type="table", data=inventory,
                         description="Available full profiles; mass uses the declared units. Unknown metadata remains unspecified. "
                                     "Typed numeric tables and metadata are in multiqc_samovar/profiles/. No gold standard is required."),
                    parent_id=spec["id"], parent_name=spec["title"],
                    parent_description=spec["description"], stem="profile_inventory")
                _emit_mqc(payload, dest / f"{i:02d}_{phase}_profile_inventory_mqc.json")
            if {"composition", "alpha", "beta"} & enabled:
                tables, metas = read_profiles(dest / "profiles" / phase)
            else:
                tables, metas = {}, {}
            if "composition" in enabled:
                _write_composition_plots(
                    dest, phase, tables, metas,
                    parent_id=spec["id"], parent_name=spec["title"],
                    parent_description=spec["description"], order=i,
                )
            if "alpha" in enabled and (_requested(settings, "alpha") or _enough_samples(tables)):
                _write_alpha_tables(
                    dest, phase, tables, metas,
                    parent_id=spec["id"], parent_name=spec["title"],
                    parent_description=spec["description"], order=i,
                )
            if "beta" in enabled and (_requested(settings, "beta") or _enough_samples(tables)):
                shared = _load_yaml(root / ".log" / "configs" / "config_annotation2iss.yaml")
                scorer_config = {key: shared[key] for key in ("concordance", "seed", "permutations") if key in shared}
                scorer_config.update(config)
                if "concordance" not in scorer_config:
                    scorer_config["concordance"] = (
                        _load_yaml(root / ".log" / "configs" / "config_init.yaml").get("concordance")
                        or "mantel"
                    )
                _write_beta_plots(
                    dest, phase, tables, metas,
                    parent_id=spec["id"], parent_name=spec["title"],
                    parent_description=spec["description"], order=i,
                    config=scorer_config,
                )

    if "qc" in enabled:
        qc_dir = dest / "qc"
        for source in qc_sources(root):
            if source.parent.name.removesuffix("_trimmed") not in stages:
                continue
            qc_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, qc_dir / source.name)
    corrections = correction_sources(root) if "correction" in enabled and "reprofiled" in stages else []
    if corrections:
        payload = {
            "id": "samovar_correction",
            "section_name": "Correction",
            "description": "Saved correction artifact. The model is not retrained.",
            "plot_type": "table",
            "pconfig": {"id": "samovar_correction_table", "title": "Correction", "col1_header": "Artifact"},
            "headers": {"present": {"title": "Present", "format": "{:.0f}"}},
            "data": {name: {"present": 1} for name in corrections},
        }
        _emit_mqc(payload, dest / "correction_artifacts_mqc.json")
    if "runtime" in enabled:
        _write_runtime_section(root, dest, settings)
    produced = apply_selection(dest, settings)
    if corrections:
        produced.add("correction")
    missing = missing_sections(settings, produced)
    if missing:
        items = "".join(f"<li><strong>{html.escape(name)}</strong>: {html.escape(reason)}</li>" for name, reason in missing)
        status = dest / "98_report_status_mqc.html"
        status.write_text(
            _html_comment(
                {
                    "id": "samovar_report_status",
                    "section_name": "Report status",
                    "description": "Selected sections with nothing to plot in this run.",
                    "plot_type": "html",
                }
            )
            + "<p>These selected sections have no saved data in this run. Nothing was recomputed from reads or databases.</p><ul>"
            + items
            + "</ul>\n",
            encoding="utf-8",
        )
    (dest / "report_settings.json").write_text(
        json.dumps(settings_document(settings), indent=2) + "\n",
        encoding="utf-8",
    )
    hidden_ids = _hidden_parent_ids(dest)
    options_html = dest / "00_run_options_mqc.html"
    options_html.write_text(
        _html_comment(
            {
                "id": "samovar_run_options",
                "section_name": "Run options",
                "description": "Settings used for this SAMOVAR run.",
                "plot_type": "html",
            }
        )
        + _run_options_html(root, hidden_ids, settings)
        + "\n",
        encoding="utf-8",
    )
    conclusion_html = dest / "99_conclusion_mqc.html"
    conclusion_html.write_text(
        _html_comment(
            {
                "id": "samovar_conclusion",
                "section_name": "Conclusion",
                "description": "Best single-tool stats and SAMOVAR ensemble improvement.",
                "plot_type": "html",
            }
        )
        + _conclusion_html(root, settings)
        + "\n",
        encoding="utf-8",
    )
    _write_multiqc_config(dest, hidden_ids)
    return dest


def run_multiqc(
    output_dir: PathLike,
    extra_args: Optional[Sequence[str]] = None,
    settings: Optional[Dict[str, Any]] = None,
) -> int:
    """Invoke the real MultiQC CLI on staged ``*_mqc`` files.

    Report flags (``--sections``, ``--exclude``, ``--stages``, ``--annotators``,
    ``--config``) are read before ``--``. Everything after ``--`` is passed to
    MultiQC, for example ``samovar multiqc --output_dir RUN -- --export``.
    Native Plotly plots (heatmap / scatter / bar / table) show MultiQC's
    in-report export checkboxes; ``--export`` / ``-p`` writes png/svg/pdf.
    """
    import subprocess

    from samovar.multiqc_report import parse_cli, resolve_settings
    from samovar.paths import discover_multiqc

    cli, extra = parse_cli(list(extra_args or []))
    if settings is None:
        config_path = Path(cli["config"]) if cli.get("config") else None
        settings = resolve_settings(as_path(output_dir), cli, config_path)
    staged = bundle_multiqc(output_dir, settings)
    from samovar.repeats import manifest_path

    root = as_path(output_dir)
    out = root / "summary" / "multiqc" if manifest_path(root).is_file() else root / "multiqc"
    out.mkdir(parents=True, exist_ok=True)
    cfg = staged / "multiqc_config.yaml"
    exe = discover_multiqc()
    if exe:
        cmd = [exe, str(staged), "-o", str(out), "-f", "-c", str(cfg)]
    else:
        cmd = [sys.executable, "-m", "multiqc", str(staged), "-o", str(out), "-f", "-c", str(cfg)]
    if extra:
        cmd.extend(extra)
    else:
        cmd.append("--interactive")
    print(" ".join(cmd), flush=True)
    try:
        rc = subprocess.call(cmd)
    except FileNotFoundError:
        rc = 127
    if rc != 0:
        print(
            f"MultiQC was not run (exit {rc}). Stage JSON and *_mqc files are in {staged}. "
            "Optional install: ./install.sh MultiQC",
            file=sys.stderr,
        )
        return rc
    return rc


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m samovar.stage_report",
        description="Write SamovaR JSON summaries and MultiQC custom content",
    )
    sub = parser.add_subparsers(dest="command", required=True)
    emit = sub.add_parser("emit", help="Write JSON for one completed stage")
    emit.add_argument("output_dir")
    emit.add_argument("stage")
    overview = sub.add_parser("overview", help="Write overview JSON from existing stage files")
    overview.add_argument("output_dir")
    summary = sub.add_parser("summary", help="Write a Markdown report from saved artifacts")
    summary.add_argument("log_or_run_dir", metavar="log|run_dir")
    bundle = sub.add_parser("bundle", help="Stage *_mqc files for MultiQC")
    bundle.add_argument("output_dir")
    bundle.add_argument("--sections", default=None, help="Comma-separated section names, or all")
    bundle.add_argument("--include", default=None)
    bundle.add_argument("--exclude", default=None)
    bundle.add_argument("--stages", default=None, help="initial, regenerated, reprofiled, or all")
    bundle.add_argument("--annotators", default=None)
    bundle.add_argument("--config", default=None, help="YAML with a multiqc block; overrides .hydra")
    render = sub.add_parser("multiqc", help="Bundle and run the MultiQC CLI")
    render.add_argument("output_dir")
    render.add_argument("--sections", default=None, help="Comma-separated section names, or all")
    render.add_argument("--include", default=None)
    render.add_argument("--exclude", default=None)
    render.add_argument("--stages", default=None, help="initial, regenerated, reprofiled, or all")
    render.add_argument("--annotators", default=None)
    render.add_argument("--config", default=None, help="YAML with a multiqc block; overrides .hydra")
    render.add_argument("multiqc_args", nargs=argparse.REMAINDER, help="Passed to multiqc after --")
    return parser


def _report_help(raw: Sequence[str]) -> bool:
    """``-h``/``--help`` before ``--`` is SamovaR help, not a MultiQC flag."""
    if not raw or raw[0] not in {"bundle", "multiqc"}:
        return False
    body = list(raw[1:])
    if "--" in body:
        body = body[: body.index("--")]
    return "-h" in body or "--help" in body


def _report_command(raw: Sequence[str]) -> Optional[int]:
    """Parse report flags ourselves. argparse REMAINDER would swallow them."""
    if not raw or raw[0] not in {"bundle", "multiqc"}:
        return None
    if _report_help(raw):
        try:
            _parser().parse_args([raw[0], "--help"])
        except SystemExit as exc:
            return int(exc.code or 0)
    if len(raw) < 2:
        raise ValueError(f"{raw[0]} needs an output directory")
    from samovar.multiqc_report import parse_cli, resolve_settings

    cli, extra = parse_cli(raw[2:])
    config_path = Path(cli["config"]) if cli.get("config") else None
    settings = resolve_settings(Path(raw[1]), cli, config_path)
    if raw[0] == "bundle":
        bundle_multiqc(raw[1], settings)
        return 0
    return run_multiqc(raw[1], extra_args=["--", *extra], settings=settings)


def main(argv: Optional[Sequence[str]] = None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    try:
        handled = _report_command(raw)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    if handled is not None:
        return handled
    args = _parser().parse_args(raw)
    if args.command == "emit":
        write_stage_report(args.output_dir, args.stage)
        return 0
    if args.command == "overview":
        write_overview_report(args.output_dir)
        return 0
    if args.command == "summary":
        from samovar.run_summary import write_summary

        try:
            print(write_summary(Path(args.log_or_run_dir)))
        except (OSError, ValueError, RuntimeError) as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 2
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
