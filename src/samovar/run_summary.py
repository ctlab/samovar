"""Read-only view of a saved SAMOVAR invocation, run, or repeat package."""

from __future__ import annotations

import csv
import json
import os
import re
from pathlib import Path
from urllib.parse import quote

from samovar.citations import _atomic_write_text
from samovar.exec_control import PIPELINE_MODES
from samovar.runtime import load_sample_runtimes, load_stage_runtimes
from samovar.stage_report import (
    CHECKPOINT_STEPS,
    JSON_NAME,
    STAGE_DIRS,
    _SCORE_TABLES,
    _is_finite_number,
    _read_score_tables,
    _stale_score_table,
    multiqc_stage_dir,
    report_dir,
    table_selection_paths,
)

_ATTEMPT_NAME = re.compile(r"([0-9]+)\.[A-Za-z0-9]{8}")
_PIPELINE_NAME = re.compile(r"samovar(?:_v[0-9]+)?\.sh")
_MARKER = re.compile(r"\[checkpoint\] (run|skip|done) (\w+)")
_RULE_ERROR = re.compile(r"Error in rule ([\w.-]+):")
_ELAPSED = re.compile(r"Elapsed time: (?:\d+ days?, )?\d+:\d{2}:\d{2}(?:\.\d+)?")
_DISPLAY_ESCAPES = str.maketrans({char: f"&#{ord(char)};" for char in "\\`*_[]~|:!@#&<>"})
_UNAVAILABLE = ("unavailable", "No saved outcome", None)


def _read_text(path: Path) -> str:
    if path.is_file():
        try:
            return path.read_text(encoding="utf-8")
        except (OSError, UnicodeError):
            pass
    return ""


def _read_json(path: Path) -> dict:
    try:
        payload = json.loads(_read_text(path))
    except (ValueError, RecursionError):
        return {}
    return payload if isinstance(payload, dict) else {}


def _records(value) -> list:
    return [row for row in value if isinstance(row, dict) and row] if isinstance(value, list) else []


def _display(value) -> str:
    if isinstance(value, str):
        return " ".join(value.split()).translate(_DISPLAY_ESCAPES)
    if _is_finite_number(value):
        return str(value)
    if isinstance(value, list):
        return ", ".join(_display(item) for item in value if isinstance(item, (str, int, float)))
    return ""


def _row(*cells: str) -> str:
    return "| " + " | ".join(cells) + " |"


def _table(*headers: str) -> list[str]:
    return [_row(*headers), _row(*("---" for _ in headers))]


def _link(path: Path, base: Path, label: str | None = None, *, line: int | None = None) -> str:
    relative = os.path.relpath(path, base)
    fragment = f"#L{line}" if line is not None else ""
    return f"[{_display(label or relative)}](./{quote(relative)}{fragment})"


def _is_run(root: Path) -> bool:
    log = root / ".log"
    return (
        any((log / name).exists() for name in ("repeats.json", "checkpoints", "multiqc", "window.env", "exec"))
        or any(_PIPELINE_NAME.fullmatch(p.name) for p in log.glob("samovar*.sh") if p.is_file())
        or (root / "runtime" / "stages").is_dir()
        or (root / "methods.md").is_file()
        or (log / "configs" / "methods.md").is_file()
    )


def _log_root(path: Path) -> Path | None:
    for folder in path.parents:
        if folder.name == ".log" and _is_run(folder.parent):
            return folder.parent
        if folder.name == "log" and folder.parent.name == ".snakemake" and _is_run(folder.parent.parent):
            return folder.parent.parent
    return None


def _attempt(root: Path, log: Path | None) -> Path | None:
    folder = root / ".log" / "exec"
    if log is not None:
        if (
            log.name == "events.tsv" and log.parent.parent == folder
            and _ATTEMPT_NAME.fullmatch(log.parent.name)
        ):
            return log.parent
        return None
    candidates = []
    for path in folder.glob("*"):
        match = _ATTEMPT_NAME.fullmatch(path.name)
        if match and path.is_dir() and not path.is_symlink():
            candidates.append((int(match[1]), path))
    return max(candidates)[1] if candidates else None


def _exit_code(value: str) -> int | None:
    if re.fullmatch(r"[0-9]{1,3}", value) and int(value) <= 255:
        return int(value)
    return None


def _read_attempt(path: Path) -> tuple[dict, int | None, bool]:
    """Only accept stage outcomes that follow the recorded stage lifecycle."""
    events = "" if path.is_symlink() else _read_text(path)
    stages = {}
    started = set()
    configuration = None
    rc = None
    main_entered = False
    for number, line in enumerate(events.split("\n")[:-1], 1):
        fields = line.split("\t")
        if len(fields) < 2:
            continue
        kind, stage = fields[:2]
        if kind == "invocation" and stage == "main":
            main_entered = True
            continue
        if kind == "invocation" and stage == "finished" and len(fields) == 3:
            rc = _exit_code(fields[2])
            break
        if len(fields) != 4:
            continue
        value, reason = fields[2:]
        if kind == "configuration" and stage in PIPELINE_MODES and not reason:
            enabled = value.split()
            if enabled and enabled == [step for step in CHECKPOINT_STEPS if step in enabled]:
                configuration = (stage, enabled, number)
        if stage not in CHECKPOINT_STEPS:
            continue
        if kind == "started":
            started.add(stage)
            stages[stage] = ("unavailable", "Started; no saved terminal event", number)
        elif kind == "succeeded" and stage in started:
            started.remove(stage)
            stages[stage] = ("succeeded", "", number)
        elif kind == "skipped" and stage not in started and value:
            detail = f"{value} ({reason})" if reason else value
            stages[stage] = ("skipped", detail, number)
        elif (kind == "failed" and stage in started) or (kind == "gate_failed" and stage == "regenerate_reads"):
            code = _exit_code(value)
            if code:
                started.discard(stage)
                stages[stage] = ("failed", f"Exit {code}: {reason or 'error details unavailable'}", number)
    if configuration is not None:
        mode, enabled, number = configuration
        for step in CHECKPOINT_STEPS:
            if step not in enabled:
                stages.setdefault(step, ("skipped", f"disabled ({mode} configuration)", number))
    return stages, rc, main_entered


def _log_markers(path: Path) -> tuple[dict, list[tuple[int, str]]]:
    stages = {}
    diagnostics = []
    try:
        with path.open(encoding="utf-8", errors="replace") as handle:
            for number, line in enumerate(handle, 1):
                line = line.rstrip("\n")
                # A rule failure can be retried. Never infer a checkpoint outcome
                # or copy arbitrary shell commands from the surrounding log.
                if error := _RULE_ERROR.fullmatch(line):
                    diagnostics.append((number, f"Error in rule `{error[1]}`"))
                elif _ELAPSED.fullmatch(line):
                    diagnostics.append((number, line))
                match = _MARKER.fullmatch(line)
                if match and match[2] in CHECKPOINT_STEPS:
                    kind, stage = match.groups()
                    status, detail = {
                        "run": ("unavailable", "Started; no saved terminal marker"),
                        "done": ("succeeded", "Saved log marker"),
                        "skip": ("skipped", "Saved log marker; reason unavailable"),
                    }[kind]
                    stages[stage] = (status, detail, number)
    except OSError:
        pass
    return stages, diagnostics


def _checkpoints(root: Path | None, log: Path | None, base: Path, attempt: Path | None) -> list[str]:
    rows = ["## Checkpoints", ""]
    if attempt is not None:
        log = attempt / "events.tsv"
        stages, rc, main_entered = _read_attempt(log)
        rows += [f"Attempt: **{_display(attempt.name)}**", ""]
        outcome = "unavailable (no saved exit status)" if rc is None else (
            f"failed (exit {rc})" if rc else "succeeded (exit 0)"
        )
        rows += [f"Exec exit: **{outcome}**", ""]
        if not main_entered:
            rows += ["No saved main pipeline start.", ""]
    elif log is not None:
        stages, diagnostics = _log_markers(log)
        rows += ["Checkpoint outcomes are limited to markers in the selected log.", ""]
        if diagnostics:
            rows += ["Snakemake log entries (not checkpoint outcomes):", ""]
            for number, detail in diagnostics:
                rows.append(f"- {detail} — {_link(log, base, f'line {number}', line=number)}")
            rows.append("")
    else:
        checkpoint_dir = root / ".log" / "checkpoints"
        stages = {
            step: ("succeeded", "Saved checkpoint; attempt unknown", None)
            for step in CHECKPOINT_STEPS if (checkpoint_dir / f"{step}.done").is_file()
        }
        rows += ["No saved invocation. Checkpoints show saved completions, with no attempt attribution.", ""]

    log_link = _link(log, base, "Log") if log is not None and log.is_file() else ""
    rows += [f"Journal or log: {log_link or 'unavailable'}", ""]
    rows += _table("Checkpoint", "Status", "Details", "Log")
    graph = ["```mermaid", "flowchart TD"]
    for step in CHECKPOINT_STEPS:
        status, detail, number = stages.get(step, _UNAVAILABLE)
        link = _link(log, base, f"line {number}", line=number) if number is not None else ""
        rows.append(_row(f"`{step}`", status, _display(detail), link))
        graph.append(f'  {step}["{step}: {status}"]')
    graph.extend(f"  {left} --> {right}" for left, right in zip(CHECKPOINT_STEPS, CHECKPOINT_STEPS[1:]))
    return rows + ["", "Arrows show checkpoint order.", "", *graph, "```", ""]


_SCORE_CONTEXT = (
    "stage", "phase", "tool", "annotator", "run_name", "database", "sample", "sample_id",
    "read_type", "rank", "method", "scorer", "ground_truth", "schema", "taxonomy", "unit",
    "basis", "normalization", "taxonomy_version", "profile_a", "profile_b", "sample_ids",
    "omitted_samples", "n_samples", "seed", "permutations", "version", "status",
    "tp", "fp", "fn", "vp", "unscorable", "total", "mode", "winner", "left", "right",
)


def _context(row: dict) -> str:
    return "; ".join(
        f"{key}: {value}" for key in _SCORE_CONTEXT if (value := _display(row.get(key)))
    )


def _saved_scores(root: Path, stage: str):
    source = report_dir(root) / JSON_NAME.format(stage=stage)
    payload = _read_json(source)
    if payload.get("stage", stage) == stage and isinstance(payload.get("summary"), dict):
        saved = payload["summary"]
    else:
        saved = {}
    plots = next((root / name for name in STAGE_DIRS.get(stage, ()) if name.endswith("_plots")), None)
    missing = []
    for family, (filename, _) in _SCORE_TABLES.items():
        # A retained stage JSON can predate invalidation of the CSV it summarized.
        if plots is not None and _stale_score_table(plots / filename):
            continue
        records = _records(saved.get(family))
        if records:
            yield family, source, records
        else:
            missing.append(family)
    if plots is not None and missing:
        for family, records in _read_score_tables(plots, missing).items():
            yield family, plots / _SCORE_TABLES[family][0], records


def _saved_table_comparisons(root: Path):
    for source in table_selection_paths(root):
        payload = _read_json(source)
        if payload:
            break
    else:
        return
    blocks = payload.get("by_annotator")
    if not isinstance(blocks, dict) or not blocks:
        blocks = {"": payload}
    for name, block in blocks.items():
        if not isinstance(block, dict):
            continue
        metric = block.get("metric_name") or payload.get("metric_name") or "rank_value"
        context = {
            "annotator": name,
            "scorer": block.get("scorer") or payload.get("scorer"),
            "winner": block.get("winner") or payload.get("winner"),
        }
        for candidate in _records(block.get("candidates")):
            label = candidate.get("metric_name") or metric
            value = candidate.get("metric")
            if not _is_finite_number(value) and isinstance(label, str):
                value = candidate.get(label)
            if value is None and not candidate.get("reason") and not candidate.get("error"):
                label, value = "rank_value", candidate.get("rank_value")
            yield source, {**context, **candidate, "metric": label,
                           "statistic": value if candidate.get("ok") is not False else None,
                           "reason": candidate.get("reason") or candidate.get("error")}
        grid = block.get("score_matrix") or block.get("cv_matrix")
        if isinstance(grid, dict):
            for left, cells in grid.items():
                if isinstance(cells, dict):
                    for right, value in cells.items():
                        yield source, {**context, "left": left, "right": right,
                                       "metric": metric, "statistic": value}


def _scores(root: Path) -> list[str]:
    from samovar.repeats import read_custom_scores

    truth, legacy, comparisons = [], [], []
    excluded = {*_SCORE_CONTEXT, "truth_source", "warning", "reason"}

    def add_score(stage, record, metrics, source, family):
        raw_label = record.get("truth_source")
        label = raw_label.strip() if isinstance(raw_label, str) else ""
        has_truth = label.lower() not in ("", "none", "unknown", "unavailable", "unspecified", "na", "n/a", "nan")
        (truth if has_truth else legacy).append(_row(
            stage, _context(record), _display(label) or "unestablished", metrics or "unavailable",
            _display(record.get("reason") or record.get("warning")), _link(source, root, family),
        ))

    def add_comparison(stage, record, source):
        comparisons.append(_row(
            f"`{stage}`", _context(record), _display(record.get("metric")),
            _display(record.get("statistic")) or "unavailable", _display(record.get("pvalue")),
            _display(record.get("reason")), _link(source, root, source.name),
        ))

    for stage in CHECKPOINT_STEPS:
        for family, source, records in _saved_scores(root, stage):
            for record in records:
                metrics = [
                    f"{_display(key)}: {value}" for key, value in record.items()
                    if key not in excluded and _is_finite_number(value)
                ]
                add_score(f"`{stage}`", record, "; ".join(metrics), source, family)
        if stage == "score_regenerated_tables":
            for source, record in _saved_table_comparisons(root):
                add_comparison(stage, record, source)
        if stage.startswith("viz_"):
            phase = stage.removeprefix("viz_")
            source = multiqc_stage_dir(root) / "beta" / phase / "concordance.json"
            saved = _read_json(source)
            for pair in _records(saved.get("pairs")):
                pair.setdefault("scorer", saved.get("scorer"))
                pair.setdefault("stage", saved.get("stage"))
                add_comparison(stage, pair, source)
    for source in sorted(root.glob("*_scores/scores.csv")):
        if not source.is_file() or not source.resolve().is_relative_to(root):
            continue
        try:
            for record in read_custom_scores(source):
                stage = _display(record.get("stage")) or "unavailable"
                value = _display(record["value"]) or "unavailable"
                add_score(stage, record, f"{_display(record['metric'])}: {value}", source, "scores.csv")
        except (OSError, UnicodeError, csv.Error):
            continue
    rows = ["## Saved metrics and comparisons", "",
            "These artifacts may predate the selected attempt; they do not establish its outcome.", ""]
    for title, records in (("Metrics with stated truth", truth), ("Legacy or unestablished truth", legacy)):
        rows += [f"### {title}", ""]
        rows += (_table("Checkpoint", "Context", "Truth source", "Metrics", "Notes", "Source") + records
                 if records else ["unavailable"])
        rows.append("")
    rows += ["### Comparisons", ""]
    rows += (_table("Checkpoint", "Context", "Metric", "Statistic", "P-value", "Notes", "Source") + comparisons
             if comparisons else ["unavailable"])
    return rows + [""]


def _runtimes(root: Path) -> list[str]:
    rows = ["## Saved runtimes", "", "Measurements are from saved artifacts; attempt attribution is unavailable.", "",
            "### Checkpoint wall time", ""]
    times = {
        row["stage"]: row["elapsed_s"] for row in load_stage_runtimes(root)
        if row["stage"] in CHECKPOINT_STEPS
    }
    if times:
        rows += _table("Checkpoint", "Wall time (s)")
        rows += [_row(f"`{step}`", _display(times[step])) for step in CHECKPOINT_STEPS if step in times]
    else:
        rows.append("unavailable")
    rows += ["", "### Sample jobs", ""]
    samples = load_sample_runtimes(root, include_dependencies=False)
    if samples:
        rows += _table("Phase", "Tool/run", "Rule", "Sample", "Wall time (s)", "Peak RSS (MB)")
        rows += [_row(*map(_display, (r["phase"], r["run_name"], r["rule"], r["sample"],
                                    r["elapsed_s"], r["max_rss_mb"]))) for r in samples]
    else:
        rows.append("unavailable")
    return rows + [""]


def _markdown(root: Path) -> list[str]:
    rows = ["## Saved Markdown", ""]
    seen = set()

    def add(label: str, paths) -> None:
        for path in paths:
            text = _read_text(path)
            if not text.strip() or text in seen:
                continue
            seen.add(text)
            rows.extend([f"### {label}: {_link(path, root)}", "", *("    " + line for line in text.splitlines()), ""])

    for stage in CHECKPOINT_STEPS:
        paths = [report_dir(root) / f"{stage}.md"]
        for name in STAGE_DIRS.get(stage, ()):
            paths.extend(sorted((root / name).glob("*.md")))
        add(f"`{stage}`", paths)
    for folder in (root, root / ".log" / "configs"):
        path = folder / "methods.md"
        if path.is_file():
            add("Prepared methods", [path])
            break
    return rows if seen else rows + ["unavailable", ""]


def _repeat_package(root: Path) -> list[str]:
    from samovar.repeats import read_status_summary

    rows = ["## Repeat package", ""]
    try:
        saved = read_status_summary(root)
    except (OSError, ValueError, RecursionError):
        rows += ["Status: **unavailable** (unreadable or invalid repeat manifest)", ""]
    else:
        rows += [f"Status: **{saved['status']}**", "",
                 f"Successful: **{saved['n_success']}** / Expected: **{saved['n_expected']}**", ""]
        if saved["errors"]:
            rows += _table("Repeat", "Error")
            rows += [_row(_display(row["repeat_id"]), _display(row["error"])) for row in saved["errors"]]
            rows.append("")
    rows += ["### Saved package tables", ""]
    links = []
    for name in ("profiles_long.csv", "results_long.csv", "statistics.csv", "tables.json"):
        path = root / "summary" / name
        if path.is_file():
            links.append(f"- {_link(path, root)}")
    return rows + (links or ["unavailable"]) + [""]


def write_summary(source: Path) -> Path:
    source = source.expanduser().absolute()
    log = None
    if source.is_dir():
        root = source.resolve()
        if not _is_run(root):
            raise ValueError(f"no SAMOVAR run artifacts found: {root}")
    elif source.is_file():
        log = source.parent.resolve() / source.name
        root = _log_root(log)
    else:
        raise ValueError(f"expected a run directory or a log file: {source}")
    base = root if root is not None else log.parent
    dest = base / ("summary.md" if root is not None else f"{log.name}.summary.md")
    attempt = _attempt(root, log) if root is not None else None
    selected_log = attempt / "events.tsv" if attempt is not None else log
    if dest.is_symlink() or (
        selected_log is not None and selected_log.is_file() and dest.exists() and dest.samefile(selected_log)
    ):
        raise ValueError(f"summary destination conflicts with an input: {dest}")

    rows = ["# SAMOVAR summary", ""]
    if root is not None and (root / ".log" / "repeats.json").is_file():
        rows += _repeat_package(root)
    else:
        rows += _checkpoints(root, log, base, attempt)
        if root is not None:
            rows += _scores(root) + _runtimes(root) + _markdown(root)
    _atomic_write_text(dest, "\n".join(rows))
    return dest
