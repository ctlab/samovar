"""Elapsed time for a checkpoint and for one annotator or profiler sample.

Absolute time is the wall clock of a checkpoint, not the sum of its jobs.
Per-sample time and peak RSS come from that sample's Snakemake benchmark.
A missing file or a missing ``max_rss`` is not a measured zero.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional


def record_stage(output_dir: str, stage: str, started: str, finished: str) -> Path:
    begin = float(started)
    end = float(finished)
    elapsed = end - begin
    if elapsed < 0:
        raise ValueError(f"stage {stage} finished before it started")
    dest = Path(output_dir).expanduser() / "runtime" / "stages" / f"{stage}.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(
        json.dumps(
            {"stage": stage, "started": begin, "finished": end, "elapsed_s": elapsed},
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return dest


def _benchmark_row(path: Path) -> Optional[tuple]:
    """``(elapsed_s, max_rss_mb or None)``. No ``s`` column means the row is unused."""
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        return None
    header = lines[0].split("\t")
    fields = lines[1].split("\t")
    if "s" not in header:
        return None
    try:
        elapsed = float(fields[header.index("s")])
    except (ValueError, IndexError):
        return None
    if not math.isfinite(elapsed) or elapsed < 0:
        return None
    rss = None
    if "max_rss" in header:
        try:
            rss = float(fields[header.index("max_rss")])
        except (ValueError, IndexError):
            rss = None
        if rss is not None and (not math.isfinite(rss) or rss < 0):
            rss = None
    return elapsed, rss


def publish_shared_benchmark(source: Path, destinations: Iterable[Path]) -> None:
    """Copy one launch benchmark onto each sample.

    A batch job has one wall clock and one peak RSS. Dividing either would
    report a sample cost the process did not measure.
    """
    source = Path(source)
    if _benchmark_row(source) is None:
        raise ValueError(f"benchmark has no usable row: {source}")
    text = source.read_text(encoding="utf-8")
    for dest in destinations:
        dest = Path(dest)
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(text, encoding="utf-8")


def load_sample_runtimes(root: Path, *, include_dependencies: bool = True) -> List[Dict[str, Any]]:
    """One row per sample job. ``run_name`` is the annotator or profiler identity."""
    rows: List[Dict[str, Any]] = []
    for phase, base in (
        ("initial", root / "initial_reports" / "runtime" / "samples"),
        ("regenerated", root / "regenerated_reports" / "runtime" / "samples"),
    ):
        if not base.is_dir():
            continue
        for path in sorted(base.glob("*/*/*.tsv")):
            if not path.is_file():
                continue
            try:
                measured = _benchmark_row(path)
            except (OSError, UnicodeError):
                continue
            if measured is None:
                continue
            elapsed, rss = measured
            rows.append(
                {
                    "phase": phase,
                    "run_name": path.parts[-3],
                    "rule": path.parts[-2],
                    "sample": path.stem,
                    "elapsed_s": elapsed,
                    "max_rss_mb": rss,
                }
            )
    return _add_bracken_kraken(root, rows) if include_dependencies else rows


def _add_bracken_kraken(root: Path, rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Bracken's reported cost is its own sample job plus the Kraken2 job it needs."""
    kraken: Dict[tuple, List[Dict[str, Any]]] = {}
    for row in rows:
        if row["rule"] == "kraken2":
            kraken.setdefault((row["phase"], row["sample"]), []).append(row)
    summed = []
    for row in rows:
        marker = (
            root / f"{row['phase']}_reports"
            / f"{row['sample']}_{row['run_name']}.profile.csv.bracken.tsv"
        )
        partners = kraken.get((row["phase"], row["sample"]), [])
        chosen = next((item for item in partners if item["run_name"] == "kraken2"), None)
        if chosen is None and len(partners) == 1:
            chosen = partners[0]
        if row["rule"] != "profile" or not marker.is_file() or chosen is None:
            summed.append(row)
            continue
        item = dict(row)
        item["elapsed_s"] = float(row["elapsed_s"]) + float(chosen["elapsed_s"])
        rss, other = row.get("max_rss_mb"), chosen.get("max_rss_mb")
        if rss is not None and other is not None:
            item["max_rss_mb"] = float(rss) + float(other)
        elif other is not None:
            item["max_rss_mb"] = float(other)
        summed.append(item)
    return summed


def load_stage_runtimes(root: Path) -> List[Dict[str, Any]]:
    folder = root / "runtime" / "stages"
    if not folder.is_dir():
        return []
    rows = []
    for path in sorted(folder.glob("*.json")):
        if not path.is_file():
            continue
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
            if isinstance(payload["elapsed_s"], bool):
                continue
            elapsed = float(payload["elapsed_s"])
        except (OSError, UnicodeError, KeyError, TypeError, ValueError, OverflowError):
            continue
        if not math.isfinite(elapsed) or elapsed < 0:
            continue
        rows.append({"stage": str(payload.get("stage") or path.stem), "elapsed_s": elapsed})
    return rows


def mean_per_run(rows: Iterable[Dict[str, Any]]) -> List[Dict[str, Any]]:
    grouped: Dict[tuple, List[float]] = {}
    memory: Dict[tuple, List[float]] = {}
    for row in rows:
        key = (row["phase"], row["run_name"])
        grouped.setdefault(key, []).append(float(row["elapsed_s"]))
        rss = row.get("max_rss_mb")
        if rss is not None:
            memory.setdefault(key, []).append(float(rss))
    out = []
    for (phase, run_name), values in sorted(grouped.items()):
        rss_values = memory.get((phase, run_name))
        out.append(
            {
                "phase": phase,
                "run_name": run_name,
                "n": len(values),
                "mean_elapsed_s": sum(values) / len(values),
                "mean_max_rss_mb": (sum(rss_values) / len(rss_values)) if rss_values else None,
            }
        )
    return out


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(prog="samovar.runtime")
    sub = parser.add_subparsers(dest="cmd", required=True)
    record = sub.add_parser("record-stage")
    record.add_argument("output_dir")
    record.add_argument("stage")
    record.add_argument("started")
    record.add_argument("finished")
    args = parser.parse_args(argv)
    if args.cmd == "record-stage":
        record_stage(args.output_dir, args.stage, args.started, args.finished)
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
