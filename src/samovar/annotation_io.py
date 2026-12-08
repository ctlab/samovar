"""Python analog of R ``read_annotation_dir`` / ``annotation2samovar``.

Used by visualization and optional abundance-table regeneration so prepare/exec
do not depend on the R package.
"""

from __future__ import annotations

import re
import csv
import sqlite3
import tempfile
import filecmp
import stat
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, Iterable, Optional, Union

import pandas as pd


def write_annotation_csv(data: pd.DataFrame, path: Union[str, Path]) -> Path:
    """Publish a complete CSV, preserving its stamp when bytes are unchanged."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    scratch = target.parent / '.tmp'
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='annotation_csv_', dir=scratch) as directory:
        pending = Path(directory) / target.name
        data.to_csv(pending, index=False)
        if target.is_file():
            if filecmp.cmp(pending, target, shallow=False):
                return target
            pending.chmod(stat.S_IMODE(target.stat().st_mode))
        pending.replace(target)
    return target


@contextmanager
def pool_membership(paths, directory, *, repeated_tools=False):
    """Disk-backed fragment identities shared by depooling and CAT publication."""
    from samovar.seqio import strip_mate_suffix

    paths = list(paths)
    if not paths:
        raise ValueError("pooled annotation requires membership files")
    Path(directory).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="membership_", dir=directory) as scratch:
        db = sqlite3.connect(str(Path(scratch) / "members.sqlite"))
        try:
            db.execute("CREATE TABLE fragments(seq TEXT PRIMARY KEY, sample TEXT, library TEXT, original TEXT)")
            db.execute("CREATE TABLE mates(seq TEXT, mate TEXT, PRIMARY KEY(seq,mate))")
            db.execute("CREATE TEMP TABLE file_mates(seq TEXT, mate TEXT, PRIMARY KEY(seq,mate))")
            for path in paths:
                db.execute("DELETE FROM file_mates")
                with Path(path).open(newline="", encoding="utf-8") as handle:
                    reader = csv.DictReader(handle, delimiter="\t")
                    required = {"pooled_read_id", "read_id", "sample_id", "library_id", "mate"}
                    if not required.issubset(reader.fieldnames or []):
                        raise ValueError(f"membership {path} is missing required columns")
                    for row in reader:
                        if any(not row[key] for key in required):
                            raise ValueError(f"membership {path} contains empty identifiers")
                        seq = strip_mate_suffix(row["pooled_read_id"])
                        try:
                            db.execute("INSERT INTO file_mates VALUES(?,?)", (seq, row["mate"]))
                        except sqlite3.IntegrityError:
                            raise ValueError(f"duplicate pooled read membership in {path}: {seq}") from None
                        identity = (row["sample_id"], row["library_id"], strip_mate_suffix(row["read_id"]))
                        previous = db.execute("SELECT sample,library,original FROM fragments WHERE seq=?", (seq,)).fetchone()
                        if previous and previous != identity:
                            raise ValueError(f"conflicting pooled read membership: {seq}")
                        db.execute("INSERT OR IGNORE INTO fragments VALUES(?,?,?,?)", (seq, *identity))
                        try:
                            db.execute("INSERT INTO mates VALUES(?,?)", (seq, row["mate"]))
                        except sqlite3.IntegrityError:
                            if not repeated_tools:
                                raise ValueError(f"duplicate pooled read membership: {seq}") from None
            db.commit()
            yield db
        finally:
            db.close()


def depool_annotations(data: pd.DataFrame, membership_paths: Iterable[Union[str, Path]]) -> Dict[str, pd.DataFrame]:
    """Restore sample and library identities for a combined pooled annotation.

    Keep the pooled ``seq`` as the unique fragment key; ``read_id`` holds the
    original fragment ID. This avoids collisions between libraries of a sample.
    """
    from samovar.seqio import strip_mate_suffix

    with pool_membership(membership_paths, tempfile.gettempdir()) as db:
        unique = pd.read_sql_query(
            "SELECT seq AS pooled_read_id, sample AS sample_id, library AS library_id, original AS read_id FROM fragments",
            db,
        )
    if "seq" not in data or {"sample_id", "library_id", "read_id"} & set(data.columns):
        raise ValueError("pooled annotation requires seq and must not contain membership columns")
    frame = data.copy()
    frame["seq"] = frame["seq"].astype(str).map(strip_mate_suffix)
    if frame["seq"].duplicated().any():
        raise ValueError("duplicate pooled fragment in annotation")
    merged = frame.merge(unique, left_on="seq", right_on="pooled_read_id", how="outer", indicator=True)
    if (merged["_merge"] != "both").any():
        raise ValueError("pooled annotation and membership contain different read IDs")
    merged = merged.drop(columns=["pooled_read_id", "_merge"])
    return {sample: group.drop(columns="sample_id").reset_index(drop=True)
            for sample, group in merged.groupby("sample_id", sort=True)}


def _normalize_colnames(columns: Iterable) -> list:
    """Canonicalize taxID spelling; keep ``taxID_<tool>_<n>`` when several DBs share a tool."""
    prepared = []
    for col in columns:
        name = str(col)
        name = re.sub(r'^taxid', 'taxID', name, flags=re.IGNORECASE)
        name = re.sub(r"\.\.\.[0-9]+$", "", name)
        stripped = re.sub(r"_[0-9]+$", "", name)
        prepared.append((name, stripped))
    tax_stripped = [s for name, s in prepared if name.startswith("taxID_")]
    collisions = {s for s in tax_stripped if tax_stripped.count(s) > 1}
    out = []
    for name, stripped in prepared:
        if name.startswith("taxID_") and stripped in collisions:
            out.append(name)
        elif name.startswith("taxID_") or name.startswith("N_"):
            out.append(stripped if name.startswith("taxID_") else name)
        elif name.startswith("feat_"):
            out.append(name)
        else:
            out.append(stripped)
    renamed = dict(zip((name for name, _ in prepared), out))
    return [renamed[name[:-len('_confidence')]] + '_confidence'
            if name.lower().endswith('_confidence') and name[:-len('_confidence')] in renamed else result
            for (name, _), result in zip(prepared, out)]


def _coalesce_duplicate_columns(df: pd.DataFrame) -> pd.DataFrame:
    seen = {}
    drop = []
    for i, col in enumerate(df.columns):
        if col not in seen:
            seen[col] = i
            continue
        first = seen[col]
        df.iloc[:, first] = df.iloc[:, first].combine_first(df.iloc[:, i])
        drop.append(i)
    if drop:
        keep = [i for i in range(df.shape[1]) if i not in set(drop)]
        df = df.iloc[:, keep]
    return df


_TAX_TOOL = re.compile(r"taxid[_./]*([a-z][a-z0-9]*)", re.I)
_NOT_A_TOOL = {"samovar", "true", "length", "sample", "read", "feat"}


def comparable_contract_names(columns) -> list:
    """Fold ``taxID_<tool>_<n>`` and ``feat_*_<n>`` to the names training uses.

    ``taxID_kaiju_0`` and ``taxid_kaiju`` are one column. Two different tools
    stay two columns.
    """
    out = []
    seen = set()
    for col in columns:
        name = str(col)
        low = name.lower()
        if low.startswith("feat_"):
            key = re.sub(r"_[0-9]+(?=(_|$))", "", name, count=1)
        elif low.startswith("taxid"):
            match = _TAX_TOOL.match(low)
            if not match or match.group(1) in _NOT_A_TOOL:
                continue
            key = "taxid_" + match.group(1)
        else:
            continue
        if key not in seen:
            seen.add(key)
            out.append(key)
    return out


def align_contract_columns(*frames: pd.DataFrame) -> list:
    """Give every frame the same tax and feature columns.

    A tool that classified only on one side (or returned taxid 0) still occupies
    its column on the other side, filled with 0 for tax IDs and blank for features.
    """
    import warnings

    ordered = []
    seen = set()
    for frame in frames:
        if not isinstance(frame, pd.DataFrame):
            continue
        for name in comparable_contract_names(frame.columns):
            if name not in seen:
                seen.add(name)
                ordered.append(name)
    aligned = []
    for frame in frames:
        if not isinstance(frame, pd.DataFrame):
            aligned.append(frame)
            continue
        have = set(comparable_contract_names(frame.columns))
        missing = [name for name in ordered if name not in have]
        if not missing:
            aligned.append(frame)
            continue
        work = frame.copy()
        for name in missing:
            work[name] = 0 if name.lower().startswith("taxid_") else ""
        warnings.warn(
            "Combined annotation columns differ ("
            + ", ".join(missing)
            + "). Missing columns are filled so the ML feature set matches.",
            UserWarning,
            stacklevel=2,
        )
        aligned.append(work)
    return aligned


def _read_annotation_csv(path: Path) -> Optional[pd.DataFrame]:
    try:
        tmp = pd.read_csv(path)
    except (pd.errors.EmptyDataError, pd.errors.ParserError, OSError):
        return None
    if tmp.empty:
        return None
    tmp.columns = _normalize_colnames(tmp.columns)
    return _coalesce_duplicate_columns(tmp)


def read_annotation_dir(
    data_dir: Union[str, Path],
    sample_name_position: int = 0,
) -> pd.DataFrame:
    """Load per-sample annotation CSVs.

    When those files are gone, read ``combined_annotation_table*.csv`` and keep
    its ``sample`` column.
    """
    data_dir = Path(data_dir)
    frames = []
    profile_files = set()
    manifest = data_dir / ".profiles.json"
    if manifest.is_file():
        import json
        profile_files = {f"{name}.csv" for name in json.loads(manifest.read_text())["profiles"]}
    for path in sorted(data_dir.glob("*.csv")):
        if path.name in profile_files:
            continue
        if path.name.startswith("combined_annotation_table"):
            continue
        parts = path.name.split(".")
        sample_name = "_".join(parts[: sample_name_position + 1])
        tmp = _read_annotation_csv(path)
        if tmp is None:
            continue
        if manifest.is_file() and "seq" not in tmp and "taxid" in tmp and any(str(c).startswith("N_") for c in tmp):
            continue  # An older profile CSV is not a per-read annotation.
        if 'sample' not in tmp.columns:
            tmp["sample"] = sample_name
        frames.append(tmp)
    if not frames:
        for path in sorted(data_dir.glob("combined_annotation_table*.csv")):
            tmp = _read_annotation_csv(path)
            if tmp is None:
                continue
            if "sample" not in tmp.columns:
                tmp["sample"] = path.stem
            frames.append(tmp)
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True, sort=False)


def annotator_columns(df: pd.DataFrame) -> list:
    from samovar.annotation_columns import tax_annotator_columns

    cols = tax_annotator_columns(df.columns, include_n=True)
    return [c for c in cols if str(c).lower() != "read_type"]


def annotation_to_abundance(
    data: pd.DataFrame,
    n_reads: Optional[int] = None,
) -> Dict[str, pd.DataFrame]:
    """Count taxIDs per sample for each annotator (Python ``annotation2samovar``).

    Returns ``{annotator: DataFrame(taxid, N_<sample>...)}``. When ``n_reads``
    is set, counts are rescaled so each sample sums to that many reads.
    """
    result: Dict[str, pd.DataFrame] = {}
    if data is None or data.empty:
        return result
    sample_col = "sample" if "sample" in data.columns else None
    for col in annotator_columns(data):
        work = data[[col] + ([sample_col] if sample_col else [])].copy()
        if sample_col is None:
            work["sample"] = "1"
            sample_col_use = "sample"
        else:
            sample_col_use = sample_col
        work[col] = work[col].astype(str)
        counts = (
            work.groupby([col, sample_col_use], dropna=False)
            .size()
            .reset_index(name="n")
        )
        wide = counts.pivot(index=col, columns=sample_col_use, values="n").fillna(0)
        if n_reads:
            totals = wide.sum(axis=0).replace(0, 1)
            wide = (wide / totals * int(n_reads)).round()
        wide = wide.reset_index()
        wide.columns = ["taxid"] + [f"N_{c}" for c in wide.columns[1:]]
        result[str(col)] = wide
    return result
