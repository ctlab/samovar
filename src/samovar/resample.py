"""Grouped whole-row resampling of an existing regenerated CAT."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, Mapping, Sequence

import numpy as np
import pandas as pd

SCHEMA_VERSION = 1
SOLVER = "raking-v1"
PROVENANCE_COLUMNS = ("draw_id", "source_row", "resampling_group")
_FORBIDDEN_MATCH = {
    "true",
    "taxid_samovar",
    "seq",
    "sample",
    "draw_id",
    "source_row",
    "resampling_group",
}


def _frame(table: Any) -> pd.DataFrame:
    if isinstance(table, pd.DataFrame):
        return table.copy()
    raise TypeError("CAT resampling expects a DataFrame")


def _canonical_columns(columns) -> list[str]:
    """Map ``taxID_<tool>_<n>`` onto the single-database name ML already uses."""
    probe = standardize_frames(pd.DataFrame(columns=[str(column) for column in columns]))[0]
    return [str(column) for column in probe.columns]


def validate_resampling_block(block: Mapping[str, Any], output_dir=None) -> None:
    """Reject a resampling block that prepare cannot execute."""
    if not isinstance(block, Mapping):
        raise ValueError("--resampling-config must contain a YAML mapping")
    columns = block.get("columns")
    if not isinstance(columns, list) or not [str(column).strip() for column in columns]:
        raise ValueError("resampling needs at least one matching column")
    groups = block.get("groups")
    if not isinstance(groups, list) or not groups:
        raise ValueError("resampling needs at least one group")
    default = str(block.get("mode") or "").strip().lower()
    for group in groups:
        if not isinstance(group, Mapping):
            raise ValueError("resampling groups must be mappings")
        name = str(group.get("name") or "").strip()
        mode = str(group.get("mode") or default).strip().lower()
        if mode not in {"separate", "finetune"}:
            raise ValueError(f"group {name or '?'} needs mode separate or finetune")
        if not name:
            raise ValueError("resampling groups need non-empty names")
        if not group.get("samples"):
            raise ValueError(f"group {name} needs at least one initial sample")
        if not str(group.get("dataset") or "").strip():
            raise ValueError(f"group {name} needs a regenerated dataset")
    if output_dir is None:
        return
    root = Path(output_dir)
    initial_path = root / "initial_annotations" / "combined_annotation_table.csv"
    regenerated_path = root / "regenerated_annotations" / "combined_annotation_table.csv"
    if not initial_path.is_file() or not regenerated_path.is_file():
        return
    initial = pd.read_csv(initial_path, nrows=0)
    regenerated = pd.read_csv(regenerated_path, nrows=0)
    _validate_columns(
        standardize_frames(initial)[0],
        {"regenerated": standardize_frames(regenerated)[0]},
        _canonical_columns(columns),
    )


def standardize_frames(*frames: pd.DataFrame) -> list[pd.DataFrame]:
    from samovar.reprofiling import standardize_taxid_columns, annotator_taxid_columns
    from samovar.annotation_io import _normalize_colnames

    result = []
    for frame in frames:
        columns = annotator_taxid_columns(frame)
        renamed = frame.rename(columns=dict(zip(columns, _normalize_colnames(columns))))
        result.append(standardize_taxid_columns(renamed))
    return result


def _validate_columns(initial: pd.DataFrame, pools: Mapping[str, pd.DataFrame], columns) -> list[str]:
    selected = [str(column) for column in columns]
    if not selected:
        raise ValueError("resampling needs at least one matching column")
    if len(selected) != len(set(selected)):
        raise ValueError("resampling matching columns must be unique")
    forbidden = [column for column in selected if column.strip().lower() in _FORBIDDEN_MATCH]
    if forbidden:
        raise ValueError("resampling matching cannot use " + ", ".join(forbidden))
    missing = [column for column in selected if column not in initial.columns]
    if missing:
        raise ValueError("initial CAT is missing matching columns: " + ", ".join(missing))
    for name, pool in pools.items():
        absent = [column for column in selected if column not in pool.columns]
        if absent:
            raise ValueError(f"regenerated dataset {name!r} is missing: {', '.join(absent)}")
    return selected


def _is_taxid_column(column: str) -> bool:
    low = str(column).strip().lower()
    if "confidence" in low or low.endswith("_conf") or low.endswith("_abstain_reason"):
        return False
    return low == "taxid" or low.startswith("taxid_")


def _tokens(values: pd.Series, column: str | None = None) -> pd.Series:
    text = values.astype("string")
    if column and _is_taxid_column(column):
        numeric = pd.to_numeric(values, errors="coerce")
        integral = numeric.notna() & (np.abs(numeric % 1) < 1e-9)
        if integral.any():
            text = text.astype("object")
            text.loc[integral] = numeric.loc[integral].round().astype("int64").astype(str)
    return text.fillna("<NA>").astype(str)


def _is_categorical(column: str, target: pd.Series, pool: pd.Series) -> bool:
    low = str(column).strip().lower()
    if (
        _is_taxid_column(column)
        or low.endswith("_kmer_cluster")
        or low == "mag_id"
        or low.endswith("_mag_id")
    ):
        return True
    target_numeric = pd.to_numeric(target, errors="coerce")
    pool_numeric = pd.to_numeric(pool, errors="coerce")
    target_values = int(target.notna().sum())
    pool_values = int(pool.notna().sum())
    return (
        not target_values
        or not pool_values
        or int(target_numeric.notna().sum()) < target_values
        or int(pool_numeric.notna().sum()) < pool_values
    )


def _descriptor(column: str, target: pd.Series, pool: pd.Series) -> dict:
    categorical = _is_categorical(column, target, pool)
    if categorical:
        target_values = _tokens(target, column)
        pool_values = _tokens(pool, column)
    else:
        target_numeric = pd.to_numeric(target, errors="coerce")
        pool_numeric = pd.to_numeric(pool, errors="coerce")
        quantiles = np.linspace(0, 1, min(20, max(2, len(target_numeric))) + 1)
        edges = np.unique(target_numeric.quantile(quantiles).dropna().to_numpy(dtype=float))
        if len(edges) < 2:
            value = float(edges[0]) if len(edges) else 0.0
            epsilon = max(abs(value) * 1e-9, 1e-9)
            edges = np.asarray([-np.inf, value - epsilon, value + epsilon, np.inf])
        else:
            midpoints = (edges[:-1] + edges[1:]) / 2
            edges = np.concatenate(([-np.inf], midpoints, [np.inf]))
        target_values = pd.Series(
            pd.cut(target_numeric, edges, include_lowest=True, duplicates="drop").astype(str),
            index=target.index,
        )
        pool_values = pd.Series(
            pd.cut(pool_numeric, edges, include_lowest=True, duplicates="drop").astype(str),
            index=pool.index,
        )
    target_counts = target_values.value_counts(normalize=True)
    pool_support = set(pool_values)
    missing = [str(value) for value in target_counts.index if value not in pool_support]
    return {
        "column": column,
        "categorical": categorical,
        "target": target_values,
        "pool": pool_values,
        "target_frequency": target_counts.to_dict(),
        "missing": missing,
    }


def _joint_frame(descriptors: Sequence[dict], side: str) -> pd.DataFrame:
    return pd.concat(
        [item[side].rename(item["column"]).reset_index(drop=True) for item in descriptors],
        axis=1,
    )


def _joint_descriptor(descriptors: Sequence[dict]) -> dict:
    target_frame = _joint_frame(descriptors, "target")
    pool_frame = _joint_frame(descriptors, "pool")
    target = pd.Series(
        [int(value) for value in pd.util.hash_pandas_object(target_frame, index=False)],
        index=target_frame.index,
    )
    pool = pd.Series(
        [int(value) for value in pd.util.hash_pandas_object(pool_frame, index=False)],
        index=pool_frame.index,
    )
    labels = (
        target_frame.astype("string").fillna("<NA>").astype(str).agg(" | ".join, axis=1)
    )
    label_for_key = dict(zip(target.tolist(), labels.tolist()))
    target_counts = target.value_counts(normalize=True)
    pool_support = set(pool.tolist())
    missing = [
        label_for_key[value]
        for value in target_counts.index
        if value not in pool_support
    ]
    return {
        "column": "<joint>",
        "categorical": True,
        "target": target,
        "pool": pool,
        "target_frequency": target_counts.to_dict(),
        "missing": missing,
    }


def _rake_weights(descriptors: Sequence[dict], n_rows: int) -> np.ndarray:
    weights = np.full(n_rows, 1.0 / n_rows)
    for _ in range(25):
        previous = weights.copy()
        for descriptor in descriptors:
            pool_values = descriptor["pool"].reset_index(drop=True)
            current = pd.Series(weights).groupby(pool_values).sum()
            factors = {
                value: float(target) / float(current.get(value, 0.0))
                for value, target in descriptor["target_frequency"].items()
                if current.get(value, 0.0) > 0
            }
            adjusted = pool_values.map(factors).fillna(0.0).to_numpy(dtype=float)
            candidate = weights * adjusted
            total = float(candidate.sum())
            if total > 0:
                weights = candidate / total
        if float(np.abs(weights - previous).sum()) < 1e-10:
            break
    return weights


def _categorical_distance(left: pd.Series, right: pd.Series, column: str) -> float:
    left_freq = _tokens(left, column).value_counts(normalize=True)
    right_freq = _tokens(right, column).value_counts(normalize=True)
    keys = left_freq.index.union(right_freq.index)
    return float(
        np.abs(
            left_freq.reindex(keys, fill_value=0).to_numpy()
            - right_freq.reindex(keys, fill_value=0).to_numpy()
        ).sum()
        / 2
    )


def _numeric_distance(left: pd.Series, right: pd.Series) -> float:
    a = np.sort(pd.to_numeric(left, errors="coerce").dropna().to_numpy(dtype=float))
    b = np.sort(pd.to_numeric(right, errors="coerce").dropna().to_numpy(dtype=float))
    if not len(a) or not len(b):
        return 1.0
    values = np.unique(np.concatenate([a, b]))
    return float(
        np.max(
            np.abs(
                np.searchsorted(a, values, side="right") / len(a)
                - np.searchsorted(b, values, side="right") / len(b)
            )
        )
    )


def distribution_mismatch(left: pd.DataFrame, right: pd.DataFrame, columns) -> float:
    distances = []
    for column in columns:
        if _is_categorical(column, left[column], right[column]):
            distances.append(_categorical_distance(left[column], right[column], column))
        else:
            distances.append(_numeric_distance(left[column], right[column]))
    return float(np.mean(distances)) if distances else 0.0


class StreamedInitial:
    """Exact target statistics on disk, without materializing the initial CAT."""

    def __init__(self, directory, groups, columns, scratch):
        import sqlite3
        import tempfile
        from samovar.reprofilers import iter_annotation_csvs

        if not directory or not Path(directory).is_dir():
            raise ValueError('resampling needs an initial annotation directory')
        self.columns = _canonical_columns(columns)
        self.groups = groups
        self.samples = set()
        self.owner = {str(sample): str(group['name']) for group in groups for sample in group['samples']}
        if sum(len(group['samples']) for group in groups) != len(self.owner):
            raise ValueError('initial samples must belong to exactly one resampling group')
        Path(scratch).mkdir(parents=True, exist_ok=True)
        self.temporary = tempfile.TemporaryDirectory(prefix='resampling_', dir=scratch)
        self.db = sqlite3.connect(str(Path(self.temporary.name) / 'targets.sqlite'))
        self.db.execute('PRAGMA cache_size=-8192')
        self.db.execute('PRAGMA temp_store=FILE')
        self.db.execute('CREATE TABLE counts(g TEXT,c TEXT,v TEXT,n INTEGER,num REAL,PRIMARY KEY(g,c,v)) WITHOUT ROWID')
        try:
            paths = list(iter_annotation_csvs(directory))
            self.combined = not paths
            if self.combined:
                paths = list(iter_annotation_csvs(directory, skip_prefixes=()))
            self.sources = []
            for path in paths:
                header = pd.read_csv(path, nrows=0)
                selected = [old for old in header.columns
                            if _canonical_columns([old])[0] in self.columns or old == 'sample']
                _validate_columns(standardize_frames(header)[0], {}, self.columns)
                self.sources.append((path, selected))
            for group, tokens in self._chunks():
                for column in self.columns:
                    counts = tokens[column].value_counts(sort=False)
                    numeric = pd.to_numeric(counts.index, errors='coerce')
                    self.db.executemany('INSERT INTO counts VALUES(?,?,?,?,?) ON CONFLICT(g,c,v) DO UPDATE SET n=n+excluded.n',
                                        [(group, column, str(v), int(n), None if pd.isna(x) else float(x))
                                         for (v, n), x in zip(counts.items(), numeric)])
                self.db.commit()
            self.frame = pd.DataFrame(columns=['sample', *self.columns])
        except BaseException:
            self.close()
            raise

    def _chunks(self):
        for path, selected in self.sources:
            for chunk in pd.read_csv(path, usecols=selected, dtype=str, chunksize=20_000):
                chunk = standardize_frames(chunk)[0]
                if 'sample' not in chunk:
                    chunk['sample'] = path.stem
                self.samples.update(chunk['sample'].dropna().astype(str))
                chunk['_group'] = chunk['sample'].map(self.owner)
                for group, rows in chunk.dropna(subset=['_group']).groupby('_group', sort=False):
                    yield group, pd.DataFrame({c: _tokens(rows[c], c) for c in self.columns})

    def close(self):
        self.db.close()
        self.temporary.cleanup()

    def _values(self, group, column):
        return self.db.execute('SELECT num,SUM(n) FROM counts WHERE g=? AND c=? AND num IS NOT NULL GROUP BY num ORDER BY num', (group, column))

    def _edges(self, group, column):
        total, length = self.db.execute('SELECT SUM(CASE WHEN num IS NOT NULL THEN n ELSE 0 END),SUM(n) FROM counts WHERE g=? AND c=?', (group, column)).fetchone()
        positions = np.linspace(0, 1, min(20, max(2, length or 0)) + 1) * max(0, (total or 0) - 1)
        ranks = sorted(set(np.floor(positions).astype(int)) | set(np.ceil(positions).astype(int)))
        values = {}
        before = 0
        index = 0
        for number, count in self._values(group, column):
            while index < len(ranks) and ranks[index] < before + count:
                values[ranks[index]] = number
                index += 1
            before += count
        edges = np.unique([values[int(np.floor(p))] + (values[int(np.ceil(p))] - values[int(np.floor(p))]) * (p % 1)
                           for p in positions]) if total else np.asarray([])
        edges = edges[~pd.isna(edges)]
        if len(edges) < 2:
            value = float(edges[0]) if len(edges) else 0.0
            epsilon = max(abs(value) * 1e-9, 1e-9)
            return np.asarray([-np.inf, value - epsilon, value + epsilon, np.inf])
        return np.concatenate(([-np.inf], (edges[:-1] + edges[1:]) / 2, [np.inf]))

    @staticmethod
    def _encode(values, column, edges):
        if edges is None:
            return _tokens(values, column)
        return pd.cut(pd.to_numeric(values, errors='coerce'), edges, include_lowest=True, duplicates='drop').astype(str)

    def descriptors(self, group, pool, columns):
        name = str(group['name'])
        descriptors = []
        self.db.execute('CREATE TEMP TABLE IF NOT EXISTS bins(c TEXT,v TEXT,n INTEGER,label TEXT,PRIMARY KEY(c,v)) WITHOUT ROWID')
        self.db.execute('DELETE FROM bins')
        for column in columns:
            nonnumeric = self.db.execute("SELECT 1 FROM counts WHERE g=? AND c=? AND v!='<NA>' AND num IS NULL LIMIT 1", (name, column)).fetchone()
            numeric = self.db.execute('SELECT 1 FROM counts WHERE g=? AND c=? AND num IS NOT NULL LIMIT 1', (name, column)).fetchone()
            target_probe = pd.Series(['x'] if nonnumeric else [0] if numeric else [None])
            categorical = _is_categorical(column, target_probe, pool[column])
            edges = None if categorical else self._edges(name, column)
            descriptor = dict(column=column, categorical=categorical, edges=edges,
                              pool=self._encode(pool[column], column, edges))
            descriptors.append(descriptor)
            cursor = self.db.execute('SELECT v,n FROM counts WHERE g=? AND c=?', (name, column))
            while batch := cursor.fetchmany(20_000):
                codes = self._encode(pd.Series([v for v, _ in batch]), column, edges)
                self.db.executemany('INSERT INTO bins VALUES(?,?,?,?) ON CONFLICT(c,v) DO UPDATE SET n=n+excluded.n',
                                    [(column, str(v), int(n), str(v)) for v, (_, n) in zip(codes, batch)])
        # Re-read projected rows after fitting numeric bins, without storing raw joint tuples.
        for group_name, frame in self._chunks():
            if group_name != name:
                continue
            encoded = pd.DataFrame({d['column']: self._encode(frame[d['column']], d['column'], d['edges']) for d in descriptors})
            counts = encoded.value_counts(sort=False, dropna=False)
            unique = counts.index.to_frame(index=False)
            keys = pd.util.hash_pandas_object(unique, index=False).astype(str)
            labels = unique.agg(' | '.join, axis=1)
            self.db.executemany('INSERT INTO bins VALUES(?,?,?,?) ON CONFLICT(c,v) DO UPDATE SET n=n+excluded.n',
                                [('<joint>', key, int(n), label) for key, label, n in zip(keys, labels, counts)])
            self.db.commit()
        joint_pool = _joint_frame(descriptors, 'pool')
        joint = dict(column='<joint>', categorical=True,
                     pool=pd.util.hash_pandas_object(joint_pool, index=False).astype(str))
        for descriptor in [*descriptors, joint]:
            column = descriptor['column']
            support = set(descriptor['pool'])
            total = self.db.execute('SELECT SUM(n) FROM bins WHERE c=?', (column,)).fetchone()[0] or 1
            frequency, missing, missing_count = {}, [], 0
            for value, count, label in self.db.execute('SELECT v,n,label FROM bins WHERE c=?', (column,)):
                if value in support:
                    frequency[value] = count / total
                else:
                    missing_count += 1
                    if len(missing) < 20:
                        missing.append(label)
            descriptor.update(target_frequency=frequency, missing=missing, missing_count=missing_count)
        self.db.commit()
        return descriptors, joint

    def mismatch(self, group, candidate, descriptors):
        distances = []
        for descriptor in descriptors:
            column = descriptor['column']
            if descriptor['categorical']:
                observed = _tokens(candidate[column], column).value_counts(normalize=True)
                target = descriptor['target_frequency']
                distances.append((sum(abs(float(observed.get(v, 0)) - f) for v, f in target.items())
                                  + sum(float(n) for v, n in observed.items() if v not in target)
                                  + 1 - sum(target.values())) / 2)
            else:
                values = np.sort(pd.to_numeric(candidate[column], errors='coerce').dropna().to_numpy(dtype=float))
                total = self.db.execute('SELECT SUM(n) FROM counts WHERE g=? AND c=? AND num IS NOT NULL', (str(group['name']), column)).fetchone()[0] or 0
                distance, before = (0.0, 0) if len(values) and total else (1.0, 0)
                if len(values) and total:
                    for value, count in self._values(str(group['name']), column):
                        distance = max(distance, abs(np.searchsorted(values, value, side='left') / len(values) - before / total),
                                       abs(np.searchsorted(values, value, side='right') / len(values) - (before + count) / total))
                        before += count
                distances.append(float(distance))
        return float(np.mean(distances)) if distances else 0.0

    def write_distributions(self, path):
        with Path(path).open('w') as out:
            out.write('{')
            for i, group in enumerate(self.groups):
                name = str(group['name'])
                out.write((',' if i else '') + json.dumps(name) + ':{')
                for j, column in enumerate(self.columns):
                    total = self.db.execute('SELECT SUM(n) FROM counts WHERE g=? AND c=?', (name, column)).fetchone()[0] or 1
                    out.write((',' if j else '') + json.dumps(column) + ':{')
                    for k, (value, n) in enumerate(self.db.execute('SELECT v,n FROM counts WHERE g=? AND c=? ORDER BY v', (name, column))):
                        out.write((',' if k else '') + json.dumps(value) + ':' + json.dumps(n / total))
                    out.write('}')
                out.write('}')
            out.write('}\n')


def resample_cat(
    initial: Any,
    regenerated: Mapping[str, Any],
    groups: Sequence[Mapping[str, Any]],
    *,
    columns: Sequence[str],
    seed: int = 0,
) -> Dict[str, Any]:
    streamed = isinstance(initial, StreamedInitial)
    initial_cat = initial.frame if streamed else _frame(initial)
    if "sample" not in initial_cat.columns:
        raise ValueError("initial CAT needs a sample column")
    known = initial.samples if streamed else set(initial_cat["sample"].astype(str))
    pools = {str(name): _frame(table) for name, table in regenerated.items()}
    selected = _canonical_columns(columns)
    initial_cat, *pool_frames = standardize_frames(initial_cat, *pools.values())
    pools = dict(zip(pools, pool_frames))
    selected = _validate_columns(initial_cat, pools, selected)
    rng = np.random.default_rng(int(seed))
    parts = []
    reports = []
    names = [str(group.get("name", "")) for group in groups]
    if not names or any(not name for name in names):
        raise ValueError("resampling groups need non-empty names")
    if len(names) != len(set(names)):
        raise ValueError("resampling group names must be unique")
    owner: Dict[str, str] = {}
    for group in groups:
        name = str(group["name"])
        for sample in group.get("samples") or []:
            key = str(sample)
            if key in owner:
                raise ValueError(f"sample {key} is in groups {owner[key]} and {name}")
            owner[key] = name
    for group in groups:
        name = str(group["name"])
        samples = [str(sample) for sample in group["samples"]]
        if not samples:
            raise ValueError(f"group {name} needs at least one initial sample")
        unknown = [sample for sample in samples if sample not in known]
        if unknown:
            raise ValueError(
                f"group {name} sample ids are not in the initial CAT: {', '.join(unknown)}"
            )
        dataset = str(group["dataset"])
        if dataset not in pools:
            raise ValueError(f"group {name} dataset {dataset!r} is not in the regenerated CAT")
        pool = pools[dataset]
        collision = set(PROVENANCE_COLUMNS) & set(pool.columns)
        if collision:
            raise ValueError(
                f"dataset {dataset} already has reserved resampling columns: "
                + ", ".join(sorted(collision))
            )
        member_rows = initial_cat[initial_cat["sample"].astype(str).isin(samples)]
        if "size" not in group:
            raise ValueError(f"group {name} needs an explicit regenerated row size")
        n_rows = int(group["size"])
        if n_rows < 0:
            raise ValueError(f"group {name} size must be non-negative")
        if n_rows and pool.empty:
            raise ValueError(f"dataset {dataset} has no rows to draw")
        if streamed:
            descriptors, joint = initial.descriptors(group, pool, selected)
        else:
            descriptors = [_descriptor(column, member_rows[column], pool[column]) for column in selected]
            joint = _joint_descriptor(descriptors)
        weights = _rake_weights([*descriptors, joint], len(pool)) if len(pool) else np.asarray([])
        best = None
        best_mismatch = math.inf
        for _ in range(8 if n_rows else 1):
            candidate = (
                rng.choice(len(pool), size=n_rows, replace=True, p=weights)
                if n_rows
                else np.asarray([], dtype=int)
            )
            mismatch = (
                (initial.mismatch(group, pool.iloc[candidate], descriptors) if streamed
                 else distribution_mismatch(member_rows, pool.iloc[candidate], selected))
                if n_rows
                else 0.0
            )
            if mismatch < best_mismatch:
                best, best_mismatch = candidate, mismatch
        chosen = best if best is not None else np.asarray([], dtype=int)
        drawn = pool.iloc[list(chosen)].copy().reset_index(drop=True)
        drawn.insert(0, "draw_id", [f"{name}:{i}" for i in range(n_rows)])
        drawn.insert(1, "source_row", [f"{dataset}:{int(i)}" for i in chosen])
        drawn.insert(2, "resampling_group", name)
        parts.append(drawn)
        gaps = [
            {
                "column": descriptor["column"],
                "missing_count": descriptor.get("missing_count", len(descriptor["missing"])),
                "examples": [str(value) for value in descriptor["missing"][:20]],
            }
            for descriptor in [*descriptors, joint]
            if descriptor["missing"]
        ]
        reports.append(
            {
                "group": name,
                "dataset": dataset,
                "n": n_rows,
                "samples": samples,
                "support_gaps": gaps,
                "residual_mismatch": best_mismatch,
            }
        )
    table = pd.concat(parts, ignore_index=True) if parts else initial_cat.iloc[0:0].copy()
    return {
        "schema_version": SCHEMA_VERSION,
        "solver": SOLVER,
        "seed": int(seed),
        "columns": selected,
        "table": table,
        "groups": reports,
        "native_profiler_resampled": False,
    }


def group_distributions(initial, groups, columns) -> Dict[str, Dict[str, Dict[str, float]]]:
    """Frequency of each matching column on one group's initial rows."""
    frame = initial if isinstance(initial, pd.DataFrame) else _initial_frame(initial)
    if "sample" not in frame.columns:
        raise ValueError("initial CAT needs a sample column")
    selected = _canonical_columns(columns)
    frame = standardize_frames(frame)[0]
    forbidden = [column for column in selected if column.strip().lower() in _FORBIDDEN_MATCH]
    if forbidden:
        raise ValueError("resampling matching cannot use " + ", ".join(forbidden))
    missing = [column for column in selected if column not in frame.columns]
    if missing:
        raise ValueError(
            "distribution columns are not in the initial CAT: " + ", ".join(missing)
        )
    distributions: Dict[str, Dict[str, Dict[str, float]]] = {}
    for group in groups:
        name = str(group["name"])
        samples = {str(sample) for sample in group["samples"]}
        rows = frame[frame["sample"].astype(str).isin(samples)]
        column_dist: Dict[str, Dict[str, float]] = {}
        for column in selected:
            values = _tokens(rows[column], column) if _is_taxid_column(column) else rows[column].astype(str)
            counts = values.value_counts(dropna=False)
            total = float(counts.sum()) or 1.0
            column_dist[column] = {
                str(value): float(counts[value]) / total for value in counts.index
            }
        distributions[name] = column_dist
    return distributions


def _initial_frame(initial: Mapping[str, pd.DataFrame]) -> pd.DataFrame:
    if isinstance(initial, StreamedInitial):
        return initial
    frames = []
    for sample, table in initial.items():
        work = _frame(table)
        work["sample"] = str(sample)
        frames.append(work)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def save_resampling(result: Mapping[str, Any], output_dir) -> None:
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    table = result["table"]
    table.to_csv(destination / "resampled_training_table.csv", index=False)
    from samovar.annotation_io import write_annotation_artifact
    write_annotation_artifact(destination / "resampled_training_table.csv", 'training', len(table))
    report = {key: value for key, value in result.items() if key != "table"}
    (destination / "resampling.json").write_text(
        json.dumps(report, indent=2, sort_keys=True),
        encoding="utf-8",
    )
    from samovar.abundance import annotation_to_abundance_tables

    abundance_dir = destination / "resampled_training_abundance"
    abundance_dir.mkdir(exist_ok=True)
    counted = table[
        [
            column
            for column in table.columns
            if not str(column).lower().startswith("taxid_samovar")
        ]
    ]
    for name, abundance in annotation_to_abundance_tables(counted).items():
        abundance.to_csv(abundance_dir / f"{name}.csv", index=False)


def _run_resampler(tool, initial, regenerated, groups, config) -> dict:
    if tool in {"builtin", "native", "default"}:
        result = resample_cat(
            initial,
            regenerated,
            groups,
            columns=config.get("columns") or [],
            seed=int(config.get("seed", 0)),
        )
    else:
        from samovar.main_config import iter_tools, parse_tool_entry, tool_path
        from samovar.paths import load_config
        from samovar.tool_contracts import load_python_module

        tools = iter_tools(load_config())
        if tool not in tools:
            raise ValueError(
                f"unknown resampling tool {tool!r}; import it with "
                "`samovar tools import --type resampling`"
            )
        spec = parse_tool_entry(tools[tool], tool)
        if len(spec) < 4 or spec[3] != "resampling":
            raise ValueError(f"{tool!r} is not a resampling tool")
        module = load_python_module(Path(tool_path(spec, tool)), f"samovar_resampling_{tool}")
        function = getattr(module, "resample", None)
        if not callable(function):
            raise ValueError(f"resampling tool {tool!r} does not define resample()")
        result = function(initial, regenerated, groups, dict(config))
    if not isinstance(result, dict) or not isinstance(result.get("table"), pd.DataFrame):
        raise ValueError(f"resampling tool {tool!r} must return a dict with DataFrame table")
    missing = {
        "schema_version",
        "solver",
        "seed",
        "columns",
        "groups",
        "native_profiler_resampled",
    } - set(result)
    if missing:
        raise ValueError(f"resampling tool {tool!r} omitted: {', '.join(sorted(missing))}")
    table = result["table"]
    if not set(PROVENANCE_COLUMNS) <= set(table.columns):
        raise ValueError(f"resampling tool {tool!r} omitted draw provenance columns")
    if not table["draw_id"].is_unique:
        raise ValueError(f"resampling tool {tool!r} returned duplicate draw_id values")
    return result


def apply_resampling(
    regenerated: pd.DataFrame,
    initial: Mapping[str, pd.DataFrame],
    config: Mapping[str, Any],
    output_dir,
) -> tuple[pd.DataFrame, dict | None]:
    block = config.get("resampling")
    if not isinstance(block, Mapping) or not block:
        return regenerated, None
    tool = str(block.get("tool") or "builtin")
    tool_config = dict(block)
    tool_config["seed"] = int(block.get("seed", config.get("seed", 0)))
    result = _run_resampler(
        tool,
        _initial_frame(initial),
        {"regenerated": regenerated.copy()},
        block.get("groups") or [],
        tool_config,
    )
    save_resampling(result, output_dir)
    selected = result["table"].drop(columns=["draw_id", "source_row"], errors="ignore")
    return selected, {key: value for key, value in result.items() if key != "table"}
