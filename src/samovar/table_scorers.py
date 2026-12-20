"""Score regenerated abundance tables against the observed annotation.

Built-ins at this stage (``--table-score`` / ``table_score``) share the same
ranking block: one row per regeneration method, lower ``rank_value`` wins.

- ``shannon_ks``: KS on per-sample Shannon entropy
- ``bray_ks``: KS on pairwise Bray–Curtis distances
- ``sparsedossa2_cv``: SparseDOSSA2 ``fitCV`` (higher GOF → lower rank_value)

Imported ``--type table-scoring`` Python modules fill the same ranking block
via ``score_annotator(...)`` or ``score_table(observed, generated, config)``.
Annotation/viz ``--type scoring`` (``score(inputs, dest, config)``) is a
different contract and is not used here.
"""

from __future__ import annotations

import sys

import json
import math
import re
import warnings
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Union

import numpy as np
import pandas as pd

UNCLASSIFIED = frozenset({"0", "unclassified", "unclassified_root", "nan", "none", ""})
BUILTIN_TABLE_SCORERS = frozenset(
    {
        "shannon_ks",
        "ks",
        "shannon",
        "alpha_ks",
        "bray_ks",
        "bray",
        "bray_curtis_ks",
        "sparsedossa2_cv",
        "sparsedossa2-cv",
        "sparsedossa2",
        "sd2_cv",
        "sd2-cv",
        "fitcv",
    }
)

PathLike = Union[str, Path]
TABLE_SCORING_GROUP = "table_scoring"


class MissingTableScorerError(ValueError):
    """``tools.<name>`` is missing or is not ``--type table-scoring``."""


def flags_apply_to_table_scorer(target: str, name: Optional[str] = None) -> bool:
    from samovar.main_config import flags_target_matches

    names = [name] if name else []
    return flags_target_matches(
        target,
        *names,
        groups=("table_scoring", "table-scoring", "table_score"),
    )


def lookup_table_scorer(name: str):
    """Return ``(config_key, parsed_spec)`` for an imported table scorer."""
    from samovar.main_config import iter_tools, parse_tool_entry, tool_path
    from samovar.paths import load_config

    key = str(name or "").strip()
    if not key:
        raise MissingTableScorerError(
            "Empty table scorer name. Import a tool with "
            "`samovar tools import -n NAME --type table-scoring`."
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
        raise MissingTableScorerError(
            f"table-scoring tool {key!r} is not in the install config. "
            "Register it with `samovar tools import -n "
            f"{key} --exec-path /path/to/script.py --type table-scoring`."
        )
    parsed = parse_tool_entry(spec, matched)
    group = str(parsed[3] or "").strip()
    if group != TABLE_SCORING_GROUP:
        raise MissingTableScorerError(
            f"tools.{matched} has group {group!r}, expected {TABLE_SCORING_GROUP!r}. "
            "Re-import with --type table-scoring (not --type scoring)."
        )
    path = tool_path(parsed, matched)
    if not path:
        raise MissingTableScorerError(
            f"tools.{matched} has an empty path. Re-import with --exec-path."
        )
    return matched, parsed


def shannon_entropy(counts: Iterable[float]) -> float:
    vec = np.asarray(list(counts), dtype=float)
    vec = vec[np.isfinite(vec) & (vec > 0)]
    total = float(vec.sum())
    if total <= 0:
        return 0.0
    p = np.sort(vec / total)
    return float(-(p * np.log(p)).sum())


def _drop_unclassified_rows(matrix: pd.DataFrame) -> pd.DataFrame:
    if matrix.empty:
        return matrix
    keep = ~matrix.index.astype(str).str.lower().isin(UNCLASSIFIED)
    return matrix.loc[keep]


def shannon_vector_from_annotation(data: pd.DataFrame) -> np.ndarray:
    """Shannon diversity per (annotator, sample) from annotation or abundance."""
    from samovar.abundance import input_to_abundance_tables

    chunks = [
        shannon_vector_from_table(table)
        for table in input_to_abundance_tables(data).values()
    ]
    nonempty = [c for c in chunks if c.size]
    if not nonempty:
        return np.array([], dtype=float)
    return np.concatenate(nonempty)


def shannon_vector_from_table(table: pd.DataFrame) -> np.ndarray:
    from samovar.abundance import abundance_to_matrix, is_abundance_table, normalize_abundance_table

    if table is None or getattr(table, "empty", True):
        return np.array([], dtype=float)
    if is_abundance_table(table) or "taxid" in getattr(table, "columns", []):
        work = normalize_abundance_table(table)
        mat = _drop_unclassified_rows(abundance_to_matrix(work))
    else:
        return np.array([], dtype=float)
    if mat.empty:
        return np.array([], dtype=float)
    values: List[float] = []
    for col in mat.columns:
        values.append(shannon_entropy(mat[col].to_numpy(dtype=float)))
    return np.asarray(values, dtype=float)


def shannon_vector_from_tables(tables: Dict[str, pd.DataFrame]) -> np.ndarray:
    """Shannon diversity per (annotator table, N_* sample column)."""
    chunks = [shannon_vector_from_table(table) for table in (tables or {}).values()]
    nonempty = [c for c in chunks if c.size]
    if not nonempty:
        return np.array([], dtype=float)
    return np.concatenate(nonempty)


def shannon_vector_from_annotation_annotator(data: pd.DataFrame, annotator: str) -> np.ndarray:
    from samovar.abundance import input_to_abundance_tables

    tables = input_to_abundance_tables(data)
    if annotator in tables:
        return shannon_vector_from_table(tables[annotator])
    if len(tables) == 1:
        return shannon_vector_from_table(next(iter(tables.values())))
    return np.array([], dtype=float)


IDENTITY_REASON = "identity copy is not comparable with itself"


def _fractions(table: Any) -> Optional[pd.DataFrame]:
    from samovar.abundance import abundance_to_matrix

    if not isinstance(table, pd.DataFrame) or table.empty:
        return None
    matrix = abundance_to_matrix(table)
    if matrix.empty:
        return None
    totals = matrix.sum(axis=0)
    fractions = matrix.div(totals.where(totals > 0), axis=1).fillna(0.0)
    fractions.index = fractions.index.astype(str)
    return fractions.sort_index()


def compositions_match(observed: Any, generated: Any) -> bool:
    """True when two abundance tables have the same sample composition."""
    left = _fractions(observed)
    right = _fractions(generated)
    if left is None or right is None:
        return False
    if {str(column) for column in left.columns} != {str(column) for column in right.columns}:
        return False
    right = right[list(left.columns)]
    if set(left.index) != set(right.index):
        return False
    right = right.reindex(left.index)
    return bool(
        np.allclose(
            left.to_numpy(dtype=float),
            right.to_numpy(dtype=float),
            atol=1e-8,
            equal_nan=True,
        )
    )


def _mark_identity(score: Dict[str, Any], observed: Any, generated: Any) -> Dict[str, Any]:
    if compositions_match(observed, generated):
        score["ok"] = False
        score["reason"] = IDENTITY_REASON
    return score


def ks_shannon(
    observed: np.ndarray,
    generated: np.ndarray,
) -> Dict[str, Any]:
    """Two-sample KS test; ``rank_value`` is the statistic (lower is better)."""
    obs = np.asarray(observed, dtype=float)
    gen = np.asarray(generated, dtype=float)
    obs = obs[np.isfinite(obs)]
    gen = gen[np.isfinite(gen)]
    n_obs, n_gen = int(obs.size), int(gen.size)
    if n_obs == 0 or n_gen == 0:
        return _candidate_row(
            scorer="shannon_ks",
            rank_value=1.0,
            metric=1.0,
            metric_name="ks_statistic",
            pvalue=0.0,
            n_observed=n_obs,
            n_generated=n_gen,
            ks_statistic=1.0,
        )
    from scipy.stats import ks_2samp

    result = ks_2samp(obs, gen, alternative="two-sided", mode="auto")
    stat = float(result.statistic)
    pvalue = float(result.pvalue)
    if not math.isfinite(stat):
        stat = 1.0
    if not math.isfinite(pvalue):
        pvalue = 0.0
    return _candidate_row(
        scorer="shannon_ks",
        rank_value=stat,
        metric=stat,
        metric_name="ks_statistic",
        pvalue=pvalue,
        n_observed=n_obs,
        n_generated=n_gen,
        ks_statistic=stat,
        observed_shannon=[float(x) for x in obs],
        generated_shannon=[float(x) for x in gen],
    )


_FORBIDDEN_DISTRIBUTION_COLUMNS = frozenset({"true", "taxid_samovar"})


def _distribution_frame(source: Any) -> pd.DataFrame:
    if isinstance(source, pd.DataFrame):
        return source
    frame = getattr(source, "DataFrame", None)
    if isinstance(frame, pd.DataFrame):
        return frame
    raise TypeError("distribution score expects a DataFrame or an Annotation")


def _distribution_token(value: Any) -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    if isinstance(value, (bool, np.bool_)):
        return str(value)
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, (float, np.floating)) and math.isfinite(float(value)):
        number = float(value)
        if number.is_integer():
            return str(int(number))
    return str(value).strip()


def _bray_curtis_frequencies(left: pd.Series, right: pd.Series) -> float:
    """Bray–Curtis on normalized value frequencies. Identical proportions score 0."""
    left_counts = left.map(_distribution_token).value_counts()
    right_counts = right.map(_distribution_token).value_counts()
    keys = left_counts.index.union(right_counts.index)
    observed = left_counts.reindex(keys, fill_value=0).to_numpy(dtype=float)
    generated = right_counts.reindex(keys, fill_value=0).to_numpy(dtype=float)
    observed_total = float(observed.sum())
    generated_total = float(generated.sum())
    if observed_total <= 0 or generated_total <= 0:
        raise ValueError("distribution score needs rows in both annotations")
    observed /= observed_total
    generated /= generated_total
    denominator = float(observed.sum() + generated.sum())
    return float(np.abs(observed - generated).sum() / denominator)


def score_annotation_distributions(left: Any, right: Any, columns: Sequence[str]) -> float:
    """Mean Bray–Curtis distance between value distributions of the named columns.

    ``left`` and ``right`` are annotation tables or ``Annotation`` objects
    (``initial`` against the regenerated table used to train). ``columns`` are
    the training features to compare. ``true`` and ``taxid_SAMOVAR`` are not
    features. A column that is not listed does not affect the score. 0 means
    the selected distributions match.
    """
    selected = [str(column) for column in columns]
    if not selected:
        raise ValueError("distribution score needs at least one column")
    for name in selected:
        if name.strip().lower() in _FORBIDDEN_DISTRIBUTION_COLUMNS:
            raise ValueError(f"{name} cannot be a distribution column")
    left_frame = _distribution_frame(left)
    right_frame = _distribution_frame(right)
    if left_frame.empty or right_frame.empty:
        raise ValueError("distribution score needs rows in both annotations")
    distances = []
    for name in selected:
        if name not in left_frame.columns or name not in right_frame.columns:
            raise ValueError(f"distribution column {name} is missing from one annotation")
        distances.append(_bray_curtis_frequencies(left_frame[name], right_frame[name]))
    return float(np.mean(distances))


def _candidate_row(
    *,
    scorer: str,
    rank_value: float,
    metric: Optional[float] = None,
    metric_name: str = "rank_value",
    ok: bool = True,
    mode: Optional[str] = None,
    annotator: Optional[str] = None,
    pvalue: float = 0.0,
    n_observed: int = 0,
    n_generated: int = 0,
    error: Optional[str] = None,
    **extra: Any,
) -> Dict[str, Any]:
    """Shared table-scorer row: same keys for shannon_ks and sparsedossa2_cv."""
    row: Dict[str, Any] = {
        "scorer": scorer,
        "ok": bool(ok),
        "rank_value": float(rank_value) if math.isfinite(float(rank_value)) else 1.0e9,
        "metric": metric if metric is None or math.isfinite(float(metric)) else None,
        "metric_name": metric_name,
        "pvalue": float(pvalue) if pvalue is not None and math.isfinite(float(pvalue)) else 0.0,
        "n_observed": int(n_observed),
        "n_generated": int(n_generated),
    }
    if mode is not None:
        row["mode"] = mode
    if annotator is not None:
        row["annotator"] = annotator
    if error:
        row["error"] = str(error)[-2000:]
    if extra.get("ks_statistic") is not None:
        row["ks_statistic"] = extra["ks_statistic"]
    if extra.get("cv_goodness_of_fit") is not None:
        row["cv_goodness_of_fit"] = extra["cv_goodness_of_fit"]
    for key in ("observed_shannon", "generated_shannon", "details"):
        if key in extra and extra[key] is not None:
            row[key] = extra[key]
    return row


def canonicalize_table_scorer(name: Optional[str]) -> str:
    key = str(name or "shannon_ks").strip()
    low = key.lower().replace("-", "_")
    if low in {"sparsedossa2_cv", "sparsedossa2", "sd2_cv", "fitcv"}:
        return "sparsedossa2_cv"
    if low in {"shannon_ks", "ks", "shannon", "alpha_ks"}:
        return "shannon_ks"
    if low in {"bray_ks", "bray", "bray_curtis_ks"}:
        return "bray_ks"
    if not key:
        return "shannon_ks"
    try:
        matched, _spec = lookup_table_scorer(key)
        return matched
    except MissingTableScorerError:
        pass
    raise ValueError(
        f"Unknown table scorer {name!r}. Built-in: shannon_ks, sparsedossa2_cv, bray_ks. "
        "Or import one with `samovar tools import --type table-scoring` and pass its name to --table-score."
    )


def _tables_to_matrices(tables: Dict[str, pd.DataFrame]) -> Dict[str, pd.DataFrame]:
    from samovar.abundance import abundance_to_matrix, is_abundance_table, normalize_abundance_table

    matrices: Dict[str, pd.DataFrame] = {}
    for name, table in (tables or {}).items():
        if table is None or getattr(table, "empty", True):
            continue
        if is_abundance_table(table) or "taxid" in table.columns:
            mat = abundance_to_matrix(normalize_abundance_table(table))
        else:
            continue
        if mat is None or mat.empty:
            continue
        matrices[str(name)] = mat
    return matrices


def score_sparsedossa2_cv(
    annotation: pd.DataFrame,
    tables: Dict[str, pd.DataFrame],
    config: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """fitCV_SparseDOSSA2 on generated feature×sample tables. Higher GOF is better."""
    _ = annotation
    from samovar.sparsedossa2 import fitcv_score_matrix

    details: List[Dict[str, Any]] = []
    scores: List[float] = []
    for name, matrix in _tables_to_matrices(tables).items():
        payload = dict(fitcv_score_matrix(matrix, config=config or {}))
        payload["annotator"] = name
        details.append(payload)
        val = payload.get("cv_goodness_of_fit")
        try:
            num = float(val)
        except (TypeError, ValueError):
            num = float("nan")
        if math.isfinite(num):
            scores.append(num)
    if scores:
        mean = float(sum(scores) / len(scores))
        rank = -mean
    else:
        mean = float("nan")
        rank = 1.0e9
    n_gen = int(sum(m.shape[1] for m in _tables_to_matrices(tables).values()))
    n_obs = int(sum(m.shape[0] for m in _tables_to_matrices(tables).values()))
    return _candidate_row(
        scorer="sparsedossa2_cv",
        rank_value=rank,
        metric=mean if math.isfinite(mean) else None,
        metric_name="cv_goodness_of_fit",
        n_observed=n_obs,
        n_generated=n_gen,
        cv_goodness_of_fit=mean if math.isfinite(mean) else None,
        ok=bool(scores),
        details=details,
    )


def _cv_cell_matrix(
    left: pd.DataFrame,
    right: pd.DataFrame,
    same: bool,
) -> pd.DataFrame:
    from samovar.sparsedossa2 import concat_aligned_matrices

    if same:
        return left
    return concat_aligned_matrices(left, right)


def score_sparsedossa2_cv_grid(
    tables_by_mode: Dict[str, Dict[str, pd.DataFrame]],
    annotator: str,
    modes: Sequence[str],
    config: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """fitCV grid for one annotation table: methods × methods.

    Diagonal cells score that method's table. Off-diagonal cells score the
    sample-concatenated pair of two methods (same annotator only).
    """
    from samovar.sparsedossa2 import fitcv_score_jobs

    matrices: Dict[str, pd.DataFrame] = {}
    for mode in modes:
        tables = tables_by_mode.get(mode) or {}
        mats = _tables_to_matrices({annotator: tables[annotator]} if annotator in tables else {})
        if annotator in mats:
            matrices[mode] = mats[annotator]
    jobs: List[tuple] = []
    keys: List[tuple] = []
    for mode_i in modes:
        if mode_i not in matrices:
            continue
        for mode_j in modes:
            if mode_j not in matrices:
                continue
            key = f"{mode_i}__vs__{mode_j}"
            cell = _cv_cell_matrix(matrices[mode_i], matrices[mode_j], mode_i == mode_j)
            jobs.append((key, cell))
            keys.append((mode_i, mode_j, key))
    payloads = fitcv_score_jobs(jobs, config=config) if jobs else {}
    grid: Dict[str, Dict[str, Any]] = {m: {} for m in modes}
    diag_rows: List[Dict[str, Any]] = []
    for mode_i, mode_j, key in keys:
        payload = dict(payloads.get(key) or {})
        val = payload.get("cv_goodness_of_fit")
        try:
            num = float(val)
        except (TypeError, ValueError):
            num = float("nan")
        grid[mode_i][mode_j] = num
        if mode_i == mode_j:
            rank = -num if math.isfinite(num) else 1.0e9
            mat = matrices.get(mode_i)
            diag_rows.append(
                _candidate_row(
                    scorer="sparsedossa2_cv",
                    rank_value=rank,
                    metric=num if math.isfinite(num) else None,
                    metric_name="cv_goodness_of_fit",
                    ok=math.isfinite(num),
                    mode=mode_i,
                    annotator=annotator,
                    n_observed=int(mat.shape[0]) if mat is not None else 0,
                    n_generated=int(mat.shape[1]) if mat is not None else 0,
                    cv_goodness_of_fit=num if math.isfinite(num) else None,
                    error=payload.get("error"),
                    details=payload,
                )
            )
    winner = pick_best_table_method(diag_rows)
    if not winner:
        for mode in modes:
            if mode in matrices:
                winner = mode
                break
    return {
        "scorer": "sparsedossa2_cv",
        "annotator": annotator,
        "winner": winner,
        "score_matrix": grid,
        "cv_matrix": grid,
        "candidates": diag_rows,
        "metric_name": "cv_goodness_of_fit",
    }


def score_shannon_ks_annotator(
    annotation: pd.DataFrame,
    tables_by_mode: Dict[str, Dict[str, pd.DataFrame]],
    annotator: str,
    modes: Sequence[str],
) -> Dict[str, Any]:
    from samovar.abundance import input_to_abundance_tables

    observed_tables = input_to_abundance_tables(annotation)
    observed_table = observed_tables.get(annotator)
    if observed_table is None and len(observed_tables) == 1:
        observed_table = next(iter(observed_tables.values()))
    observed = shannon_vector_from_annotation_annotator(annotation, annotator)
    generated_by_mode: Dict[str, np.ndarray] = {}
    rows: List[Dict[str, Any]] = []
    for mode in modes:
        table = (tables_by_mode.get(mode) or {}).get(annotator)
        generated = shannon_vector_from_table(table) if table is not None else np.array([])
        generated_by_mode[mode] = generated
        score = _mark_identity(ks_shannon(observed, generated), observed_table, table)
        score["mode"] = mode
        score["annotator"] = annotator
        score["ok"] = bool(table is not None and not getattr(table, "empty", True)) and score.get("ok", True)
        rows.append(score)
    grid: Dict[str, Dict[str, Any]] = {m: {} for m in modes}
    for mode_i in modes:
        for mode_j in modes:
            if mode_i == mode_j:
                grid[mode_i][mode_j] = next(
                    (r.get("ks_statistic") for r in rows if r.get("mode") == mode_i),
                    None,
                )
            else:
                pair = ks_shannon(generated_by_mode.get(mode_i, np.array([])), generated_by_mode.get(mode_j, np.array([])))
                grid[mode_i][mode_j] = pair.get("ks_statistic")
    return {
        "scorer": "shannon_ks",
        "annotator": annotator,
        "winner": pick_best_table_method(rows),
        "score_matrix": grid,
        "cv_matrix": grid,
        "candidates": rows,
        "metric_name": "ks_statistic",
    }


def _bray_vector_from_tables(tables: Dict[str, pd.DataFrame]) -> np.ndarray:
    chunks = [pairwise_bray_curtis(table) for table in (tables or {}).values()]
    nonempty = [c for c in chunks if c.size]
    if not nonempty:
        return np.array([], dtype=float)
    return np.concatenate(nonempty)


def pairwise_bray_curtis(table: pd.DataFrame) -> np.ndarray:
    """Upper-triangle Bray–Curtis distances between sample columns."""
    from samovar.abundance import abundance_to_matrix, normalize_abundance_table

    if table is None or getattr(table, "empty", True):
        return np.array([], dtype=float)
    mat = _drop_unclassified_rows(abundance_to_matrix(normalize_abundance_table(table)))
    if mat.shape[1] < 2:
        return np.array([], dtype=float)
    arr = np.maximum(mat.to_numpy(dtype=float), 0.0)
    dists: List[float] = []
    n = arr.shape[1]
    for i in range(n):
        for j in range(i + 1, n):
            num = float(np.abs(arr[:, i] - arr[:, j]).sum())
            den = float(arr[:, i].sum() + arr[:, j].sum())
            dists.append(num / den if den else 0.0)
    return np.asarray(dists, dtype=float)


def ks_bray(observed: pd.DataFrame, generated: pd.DataFrame) -> Dict[str, Any]:
    """KS test on pairwise Bray–Curtis distances (lower D is a closer community)."""
    row = ks_shannon(pairwise_bray_curtis(observed), pairwise_bray_curtis(generated))
    row["scorer"] = "bray_ks"
    return row


def score_bray_ks_annotator(
    annotation: Any,
    tables_by_mode: Dict[str, Dict[str, pd.DataFrame]],
    annotator: str,
    modes: Sequence[str],
) -> Dict[str, Any]:
    from samovar.abundance import input_to_abundance_tables

    observed_tables = input_to_abundance_tables(annotation)
    observed = observed_tables.get(annotator)
    if observed is None and len(observed_tables) == 1:
        observed = next(iter(observed_tables.values()))
    generated_by_mode: Dict[str, pd.DataFrame] = {}
    rows: List[Dict[str, Any]] = []
    for mode in modes:
        table = (tables_by_mode.get(mode) or {}).get(annotator)
        generated_by_mode[mode] = table if table is not None else pd.DataFrame()
        score = _mark_identity(
            ks_bray(observed if observed is not None else pd.DataFrame(), generated_by_mode[mode]),
            observed,
            table,
        )
        score["mode"] = mode
        score["annotator"] = annotator
        score["ok"] = bool(table is not None and not getattr(table, "empty", True)) and score.get("ok", True)
        rows.append(score)
    grid: Dict[str, Dict[str, Any]] = {m: {} for m in modes}
    for mode_i in modes:
        for mode_j in modes:
            if mode_i == mode_j:
                grid[mode_i][mode_j] = next(
                    (r.get("ks_statistic") for r in rows if r.get("mode") == mode_i),
                    None,
                )
            else:
                pair = ks_bray(generated_by_mode.get(mode_i), generated_by_mode.get(mode_j))
                grid[mode_i][mode_j] = pair.get("ks_statistic")
    return {
        "scorer": "bray_ks",
        "annotator": annotator,
        "winner": pick_best_table_method(rows),
        "score_matrix": grid,
        "cv_matrix": grid,
        "candidates": rows,
        "metric_name": "ks_statistic",
    }


def _load_imported_table_scorer(name: str) -> Any:
    import importlib.util

    from samovar.main_config import tool_path

    matched, spec = lookup_table_scorer(name)
    path = Path(tool_path(spec, matched)).expanduser()
    if path.suffix.lower() != ".py" or not path.is_file():
        raise ValueError(
            f"Imported table scorer {name!r} must be a Python module with "
            "score_annotator() or score_table() "
            "(annotation --type scoring is a different contract)."
        )
    loaded = importlib.util.spec_from_file_location(f"samovar_table_scorer_{matched}", path)
    if loaded is None or loaded.loader is None:
        raise ValueError(f"Cannot load table scorer {path}")
    module = importlib.util.module_from_spec(loaded)
    sys.modules[loaded.name] = module
    loaded.loader.exec_module(module)
    return module


def score_imported_annotator(
    name: str,
    annotation: Any,
    tables_by_mode: Dict[str, Dict[str, pd.DataFrame]],
    annotator: str,
    modes: Sequence[str],
    config: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Same ranking block as shannon_ks, filled by an imported --type table-scoring module."""
    module = _load_imported_table_scorer(name)
    cfg = dict(config or {})
    fn_ann = getattr(module, "score_annotator", None)
    if callable(fn_ann):
        block = fn_ann(annotation, tables_by_mode, annotator, list(modes), cfg)
        if not isinstance(block, dict):
            raise TypeError(f"{name}.score_annotator() must return a dict")
        block.setdefault("scorer", name)
        block.setdefault("annotator", annotator)
        block.setdefault("metric_name", "rank_value")
        return block
    fn_one = getattr(module, "score_table", None)
    if not callable(fn_one):
        raise ValueError(
            f"Imported scorer {name!r} needs score_annotator(...) or score_table(observed, generated, config). "
            "The annotation-stage score(inputs, dest, config) hook is not used for table regenerate."
        )
    from samovar.abundance import input_to_abundance_tables

    observed_tables = input_to_abundance_tables(annotation)
    observed = observed_tables.get(annotator)
    if observed is None and len(observed_tables) == 1:
        observed = next(iter(observed_tables.values()))
    rows: List[Dict[str, Any]] = []
    for mode in modes:
        generated = (tables_by_mode.get(mode) or {}).get(annotator)
        raw = fn_one(
            observed if observed is not None else pd.DataFrame(),
            generated if generated is not None else pd.DataFrame(),
            cfg,
        )
        if not isinstance(raw, dict):
            raise TypeError(f"{name}.score_table() must return a dict")
        row = dict(raw)
        row.setdefault("scorer", name)
        row["mode"] = mode
        row["annotator"] = annotator
        row.setdefault("ok", generated is not None and not getattr(generated, "empty", True))
        if "rank_value" not in row:
            row["rank_value"] = float(row.get("metric") or row.get("ks_statistic") or 1.0e9)
        rows.append(row)
    return {
        "scorer": name,
        "annotator": annotator,
        "winner": pick_best_table_method(rows),
        "score_matrix": {},
        "cv_matrix": {},
        "candidates": rows,
        "metric_name": str(rows[0].get("metric_name") or "rank_value") if rows else "rank_value",
    }


def rank_methods_per_annotator(
    annotation: pd.DataFrame,
    tables_by_mode: Dict[str, Dict[str, pd.DataFrame]],
    scorer: Optional[str] = None,
    config: Optional[Dict[str, Any]] = None,
    modes: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    """Score regeneration methods independently for each annotation table."""
    kind = canonicalize_table_scorer(scorer)
    mode_list = list(modes or tables_by_mode.keys())
    annotators: List[str] = []
    seen = set()
    for tables in tables_by_mode.values():
        for name in tables or {}:
            if name not in seen:
                seen.add(name)
                annotators.append(name)
    by_annotator: Dict[str, Any] = {}
    winner_by_annotator: Dict[str, str] = {}
    mixed: Dict[str, pd.DataFrame] = {}
    for annotator in annotators:
        if kind == "sparsedossa2_cv":
            block = score_sparsedossa2_cv_grid(
                tables_by_mode, annotator, mode_list, config=config
            )
            unsupported = [
                row for row in block["candidates"]
                if (row.get("details") or {}).get("status") == "unsupported"
            ]
            if unsupported:
                reason = "; ".join(
                    f"{row['mode']}: {row['error']}" for row in unsupported
                )
                warnings.warn(
                    f"{annotator}: {reason}. Comparing all candidates with shannon_ks.",
                    RuntimeWarning,
                )
                cv_block = block
                block = score_shannon_ks_annotator(
                    annotation, tables_by_mode, annotator, mode_list
                )
                block.update(
                    requested_scorer=kind,
                    fallback_reason=reason,
                    sparsedossa2_cv=cv_block,
                )
        elif kind == "shannon_ks":
            block = score_shannon_ks_annotator(
                annotation, tables_by_mode, annotator, mode_list
            )
        elif kind == "bray_ks":
            block = score_bray_ks_annotator(
                annotation, tables_by_mode, annotator, mode_list
            )
        else:
            block = score_imported_annotator(
                kind, annotation, tables_by_mode, annotator, mode_list, config=config
            )
        by_annotator[annotator] = block
        winner = block.get("winner")
        if winner:
            winner_by_annotator[annotator] = str(winner)
            table = (tables_by_mode.get(winner) or {}).get(annotator)
            if table is not None and not table.empty:
                mixed[annotator] = table
        if annotator not in mixed:
            for mode in mode_list:
                if any(
                    row.get("mode") == mode and row.get("reason") == IDENTITY_REASON
                    for row in block.get("candidates") or []
                ):
                    continue
                table = (tables_by_mode.get(mode) or {}).get(annotator)
                if table is not None and not table.empty:
                    mixed[annotator] = table
                    winner_by_annotator.setdefault(annotator, str(mode))
                    break
    winners = list(winner_by_annotator.values())
    overall = winners[0] if winners and all(w == winners[0] for w in winners) else "mixed"
    flat = []
    for block in by_annotator.values():
        flat.extend(block.get("candidates") or [])
    metric_names = {block["metric_name"] for block in by_annotator.values()
                    if block.get("metric_name")}
    metric_name = next(iter(metric_names), "rank_value") if len(metric_names) <= 1 else "mixed"
    effective_scorers = {block["scorer"] for block in by_annotator.values()}
    return {
        "scorer": next(iter(effective_scorers), kind) if len(effective_scorers) <= 1 else "mixed",
        "requested_scorer": kind,
        "winner": overall,
        "winner_by_annotator": winner_by_annotator,
        "by_annotator": by_annotator,
        "candidates": flat,
        "tables": mixed,
        "metric_name": metric_name,
    }


def score_generated_tables(
    annotation: pd.DataFrame,
    tables: Dict[str, pd.DataFrame],
    scorer: Optional[str] = None,
    config: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    kind = canonicalize_table_scorer(scorer)
    if kind == "shannon_ks":
        return ks_shannon(
            shannon_vector_from_annotation(annotation),
            shannon_vector_from_tables(tables),
        )
    if kind == "bray_ks":
        from samovar.abundance import input_to_abundance_tables

        row = ks_shannon(
            _bray_vector_from_tables(input_to_abundance_tables(annotation)),
            _bray_vector_from_tables(tables),
        )
        row["scorer"] = "bray_ks"
        return row
    if kind == "sparsedossa2_cv":
        return score_sparsedossa2_cv(annotation, tables, config=config)
    ranked = rank_methods_per_annotator(
        annotation, {"_one": tables}, scorer=kind, config=config, modes=["_one"]
    )
    cands = list(ranked.get("candidates") or [])
    if not cands:
        raise ValueError(f"Imported table scorer {kind!r} returned no candidates")
    return min(cands, key=lambda r: float(r.get("rank_value", 1.0e9)))


def pick_best_table_method(rows: Sequence[Dict[str, Any]]) -> Optional[str]:
    """Smallest KS statistic, then largest p-value, then original order."""
    ranked = []
    for index, row in enumerate(rows):
        if not row.get("ok", True):
            continue
        ranked.append(
            (
                float(row.get("rank_value", 1.0)),
                -float(row.get("pvalue", 0.0)),
                index,
                str(row.get("mode") or ""),
            )
        )
    if not ranked:
        return None
    ranked.sort()
    return ranked[0][3]


def write_table_selection(
    dest: PathLike,
    payload: Dict[str, Any],
) -> Path:
    path = Path(dest)
    path.parent.mkdir(parents=True, exist_ok=True)

    path.write_text(_selection_text(payload), encoding="utf-8")
    return path


def _selection_text(payload):
    def _sanitize(obj: Any) -> Any:
        if isinstance(obj, dict):
            return {str(k): _sanitize(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [_sanitize(v) for v in obj]
        if isinstance(obj, float) and not math.isfinite(obj):
            return None
        if isinstance(obj, (np.floating, np.integer)):
            val = obj.item()
            if isinstance(val, float) and not math.isfinite(val):
                return None
            return val
        if isinstance(obj, np.ndarray):
            return _sanitize(obj.tolist())
        return obj

    return json.dumps(_sanitize(payload), indent=2) + "\n"


CANDIDATE_KEYS = (
    "scorer",
    "ok",
    "rank_value",
    "metric",
    "metric_name",
    "pvalue",
    "n_observed",
    "n_generated",
)


def _grid_to_frame(grid: Dict[str, Dict[str, Any]], modes: Sequence[str]) -> pd.DataFrame:
    rows = []
    for mode_i in modes:
        row = []
        for mode_j in modes:
            val = (grid.get(mode_i) or {}).get(mode_j)
            try:
                num = float(val)
            except (TypeError, ValueError):
                num = float("nan")
            row.append(num if math.isfinite(num) else np.nan)
        rows.append(row)
    return pd.DataFrame(rows, index=list(modes), columns=list(modes))


def table_score_plot_dirs(abundance_dir: PathLike) -> List[Path]:
    out = Path(abundance_dir)
    dirs = [out / "table_score_plots"]
    if out.name == ".regenerated_abundance":
        parent = out.parent
        run = parent.parent if parent.name == "regenerated" else parent
        dirs.append(run / "regenerated_annotations_plots")
    return dirs


def _save_table_score_heatmap_png(matrix: pd.DataFrame, path: Path, title: str, xlabel: str, ylabel: str) -> None:
    try:
        from samovar.viz_annotation import _use_agg_backend
    except Exception:
        return
    try:
        _use_agg_backend()
        import matplotlib.pyplot as plt
        from matplotlib.colors import LinearSegmentedColormap
    except Exception:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    # cnsplots sets savefig.transparent; that drops axis labels on a dark viewer
    # and masked NaNs then look like a 1×1 heatmap.
    plt.rcParams["savefig.transparent"] = False
    values = matrix.to_numpy(dtype=float)
    n_rows, n_cols = values.shape
    n = max(n_rows, n_cols, 1)
    fig, ax = plt.subplots(
        figsize=(max(5.2, 0.95 * n + 2.2), max(4.4, 0.75 * n + 2.0)),
        facecolor="white",
    )
    ax.set_facecolor("white")
    cmap = LinearSegmentedColormap.from_list("samovar_table_score", ["#F7FCF5", "#78C679", "#004529"])
    cmap.set_bad("#D9D9D9")
    masked = np.ma.masked_invalid(values)
    im = ax.imshow(masked, cmap=cmap, aspect="equal", origin="upper")
    ax.set_xticks(range(n_cols))
    ax.set_yticks(range(n_rows))
    ax.set_xticklabels([str(c) for c in matrix.columns], rotation=35, ha="right", color="black")
    ax.set_yticklabels([str(c) for c in matrix.index], color="black")
    ax.set_xlabel(xlabel, color="black")
    ax.set_ylabel(ylabel, color="black")
    ax.set_title(title, color="black")
    ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.5)
    ax.tick_params(which="minor", bottom=False, left=False)
    finite = values[np.isfinite(values)]
    dark_cut = float(np.nanmedian(finite)) if finite.size else 0.0
    for i in range(n_rows):
        for j in range(n_cols):
            val = values[i, j]
            if not math.isfinite(float(val)):
                label, color = "—", "black"
            else:
                label = f"{val:.2f}"
                color = "white" if val >= dark_cut and finite.size > 1 else "black"
            ax.text(j, i, label, ha="center", va="center", color=color, fontsize=8)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(
        path,
        dpi=150,
        bbox_inches="tight",
        facecolor="white",
        transparent=False,
        edgecolor="none",
    )
    plt.close("all")


def _table_signature(payload, pages):
    from hashlib import sha256

    return {'selection': sha256(_selection_text(payload).encode()).hexdigest(),
            'pages': {p.name: sha256(p.read_bytes()).hexdigest() for p in pages}}


def current_table_views(payload, primary, mirror, style):
    """Reuse the earlier table stage only if both complete copies still match."""
    suffix = '.png' if style == 'cnsplots' else '.html'
    try:
        saved = json.loads((primary / '.table-views.json').read_text())
        for folder in (primary, mirror):
            pages = [p for p in folder.glob('TableScore_*') if p.suffix in {'.png', '.html'}]
            if not pages or any(p.suffix != suffix for p in pages) or saved != _table_signature(payload, pages):
                return False
    except (OSError, ValueError):
        return False
    return True


class TableExportError(RuntimeError):
    """The numeric report is complete but at least one figure is missing."""


def publish_table_scores(payload, abundance_dir, config, *, candidates=None, winners=None):
    """Keep numerical failures fatal, and report optional figure errors separately."""
    import logging

    folders = table_score_plot_dirs(abundance_dir)
    selections = [Path(abundance_dir) / 'table_selection.json']
    if winners is not None:
        from samovar.regenerate import _table_stem

        payload = {**payload, 'published_tables': [_table_stem(name) for name in winners]}
    if candidates is not None:
        selections.append(Path(candidates) / 'table_selection.json')
    try:
        write_table_score_plots(payload, folders[0], config, selections=selections, winners=winners,
                                mirror=folders[1] if len(folders) > 1 else None)
    except TableExportError as exc:
        logging.getLogger(__name__).warning('%s', exc)


def write_table_score_plots(
    payload: Dict[str, Any],
    dest: PathLike,
    config: Optional[Dict[str, Any]] = None,
    *, strict: bool = False, mirror: Optional[PathLike] = None, selections=(), winners=None,
) -> List[Path]:
    """MultiQC JSON plus optional cnsplots PNG / Altair HTML for table scoring."""
    from tempfile import TemporaryDirectory
    from shutil import copyfile
    from os.path import commonpath
    from samovar.score_views import STYLES, _install_pages, selected_styles

    out = Path(dest)
    out.mkdir(parents=True, exist_ok=True)
    # Respect explicit plot backends from pre-viz.style table scoring configs.
    config = config or {}
    backends = {str(x).strip().lower() for x in config.get('scoring_tools') or ()}
    backends &= {'cnsplots', 'altair', 'matplotlib'}
    style = (config.get('viz') or {}).get('style')
    automatic = style is None and not backends
    choices = STYLES if automatic else (selected_styles(style) if style else sorted(backends))
    formats = dict.fromkeys('png' if s in {'matplotlib', 'cnsplots'} else 'html' for s in choices)
    folders = [out] if mirror is None else [out, Path(mirror)]
    root = Path(commonpath([*folders, *selections]))
    written = []
    if not strict:
        # Build one numerical report; commit it and its mirror before rendering.
        with TemporaryDirectory(dir=root) as tmp:
            staging = Path(tmp)
            primary = staging / out.relative_to(root)
            reports = _table_panels(payload, primary, set())
            if mirror is not None:
                secondary = staging / folders[1].relative_to(root)
                secondary.mkdir(parents=True, exist_ok=True)
                reports += [copyfile(report, secondary / report.name) for report in reports]
            obsolete = [path for folder in folders for path in folder.glob('TableScore_*_mqc.json')]
            # Retire old figures with changed numerical data, not with a
            # style-only retry of the same result (which can roll back).
            prior = {p.relative_to(root): p.read_bytes() for p in obsolete}
            if prior != {p.relative_to(staging): p.read_bytes() for p in reports}:
                obsolete.extend(p for folder in folders for p in folder.glob('TableScore_*')
                                if p.suffix in {'.png', '.html'})
            # prepare redraws from the selection; MultiQC reads the reports.
            # Roll both readers back to the same result on a failed rename.
            saved = [write_table_selection(staging / path.relative_to(root), payload) for path in selections]
            if winners is not None:
                from samovar.abundance import write_abundance_dir
                from samovar.regenerate import _table_stem

                # Only retire previously published CSVs. Unrelated files
                # sharing this directory are not part of the transaction.
                selection = selections[0]
                if selection.is_file():
                    previous = json.loads(selection.read_text())
                    names = previous.get('published_tables')
                    if names is None:
                        # A legacy candidate need not have been published.
                        # Never infer ownership from by_annotator alone.
                        names = set(previous.get('winner_by_annotator') or {})
                        unknown = set(previous.get('by_annotator') or {}) - names
                        ambiguous = any((selection.parent / f'{_table_stem(name)}.csv').exists() for name in unknown)
                        if ambiguous or (not names and any(selection.parent.glob('*.csv'))):
                            raise ValueError('Cannot identify previously published tables; use a fresh output directory')
                    obsolete.extend(selection.parent / f'{_table_stem(name)}.csv' for name in names)

                # Stage winner CSVs beside the authoritative selection. No
                # live file changes until every numerical output is ready.
                winner_dir = saved[0].parent
                write_abundance_dir(winner_dir, winners)
                saved.extend(sorted(winner_dir.glob('*.csv')))
            written.extend(_install_pages(staging, root, [*saved, *reports], obsolete))
    errors = []
    for ext in formats:
        try:
            with TemporaryDirectory(dir=root) as tmp:
                staging = Path(tmp)
                primary = staging / out.relative_to(root)
                backend = 'cnsplots' if ext == 'png' else 'altair'
                _table_panels(payload, primary, {backend})
                pages = list(primary.glob(f'TableScore_*.{ext}'))
                if mirror is not None:
                    secondary = staging / folders[1].relative_to(root)
                    secondary.mkdir(parents=True, exist_ok=True)
                    pages += [copyfile(page, secondary / page.name) for page in pages]
                obsolete = [path for folder in folders for path in folder.glob('TableScore_*')
                            if path.suffix in {'.png', '.html'} and
                            (automatic or path.suffix == '.' + ext or path.suffix[1:] not in formats)]
                if automatic and mirror is not None:
                    marker = primary / '.table-views.json'
                    marker.write_text(json.dumps(_table_signature(payload, pages)))
                    pages.append(marker)
                written.extend(p for p in _install_pages(staging, root, pages, obsolete) if p.suffix != '.json')
            if automatic:
                return written
        except Exception as exc:
            errors.append(f'{ext}: {exc}')
    if errors:
        raise TableExportError('Incomplete TableScore export: ' + '; '.join(errors))
    return written


def _table_panels(payload, dest, backends):
    from samovar.score_views import export_panel
    from samovar.scores import SCORE_DISPLAY, save_scores_altair, save_scores_barplot
    from samovar.stage_report import write_bargraph_mqc, write_heatmap_mqc, write_table_mqc

    out = Path(dest)
    out.mkdir(parents=True, exist_ok=True)
    written: List[Path] = []
    by_annotator = payload.get("by_annotator") or {}
    if not by_annotator and payload.get("candidates"):
        by_annotator = {"all": {"candidates": payload["candidates"], "score_matrix": {}}}
    strict = True
    want_png = bool(backends & {'cnsplots', 'matplotlib'})
    want_html = bool(backends & {'altair', 'opal'})

    all_rows: List[Dict[str, Any]] = []
    fallback_notes: List[str] = [
        f"Unsupported table generator {mode}: {reason}."
        for mode, reason in (payload.get("unsupported") or {}).items()
    ]
    for annotator, block in by_annotator.items():
        if block.get("fallback_reason"):
            fallback_notes.append(
                f"{annotator}: requested {block['requested_scorer']}, "
                f"used {block['scorer']}. {block['fallback_reason']}."
            )
        rows = list(block.get("candidates") or [])
        for row in rows:
            labeled = dict(row)
            labeled["label"] = f"{annotator} / {row.get('mode') or 'method'}"
            all_rows.append(labeled)
        metric_name = str(block.get("metric_name") or payload.get("metric_name") or "rank_value")
        metric_label = SCORE_DISPLAY.get(metric_name, metric_name.replace("_", " "))
        grid = block.get("score_matrix") or block.get("cv_matrix") or {}
        modes = list(grid.keys()) if grid else [str(r.get("mode")) for r in rows if r.get("mode")]
        if grid and modes:
            matrix = _grid_to_frame(grid, modes)
            slug = re.sub(r"[^A-Za-z0-9._-]+", "_", str(annotator)).strip("_") or "annotator"
            mqc = out / f"TableScore_{slug}_mqc.json"
            finite = [v for v in matrix.to_numpy(dtype=float).ravel() if math.isfinite(v)]
            min_value = 0.0 if metric_name == "ks_statistic" else None
            if min_value is None and finite and min(finite) >= 0:
                min_value = 0.0
            write_heatmap_mqc(
                matrix,
                mqc,
                section_name=f"Table score — {annotator}",
                description=(
                    f"{metric_label}: diagonal is that method alone; "
                    "off-diagonal is the two methods concatenated. "
                    "Missing cells are fits that failed, not unused methods."
                ),
                xlab="Method",
                ylab="Method",
                min_value=min_value,
            )
            written.append(mqc)
            if want_png:
                png = out / f'TableScore_{slug}.png'
                if export_panel(png, lambda path: _save_table_score_heatmap_png(
                        matrix, path, f'Table score — {annotator}', 'Method', 'Method'), strict=strict):
                    written.append(png)
            if want_html and matrix.size <= 2500:
                from samovar.viz_annotation import _altair_heatmap, _save_altair

                html = out / f'TableScore_{slug}.html'
                if export_panel(html, lambda path: _save_altair(
                        _altair_heatmap(matrix, f'Table score — {annotator}', 'Method', 'Method'), path), strict=strict):
                    written.append(html)
        if rows:
            series: Dict[str, Dict[str, float]] = {metric_label: {}}
            for row in rows:
                mode = str(row.get("mode") or "method")
                val = row.get(metric_name)
                if val is None:
                    val = row.get("metric")
                if val is None or not math.isfinite(float(val)):
                    continue
                series[metric_label][mode] = float(val)
            if series[metric_label]:
                bars = out / f"TableScore_{re.sub(r'[^A-Za-z0-9._-]+', '_', str(annotator)).strip('_')}_bars_mqc.json"
                write_bargraph_mqc(
                    series,
                    bars,
                    section_name=f"Table score bars — {annotator}",
                    description=metric_label,
                    xlab=metric_label,
                )
                written.append(bars)
                plot_frame = pd.DataFrame(series[metric_label].items(), columns=['annotator', metric_name])
                display = {metric_name: metric_label}
                slug = re.sub(r'[^A-Za-z0-9._-]+', '_', str(annotator)).strip('_')
                if want_png:
                    export_panel(out / f'TableScore_{slug}_bars.png', lambda path: save_scores_barplot(
                        plot_frame, path, title=f'Table score — {annotator}', display=display), strict=strict)
                if want_html:
                    export_panel(out / f'TableScore_{slug}_bars.html', lambda path: save_scores_altair(
                        plot_frame, path, display=display), strict=strict)

    if all_rows:
        table_path = out / "TableScore_quality_scores_mqc.json"
        write_table_mqc(
            all_rows,
            table_path,
            section_name="Table generator scores",
            description=("Per-annotator ranking of table_reads_generator methods. "
                         + " ".join(fallback_notes)),
            col1_header="Annotator / method",
            id_field="label",
            numeric_fields=(
                "metric",
                "rank_value",
                "pvalue",
                "ks_statistic",
                "cv_goodness_of_fit",
                "n_observed",
                "n_generated",
            ),
        )
        written.append(table_path)
    return written


def _candidate_generation_status(dest: Path) -> Dict[str, Any]:
    selection = dest / ".table_candidates" / "table_selection.json"
    if not selection.is_file():
        return {}
    return json.loads(selection.read_text(encoding="utf-8"))


def load_tables_by_mode_from_run(output_dir: PathLike) -> Dict[str, Dict[str, pd.DataFrame]]:
    from samovar.abundance import load_abundance_dir, regenerated_abundance_dir

    dest = regenerated_abundance_dir(output_dir)
    candidates = dest / ".table_candidates"
    status = _candidate_generation_status(dest)
    failed = {
        re.sub(r"[^A-Za-z0-9._-]+", "_", mode)
        for mode in {**(status.get("generate_errors") or {}), **(status.get("unsupported") or {})}
    }
    active = status.get('active_tables')
    tables_by_mode: Dict[str, Dict[str, pd.DataFrame]] = {}
    if candidates.is_dir():
        for child in sorted(candidates.iterdir()):
            if not child.is_dir() or child.name in failed or (active is not None and child.name not in active):
                continue
            loaded = load_abundance_dir(child)
            if active is not None:
                loaded = {name: loaded[name] for name in active[child.name] if name in loaded}
            if loaded:
                tables_by_mode[child.name] = loaded
    if active is not None:
        # The persisted inventory follows generation order. Equal scores and
        # p-values use this order as the last tie-breaker, including on retry.
        return {mode: tables_by_mode[mode] for mode in active if mode in tables_by_mode}
    if not tables_by_mode and not failed:
        loaded = load_abundance_dir(dest)
        if loaded:
            tables_by_mode["generated"] = loaded
    return tables_by_mode


def stage_score_regenerated_tables(
    output_dir: PathLike,
    config: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Checkpoint ``score_regenerated_tables``: rank methods and write winner CSVs."""
    from samovar.abundance import (
        has_abundance_tables,
        load_table_input,
        materialize_observed_abundance,
        observed_abundance_dir,
        regenerated_abundance_dir,
    )

    cfg = dict(config or {})
    root = Path(output_dir)
    observed_dir = observed_abundance_dir(root)
    if not has_abundance_tables(observed_dir):
        materialize_observed_abundance(root)
    observed = load_table_input(observed_dir)
    tables_by_mode = load_tables_by_mode_from_run(root)
    if not tables_by_mode:
        raise FileNotFoundError(
            f"No regenerated abundance tables under {regenerated_abundance_dir(root)}"
        )
    scorer = cfg.get("table_score") or cfg.get("table_reads_scorer") or "shannon_ks"
    ranked = rank_methods_per_annotator(
        observed, tables_by_mode, scorer, config=cfg, modes=list(tables_by_mode)
    )
    mixed = ranked.get("tables") or {}
    dest = regenerated_abundance_dir(root)
    status = _candidate_generation_status(dest)
    ranked["generate_errors"] = status.get("generate_errors") or {}
    ranked["unsupported"] = status.get("unsupported") or {}
    payload = {k: v for k, v in ranked.items() if k != "tables"}
    # A single method may be an identity copy: it is still the generated
    # input, not a scored winner. Preserve its CSV without inventing a rank.
    output = mixed
    if set(tables_by_mode) == {'generated'}:
        output = {**tables_by_mode['generated'], **mixed}
    if not output:
        raise RuntimeError('No comparable winner; previous table publication was not changed')
    publish_table_scores(payload, dest, cfg, winners=output)
    return ranked


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse

    import yaml

    parser = argparse.ArgumentParser(prog="python -m samovar.table_scorers")
    sub = parser.add_subparsers(dest="command", required=True)
    stage = sub.add_parser("stage", help="Score regenerated abundance tables for a run")
    from samovar.paths import add_output_dir_argument

    add_output_dir_argument(stage, required=True)
    stage.add_argument("--config", default="")
    args = parser.parse_args(list(argv) if argv is not None else None)
    if args.command == "stage":
        cfg: Dict[str, Any] = {}
        if args.config:
            cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8")) or {}
        ranked = stage_score_regenerated_tables(args.output_dir, cfg)
        print(f"scorer={ranked.get('scorer')} winner={ranked.get('winner')}")
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())

