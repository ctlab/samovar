"""Spearman correlation of tax / feat / true columns on an Annotation table.

This is a pipeline helper (not a ``samovar tools import`` contract). It replaces
the old pairwise annotator cross-tab heatmaps with one generalised matrix.
"""

from __future__ import annotations

import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from samovar.annotation_columns import feat_annotator_columns, is_feat_column, is_tax_column

PathLike = Union[str, Path]
MAX_FEAT_COLUMNS = 20
DEFAULT_SPEARMAN_SAMPLE_ROWS = 10_000
CORRELATION_TYPES = frozenset(
    {"cv", "cross-validation", "correlation", "spearman", "corr"}
)
DIVERGING_COLSTOPS = [
    [0.0, "#2166AC"],
    [0.25, "#92C5DE"],
    [0.5, "#F7F7F7"],
    [0.75, "#F4A582"],
    [1.0, "#B2182B"],
]


def annotation_stage_allows_correlation(
    annotation_dir: Optional[PathLike] = None,
    output_dir: Optional[PathLike] = None,
) -> bool:
    """True for regenerated / reprofiled viz folders (not Raw / initial)."""
    blob = f"{annotation_dir or ''} {output_dir or ''}".lower().replace("-", "_")
    return "regenerated" in blob or "reprofiled" in blob


def _as_frame(annotation: Any) -> pd.DataFrame:
    if annotation is None:
        return pd.DataFrame()
    if isinstance(annotation, pd.DataFrame):
        return annotation
    to_long = getattr(annotation, "to_long_table", None) or getattr(
        annotation, "to_dataframe", None
    )
    if callable(to_long):
        frame = to_long()
        if isinstance(frame, pd.DataFrame):
            return frame
    table = getattr(annotation, "table", None)
    if isinstance(table, pd.DataFrame):
        return table
    if isinstance(annotation, (str, Path)) and Path(annotation).is_file():
        path = Path(annotation)
        sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
        return pd.read_csv(path, sep=sep)
    return pd.DataFrame()


def _spearman_pair(left: pd.Series, right: pd.Series) -> float:
    """Spearman ρ; 0 when ranks cannot be compared (constant or too few pairs)."""
    both = pd.concat([left, right], axis=1, keys=["a", "b"]).dropna()
    if len(both) < 2:
        return 0.0
    if int(both["a"].nunique()) < 2 or int(both["b"].nunique()) < 2:
        return 0.0
    rho = both["a"].corr(both["b"], method="spearman")
    if rho is None or pd.isna(rho):
        return 0.0
    return float(rho)


def _rankable_series(series: pd.Series) -> pd.Series:
    numeric = pd.to_numeric(series, errors="coerce")
    if float(numeric.notna().mean()) >= 0.5:
        return numeric
    extracted = series.astype(str).str.extract(r"(-?\d+)", expand=False)
    from_digits = pd.to_numeric(extracted, errors="coerce")
    if from_digits.notna().any():
        return from_digits
    text = series.astype(str).str.strip()
    blank = text.str.lower().isin({"", "nan", "none", "na", "<na>"})
    codes, _uniques = pd.factorize(text.where(~blank), sort=True)
    out = pd.Series(codes, index=series.index, dtype=float)
    valid = pd.Series(np.asarray(codes) >= 0, index=series.index)
    return out.where(valid)


META_SKIP = frozenset(
    {"seq", "sample", "true", "read_type", "length", "classified", "taxa"}
)


def correlation_columns(annotation: Any) -> List[str]:
    frame = _as_frame(annotation)
    tax: List[str] = []
    for col in frame.columns:
        if is_tax_column(str(col), include_true=False):
            tax.append(str(col))
    if not tax:
        for col in frame.columns:
            name = str(col)
            low = name.lower()
            if low in META_SKIP or "conf" in low:
                continue
            if is_feat_column(name):
                continue
            tax.append(name)
    feat = [str(c) for c in feat_annotator_columns(frame.columns)]
    cols = tax + feat
    if "true" in frame.columns and "true" not in cols:
        cols.append("true")
    seen = set()
    ordered = []
    for col in cols:
        if col not in seen and col in {str(c) for c in frame.columns}:
            seen.add(col)
            ordered.append(col)
    return ordered


def importance_key(name: str) -> str:
    """Match FI names to heatmap columns (taxid_/feat_ prefixes and run indices)."""
    text = str(name).strip().lower().replace("-", "_")
    text = re.sub(r"^(taxid|tax|feat)_+", "", text)
    text = re.sub(r"^([a-z][a-z0-9]*)_\d+_", r"\1_", text)
    text = re.sub(r"^([a-z][a-z0-9]*)_\d+$", r"\1", text)
    return text


def load_feature_importance_scores(root: Optional[PathLike]) -> Optional[pd.Series]:
    """Load the default model's feature-importance vector from a run directory."""
    if not root:
        return None
    base = Path(root)
    folders: List[Path] = []
    low = base.name.lower()
    if low.endswith("_plots") or low.endswith("_annotations"):
        folders.append(base.parent / "feature_importance_plots")
        folders.append(base.parent / "reprofiled_annotations" / "feature_importance")
        folders.append(base.parent)
    folders.extend(
        [
            base / "feature_importance_plots",
            base / "reprofiled_annotations" / "feature_importance",
            base,
        ]
    )
    files: List[Path] = []
    seen = set()
    for folder in folders:
        key = str(folder)
        if key in seen:
            continue
        seen.add(key)
        if folder.is_dir():
            files.extend(sorted(p for p in folder.glob("feature_importance_*.tsv") if p.is_file()))
    preferred = [
        path
        for path in files
        if any(tok in path.stem.lower() for tok in ("best", "randomforest", "rf"))
    ]
    for path in preferred + [p for p in files if p not in preferred]:
        try:
            table = pd.read_csv(path, sep="\t")
        except Exception:
            continue
        if "feature" not in table.columns or "importance" not in table.columns:
            continue
        series = pd.Series(
            pd.to_numeric(table["importance"], errors="coerce").fillna(0.0).to_numpy(dtype=float),
            index=table["feature"].astype(str),
        )
        if not series.empty:
            return series
    return None


def _importance_lookup(scores: Optional[pd.Series]) -> Dict[str, float]:
    lookup: Dict[str, float] = {}
    if scores is None:
        return lookup
    for name, value in scores.items():
        key = importance_key(str(name))
        if not key:
            continue
        num = 0.0 if pd.isna(value) else float(value)
        lookup[key] = max(lookup.get(key, 0.0), num)
    return lookup


def _column_rank_score(
    name: str,
    lookup: Mapping[str, float],
    rho_abs: Mapping[str, float],
) -> float:
    if lookup:
        return float(lookup.get(importance_key(name), 0.0))
    return float(rho_abs.get(name, 0.0))


def _select_and_order(
    columns: Sequence[str],
    numeric: pd.DataFrame,
    max_feat: int,
    importance: Optional[pd.Series] = None,
    rho_abs: Optional[Mapping[str, float]] = None,
) -> List[str]:
    feat_set = {
        c
        for c in columns
        if c in feat_annotator_columns(columns) or str(c).lower().startswith("feat_")
    }
    true_cols = [c for c in columns if str(c).lower() == "true"]
    core = [c for c in columns if c not in feat_set and str(c).lower() != "true"]
    feat = [c for c in columns if c in feat_set]
    scored: Dict[str, float] = {}
    if rho_abs:
        scored = {str(k): float(v) for k, v in rho_abs.items()}
    elif "true" in numeric.columns:
        target = numeric["true"]
        for col in list(core) + feat:
            scored[col] = abs(_spearman_pair(numeric[col], target))
    else:
        for col in feat:
            scored[col] = float(numeric[col].var(skipna=True) or 0.0)
    rho_abs = scored
    lookup = _importance_lookup(importance)
    feat_ranked = sorted(
        feat,
        key=lambda col: (_column_rank_score(col, lookup, rho_abs), str(col)),
        reverse=True,
    )
    keep_feat = feat_ranked[: max(0, int(max_feat))]
    selected = core + keep_feat
    selected = sorted(
        selected,
        key=lambda col: (_column_rank_score(col, lookup, rho_abs), str(col)),
        reverse=True,
    )
    return selected + true_cols


def _full_table_requested(flag: Optional[bool]) -> bool:
    """True only when the caller or SAMOVAR_SPEARMAN_FULL asks for the old path."""
    if flag is not None:
        return bool(flag)
    return os.environ.get("SAMOVAR_SPEARMAN_FULL", "").strip().lower() in {
        "1",
        "true",
        "yes",
        "on",
    }


def sample_annotation_rows(
    frame: pd.DataFrame,
    sample_rows: int,
    seed: int,
) -> List[Tuple[str, pd.DataFrame]]:
    """One draw of at most ``sample_rows`` rows from each sample. Never concatenates them."""
    limit = max(1, int(sample_rows))
    rng = np.random.default_rng(int(seed))
    if "sample" in frame.columns and frame["sample"].notna().any():
        key = frame["sample"].fillna("__missing__").astype(str)
        groups = list(frame.groupby(key, sort=True))
    else:
        groups = [("all", frame)]
    drawn: List[Tuple[str, pd.DataFrame]] = []
    for name, sub in groups:
        sub = sub.reset_index(drop=True)
        n = len(sub)
        if n == 0:
            continue
        if n > limit:
            pick = np.sort(rng.choice(n, size=limit, replace=False))
            sub = sub.iloc[pick]
        drawn.append((str(name), sub))
    return drawn


def _spearman_binary() -> Path:
    from samovar.paths import repo_root

    return repo_root() / "bin" / "samovar_spearman"


def ensure_spearman_binary() -> Path:
    """Build ``bin/samovar_spearman`` when the source is newer. OpenMP when the compiler allows it."""
    from samovar.paths import cpp_binary_loadable, cxx_compiler, repo_root

    binary = _spearman_binary()
    source = repo_root() / "src" / "cpp" / "spearman.cpp"
    if not source.is_file():
        raise FileNotFoundError(f"Spearman source not found: {source}")
    if binary.is_file() and not cpp_binary_loadable(binary):
        binary.unlink()
    needs = (not binary.is_file()) or source.stat().st_mtime > binary.stat().st_mtime
    if not needs:
        return binary
    cxx = cxx_compiler()
    if not cxx:
        raise FileNotFoundError("No C++ compiler found (g++, c++, or clang++). Set CXX.")
    binary.parent.mkdir(parents=True, exist_ok=True)
    cmd = [cxx, "-O3", "-std=c++17", "-fopenmp", "-o", str(binary), str(source)]
    try:
        subprocess.check_call(cmd)
    except subprocess.CalledProcessError:
        subprocess.check_call([cxx, "-O3", "-std=c++17", "-o", str(binary), str(source)])
    return binary


def _format_numeric_cell(value: float) -> str:
    if value != value:
        return "nan"
    return repr(float(value))


def _spearman_cpp_matrices(
    samples: Sequence[Tuple[str, pd.DataFrame]],
    columns: Sequence[str],
    *,
    threads: Optional[int] = None,
    against_last: bool = False,
) -> Dict[str, pd.DataFrame]:
    """Pairwise Spearman of ``columns`` inside each already-sampled frame."""
    names = [str(c) for c in columns]
    if len(names) < 2 or not samples:
        return {}
    binary = ensure_spearman_binary()
    n_threads = int(threads or os.cpu_count() or 1)
    lines = [f"SAMPLES {len(samples)}"]
    for sample_name, numeric in samples:
        lines.append(f"SAMPLE\t{sample_name}\t{len(numeric)}")
        lines.append("\t".join(names))
        values = numeric.loc[:, names].to_numpy(dtype=float, copy=False)
        for row in values:
            lines.append("\t".join(_format_numeric_cell(float(v)) for v in row))
    payload = "\n".join(lines) + "\n"
    with tempfile.TemporaryDirectory(prefix="samovar-spearman-") as tmp:
        src = Path(tmp) / "in.txt"
        src.write_text(payload, encoding="utf-8")
        with src.open("rb") as handle:
            cmd = [str(binary), "--threads", str(max(1, n_threads))]
            if against_last:
                cmd.append("--against-last")
            proc = subprocess.run(
                cmd,
                stdin=handle,
                capture_output=True,
                check=False,
            )
    if proc.returncode != 0:
        err = (proc.stderr or b"").decode("utf-8", errors="replace").strip()
        raise RuntimeError(err or f"samovar_spearman exited {proc.returncode}")
    text = (proc.stdout or b"").decode("utf-8", errors="replace").splitlines()
    out: Dict[str, pd.DataFrame] = {}
    i = 0
    while i < len(text):
        if not text[i].startswith("SAMPLE\t"):
            i += 1
            continue
        sample_name = text[i].split("\t", 1)[1]
        header = text[i + 1].split("\t")
        block = []
        i += 2
        while i < len(text) and not text[i].startswith("SAMPLE\t"):
            block.append([float(x) for x in text[i].split("\t")])
            i += 1
        out[sample_name] = pd.DataFrame(block, index=header, columns=header)
    return out


def _fisher_mean(matrices: Sequence[pd.DataFrame], columns: Sequence[str]) -> pd.DataFrame:
    names = [str(c) for c in columns]
    acc = np.zeros((len(names), len(names)), dtype=float)
    weight = np.zeros((len(names), len(names)), dtype=float)
    for matrix in matrices:
        aligned = matrix.reindex(index=names, columns=names)
        values = aligned.to_numpy(dtype=float)
        finite = np.isfinite(values)
        clipped = np.clip(values, -1.0 + 1e-7, 1.0 - 1e-7)
        acc += np.where(finite, np.arctanh(clipped), 0.0)
        weight += finite.astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.tanh(np.divide(acc, weight, out=np.zeros_like(acc), where=weight > 0))
    mean = np.where(weight > 0, mean, 0.0)
    np.fill_diagonal(mean, 1.0)
    return pd.DataFrame(mean, index=names, columns=names)


def _pairwise_frame(numeric: pd.DataFrame, names: Sequence[str]) -> pd.DataFrame:
    n = len(names)
    arr = np.eye(n, dtype=float)
    for i, left in enumerate(names):
        for j in range(i + 1, n):
            rho = _spearman_pair(numeric[left], numeric[names[j]])
            arr[i, j] = arr[j, i] = rho
    return pd.DataFrame(arr, index=list(names), columns=list(names))


def spearman_annotation_correlation(
    annotation,
    *,
    max_feat: int = MAX_FEAT_COLUMNS,
    importance: Optional[pd.Series] = None,
    importance_dir: Optional[PathLike] = None,
    full_table: Optional[bool] = None,
    sample_rows: int = DEFAULT_SPEARMAN_SAMPLE_ROWS,
    seed: int = 42,
    threads: Optional[int] = None,
    by_sample: Optional[Dict[str, pd.DataFrame]] = None,
) -> pd.DataFrame:
    """Pairwise Spearman ρ among tax annotators, top feat_ columns, and true taxid.

    By default each sample contributes a random ``sample_rows`` reads, Spearman
    runs in ``samovar_spearman``, and the published matrix is the Fisher-z mean
    of those per-sample matrices. ``full_table=True`` (or ``SAMOVAR_SPEARMAN_FULL``)
    correlates the concatenated table in Python instead.
    """
    frame = _as_frame(annotation)
    names = correlation_columns(frame)
    if len(names) < 2:
        return pd.DataFrame()
    scores = importance if importance is not None else load_feature_importance_scores(importance_dir)
    if _full_table_requested(full_table):
        numeric = pd.DataFrame({name: _rankable_series(frame[name]) for name in names})
        names = _select_and_order(names, numeric, max_feat, scores)
        if len(names) < 2:
            return pd.DataFrame()
        return _pairwise_frame(numeric, names)

    drawn = sample_annotation_rows(frame, sample_rows, seed)
    if not drawn:
        return pd.DataFrame()
    sample_numeric: List[Tuple[str, pd.DataFrame]] = []
    for sample_name, sub in drawn:
        sample_numeric.append(
            (sample_name, pd.DataFrame({name: _rankable_series(sub[name]) for name in names}))
        )
    # Wide k-mer tables: correlate each column with true, keep the top feats,
    # then run the pairwise matrix only on that short list.
    wide = len(names) > 64 and "true" in names
    ordered_cols = ([c for c in names if c != "true"] + ["true"]) if wide else list(names)
    matrices = _spearman_cpp_matrices(
        sample_numeric,
        ordered_cols,
        threads=threads,
        against_last=wide,
    )
    ordered_all = [matrices[name] for name, _numeric in sample_numeric if name in matrices]
    rho_abs: Dict[str, float] = {}
    if ordered_all and "true" in names:
        acc = {col: 0.0 for col in names if col != "true"}
        for matrix in ordered_all:
            for col in acc:
                value = matrix.loc[col, "true"] if col in matrix.index and "true" in matrix.columns else 0.0
                acc[col] += abs(float(value))
        scale = float(len(ordered_all))
        rho_abs = {col: value / scale for col, value in acc.items()}
    probe = sample_numeric[0][1]
    selected = _select_and_order(names, probe, max_feat, scores, rho_abs or None)
    if len(selected) < 2:
        return pd.DataFrame()
    if wide:
        matrices = _spearman_cpp_matrices(
            sample_numeric,
            selected,
            threads=threads,
        )
    matrices = {name: matrix.reindex(index=selected, columns=selected) for name, matrix in matrices.items()}
    ordered = [matrices[name] for name, _numeric in sample_numeric if name in matrices]
    if by_sample is not None:
        by_sample.clear()
        by_sample.update(matrices)
    if len(ordered) == 1:
        only = ordered[0].reindex(index=selected, columns=selected)
        # reindex can hand back a read-only block; fill_diagonal needs a copy.
        values = np.array(only.to_numpy(), dtype=float, copy=True)
        np.fill_diagonal(values, 1.0)
        return pd.DataFrame(values, index=list(only.index), columns=list(only.columns)).fillna(0.0)
    return _fisher_mean(ordered, selected)


def _save_cns_heatmap(matrix: pd.DataFrame, path: Path, title: str) -> None:
    try:
        import cnsplots as cns
        import matplotlib.pyplot as plt
        from matplotlib.colors import TwoSlopeNorm

        fig, ax = plt.subplots(
            figsize=(max(4.0, 0.38 * matrix.shape[1] + 2.2), max(4.0, 0.38 * matrix.shape[0] + 2.2))
        )
        values = matrix.to_numpy(dtype=float)
        norm = TwoSlopeNorm(vmin=-1.0, vcenter=0.0, vmax=1.0)
        im = ax.imshow(values, cmap="RdBu_r", norm=norm, origin="upper", aspect="auto")
        ax.set_xticks(range(len(matrix.columns)))
        ax.set_yticks(range(len(matrix.index)))
        ax.set_xticklabels([str(c) for c in matrix.columns], rotation=90, fontsize=7)
        ax.set_yticklabels([str(c) for c in matrix.index], fontsize=7)
        ax.set_title(title)
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Spearman ρ")
        n = min(matrix.shape[0], 40)
        if matrix.size <= 1600:
            for i in range(n):
                for j in range(min(matrix.shape[1], 40)):
                    val = values[i, j]
                    if val == val:
                        ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=5)
        fig.tight_layout()
        path.parent.mkdir(parents=True, exist_ok=True)
        save = getattr(cns, "savefig", None)
        if callable(save):
            save(str(path))
            try:
                save(str(path.with_suffix(".svg")))
            except Exception:
                fig.savefig(path.with_suffix(".svg"), bbox_inches="tight")
        else:
            fig.savefig(path, dpi=150, bbox_inches="tight")
            fig.savefig(path.with_suffix(".svg"), bbox_inches="tight")
        plt.close(fig)
    except Exception:
        pass


def _save_altair_heatmap(matrix: pd.DataFrame, path: Path, title: str) -> None:
    try:
        import altair as alt

        long = (
            matrix.rename_axis("y")
            .reset_index()
            .melt(id_vars="y", var_name="x", value_name="rho")
        )
        chart = (
            alt.Chart(long)
            .mark_rect()
            .encode(
                x=alt.X("x:N", title="Column", sort=list(matrix.columns.astype(str))),
                y=alt.Y("y:N", title="Column", sort=list(matrix.index.astype(str))),
                color=alt.Color(
                    "rho:Q",
                    scale=alt.Scale(domain=[-1, 0, 1], scheme="redblue", reverse=True),
                    title="Spearman ρ",
                ),
                tooltip=["x", "y", "rho"],
            )
            .properties(title=title, width=max(180, 18 * matrix.shape[1]), height=max(180, 18 * matrix.shape[0]))
        )
        path.parent.mkdir(parents=True, exist_ok=True)
        chart.save(str(path))
    except Exception:
        pass


def write_spearman_correlation(
    matrix: pd.DataFrame,
    dest: PathLike,
    *,
    stem: str = "spearman_correlation",
    section_name: str = "Spearman correlation",
    description: str = "",
    style=None,
) -> Dict[str, Any]:
    """Write MultiQC heatmap JSON plus optional altair / cnsplots figures."""
    from samovar.stage_report import write_heatmap_mqc

    folder = Path(dest)
    folder.mkdir(parents=True, exist_ok=True)
    if matrix is None or matrix.empty:
        return {}
    tsv = folder / f"{stem}.tsv"
    matrix.to_csv(tsv, sep="\t")
    desc = description or (
        "Spearman rank correlation of tax annotator columns, the top 20 feat_ "
        "columns by feature importance (default), and true taxid (when present)."
    )
    write_heatmap_mqc(
        matrix,
        folder / f"{stem}_mqc.json",
        section_name=section_name,
        description=desc,
        xlab="Column",
        ylab="Column",
        min_value=-1,
        max_value=1,
        colstops=DIVERGING_COLSTOPS,
    )
    from samovar.score_views import export_panel, selected_styles

    styles = selected_styles(style) if style != [] else []
    if 'altair' in styles or 'opal' in styles:
        export_panel(folder / f"{stem}.html", lambda path: _save_altair_heatmap(matrix, path, section_name))
    if 'cnsplots' in styles:
        export_panel(folder / f"{stem}.png", lambda path: _save_cns_heatmap(matrix, path, section_name))
    return {"matrix": matrix, "path": str(folder / f"{stem}_mqc.json")}


def plot_spearman_annotation_correlation(
    annotation,
    output_dir: PathLike,
    *,
    read_type: Optional[str] = None,
    style=None,
    max_feat: int = MAX_FEAT_COLUMNS,
    importance: Optional[pd.Series] = None,
    importance_dir: Optional[PathLike] = None,
    full_table: Optional[bool] = None,
    sample_rows: int = DEFAULT_SPEARMAN_SAMPLE_ROWS,
    seed: int = 42,
    threads: Optional[int] = None,
) -> Optional[pd.DataFrame]:
    per_sample: Dict[str, pd.DataFrame] = {}
    matrix = spearman_annotation_correlation(
        annotation,
        max_feat=max_feat,
        importance=importance,
        importance_dir=importance_dir if importance_dir is not None else output_dir,
        full_table=full_table,
        sample_rows=sample_rows,
        seed=seed,
        threads=threads,
        by_sample=per_sample,
    )
    if matrix.empty:
        return None
    stem = "spearman_correlation"
    title = "Spearman correlation (tax / top-20 feat by importance / true)"
    if read_type:
        stem = f"{stem}.{read_type}"
        title = f"{title} — {read_type}"
    if _full_table_requested(full_table):
        description = ""
    else:
        description = (
            f"Spearman rank correlation on a random {int(sample_rows)} reads from each sample, "
            "computed in parallel in C++ and averaged with a Fisher z-transform. "
            "Columns are tax annotators, the top 20 feat_ columns, and true taxid when present."
        )
    write_spearman_correlation(
        matrix, output_dir, stem=stem, section_name=title, description=description, style=style
    )
    if len(per_sample) > 1:
        folder = Path(output_dir)
        for sample_name, sample_matrix in per_sample.items():
            safe = re.sub(r"[^A-Za-z0-9._-]+", "_", sample_name).strip("_") or "sample"
            sample_matrix.to_csv(folder / f"{stem}.{safe}.tsv", sep="\t")
    return matrix


def refresh_spearman_heatmaps(run_dir: PathLike) -> None:
    """Rewrite Regenerated/Reprofiled Spearman heatmaps using saved feature importance."""
    from samovar.annotation_io import read_annotation_dir
    from samovar.viz_annotation import _strip_annotator_prefixes

    root = Path(run_dir)
    from samovar.scorers import load_scoring_config

    config = load_scoring_config(root / '.log/configs/config_scoring.yaml')
    style = (config.get('viz') or {}).get('style')
    scores = load_feature_importance_scores(root)
    for stage in ("regenerated", "reprofiled"):
        annotation_dir = root / f"{stage}_annotations"
        dest = root / f"{stage}_annotations_plots"
        if not annotation_dir.is_dir():
            continue
        try:
            data = read_annotation_dir(str(annotation_dir))
        except Exception:
            data = pd.DataFrame()
        if data.empty:
            combined = annotation_dir / "combined_annotation_table.csv"
            if combined.is_file():
                data = pd.read_csv(combined)
        if data.empty:
            continue
        work = _strip_annotator_prefixes(data)
        plot_spearman_annotation_correlation(work, dest, importance=scores, style=style)
