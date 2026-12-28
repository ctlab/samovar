"""Python analog of ``R/viz_annotation.R``.

Publication PNGs use cnsplots (+ matplotlib). Interactive HTML uses Altair.
Rank remapping is in-memory only; combined CSVs on disk stay at exact taxIDs.
"""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from samovar.annotation_io import annotator_columns, read_annotation_dir, write_annotation_csv
from samovar.annotation_columns import is_feat_column, is_tax_column
from samovar.parse_annotators import (
    ensure_taxid_name_map,
    remap_taxid_dataframe,
)

PALETTE_F1 = [
    "#FFFFFF",
    "#FFFFE5",
    "#F7FCB9",
    "#E6E487",
    "#D9F0A3",
    "#ADDD8E",
    "#78C679",
    "#41AB5D",
    "#238443",
    "#006837",
    "#004529",
]


def normalize_viz_config(settings=None) -> dict:
    """Validate the shared prepare/workflow visualization settings."""
    from samovar.scores import LEGACY_CLOSED_SET_F1, SCORE_COLUMNS, _PURITY_COLUMNS, _RATE_COLUMNS

    from samovar.score_views import selected_styles

    out = dict(full=False, opal=False, metrics_sample=0, metrics=None, style=None)
    if settings is not None:
        if not isinstance(settings, dict):
            raise ValueError("viz must be a mapping")
        unknown = set(settings) - set(out)
        if unknown:
            raise ValueError(f"Unknown viz setting(s): {', '.join(sorted(unknown))}")
        out.update(settings)
    if out['style'] is not None:
        styles = selected_styles(out['style'])
        out['style'] = styles[0] if len(styles) == 1 else styles
    for key in ("full", "opal"):
        if not isinstance(out[key], bool):
            raise ValueError(f"viz.{key} must be true or false")
    n = out["metrics_sample"]
    if isinstance(n, bool) or not isinstance(n, int) or n < 0:
        raise ValueError("viz.metrics_sample must be a nonnegative integer (0 = all rows)")
    metrics = out["metrics"]
    if metrics is not None:
        if isinstance(metrics, str):
            metrics = [metrics]
        if not isinstance(metrics, (list, tuple)):
            raise ValueError("viz.metrics must be a list or comma-separated names")
        names = list(dict.fromkeys(token for value in metrics
                                   for token in re.split(r"[,\s]+", str(value).strip()) if token))
        if names == ["all"]:
            names = None
        elif names == ["none"]:
            names = []
        else:
            allowed = (
                (set(SCORE_COLUMNS) - {"annotator", "schema"})
                | set(_PURITY_COLUMNS)
                | set(_RATE_COLUMNS)
                | {"f1", LEGACY_CLOSED_SET_F1}
            )
            unknown = set(names) - allowed
            if unknown:
                raise ValueError(f"Unknown viz metrics: {', '.join(sorted(unknown))}")
        out["metrics"] = names
    return out


def _use_agg_backend() -> None:
    import matplotlib

    matplotlib.use("Agg")


def require_viz_backend() -> str:
    """Return the first available rendering backend."""
    from samovar.score_views import selected_styles

    return selected_styles()[0]


def _setup_cns():
    _use_agg_backend()
    try:
        import cnsplots as cns

        if hasattr(cns, "setup_matplotlib"):
            cns.setup_matplotlib()
        return cns
    except Exception:
        return None


def is_special_taxon(x) -> bool:
    token = str(x).strip().lower()
    return token in {"0", "other", "unclassified", "none", "na", "nan", ""}


def normalize_taxon_token(x) -> str:
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "0"
    text = str(x).strip()
    if text.lower() in {"", "nan", "none", "na", "other"}:
        return "other" if text.lower() == "other" else "0"
    if text.endswith(".0") and text[:-2].lstrip("-").isdigit():
        text = text[:-2]
    return text


def normalize_series(values) -> pd.Series:
    """Vectorized ``normalize_taxon_token``: map each unique value once."""
    s = values if isinstance(values, pd.Series) else pd.Series(list(values), dtype=object)
    if isinstance(s.dtype, pd.CategoricalDtype):
        tokens = [normalize_taxon_token(u) for u in s.cat.categories] + ["0", "other"]
        mapped, categories = pd.factorize(np.asarray(tokens, dtype=object))
        codes = s.cat.codes.to_numpy()
        codes = mapped[np.where(codes >= 0, codes, len(tokens) - 2)]
        return pd.Series(pd.Categorical.from_codes(codes, categories), index=s.index)
    codes, uniq = pd.factorize(s, use_na_sentinel=False)
    mapped = np.array([normalize_taxon_token(u) for u in uniq] + ["0"], dtype=object)
    return pd.Series(mapped[codes], index=s.index, dtype=object)


def special_mask(values) -> np.ndarray:
    """Vectorized ``is_special_taxon`` over a Series or iterable."""
    s = values if isinstance(values, pd.Series) else pd.Series(list(values), dtype=object)
    if isinstance(s.dtype, pd.CategoricalDtype):
        flags = np.array([is_special_taxon(u) for u in s.cat.categories] + [True], dtype=bool)
        return flags[s.cat.codes.to_numpy()]
    codes, uniq = pd.factorize(s, use_na_sentinel=False)
    flags = np.array([is_special_taxon(u) for u in uniq] + [True], dtype=bool)
    return flags[codes]


def fpc_taxon_order(freq_df: pd.DataFrame, col_x: str, col_y: str, freq_col: str = "Freq") -> List[str]:
    x = normalize_series(freq_df[col_x])
    y = normalize_series(freq_df[col_y])
    f = pd.to_numeric(freq_df[freq_col], errors="coerce").fillna(0)
    core = [t for t in pd.unique(pd.concat([x, y], ignore_index=True)) if not is_special_taxon(t)]
    if len(core) <= 1:
        return core
    idx = {t: i for i, t in enumerate(core)}
    mat = np.zeros((len(core), len(core)), dtype=float)
    for a, b, n in zip(y, x, f):
        if a in idx and b in idx:
            mat[idx[a], idx[b]] += float(n)
    mat_s = mat + mat.T
    np.fill_diagonal(mat_s, np.diag(mat))
    try:
        if mat_s.shape[0] < 2 or np.std(mat_s) == 0:
            order = np.argsort(-mat_s.sum(axis=1))
        else:
            centered = mat_s - mat_s.mean(axis=0)
            _, _, vt = np.linalg.svd(centered, full_matrices=False)
            order = np.argsort(centered @ vt[0])
    except Exception:
        order = np.argsort(-mat_s.sum(axis=1))
    return [core[i] for i in order]


def axis_levels_from_fpc(present: Iterable, fpc_core: Sequence[str]) -> List[str]:
    present = [normalize_taxon_token(v) for v in pd.Series(list(present), dtype=str).unique()]
    core = [t for t in fpc_core if t in present]
    extra = [t for t in present if not is_special_taxon(t) and t not in core]
    spec = [t for t in ("0", "other") if t in present]
    return core + extra + spec


def _rename_runs(df: pd.DataFrame, out_dir: Optional[Path]) -> pd.DataFrame:
    if out_dir is None:
        return df
    from samovar.stage_report import annotator_display_name, read_annotator_labels, run_config_near

    labels = read_annotator_labels(run_config_near(out_dir))
    if not labels:
        return df
    rename = {}
    taken = set(df.columns)
    for col in df.columns:
        shown = annotator_display_name(str(col), labels)
        if shown == col or shown in taken:
            continue
        rename[col] = shown
        taken.add(shown)
    return df.rename(columns=rename) if rename else df


def _strip_annotator_prefixes(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    rename = {}
    for col in out.columns:
        name = re.sub(r"^taxid_", "", str(col), flags=re.I)
        name = re.sub(r"^N_", "", name, flags=re.I)
        rename[col] = name
    out = out.rename(columns=rename)
    names = [str(c) for c in out.columns]
    stripped = [re.sub(r"_[0-9]+$", "", n) for n in names]
    collisions = {s for s in stripped if stripped.count(s) > 1}
    meta = {"length", "sample", "true", "seq", "read_type"}
    rename2 = {}
    for col, short in zip(names, stripped):
        if col in meta or short in collisions or short == col:
            continue
        rename2[col] = short
    if rename2:
        out = out.rename(columns=rename2)
    if "length" not in out.columns:
        out["length"] = np.nan
    if "sample" not in out.columns:
        out["sample"] = np.nan
    return out


def _annotator_names(df: pd.DataFrame) -> List[str]:
    skip = {"length", "sample", "true", "seq", "read_type"}
    names = []
    for col in df.columns:
        if col in skip or "confidence" in str(col).lower() or str(col).endswith("_conf") or str(col).lower().endswith("_abstain_reason"):
            continue
        if is_feat_column(col) or str(col).lower().startswith("feat_"):
            continue
        if str(col).startswith("taxID") or str(col) in skip:
            continue
        names.append(col)
    if names:
        return names
    return [
        c
        for c in df.columns
        if c not in skip
        and "conf" not in str(c).lower()
        and not is_feat_column(c)
        and not str(c).lower().startswith("feat_")
    ]


def _collapse_other(pred: pd.Series, true: pd.Series) -> pd.Series:
    allowed = set(pd.unique(normalize_series(true))) | {"0"}
    out = normalize_series(pred)
    return out.where(out.isin(allowed), "other")


def _confusion_counts(true: pd.Series, pred: pd.Series) -> pd.DataFrame:
    tmp = pd.DataFrame(
        {
            "true": normalize_series(true),
            "pred": normalize_series(pred),
        }
    )
    return tmp.value_counts().rename("Freq").reset_index()


def _f1_from_counts(counts: pd.DataFrame) -> float:
    rect = counts["true"].astype(str) == counts["pred"].astype(str)
    tp = counts.loc[rect, "Freq"].sum()
    off = counts.loc[~rect, "Freq"].sum()
    precision = tp / (tp + off) if (tp + off) else 0.0
    recall = precision  # same off-diagonal pool as the R implementation
    if precision + recall == 0:
        return 0.0
    return float(2 * precision * recall / (precision + recall))


def _clip_taxon_label(text: str, max_len: int = 25) -> str:
    s = str(text)
    if len(s) <= max_len:
        return s
    return s[: max_len - 1] + "…"


def _taxon_label(token: str, name_map: Dict[str, str]) -> str:
    if is_special_taxon(token):
        raw = "other" if str(token).lower() == "other" else "0"
        return _clip_taxon_label(raw)
    key = str(token)
    name = name_map.get(key, name_map.get(key.rstrip(".0"), key))
    return _clip_taxon_label(name)


def _trim_matrix(matrix: pd.DataFrame, max_axis: int = 40) -> pd.DataFrame:
    """Keep abundant taxa so heatmaps stay publication-sized (avoids OOM)."""
    if matrix.shape[0] <= max_axis and matrix.shape[1] <= max_axis:
        return matrix
    row_keep = list(matrix.sum(axis=1).sort_values(ascending=False).head(max_axis).index)
    col_keep = list(matrix.sum(axis=0).sort_values(ascending=False).head(max_axis).index)
    special = [t for t in ("0", "other") if t in matrix.index or t in matrix.columns]
    rows = []
    for t in row_keep + special:
        if t in matrix.index and t not in rows:
            rows.append(t)
    cols = []
    for t in col_keep + special:
        if t in matrix.columns and t not in cols:
            cols.append(t)
    return matrix.reindex(index=rows[:max_axis], columns=cols[:max_axis], fill_value=0)


def _align_xticklabels(ax, labels: Sequence[str], italic: bool) -> None:
    """Draw 90° x labels flush with the spine (ggplot hjust=1, vjust=0.5).

    Native tick labels + cnsplots ``xtick.alignment`` keep the string centered on
    the axis, so half of each name crosses into the heatmap. Explicit ``ax.text``
    at y=0 in axes coordinates puts the top of the text on the spine.
    """
    ax.set_xticklabels([])
    ax.tick_params(axis="x", pad=2, length=3, width=0.6, labelbottom=False)
    for artist in list(ax.texts):
        if getattr(artist, "_samovar_xtick", False):
            artist.remove()
    from matplotlib.transforms import ScaledTranslation

    # A few points below the spine so glyphs do not cross into the heatmap.
    offset = ScaledTranslation(0, -8 / 72.0, ax.figure.dpi_scale_trans)
    trans = ax.get_xaxis_transform() + offset
    for j, text in enumerate(labels):
        t = ax.text(
            j,
            0.0,
            text,
            transform=trans,
            rotation=90,
            ha="center",
            va="top",
            fontsize=7,
            clip_on=False,
            zorder=6,
        )
        t._samovar_xtick = True
        if italic and text not in {"0", "other"}:
            t.set_style("italic")


def _xtick_text_artists(ax):
    return [t for t in ax.texts if getattr(t, "_samovar_xtick", False)]


def _outline_diagonal_cells(ax, matrix: pd.DataFrame) -> None:
    from matplotlib.patches import Rectangle

    for i, y_tok in enumerate(matrix.index):
        for j, x_tok in enumerate(matrix.columns):
            if str(y_tok) != str(x_tok):
                continue
            ax.add_patch(
                Rectangle(
                    (j - 0.5, i - 0.5),
                    1,
                    1,
                    fill=False,
                    edgecolor="0.45",
                    linewidth=2.0,
                    zorder=4,
                    clip_on=False,
                )
            )


def _annotate_heatmap_counts(ax, matrix: pd.DataFrame, log_values: np.ndarray) -> None:
    if max(matrix.shape) > 16:
        return
    vmin = float(np.nanmin(log_values)) if log_values.size else 0.0
    vmax = float(np.nanmax(log_values)) if log_values.size else 1.0
    span = vmax - vmin
    n_pal = max(2, len(PALETTE_F1))
    dark_cut = (n_pal - 3) / (n_pal - 1)
    for i, y_tok in enumerate(matrix.index):
        for j, x_tok in enumerate(matrix.columns):
            val = matrix.iat[i, j]
            if val <= 0:
                continue
            frac = 0.0 if span <= 0 else (log_values[i, j] - vmin) / span
            unclassified = is_special_taxon(x_tok) or is_special_taxon(y_tok)
            if frac >= dark_cut:
                color = "white"
            elif unclassified:
                color = "saddlebrown"
            else:
                color = "black"
            ax.text(j, i, str(int(val)), ha="center", va="center", fontsize=6, color=color, zorder=5)


def _save_heatmap_png(
    matrix: pd.DataFrame,
    path: Path,
    title: str,
    xlabel: str,
    ylabel: str,
    caption: str,
    name_map: Dict[str, str],
    italic: bool,
) -> None:
    cns = _setup_cns()
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    x_labels = [_taxon_label(c, name_map) for c in matrix.columns]
    y_labels = [_taxon_label(c, name_map) for c in matrix.index]
    values = np.log10(matrix.to_numpy(dtype=float) + 1)
    n = max(matrix.shape)
    longest_x = max((len(s) for s in x_labels), default=1)
    longest_y = max((len(s) for s in y_labels), default=1)
    # Extra height/width so rotated x ticks and y names are not clipped.
    width = max(5.0, 0.42 * n + 1.4 + 0.07 * min(longest_y, 24))
    height = max(5.0, 0.42 * n + 1.8 + 0.08 * min(longest_x, 25))
    fig, ax = plt.subplots(figsize=(width, height), facecolor="white")
    ax.set_facecolor("white")
    ax.margins(0)
    cmap = LinearSegmentedColormap.from_list("samovar_f1", PALETTE_F1)
    im = ax.imshow(values, cmap=cmap, aspect="equal", origin="upper")
    ax.set_xlim(-0.5, max(len(x_labels) - 0.5, 0.5))
    ax.set_ylim(max(len(y_labels) - 0.5, 0.5), -0.5)
    ax.set_xticks(range(len(x_labels)))
    ax.set_yticks(range(len(y_labels)))
    ax.set_xticklabels([])
    ax.set_yticklabels(y_labels, fontsize=7)
    if italic:
        for lab in ax.get_yticklabels():
            if lab.get_text() not in {"0", "other"}:
                lab.set_style("italic")
    _align_xticklabels(ax, x_labels, italic)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel, labelpad=8)
    ax.set_title(title)
    ax.set_xticks(np.arange(-0.5, len(x_labels), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(y_labels), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=0.3)
    ax.tick_params(which="minor", bottom=False, left=False)
    _outline_diagonal_cells(ax, matrix)
    _annotate_heatmap_counts(ax, matrix, values)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    dpi = float(fig.dpi)
    tick_artists = _xtick_text_artists(ax)
    tick_h = max(
        (t.get_window_extent(renderer=renderer).height for t in tick_artists),
        default=0.0,
    )
    ax.xaxis.labelpad = tick_h * 72.0 / dpi + 10
    fig.tight_layout()
    _align_xticklabels(ax, x_labels, italic)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    if caption:
        boxes = [ax.xaxis.label.get_window_extent(renderer=renderer)]
        boxes.extend(t.get_window_extent(renderer=renderer) for t in _xtick_text_artists(ax))
        lowest = min(b.y0 for b in boxes)
        _, y_fig = fig.transFigure.inverted().transform((0, lowest))
        fig.text(
            0.08,
            y_fig - 0.08,
            caption,
            ha="left",
            va="top",
            fontsize=8,
            color="black",
            transform=fig.transFigure,
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        path,
        dpi=150,
        bbox_inches="tight",
        pad_inches=0.5,
        facecolor="white",
        transparent=False,
        edgecolor="none",
    )
    plt.close("all")


def _save_scatter_png(table: pd.DataFrame, path: Path, title: str, caption: str) -> None:
    cns = _setup_cns()
    import matplotlib.pyplot as plt

    if cns is not None and hasattr(cns, "figure"):
        cns.figure(220, 220)
        ax = plt.gca()
    else:
        _, ax = plt.subplots(figsize=(8, 8))
    x = table["pred_n"].to_numpy(dtype=float)
    y = table["true_n"].to_numpy(dtype=float)
    ratio = np.log10((y + 1e-9) / (x + 1e-9))
    ax.scatter(x, y, c=ratio, cmap="RdYlGn_r", edgecolors="none")
    if len(x) >= 2 and float(np.std(x)) > 0:
        coef = np.polyfit(x, y, 1)
        xs = np.linspace(min(x.min(), y.min()), max(x.max(), y.max()), 50)
        ax.plot(xs, np.polyval(coef, xs), color="0.4", alpha=0.5)
    lims = [0, max(x.max(), y.max(), 1) * 1.05]
    ax.plot(lims, lims, color="red", linestyle="--")
    for _, row in table.iterrows():
        ax.text(row["pred_n"], row["true_n"] + max(y.max() / 20, 1), str(row["true"]), fontsize=7)
    ax.set_xlabel("Predicted taxon", labelpad=8)
    ax.set_ylabel("True taxon")
    ax.set_title(title)
    ax.set_aspect("equal", adjustable="box")
    fig = ax.figure
    fig.tight_layout()
    if caption:
        ax.annotate(
            caption,
            xy=(0.0, 0.0),
            xycoords="axes fraction",
            xytext=(0, -56),
            textcoords="offset points",
            ha="left",
            va="top",
            fontsize=8,
            annotation_clip=False,
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        path,
        dpi=150,
        bbox_inches="tight",
        pad_inches=0.35,
        facecolor="white",
        transparent=False,
        edgecolor="none",
    )
    plt.close("all")


def _save_confidence_png(df: pd.DataFrame, path: Path, title: str) -> None:
    cns = _setup_cns()
    import matplotlib.pyplot as plt

    if cns is not None and hasattr(cns, "figure"):
        cns.figure(240, 180)
        ax = plt.gca()
    else:
        _, ax = plt.subplots(figsize=(8, 6))
    taxa = list(df["y"].astype(str).unique())
    data = [df.loc[df["y"].astype(str) == t, "x"].dropna().to_numpy() for t in taxa]
    try:
        ax.boxplot(data, vert=False, tick_labels=taxa, showfliers=False)
    except TypeError:
        ax.boxplot(data, vert=False, labels=taxa, showfliers=False)
    rng = np.random.default_rng(0)
    for i, t in enumerate(taxa, start=1):
        xs = df.loc[df["y"].astype(str) == t, "x"].dropna().to_numpy()
        ax.scatter(xs, np.full_like(xs, i, dtype=float) + rng.uniform(-0.08, 0.08, size=len(xs)), s=4, alpha=0.15)
    ax.set_xlabel("confidence")
    ax.set_ylabel("taxID")
    ax.set_title(title)
    path.parent.mkdir(parents=True, exist_ok=True)
    if cns is not None and hasattr(cns, "savefig"):
        cns.savefig(str(path))
    else:
        plt.tight_layout()
        plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close("all")


def _altair_heatmap(matrix: pd.DataFrame, title: str, xlabel: str, ylabel: str):
    import altair as alt

    long = matrix.reset_index().melt(id_vars=matrix.index.name or "index", var_name="x", value_name="Freq")
    ycol = long.columns[0]
    long = long.rename(columns={ycol: "y"})
    return (
        alt.Chart(long)
        .mark_rect()
        .encode(
            x=alt.X("x:N", title=xlabel),
            y=alt.Y("y:N", title=ylabel, sort="descending"),
            color=alt.Color("Freq:Q", scale=alt.Scale(scheme="yellowgreen")),
            tooltip=["x", "y", "Freq"],
        )
        .properties(title=title)
    )


def _altair_scatter(table: pd.DataFrame, title: str):
    import altair as alt

    return (
        alt.Chart(table)
        .mark_point()
        .encode(
            x=alt.X("pred_n:Q", title="Predicted taxon"),
            y=alt.Y("true_n:Q", title="True taxon"),
            tooltip=["true", "true_n", "pred_n"],
        )
        .properties(title=title)
    )


def _save_altair(chart, path: Path, n_cells: int = 0) -> None:
    if n_cells > 2500:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        chart.save(str(path))
    except Exception:
        try:
            path.with_suffix(".json").write_text(chart.to_json())
        except Exception:
            pass


def _pivot_matrix(counts: pd.DataFrame, x_col: str, y_col: str, x_levels: List[str], y_levels: List[str]) -> pd.DataFrame:
    mat = (
        counts.pivot_table(index=y_col, columns=x_col, values="Freq", aggfunc="sum", fill_value=0)
        .reindex(index=y_levels, columns=x_levels, fill_value=0)
    )
    mat.index.name = y_col
    return mat


def viz_annotation(
    data: pd.DataFrame,
    type: Sequence[str] = ("f1", "cv", "conf", "scores"),
    show_top: int = 10,
    output_dir: Optional[str] = None,
    plot: bool = False,
    split: bool = True,
    rank: str = "genus",
    use_names: bool = True,
    reord: str = "fpc",
    spearman_full: Optional[bool] = None,
    opal: bool = False,
    metrics_sample: int = 0,
    metrics: Optional[Sequence[str]] = None,
    seed: int = 42,
    threads: Optional[int] = None,
    consensus=None,
    style=None,
    defer=False,
) -> dict:
    """Mirror ``viz_annotation()`` in R: F1 / R2 / CV / confidence / scores plots."""
    from samovar.score_views import selected_styles

    styles = selected_styles(style) if style is not None else []
    results: dict = {}
    if data is None or data.empty:
        return results
    out_dir = Path(output_dir) if output_dir else None
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)

    rank_key = "" if rank is None else str(rank).lower()
    skip_rank = rank_key in {"", "none", "exact", "taxid", "raw", "off", "false"}
    cache_file = None
    if out_dir and not skip_rank:
        cache_name = "taxid_genera_map.tsv" if rank_key in {"genus", "genera", "g"} else f"taxid_{rank_key}_map.tsv"
        cache_file = str(out_dir / cache_name)
    work = data.copy()
    from samovar.scores import (
        ENSEMBLE_NAME, canonical_annotator_name, normalize_consensus_config,
        resolve_consensus, tool_annotators,
    )
    consensus = normalize_consensus_config(consensus)
    selected = annotator_columns(work)
    tools = tool_annotators(selected)
    if len(tools) >= 2 and not any(canonical_annotator_name(c) == ENSEMBLE_NAME for c in selected):
        decisions = resolve_consensus(work, tools, consensus)
        # Remap the chosen prediction together with all other outputs; scoring
        # and purity plots below consume it rather than resolving a second tie.
        work['taxID_SAMOVAR'] = decisions['taxID_consensus']
        results['consensus'] = decisions
        if out_dir:
            decisions.to_csv(out_dir / 'consensus_assignments.csv', index=False)
            pd.DataFrame(decisions.attrs['consensus_summary']).to_csv(
                out_dir / 'consensus_summary.csv', index=False)
            context_path = out_dir / 'consensus_confidence.csv'
            if decisions.attrs.get('confidence_context'):
                pd.DataFrame(decisions.attrs['confidence_context']).to_csv(context_path, index=False)
            else:
                context_path.unlink(missing_ok=True)
    elif out_dir:
        for filename in ('consensus_assignments.csv', 'consensus_confidence.csv', 'consensus_summary.csv'):
            (out_dir / filename).unlink(missing_ok=True)
    if not skip_rank:
        work = remap_taxid_dataframe(work, rank=rank, cache_path=cache_file)
    rank_used = None if skip_rank else str(rank)

    selected = annotator_columns(work)
    work = _strip_annotator_prefixes(work)
    stripped_columns = set(work.columns)
    work = _rename_runs(work, out_dir)
    renamed_columns = set(work.columns) - stripped_columns
    annotators = []
    skip_meta = {"length", "sample", "true", "seq", "read_type"}
    renamed_selected = []
    for col in selected:
        name = re.sub(r"^taxid_", "", str(col), flags=re.I)
        name = re.sub(r"^N_", "", name, flags=re.I)
        short = re.sub(r"_[0-9]+$", "", name)
        renamed_selected.append(short if short in work.columns else name)
    for col in work.columns:
        if col in skip_meta or "confidence" in str(col).lower() or str(col).endswith("_conf") or str(col).lower().endswith("_abstain_reason"):
            continue
        if is_feat_column(col):
            continue
        if str(col).lower().startswith("feat_"):
            continue
        annotators.append(col)
    if renamed_selected:
        keep = [c for c in annotators if c in renamed_selected or c in selected or c in renamed_columns]
        if keep:
            annotators = keep

    taxid_xlab = "True taxon" if use_names else "True taxID"
    taxid_ylab = "Predicted taxon" if use_names else "Predicted taxID"
    if rank_used:
        taxid_xlab = f"{taxid_xlab} ({rank_used} or nearest rank)"
        taxid_ylab = f"{taxid_ylab} ({rank_used} or nearest rank)"
    italic = bool(use_names) and (rank_key in {"genus", "genera", "g", "species", "sp"} or skip_rank)

    name_map: Dict[str, str] = {}
    if use_names:
        ids = []
        for col in annotators + (["true"] if "true" in work.columns else []):
            ids.extend(pd.unique(work[col].dropna().astype(str)).tolist())
        name_cache = str(out_dir / "taxid_names.tsv") if out_dir else None
        try:
            name_map = ensure_taxid_name_map(ids, cache_path=name_cache)
        except Exception:
            name_map = {}

    types = {str(t).lower() for t in type}
    from samovar.scores import (
        ENSEMBLE_NAME,
        has_usable_truth,
        is_platform_read_type,
        rows_with_usable_truth,
        tool_annotators,
    )

    truth_frame = rows_with_usable_truth(work) if has_usable_truth(work) else None
    platform_types = []
    if "read_type" in work.columns:
        platform_types = sorted(
            {
                str(x).strip().lower()
                for x in work["read_type"].fillna("")
                if is_platform_read_type(x)
            }
        )

    if types & {"scores", "score", "purity"}:
        from samovar.scores import (
            purity_by_taxon,
            score_annotators,
        )

        scores_table = score_annotators(
            work, annotators, opal=opal, metrics_sample=metrics_sample, metrics=metrics,
            seed=seed, consensus=consensus,
        )
        sampling = data.attrs.get('sampling')
        if sampling and sampling['input_rows'] > sampling['sampled_rows']:
            scores_table['n_input_rows'] = sampling['input_rows']
            scores_table['sampling_seed'] = sampling['seed']
        results["scores"] = scores_table
        if out_dir and not scores_table.empty:
            from samovar.score_views import publish_view

            scores_table.to_csv(out_dir / "quality_scores.csv", index=False)
            # Full scoring will publish new F1 assets below. Never attach
            # a previous tool or read type to this new table.
            for pattern in ('F1_*_mqc.json', 'spearman_correlation*_mqc.json'):
                for asset in out_dir.glob(pattern):
                    if asset.is_file():
                        asset.unlink()
            publish_view(out_dir, style, 'quality_scores', defer=True)
            if truth_frame is not None and metrics is not None and set(metrics) & {"accuracy_purity", "f1_purity"}:
                taxon_frames = []
                ensemble_col = next((c for c in annotators
                                     if canonical_annotator_name(c) == ENSEMBLE_NAME), None)
                seen = set()
                for name in scores_table["annotator"].astype(str):
                    if name in seen:
                        continue
                    seen.add(name)
                    if name == ENSEMBLE_NAME and name not in work.columns:
                        if ensemble_col is None:
                            continue
                        pred = work[ensemble_col].reindex(truth_frame.index)
                    elif name not in work.columns:
                        continue
                    else:
                        pred = work[name].reindex(truth_frame.index)
                    per = purity_by_taxon(truth_frame["true"], pred)
                    if per.empty:
                        continue
                    per.insert(0, "annotator", name)
                    taxon_frames.append(per)
                if taxon_frames:
                    pd.concat(taxon_frames, ignore_index=True).to_csv(
                        out_dir / "purity_by_taxon.csv", index=False
                    )
            try:
                from samovar.opal import maybe_run_opal

                plot_names = [
                    n for n in scores_table["annotator"].astype(str) if n in work.columns
                ]
                if opal:
                    maybe_run_opal(
                        work,
                        plot_names,
                        out_dir,
                        rank=rank_used or "genus",
                    )
            except Exception as exc:
                import logging

                logging.getLogger(__name__).warning("OPAL step skipped: %s", exc)

    if truth_frame is not None and types & {"f1"}:
        from samovar.scores import format_f1_caption, standard_classification_metrics

        gglist = {}
        true_levels_last: List[str] = []
        f1_work = truth_frame
        for name in annotators:
            true = normalize_series(f1_work["true"])
            raw = normalize_series(f1_work[name])
            raw_counts = pd.DataFrame({"true": true, "pred": raw}).value_counts().rename("Freq").reset_index()
            f1 = _f1_from_counts(raw_counts)
            std = standard_classification_metrics(true, raw)
            from samovar.opal import confusion_rates

            std.update(confusion_rates(true, raw))
            pred = _collapse_other(raw, true)
            counts = pd.DataFrame({"true": true, "pred": pred}).value_counts().rename("Freq").reset_index()
            if reord == "fpc":
                fpc_core = fpc_taxon_order(counts, "pred", "true")
            else:
                fpc_core = sorted({t for t in list(counts["pred"]) + list(counts["true"]) if not is_special_taxon(t)})
            true_levels = axis_levels_from_fpc(true, fpc_core)
            pred_levels = axis_levels_from_fpc(pred, fpc_core)
            true_levels_last = true_levels
            caption = format_f1_caption(f1, std, rank_used)
            matrix = _trim_matrix(_pivot_matrix(counts, "true", "pred", true_levels, pred_levels))
            gglist[name] = {"f1": f1, "metrics": std, "matrix": matrix}
            if out_dir:
                from samovar.score_views import export_panel

                if 'cnsplots' in styles:
                    export_panel(out_dir / f'F1_{name}.png', lambda path: _save_heatmap_png(
                        matrix, path, name, taxid_xlab, taxid_ylab, caption, name_map, italic))
                if ('altair' in styles or 'opal' in styles) and matrix.size <= 2500:
                    export_panel(out_dir / f'F1_{name}.html', lambda path: _save_altair(
                        _altair_heatmap(matrix, name, taxid_xlab, taxid_ylab), path))
                from samovar.stage_report import write_heatmap_mqc

                write_heatmap_mqc(
                    matrix,
                    out_dir / f"F1_{name}_mqc.json",
                    section_name=f"F1 heatmap — {name}",
                    description="",
                    xlab=taxid_xlab,
                    ylab=taxid_ylab,
                )
        results["F1"] = gglist
        if out_dir and len(platform_types) >= 2:
            from samovar.stage_report import write_heatmap_mqc

            for rt in platform_types:
                sub = f1_work[f1_work["read_type"].astype(str).str.strip().str.lower() == rt]
                if sub.empty or "read_type" not in f1_work.columns:
                    continue
                for name in annotators:
                    pred = _collapse_other(sub[name], sub["true"])
                    true = normalize_series(sub["true"])
                    counts = pd.DataFrame({"true": true, "pred": pred}).value_counts().rename("Freq").reset_index()
                    if counts.empty:
                        continue
                    if reord == "fpc":
                        fpc_core = fpc_taxon_order(counts, "pred", "true")
                    else:
                        fpc_core = sorted(
                            {t for t in list(counts["pred"]) + list(counts["true"]) if not is_special_taxon(t)}
                        )
                    matrix = _trim_matrix(
                        _pivot_matrix(
                            counts,
                            "true",
                            "pred",
                            axis_levels_from_fpc(true, fpc_core),
                            axis_levels_from_fpc(pred, fpc_core),
                        )
                    )
                    write_heatmap_mqc(
                        matrix,
                        out_dir / f"F1_{name}.{rt}_mqc.json",
                        section_name=f"F1 heatmap — {name}",
                        description="",
                        xlab=taxid_xlab,
                        ylab=taxid_ylab,
                    )

    if types & {"cv", "cross-validation", "correlation", "spearman", "corr"}:
        from samovar.annotation_correlation import plot_spearman_annotation_correlation

        if out_dir:
            matrix = plot_spearman_annotation_correlation(
                work, out_dir, importance_dir=out_dir, full_table=spearman_full, threads=threads, style=styles
            )
        else:
            from samovar.annotation_correlation import spearman_annotation_correlation

            matrix = spearman_annotation_correlation(work, full_table=spearman_full, threads=threads)
        if matrix is not None and not matrix.empty:
            results["correlation"] = matrix
            if out_dir and len(platform_types) >= 2 and "read_type" in work.columns:
                for rt in platform_types:
                    sub = work[work["read_type"].astype(str).str.strip().str.lower() == rt]
                    if sub.empty:
                        continue
                    plot_spearman_annotation_correlation(
                        sub,
                        out_dir,
                        read_type=rt,
                        style=styles,
                        importance_dir=out_dir,
                        full_table=spearman_full,
                        threads=threads,
                    )

    conf_cols = [c for c in work.columns if str(c).endswith("_conf") or "_conf" in str(c)]
    if types & {"conf", "confidence"} and conf_cols:
        gglist = {}
        for conf_col in conf_cols:
            match = str(conf_col).replace("_conf", "")
            if match not in work.columns:
                continue
            tmp = pd.DataFrame({"x": pd.to_numeric(work[conf_col], errors="coerce"), "y": work[match].astype(str)})
            if show_top:
                top = tmp["y"].value_counts().head(show_top).index
                tmp = tmp[tmp["y"].isin(top)]
            gglist[match] = tmp
            if out_dir:
                _save_confidence_png(tmp, out_dir / f"confidence_{match}.png", f"{match} confidence")
        results["confidence"] = gglist

    if style is None and out_dir and results and not defer:
        _render_default(out_dir)
    return results


def _render_default(plots):
    from samovar.score_views import redraw_stage, _render_errors

    try:
        redraw_stage(plots, None)
    except Exception as exc:
        errors = _render_errors.get()
        if errors is not None:
            errors.append(str(exc))
        else:
            print(f'Incomplete stage export: {exc}', file=sys.stderr)


def compare_annotations(
    annotation_dir: str,
    output_dir: Optional[str] = None,
    csv_file: Optional[str] = None,
    show_top: int = 0,
    types: Sequence[str] = ("scores",),
    rank: str = "genus",
    split: bool = False,
    spearman_full: Optional[bool] = None,
    opal: bool = False,
    metrics_sample: int = 0,
    metrics: Optional[Sequence[str]] = None,
    seed: int = 42,
    threads: Optional[int] = None,
    consensus=None,
    style=None,
    published=None,
    mem_mb=None,
) -> pd.DataFrame:
    """CLI analog of ``workflow/compare_annotations.R``."""
    from samovar.annotation_correlation import (
        CORRELATION_TYPES,
        annotation_stage_allows_correlation,
    )

    annotation_path = Path(annotation_dir)
    if not annotation_path.is_dir():
        raise FileNotFoundError(f"annotation_dir not found: {annotation_path}")
    # Old prepared scripts used the input CAT as --csv. Reporting never owns it.
    from samovar.annotation_io import annotation_csv_paths
    input_alias = csv_file and any(Path(csv_file).resolve() == p.resolve()
                                  for p in annotation_csv_paths(annotation_path))
    if csv_file and (input_alias or Path(os.path.abspath(csv_file)).parent == Path(os.path.abspath(annotation_path))):
        print('Keeping annotation inputs unchanged; ignoring --csv inside annotation_dir', file=sys.stderr)
        csv_file = None
    from samovar.memory import memory_limit_mb
    from samovar.scores import normalize_consensus_config
    policy = normalize_consensus_config(consensus)
    data = read_annotation_dir(
        annotation_dir, max_rows=int(metrics_sample), seed=int(seed),
        memory_budget=memory_limit_mb(mem_mb) * 1024 * 1024 // 16,
        confidence=policy.get('confidence', {}) if policy['strategy'] in ('mean', 'local') else None,
    )
    if csv_file and data.attrs['sampling']['input_rows'] > len(data):
        raise ValueError('Cannot export a complete annotation CAT from sampled scoring data; use --viz-metrics-sample 0')
    if data.empty:
        print(
            f"no per-sample annotation rows in {annotation_path} "
            "(expected non-empty *.csv other than combined_annotation_table*); "
            "skipping visualization",
            file=sys.stderr,
        )
        if csv_file:
            write_annotation_csv(data, csv_file)
        return data
    tax_cols = [c for c in data.columns if is_tax_column(c)]
    if not tax_cols:
        print(
            f"no taxID_* columns in {annotation_path}; skipping visualization",
            file=sys.stderr,
        )
        if csv_file:
            write_annotation_csv(data, csv_file)
        return data
    type_list = list(types)
    if not annotation_stage_allows_correlation(annotation_dir, output_dir):
        type_list = [t for t in type_list if str(t).lower() not in CORRELATION_TYPES]
    result = viz_annotation(
        data,
        type=type_list,
        show_top=show_top,
        output_dir=output_dir,
        plot=False,
        split=split,
        rank=rank,
        spearman_full=spearman_full,
        opal=opal,
        metrics_sample=0,
        metrics=metrics,
        seed=seed,
        threads=threads,
        consensus=consensus,
        style=style,
        defer=published is not None,
    )
    if published is not None and output_dir and 'scores' in result and not result['scores'].empty:
        published.add('quality_scores')
    if output_dir:
        import json
        (Path(output_dir) / 'annotation_sampling.json').write_text(
            json.dumps(data.attrs['sampling'], sort_keys=True) + '\n')
    if csv_file:
        write_annotation_csv(data, csv_file)
    return data


def _viz_from_args(args):
    """Stage YAML plus the CLI overrides compare_annotations already accepts."""
    import yaml

    config = {}
    if getattr(args, "config", None):
        with open(args.config) as handle:
            config = yaml.safe_load(handle) or {}
    if getattr(args, 'mem_mb', None) is not None:
        config['mem_mb'] = args.mem_mb
    settings = normalize_viz_config(config.get("viz"))
    for key, value in (
        ("style", args.viz_style),
        ("full", args.full),
        ("opal", args.opal),
        ("metrics_sample", args.viz_metrics_sample),
        ("metrics", args.viz_metrics),
    ):
        if value is not None:
            settings[key] = value
    return config, normalize_viz_config(settings)


def _run_annotator_compare(args, config, viz) -> set:
    published = set()
    if args.output_dir:
        Path(args.output_dir).mkdir(parents=True, exist_ok=True)
    data = compare_annotations(
        published=published,
        annotation_dir=args.annotation_dir,
        output_dir=args.output_dir,
        csv_file=args.csv_file,
        show_top=args.show_top,
        types=("f1", "cv", "scores") if viz["full"] else ("scores",),
        rank=args.rank,
        split=args.split,
        spearman_full=True if args.spearman_full else None,
        opal=viz["opal"],
        metrics_sample=viz["metrics_sample"],
        metrics=viz["metrics"],
        seed=args.seed if args.seed is not None else int(config.get("seed", 42)),
        threads=args.threads if args.threads is not None else int(config.get("cores", 1)),
        consensus=config.get('consensus'),
        style=viz['style'],
        mem_mb=config.get('mem_mb'),
    )
    if args.output_dir and data is not None and not data.empty and "true" in data.columns:
        from samovar.scores import report_rank_fragments
        from samovar.profile_pipeline import _read_folder
        from samovar.seqio import find_fastq_mate, list_fastq_samples

        root = Path(args.annotation_dir).parent
        phase = Path(args.annotation_dir).name.removesuffix("_annotations")
        reads = _read_folder(root, "regenerated" if phase == "regenerated" else "initial")
        paired = {sample for sample in list_fastq_samples(reads) if find_fastq_mate(reads, sample, "R2")}
        if report_rank_fragments(data, args.output_dir, rank=args.rank or "genus",
                                 paired_samples=paired, style=viz["style"], defer=True, annotation_dir=args.annotation_dir):
            published.add('binning_scores')
    return published


def _add_annotator_score_flags(parser) -> None:
    import argparse

    parser.add_argument("--annotation-dir", "--annotation_dir", dest="annotation_dir", required=True)
    parser.add_argument("--output-dir", "--output_dir", dest="output_dir", default=None)
    parser.add_argument("--csv", dest="csv_file", default=None)
    parser.add_argument("--show-top", "--show_top", dest="show_top", type=int, default=0)
    parser.add_argument("--rank", default="genus")
    parser.add_argument("--split", action="store_true")
    parser.add_argument("--config", help="Stage YAML containing viz and consensus settings")
    parser.add_argument("--threads", "--cores", type=int, default=None,
                        help="Native Spearman threads; scalar metrics use vectorized counts")
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument("--viz-style", nargs="+", action="extend", help="Select score styles: altair opal cnsplots")
    parser.add_argument("--viz-metrics", action="append", default=None,
                        help="Comma-separated score column names; all or none")
    parser.add_argument(
        "--full", action=argparse.BooleanOptionalAction, default=None,
        help="Also write F1 and correlation plots. Default is the scores table and bar plot.",
    )
    parser.add_argument(
        "--opal", action=argparse.BooleanOptionalAction, default=None,
        help="Run optional external OPAL when it is installed.",
    )
    parser.add_argument("--viz-metrics-sample", type=int, default=None,
                        help="Score a seeded subset of this many rows. 0 scores every row.")
    parser.add_argument("--spearman-full", action="store_true",
                        help="Spearman on the concatenated per-read table")
    from samovar.memory import add_mem_argument
    add_mem_argument(parser)


def score_annotators_main(argv=None, *, pipeline=False) -> int:
    """Score per-read annotators. A missing or empty directory is not a failure."""
    import argparse

    parser = argparse.ArgumentParser(prog="samovar score annotators")
    _add_annotator_score_flags(parser)
    args = parser.parse_args(argv)
    try:
        config, viz = _viz_from_args(args)
    except ValueError as exc:
        parser.error(str(exc))
    path = Path(args.annotation_dir)
    if path.exists() and not path.is_dir():
        parser.error(f"annotation_dir is not a directory: {path}")
    published = set()
    if not path.is_dir():
        print(
            f"no per-sample annotation rows in {path} "
            "(expected non-empty *.csv other than combined_annotation_table*); "
            "skipping visualization",
            file=sys.stderr,
        )
    else:
        published = _run_annotator_compare(args, config, viz)
    return _finish_annotator_scores(args.output_dir, viz, published, defer=pipeline)


def _finish_annotator_scores(output_dir, viz, published, *, defer=False):
    if output_dir:
        from samovar.score_views import invalidate_scores

        missing = [name for name in ('quality_scores', 'binning_scores') if name not in published]
        invalidate_scores(output_dir, viz['style'], *missing)
        if viz['style'] is None and published and not defer:
            _render_default(Path(output_dir))
    return 0


def score_profiles_main(argv=None, *, pipeline=False) -> int:
    """Score saved profiles. Each profile keeps its own rank. Nothing to score is success."""
    import argparse

    from samovar.profile_pipeline import score

    parser = argparse.ArgumentParser(prog="samovar score profiles")
    parser.add_argument("--output-dir", "--output_dir", dest="output_dir", required=True)
    parser.add_argument("--stage", required=True, choices=("initial", "regenerated", "reprofiled"))
    parser.add_argument("--config", help="Stage YAML containing a viz mapping")
    parser.add_argument("--full", action=argparse.BooleanOptionalAction, default=None)
    parser.add_argument("--opal", action=argparse.BooleanOptionalAction, default=None)
    parser.add_argument("--viz-style", nargs="+", action="extend", help="Select score styles: altair opal cnsplots")
    parser.add_argument("--viz-metrics", action="append", default=None)
    parser.add_argument("--viz-metrics-sample", type=int, default=None)
    args = parser.parse_args(argv)
    try:
        config, viz = _viz_from_args(args)
    except ValueError as exc:
        parser.error(str(exc))
    published = score(Path(args.output_dir), args.stage, {**config, "viz": viz})
    # A published profile already finalizes the stage via publish_view. With
    # no profiles, render the deferred read panels after stale profile cleanup.
    if pipeline and not published and viz['style'] is None:
        _render_default(Path(args.output_dir) / f'{args.stage}_annotations_plots')
    return 0


def score_main(argv=None) -> int:
    """Dispatch scoring or render an existing stage without scoring it again."""
    import argparse

    parser = argparse.ArgumentParser(prog="samovar score")
    sub = parser.add_subparsers(dest="group", required=True)
    annotators = sub.add_parser("annotators", help="Per-read annotator scores", add_help=False)
    profiles = sub.add_parser("profiles", help="Profile scores, including annotations converted to profiles", add_help=False)
    for command in (annotators, profiles):
        command.add_argument('--pipeline-stage', action='store_true', help=argparse.SUPPRESS)
    sub.add_parser("correction", help="Compare raw and logistic-corrected profiles", add_help=False)
    from samovar.score_views import STYLES, render_scores

    render = sub.add_parser('render', help='Render saved score CSVs without running scorers')
    render.add_argument('--output-dir', '--output_dir', required=True)
    render.add_argument('--stage', choices=('initial', 'regenerated', 'reprofiled'), required=True)
    render.add_argument('--style', '--viz-style', nargs='+', action='extend', choices=STYLES)
    render.add_argument('--config', help='YAML containing viz.style; defaults to the saved scoring config')
    args, rest = parser.parse_known_args(argv)
    if args.group == 'render':
        import yaml

        if rest:
            render.error('unrecognized arguments: ' + ' '.join(rest))
        root = Path(args.output_dir)
        config = Path(args.config) if args.config else root / '.log/configs/config_scoring.yaml'
        try:
            saved = (yaml.safe_load(config.read_text()) or {}) if args.config or config.is_file() else {}
            if not isinstance(saved, dict):
                raise ValueError('Scoring YAML must be a mapping')
            style = args.style or normalize_viz_config(saved.get('viz'))['style']
            paths = render_scores(root / f'{args.stage}_annotations_plots', style)
        except (OSError, ValueError, RuntimeError, yaml.YAMLError) as exc:
            render.error(str(exc))
        if not paths:
            render.error(f'No saved scores for {args.stage} under {root}')
        for path in paths:
            print(path)
        return 0
    if args.group == "correction":
        from samovar.abundance_correctors import score_correction_main
        return score_correction_main(rest)
    from samovar.score_views import _render_errors

    errors = []
    token = _render_errors.set(errors)
    try:
        command = score_annotators_main if args.group == 'annotators' else score_profiles_main
        status = command(rest, pipeline=args.pipeline_stage)
    finally:
        _render_errors.reset(token)
    if errors:
        print('Incomplete score views: ' + '; '.join(errors), file=sys.stderr)
        if not args.pipeline_stage:
            return 1
    return status


def legacy_compare_main(argv=None) -> int:
    """Previous ``workflow/compare_annotations.py``: profiles, then per-read scores."""
    import argparse

    from samovar.annotation_io import read_annotation_dir
    from samovar.profile_pipeline import score

    parser = argparse.ArgumentParser(description="Visualize SamovaR annotation tables")
    _add_annotator_score_flags(parser)
    args = parser.parse_args(argv)
    try:
        config, viz = _viz_from_args(args)
    except ValueError as exc:
        parser.error(str(exc))
    root = Path(args.annotation_dir).parent
    stage = Path(args.annotation_dir).name.removesuffix("_annotations")
    has_profiles = score(root, stage, {**config, "viz": viz})
    published = set()
    from samovar.annotation_io import annotation_csv_paths
    if not has_profiles or annotation_csv_paths(args.annotation_dir):
        published = _run_annotator_compare(args, config, viz)
    return _finish_annotator_scores(args.output_dir, viz, published)
