"""Regenerate metagenome abundance tables from annotations or abundance CSVs.

Minimal contract: ``taxid`` × ``N_<sample>`` in, same shape out. Long
annotation tables (``taxID_*``) and phyloseq-style OTU tables are converted
first. Sequence regenerate (ISS) consumes that same abundance shape.

``config["max_genomes"]`` (CLI ``--max-genomes``, default 100) caps how
many taxa are kept (top by abundance) before table regenerate and how many
non-host genomes a metagenome generator uses.

Modes:

- ``direct`` (aliases: preserve, exact, raw): observed taxID counts,
  same sample names, no generative remodelling.
- ``cat-bootstrap``: whole-fragment sampling with replacement within each initial sample.
- ``bootstrap``: column bootstrap of observed sample profiles.
- ``vae``: latent-factor generative model (FactorAnalysis on log abundances).
- ``glm``: correlation-aware synthetic communities (Python).
- ``camisim-table`` (aliases camisim, cami): CAMISIM log-normal community
  design on the observed taxIDs (same engine as ``samovar generate --simulator camisim --camisim-mode table``).
- ``concat``: merge every tool and sample into one community with equal
  taxon mass. ``N_reads`` is that community's total. ``N`` other than 1 is rejected.
- ``concat_weighted`` (default): one community whose taxon weights are the
  mean relative abundance of every non-empty tool/sample column, totalling
  ``N_reads``. ``N`` other than 1 is rejected.
- ``samovar``: optional R regenerator (not part of the Python install). Looked
  up via ``SAMOVAR_R_REGENERATE`` / config ``annotation_regenerate_r``.
- any other name: custom ``table_reads_generator`` registered with
  ``samovar tools import --type table`` (see ``table_regenerators``).
"""

from __future__ import annotations

import math
import os
import re
import zlib
from copy import copy
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

UNLIMITED_MAX_GENOMES = float("inf")
DEFAULT_MAX_GENOMES = 100.0


def parse_max_genomes(
    value: Any = None,
    *,
    default_from_env: bool = True,
) -> float:
    """Count cap for taxa / non-host genomes. ``0`` / ``inf`` → unlimited.

    An omitted value uses ``SAMOVAR_MAX_GENOMES`` or 100.
    """
    if value is None and default_from_env:
        value = os.environ.get("SAMOVAR_MAX_GENOMES", "")
    if value is None or value is False:
        return DEFAULT_MAX_GENOMES if default_from_env else UNLIMITED_MAX_GENOMES
    if isinstance(value, str):
        text = value.strip().lower()
        if text == "":
            return DEFAULT_MAX_GENOMES if default_from_env else UNLIMITED_MAX_GENOMES
        if text in {"inf", "infinity", "+inf", "none", "unlimited"}:
            return UNLIMITED_MAX_GENOMES
        try:
            value = float(text)
        except ValueError:
            return UNLIMITED_MAX_GENOMES
    try:
        number = float(value)
    except (TypeError, ValueError):
        return UNLIMITED_MAX_GENOMES
    if number <= 0 or math.isinf(number):
        return UNLIMITED_MAX_GENOMES
    return float(int(number))


def argparse_max_genomes(text: str) -> float:
    return parse_max_genomes(text, default_from_env=False)


def finite_max_genomes(
    value: Any = None,
    *,
    default_from_env: bool = False,
) -> Optional[int]:
    """``None`` when unlimited, else a positive integer cap."""
    parsed = parse_max_genomes(value, default_from_env=default_from_env)
    if parsed == UNLIMITED_MAX_GENOMES:
        return None
    return int(parsed)


def max_genomes_from_config(config: Optional[Dict[str, Any]] = None) -> float:
    cfg = config or {}
    if "max_genomes" not in cfg:
        return parse_max_genomes(None, default_from_env=True)
    return parse_max_genomes(cfg.get("max_genomes"), default_from_env=False)


def cap_sequence(items: Sequence[Any], max_genomes: Any = None) -> List[Any]:
    """Keep the first ``max_genomes`` items; ``inf`` leaves the sequence unchanged."""
    limit = finite_max_genomes(max_genomes, default_from_env=False)
    seq = list(items)
    if limit is None:
        return seq
    return seq[:limit]


def cap_matrix_taxa(matrix: pd.DataFrame, max_genomes: Any = None) -> pd.DataFrame:
    """Keep the top ``max_genomes`` rows by row-sum (taxid × sample matrix)."""
    limit = finite_max_genomes(max_genomes, default_from_env=False)
    if limit is None or matrix is None or matrix.empty or len(matrix) <= limit:
        return matrix
    totals = matrix.sum(axis=1)
    keep = totals.sort_values(ascending=False, kind="mergesort").index[:limit]
    return matrix.loc[keep]


def cap_abundance_table(frame: pd.DataFrame, max_genomes: Any = None) -> pd.DataFrame:
    """Keep the top ``max_genomes`` taxa of a ``taxid`` + ``N_*`` table."""
    from samovar.abundance import n_sample_columns

    limit = finite_max_genomes(max_genomes, default_from_env=False)
    if limit is None or frame is None or frame.empty or len(frame) <= limit:
        return frame
    if "taxid" not in frame.columns:
        return cap_matrix_taxa(frame, max_genomes)
    n_cols = n_sample_columns(frame)
    if not n_cols:
        return frame.iloc[:limit].copy()
    totals = frame[n_cols].sum(axis=1)
    keep = totals.sort_values(ascending=False, kind="mergesort").index[:limit]
    return frame.loc[keep].reset_index(drop=True)


def cap_abundance_tables(
    tables: Dict[str, pd.DataFrame],
    max_genomes: Any = None,
) -> Dict[str, pd.DataFrame]:
    return {name: cap_abundance_table(table, max_genomes) for name, table in tables.items()}


def cap_generate_genome_rows(
    rows: Sequence[Dict[str, str]],
    max_genomes: Any = None,
) -> List[Dict[str, str]]:
    """Keep host rows; cap non-host genomes to ``max_genomes``."""
    limit = finite_max_genomes(max_genomes, default_from_env=False)
    listed = list(rows)
    if limit is None:
        return listed
    hosts = [row for row in listed if str(row.get("host") or "") == "1"]
    meta = [row for row in listed if str(row.get("host") or "") != "1"]
    return meta[:limit] + hosts


DIRECT_MODES = frozenset(
    {"direct", "preserve", "none", "exact", "raw", "off", "false", ""}
)
GENERATIVE_MODES = frozenset({"glm", "bootstrap", "cat-bootstrap", "vae"})
SAMOVAR_R_MODES = frozenset({"samovar", "r", "boil"})
CAMISIM_TABLE_MODES = frozenset(
    {"camisim", "camisim-table", "camisim_table", "cami"}
)
CONCAT_EQUAL_MODES = frozenset({"concat", "concat_equal", "concatenate"})
CONCAT_WEIGHTED_MODES = frozenset(
    {"concat_weighted", "concat-weighted", "concatweighted", "weighted_concat"}
)
CONCAT_MODES = CONCAT_EQUAL_MODES | CONCAT_WEIGHTED_MODES
SPARSEDOSSA2_MODE_ALIASES = {
    "sparsedossa2": "sparsedossa2-fit",
    "sparsedossa2-fit": "sparsedossa2-fit",
    "sparsedossa2_fit": "sparsedossa2-fit",
    "sd2": "sparsedossa2-fit",
    "sd2-fit": "sparsedossa2-fit",
    "sparsedossa2-stool": "sparsedossa2-stool",
    "sparsedossa2_stool": "sparsedossa2-stool",
    "sd2-stool": "sparsedossa2-stool",
    "sparsedossa2-vaginal": "sparsedossa2-vaginal",
    "sparsedossa2_vaginal": "sparsedossa2-vaginal",
    "sd2-vaginal": "sparsedossa2-vaginal",
    "sparsedossa2-ibd": "sparsedossa2-ibd",
    "sparsedossa2_ibd": "sparsedossa2-ibd",
    "sd2-ibd": "sparsedossa2-ibd",
}


def resolve_regeneration_mode(mode: Optional[str]) -> Tuple[str, str]:
    """Return ``("builtin", canonical)`` or ``("custom", name)``.

    Built-ins: ``direct`` (aliases preserve/exact/…), ``bootstrap``, ``vae``,
    ``glm``, ``samovar`` (aliases r/boil). Any other non-empty string is a
    custom ``table_reads_generator`` name (validated against the install
    config at prepare / run).
    """
    if mode is None:
        return "builtin", "direct"
    key = str(mode).strip()
    if not key:
        return "builtin", "direct"
    low = key.lower()
    if low in DIRECT_MODES:
        return "builtin", "direct"
    if low in GENERATIVE_MODES:
        return "builtin", low
    if low in SAMOVAR_R_MODES:
        return "builtin", "samovar"
    if low in CAMISIM_TABLE_MODES:
        return "builtin", "camisim-table"
    if low.replace("_", "-") in {m.replace("_", "-") for m in CONCAT_WEIGHTED_MODES} or low in CONCAT_WEIGHTED_MODES:
        return "builtin", "concat_weighted"
    if low in CONCAT_EQUAL_MODES:
        return "builtin", "concat"
    sd2 = SPARSEDOSSA2_MODE_ALIASES.get(low.replace("_", "-")) or SPARSEDOSSA2_MODE_ALIASES.get(low)
    if sd2:
        return "builtin", sd2
    return "custom", key


def normalize_regeneration_mode(mode: Optional[str]) -> str:
    """Built-in modes only. Custom names must go through ``resolve_regeneration_mode``."""
    kind, name = resolve_regeneration_mode(mode)
    if kind == "builtin":
        return name
    raise ValueError(
        f"Unknown regeneration_mode={mode!r}. "
        "Use direct, bootstrap, cat-bootstrap, vae, glm, camisim-table, concat, concat_weighted, "
        "sparsedossa2-fit, sparsedossa2-stool, samovar, or an imported "
        "table_reads_generator name (`samovar tools import --type table`)."
    )


def is_direct_mode(mode: Optional[str]) -> bool:
    kind, name = resolve_regeneration_mode(mode)
    return kind == "builtin" and name == "direct"


def is_concat_mode(mode: Optional[str]) -> bool:
    kind, name = resolve_regeneration_mode(mode)
    return kind == "builtin" and name in {"concat", "concat_weighted"}


def require_concat_community_count(mode: Optional[str], n: Any) -> None:
    """``N`` counts communities. A concat mode already has exactly one."""
    if n in (None, "", False) or not is_concat_mode(mode):
        return
    count = int(n)
    if count != 1:
        raise ValueError(
            f"{mode} builds one synthetic community. N={count} is a community "
            "count, not a read depth. Use N_reads to set that depth, or omit N."
        )


def coerce_seed(seed: Any, default: int = 42) -> int:
    """Stable non-negative seed for numpy / sklearn / ISS."""
    if seed is None or seed is False:
        return int(default)
    try:
        return int(seed)
    except (TypeError, ValueError):
        return int(default)


def rng_for(seed: Any, *parts: Any) -> np.random.Generator:
    """Independent reproducible stream per (seed, annotator, sample, ...)."""
    ints = [coerce_seed(seed)]
    for part in parts:
        if isinstance(part, (int, np.integer)):
            ints.append(int(part) & 0xFFFFFFFF)
        else:
            ints.append(zlib.crc32(str(part).encode("utf-8")) & 0xFFFFFFFF)
    return np.random.default_rng(np.random.SeedSequence(ints))


def _noisy_copy_column(
    counts: np.ndarray,
    rng: np.random.Generator,
    error_scale: float = 0.15,
) -> np.ndarray:
    """Dirichlet-multinomial resample of one abundance column (not a clone)."""
    counts = np.maximum(np.asarray(counts, dtype=float), 0.0)
    total = int(round(float(counts.sum())))
    if total <= 0:
        return np.zeros_like(counts, dtype=float)
    concentration = max(1.0, 1.0 / max(float(error_scale), 1e-6))
    alpha = counts * (concentration / float(total)) + 0.05
    p = rng.dirichlet(alpha)
    p = p / p.sum()
    return rng.multinomial(total, p).astype(float)


def _taxid_columns(df: pd.DataFrame) -> List[str]:
    from samovar.abundance import taxid_annotation_columns

    return taxid_annotation_columns(df)


def _annotator_name(col: str) -> str:
    from samovar.abundance import annotator_name

    return annotator_name(col)


def _count_matrix(
    data: pd.DataFrame,
    tax_col: str,
    sample_col: str = "sample",
) -> pd.DataFrame:
    """Species x sample count matrix (taxid rows, sample columns)."""
    work = data[[tax_col, sample_col]].copy()
    work[tax_col] = work[tax_col].astype(str)
    counts = work.groupby([tax_col, sample_col], dropna=False).size().unstack(fill_value=0)
    counts.index = counts.index.astype(str)
    return counts


def _filter_taxa(
    matrix: pd.DataFrame,
    threshold_amount: float,
    n_reads: Optional[int] = None,
    rescale: bool = False,
    max_genomes: Any = None,
) -> pd.DataFrame:
    if matrix.empty:
        return matrix
    mat = matrix.copy()
    if rescale and n_reads and n_reads > 0:
        totals = mat.sum(axis=0).replace(0, 1)
        mat = mat / totals * float(n_reads)
        if threshold_amount and threshold_amount > 0:
            keep = mat.max(axis=1) >= threshold_amount * float(n_reads)
            mat = mat.loc[keep]
        return cap_matrix_taxa(mat, max_genomes)
    if threshold_amount and threshold_amount > 0:
        totals = mat.sum(axis=0).replace(0, 1)
        fracs = mat / totals
        keep = fracs.max(axis=1) >= float(threshold_amount)
        if not bool(keep.any()):
            keep = mat.max(axis=1) > 0
        mat = mat.loc[keep]
    return cap_matrix_taxa(mat, max_genomes)


def _scale_columns_to_n_reads(matrix: pd.DataFrame, n_reads: Optional[int]) -> pd.DataFrame:
    if not n_reads or matrix.empty:
        return matrix.round()
    return matrix.apply(_allocate_community_total, target=int(n_reads))


def _apply_abundance_scale(
    matrix: pd.DataFrame,
    n_reads: Optional[int],
    rescale: bool,
) -> pd.DataFrame:
    if rescale:
        return _scale_columns_to_n_reads(matrix, n_reads)
    return matrix.round()


def _abundance_table_from_matrix(matrix: pd.DataFrame, annotator_name: str) -> pd.DataFrame:
    out = matrix.copy()
    out = out.reset_index()
    out.columns = ["taxid"] + [f"N_{c}" for c in out.columns[1:]]
    # Drop all-zero taxa
    n_cols = [c for c in out.columns if c.startswith("N_")]
    if n_cols:
        out = out[out[n_cols].sum(axis=1) > 0]
    return out


def _source_matrices(data: Any) -> List[Tuple[str, pd.DataFrame]]:
    from samovar.abundance import abundance_to_matrix, input_to_abundance_tables

    out: List[Tuple[str, pd.DataFrame]] = []
    for name, table in input_to_abundance_tables(data).items():
        mat = abundance_to_matrix(table)
        if mat is not None and not mat.empty:
            out.append((str(name), mat))
    return out


def regenerate_preserve(
    data: pd.DataFrame,
    n_reads: Optional[int] = None,
    rescale: bool = False,
    threshold_amount: float = 0.0,
    max_genomes: Any = None,
) -> Dict[str, pd.DataFrame]:
    """Keep observed abundances (annotation counts or an abundance table)."""
    result: Dict[str, pd.DataFrame] = {}
    for name, mat in _source_matrices(data):
        mat = _filter_taxa(
            mat, threshold_amount, n_reads, rescale=rescale, max_genomes=max_genomes
        )
        mat = _apply_abundance_scale(mat, n_reads, rescale)
        result[name] = _abundance_table_from_matrix(mat, name)
    return result


def _union_count_matrix(data: Any) -> pd.DataFrame:
    """Align prior annotator abundance tables on the union of taxa and samples."""
    parts = _source_matrices(data)
    if not parts:
        return pd.DataFrame()
    taxa: List[str] = []
    samples: List[str] = []
    seen_taxa = set()
    seen_samples = set()
    for _name, mat in parts:
        for tax in mat.index.astype(str):
            if tax not in seen_taxa:
                seen_taxa.add(tax)
                taxa.append(tax)
        for col in mat.columns.astype(str):
            if col not in seen_samples:
                seen_samples.add(col)
                samples.append(col)
    stacked = pd.DataFrame(0.0, index=taxa, columns=samples)
    for _name, mat in parts:
        aligned = mat.copy()
        aligned.index = aligned.index.astype(str)
        aligned.columns = aligned.columns.astype(str)
        aligned = aligned.reindex(index=taxa, columns=samples, fill_value=0.0)
        stacked = stacked.add(aligned, fill_value=0.0)
    return stacked


def _allocate_community_total(weights: pd.Series, target: int) -> pd.Series:
    """Allocate one integer community total by deterministic largest remainder."""
    values = pd.to_numeric(weights, errors="coerce").fillna(0.0).clip(lower=0.0)
    total = float(values.sum())
    if total <= 0:
        return pd.Series(0, index=values.index, dtype="int64")
    raw = values * float(target) / total
    allocated = np.floor(raw).astype("int64")
    remaining = int(target) - int(allocated.sum())
    if remaining > 0:
        # A taxid can occur on multiple rows. Award each remainder by position.
        order = np.argsort((allocated - raw).to_numpy(), kind="stable")
        allocated.iloc[order[:remaining]] += 1
    return allocated


def regenerate_concat(
    data,
    *,
    weighted: bool = False,
    n_reads: Optional[int] = None,
    max_genomes: Any = None,
    table_name: Optional[str] = None,
) -> Dict[str, pd.DataFrame]:
    """Merge prior abundance tables into exactly one synthetic community.

    ``concat`` gives every union taxon equal mass. ``concat_weighted`` uses the
    mean relative abundance across all non-empty tool/sample columns. Both
    modes allocate exactly ``n_reads`` when it is provided; otherwise weighted
    mode preserves the mean non-empty column mass and equal mode uses one count
    per taxon.
    """
    name = table_name or ("concat_weighted" if weighted else "concat")
    parts = _source_matrices(data)
    if not parts:
        return {name: pd.DataFrame(columns=["taxid"])}
    taxa = []
    seen_taxa = set()
    source_mass = []
    normalized = []
    for _source, matrix in parts:
        matrix = matrix.copy()
        matrix.index = matrix.index.astype(str)
        for taxid in matrix.index:
            if taxid not in seen_taxa:
                seen_taxa.add(taxid)
                taxa.append(taxid)
        active = matrix.columns[matrix.sum(axis=0) > 0]
        if len(active):
            source_mass.extend(matrix[active].sum(axis=0).astype(float).tolist())
            normalized.append(matrix[active].div(matrix[active].sum(axis=0), axis=1))
    if not normalized:
        return {name: pd.DataFrame(columns=["taxid"])}
    if weighted:
        weights = pd.Series(0.0, index=taxa)
        for matrix in normalized:
            weights = weights.add(matrix.sum(axis=1), fill_value=0.0)
        target = int(n_reads) if n_reads and int(n_reads) > 0 else max(
            1, round(float(np.mean(source_mass)))
        )
    else:
        weights = pd.Series(1.0, index=taxa)
        target = int(n_reads) if n_reads and int(n_reads) > 0 else len(taxa)
    weights = cap_matrix_taxa(weights.to_frame("community"), max_genomes)["community"]
    community = _allocate_community_total(weights, target)
    mat = community.to_frame("community")
    return {name: _abundance_table_from_matrix(mat, name)}


def regenerate_bootstrap(
    data: pd.DataFrame,
    n_samples: int,
    n_reads: Optional[int] = None,
    threshold_amount: float = 1e-5,
    seed: Optional[int] = 42,
    rescale: bool = False,
    error_scale: float = 0.15,
    max_genomes: Any = None,
) -> Dict[str, pd.DataFrame]:
    """Noisy copies of observed samples (Dirichlet-multinomial resampling).

    Each synthetic column is a resample of a real sample with sampling error,
    not a mixture of all columns. Named samples prefer the matching source.
    A fixed seed is reproducible but does not clone every column: each sample
    name gets its own RNG stream.
    """
    seed = coerce_seed(seed)
    result: Dict[str, pd.DataFrame] = {}
    for annotator, mat in _source_matrices(data):
        mat = cap_matrix_taxa(mat, max_genomes)
        if mat.shape[1] == 0:
            continue
        n_src = mat.shape[1]
        src_names = [str(c) for c in mat.columns]
        src_index = {name: i for i, name in enumerate(src_names)}
        names = synthetic_sample_names(src_names, n_samples)
        values = mat.to_numpy(dtype=float)
        synth = {}
        pick_rng = rng_for(seed, annotator, "source-pick")
        for name in names:
            rng = rng_for(seed, annotator, name)
            if name in src_index:
                src = src_index[name]
            else:
                src = int(pick_rng.integers(0, n_src))
            synth[name] = pd.Series(
                _noisy_copy_column(values[:, src], rng, error_scale=error_scale),
                index=mat.index,
            )
        synth_mat = pd.DataFrame(synth)
        synth_mat = _filter_taxa(
            synth_mat,
            threshold_amount,
            n_reads,
            rescale=rescale,
            max_genomes=max_genomes,
        )
        synth_mat = _apply_abundance_scale(synth_mat, n_reads, rescale)
        result[annotator] = _abundance_table_from_matrix(synth_mat, annotator)
    return result


def regenerate_vae(
    data: pd.DataFrame,
    n_samples: int,
    n_reads: Optional[int] = 1000,
    threshold_amount: float = 1e-5,
    latent_dim: int = 4,
    seed: Optional[int] = 42,
    rescale: bool = False,
    max_genomes: Any = None,
) -> Dict[str, pd.DataFrame]:
    """Sample synthetic profiles with a latent linear generative model (FA)."""
    from sklearn.decomposition import FactorAnalysis

    seed = coerce_seed(seed)
    result: Dict[str, pd.DataFrame] = {}
    for annotator, mat in _source_matrices(data):
        mat = _filter_taxa(
            mat, threshold_amount, n_reads, rescale=rescale, max_genomes=max_genomes
        )
        names = synthetic_sample_names(list(mat.columns), n_samples)
        if mat.shape[0] < 2 or mat.shape[1] < 2:
            synth = {}
            cols = list(mat.columns) or ["1"]
            for i, name in enumerate(names):
                src = cols[i % len(cols)]
                src_vec = mat[src] if src in mat.columns else mat.iloc[:, 0]
                synth[name] = _noisy_copy_column(
                    src_vec.to_numpy(dtype=float),
                    rng_for(seed, annotator, name),
                )
            synth_mat = pd.DataFrame(synth, index=mat.index)
            synth_mat = _apply_abundance_scale(synth_mat, n_reads, rescale)
            result[annotator] = _abundance_table_from_matrix(synth_mat, annotator)
            continue
        log_mat = np.log1p(mat.to_numpy(dtype=float))
        X = log_mat.T  # sklearn: samples x features (taxa)
        n_comp = min(int(latent_dim), X.shape[0] - 1, X.shape[1] - 1)
        n_comp = max(1, n_comp)
        fa = FactorAnalysis(n_components=n_comp, random_state=seed)
        fa.fit(X)
        latent = fa.transform(X)
        latent_std = np.std(latent, axis=0)
        latent_std[latent_std == 0] = 1.0
        synth_cols = {}
        for name in names:
            rng = rng_for(seed, annotator, name)
            z = rng.normal(0, 1, size=n_comp) * latent_std
            decoded = fa.mean_ + np.dot(z.reshape(1, -1), fa.components_).flatten()
            decoded = np.expm1(np.maximum(decoded, 0))
            synth_cols[name] = decoded
        synth_mat = pd.DataFrame(synth_cols, index=mat.index)
        synth_mat = _apply_abundance_scale(synth_mat, n_reads, rescale)
        result[annotator] = _abundance_table_from_matrix(synth_mat, annotator)
    return result


def regenerate_glm_python(
    data: pd.DataFrame,
    n_samples: int,
    n_reads: Optional[int] = 1000,
    threshold_amount: float = 1e-5,
    seed: Optional[int] = 42,
    noise_scale: float = 0.15,
    rescale: bool = False,
    min_cluster_size: int = 2,
    max_cluster_size: int = 100,
    max_genomes: Any = None,
) -> Dict[str, pd.DataFrame]:
    """Cluster + Gaussian GLM walk matching ``samovar_boil`` / ``concotion_pour``.

    Taxa are clustered, ``y ~ x`` Gaussian GLMs are fit on co-occurring samples
    (oriented co-occurrence, Rsq edge weights), then each synthetic community
    is generated by walking that graph from a random init taxon.
    """
    seed = coerce_seed(seed)
    result: Dict[str, pd.DataFrame] = {}
    for annotator, mat in _source_matrices(data):
        mat = _filter_taxa(
            mat, threshold_amount, n_reads, rescale=rescale, max_genomes=max_genomes
        )
        if mat.empty:
            continue
        names = synthetic_sample_names(list(mat.columns), n_samples)
        values = np.maximum(mat.to_numpy(dtype=float), 0.0)
        synth_cols = {}
        for name in names:
            profile = _glm_boil_one(
                values,
                rng_for(seed, annotator, name),
                min_cluster_size=min_cluster_size,
                max_cluster_size=max_cluster_size,
                noise_scale=noise_scale,
            )
            synth_cols[name] = profile
        synth_mat = pd.DataFrame(synth_cols, index=mat.index)
        synth_mat = _apply_abundance_scale(synth_mat, n_reads, rescale)
        result[annotator] = _abundance_table_from_matrix(synth_mat, annotator)
    return result


def regenerate_camisim(
    data: pd.DataFrame,
    n_samples: int,
    n_reads: Optional[int] = 1000,
    threshold_amount: float = 1e-5,
    seed: Optional[int] = 42,
    rescale: bool = False,
    distribution: str = "differential",
    log_mu: float = 1.0,
    log_sigma: float = 2.0,
    gauss_mu: float = 1.0,
    gauss_sigma: float = 1.0,
    max_genomes: Any = None,
) -> Dict[str, pd.DataFrame]:
    """CAMISIM-style log-normal abundances for taxIDs seen in the annotation table."""
    from samovar.camisim import design_communities

    seed = coerce_seed(seed)
    depth = int(n_reads) if n_reads not in (None, "", 0) else 1000
    result: Dict[str, pd.DataFrame] = {}
    for annotator, mat in _source_matrices(data):
        mat = _filter_taxa(
            mat, threshold_amount, n_reads, rescale=False, max_genomes=max_genomes
        )
        if mat.empty:
            continue
        taxids = [str(t) for t in mat.index if str(t) not in {"0", "nan", "None", ""}]
        if not taxids:
            continue
        names = synthetic_sample_names(list(mat.columns), n_samples)
        communities = design_communities(
            taxids,
            n_samples=len(names),
            seed=seed + (zlib.crc32(annotator.encode()) & 0xFFFF),
            mode=str(distribution or "differential"),
            log_mu=float(log_mu),
            log_sigma=float(log_sigma),
            gauss_mu=float(gauss_mu),
            gauss_sigma=float(gauss_sigma),
        )
        synth_cols = {}
        for name, frac in zip(names, communities):
            vec = np.array(
                [max(float(frac.get(tid, 0.0)), 0.0) for tid in taxids], dtype=float
            )
            total = float(vec.sum())
            if total <= 0:
                vec = np.ones(len(taxids), dtype=float)
                total = float(vec.sum())
            counts = np.round(vec / total * float(depth))
            if counts.sum() <= 0 and len(counts):
                counts[int(np.argmax(vec))] = float(depth)
            synth_cols[name] = counts
        synth_mat = pd.DataFrame(synth_cols, index=taxids)
        synth_mat = _apply_abundance_scale(synth_mat, n_reads, rescale)
        result[annotator] = _abundance_table_from_matrix(synth_mat, annotator)
    return result


def _table_stem(name):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(name))


def _candidate_files(tables_by_mode):
    return {_table_stem(mode): [_table_stem(name) for name in tables]
            for mode, tables in tables_by_mode.items() if tables}


def _write_abundance_tables(
    output_dir: Union[str, Path],
    tables: Dict[str, pd.DataFrame],
) -> None:
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(out / f"{_table_stem(name)}.csv", index=False)


def _without_unclassified(data: Any) -> Any:
    """Abundance view of ``data`` with unclassified taxids removed."""
    from samovar.abundance import input_to_abundance_tables
    from samovar.annotation_qc import drop_unclassified_abundance_tables
    from samovar.parse_annotators import Annotation

    tables = input_to_abundance_tables(data)
    if not tables:
        return data
    if isinstance(data, Annotation):
        # Preserve read-level data and metadata for custom Python regenerators.
        out = copy(data)
        out.abundance_tables = drop_unclassified_abundance_tables(tables)
        return out
    return Annotation.from_abundance_tables(drop_unclassified_abundance_tables(tables))


def _regenerate_one_mode(
    annotation_dir: Union[str, Path],
    output_dir: Union[str, Path],
    cfg: Dict[str, Any],
    data: pd.DataFrame,
) -> Dict[str, pd.DataFrame]:
    from samovar.abundance import load_table_input
    from samovar.table_regenerators import (
        attach_regenerator_flags,
        get_table_regenerator,
        load_samples_metadata,
    )

    source = _without_unclassified(load_table_input(annotation_dir, data))
    mode = cfg.get("table_reads_generator") or cfg.get("regeneration_mode", "direct")
    local = dict(cfg)
    local["annotation_dir"] = str(annotation_dir)
    local["output_dir"] = str(output_dir)
    local = attach_regenerator_flags(mode, local)
    regenerator = get_table_regenerator(mode)
    tables = regenerator.run(
        source,
        load_samples_metadata(local),
        local,
    )
    from samovar.annotation_qc import drop_unclassified_abundance_tables

    tables = drop_unclassified_abundance_tables(tables)
    tables = cap_abundance_tables(tables, max_genomes_from_config(local))
    if mode == "cat-bootstrap":
        from samovar.abundance import abundance_csv_paths
        from samovar.annotation_qc import abundance_has_classified_taxa

        if not tables or not all(abundance_has_classified_taxa(t) for t in tables.values()):
            raise ValueError("cat-bootstrap produced no classified calls for a table")
        current = {_table_stem(name) for name in tables}
        if any(path.stem not in current for path in abundance_csv_paths(output_dir)):
            raise ValueError("cat-bootstrap output contains stale tables; use a fresh output directory")
    _write_abundance_tables(output_dir, tables)
    return tables


def regenerate_annotation_tables(
    annotation_dir: Union[str, Path],
    output_dir: Union[str, Path],
    config: Optional[Dict[str, Any]] = None,
    data: Optional[pd.DataFrame] = None,
    select_best: bool = True,
) -> Dict[str, pd.DataFrame]:
    """Regenerate per-annotator abundance CSVs from an annotation directory.

    If ``table_reads_generators`` names more than one method and
    ``select_best`` is true, each candidate is scored and only the winner is
    written to ``output_dir``. With ``select_best=False`` every method is kept
    under ``.table_candidates/``. Seed a new run with the first success but
    do not replace a published winner until scoring has succeeded.
    """
    from samovar.table_regenerators import (
        UnsupportedTableRegeneratorError,
        apply_concat_choose_best_policy,
        canonical_regeneration_modes,
    )
    from samovar.table_scorers import (
        rank_methods_per_annotator,
        publish_table_scores,
        write_table_selection,
    )

    cfg = dict(config or {})
    from samovar.abundance import load_table_input

    data = _without_unclassified(load_table_input(annotation_dir, data))
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    raw_modes = (
        cfg.get("table_reads_generators")
        if cfg.get("table_reads_generators") not in (None, "", False, [])
        else cfg.get("table_reads_generator") or cfg.get("regeneration_mode", "direct")
    )
    modes = canonical_regeneration_modes(raw_modes) or ["direct"]
    if select_best and len(modes) > 1:
        import warnings

        modes, concat_warning = apply_concat_choose_best_policy(modes)
        if concat_warning:
            warnings.warn(concat_warning, UserWarning, stacklevel=2)
        modes = modes or ["direct"]

    if len(modes) == 1:
        one = dict(cfg)
        one["table_reads_generator"] = modes[0]
        one["regeneration_mode"] = modes[0]
        if not (out / 'table_selection.json').is_file():
            return _regenerate_one_mode(annotation_dir, out, one, data)
        if select_best:
            # This single-method entry point never scores. It cannot replace
            # the data underneath an existing published report.
            raise ValueError('Published table selection exists; use staged generation and scoring or a fresh output')
        # Match the name used by load_tables_by_mode_from_run for a single
        # unscored table, but keep the previous publication intact on retry.
        candidates = out / '.table_candidates'
        target = candidates / 'generated'
        one['output_dir'] = str(target)
        tables = _regenerate_one_mode(annotation_dir, target, one, data)
        write_table_selection(candidates / 'table_selection.json', {'active_tables': _candidate_files({'generated': tables})})
        return tables

    scorer = cfg.get("table_score") or cfg.get("table_reads_scorer") or "shannon_ks"
    candidates_root = out / ".table_candidates"
    tables_by_mode: Dict[str, Dict[str, pd.DataFrame]] = {}
    generate_errors: Dict[str, str] = {}
    unsupported: Dict[str, str] = {}
    for mode in modes:
        cand = candidates_root / re.sub(r"[^A-Za-z0-9._-]+", "_", mode)
        one = dict(cfg)
        one["table_reads_generator"] = mode
        one["regeneration_mode"] = mode
        one["table_reads_generators"] = [mode]
        one["output_dir"] = str(cand)
        try:
            tables_by_mode[mode] = _regenerate_one_mode(annotation_dir, cand, one, data)
        except UnsupportedTableRegeneratorError as exc:
            tables_by_mode[mode] = {}
            unsupported[mode] = str(exc)
            import warnings

            warnings.warn(f"Table regenerator '{mode}' unsupported: {exc}", UserWarning, stacklevel=2)
        except Exception as exc:
            tables_by_mode[mode] = {}
            generate_errors[mode] = str(exc)
            import warnings

            warnings.warn(f"Table regenerator '{mode}' failed: {exc}", RuntimeWarning, stacklevel=2)

    mixed: Dict[str, pd.DataFrame] = {}
    for mode in modes:
        if tables_by_mode.get(mode):
            mixed = tables_by_mode[mode]
            break
    if not mixed:
        raise RuntimeError(
            "No table_reads_generator produced abundance tables. "
            f"Tried: {', '.join(modes)}"
            + (f" Errors: {generate_errors}" if generate_errors else "")
            + (f" Unsupported: {unsupported}" if unsupported else "")
        )

    if not select_best:
        if not (out / 'table_selection.json').is_file():
            _write_abundance_tables(out, mixed)
        selected = next(mode for mode in modes if tables_by_mode.get(mode))
        payload = {"winner": selected, "generate_errors": generate_errors, "unsupported": unsupported,
                   "active_tables": _candidate_files(tables_by_mode)}
        if generate_errors:
            payload["failed"] = list(generate_errors)
        # The first success is provisional. Only scoring can replace the
        # published selection consumed by prepare and MultiQC.
        write_table_selection(candidates_root / "table_selection.json", payload)
        return mixed

    from samovar.table_scorers import rank_methods_per_annotator

    try:
        ranked = rank_methods_per_annotator(
            data, tables_by_mode, scorer, config=cfg,
            modes=[mode for mode in modes if mode not in unsupported]
        )
    except Exception as exc:
        ranked = {
            "scorer": str(scorer),
            "winner": modes[0],
            "winner_by_annotator": {},
            "by_annotator": {},
            "candidates": [
                {
                    "ok": False,
                    "error": str(exc),
                    "rank_value": 1.0e9,
                    "scorer": str(scorer),
                }
            ],
            "tables": {},
        }
    ranked["unsupported"] = unsupported
    for mode, err in generate_errors.items():
        ranked.setdefault("generate_errors", {})[mode] = err
    if generate_errors:
        ranked["failed"] = list(generate_errors)
    mixed = ranked.get("tables") or {}
    if not mixed:
        ineligible = {
            row.get("mode")
            for row in ranked.get("candidates") or []
            if row.get("reason") == "identity copy is not comparable with itself"
        }
        for mode in modes:
            if mode in ineligible or not tables_by_mode.get(mode):
                continue
            mixed = tables_by_mode[mode]
            ranked["winner"] = mode
            ranked["tables"] = mixed
            break
    payload = {k: v for k, v in ranked.items() if k != "tables"}
    if select_best and not mixed:
        # Retain first-run diagnostics without overwriting a published score.
        previous = out / "table_selection.json"
        write_table_selection(candidates_root / "table_selection.json" if previous.exists() else previous, payload)
        raise RuntimeError(
            "No regeneration mode is comparable with the observed tables. "
            "An identity copy cannot win a comparison with itself."
        )
    if not mixed:
        raise RuntimeError(
            "No table_reads_generator produced abundance tables. "
            f"Tried: {', '.join(modes)}"
            + (f" Errors: {generate_errors}" if generate_errors else "")
            + (f" Unsupported: {unsupported}" if unsupported else "")
        )
    # Candidate files already exist. Keep their inventory on scoring failure
    # so a separate scoring retry sees this generation, not its predecessor.
    write_table_selection(candidates_root / 'table_selection.json', {
        'active_tables': _candidate_files(tables_by_mode),
        'generate_errors': generate_errors, 'unsupported': unsupported,
    })
    publish_table_scores(payload, out, cfg, winners=mixed)
    return mixed


def write_samovar_config_defaults(config: Dict[str, Any]) -> Dict[str, Any]:
    """Merge SamovaR-style defaults used by R ``annotation_regenerate.R``."""
    defaults = {
        "threshold_amount": 1e-5,
        "treshhold_amount": 1e-5,
        "plot_log": False,
        "min_cluster_size": 2,
        "max_cluster_size": 100,
        "N_reads": 1_000_000,
        "regeneration_mode": "concat_weighted",
        "seed": 42,
        "vae_latent_dim": 4,
        "rescale_abundance": False,
        "bootstrap_error_scale": 0.15,
        "max_genomes": DEFAULT_MAX_GENOMES,
    }
    merged = {**defaults, **config}
    # keep R spelling alias
    if "treshhold_amount" in merged and "threshold_amount" not in config:
        merged["threshold_amount"] = merged["treshhold_amount"]
    return merged


def sample_names_from_abundance_columns(
    n_columns: List[str],
    sample_names_hint: Optional[List[str]] = None,
) -> List[str]:
    """Map ``N_*`` abundance columns to pipeline sample names."""
    if sample_names_hint and len(sample_names_hint) == len(n_columns):
        return list(sample_names_hint)
    names: List[str] = []
    for col in n_columns:
        col_s = str(col)
        if col_s.startswith("N_"):
            names.append(col_s[2:])
        else:
            names.append(col_s)
    return names


def validate_regeneration_resume(config):
    import json

    path = Path(config.output_dir) / 'regenerated' / '.regeneration.json'
    if not path.is_file():
        return
    plan = json.loads(path.read_text())
    requested = {'regeneration': config.regeneration or {}, 'N_reads': config.regeneration_n_reads,
                 'seed': config.regeneration_seed, 'mode': config.regeneration_mode}
    if 'selected_modes' in plan.get('configuration', {}):
        selection_path = Path(config.output_dir) / 'regenerated' / '.regenerated_abundance' / 'table_selection.json'
        if not selection_path.is_file():
            raise ValueError('Regeneration table selection is missing; cannot resume')
        selection = json.loads(selection_path.read_text())
        selected = selection.get('winner_by_annotator') or {}
        if not selected and selection.get('winner'):
            selected = {path.stem: selection['winner'] for path in selection_path.parent.glob('*.csv')}
        requested['selected_modes'] = selected
    if plan.get('configuration') != requested:
        raise ValueError('Regeneration library configuration changed after simulation; use a fresh run or branch before regeneration')
    if 'silva_16s' in requested['regeneration']:
        from samovar.genome_index import _file_sha256
        mapping = Path(requested['regeneration']['silva_16s']['mapping'])
        if _file_sha256(mapping) != plan.get('mapping_sha256'):
            raise ValueError('16S reference mapping changed after simulation')
    for reference in plan.get('references', {}).values():
        path = Path(reference['path'])
        if not path.is_file() and reference.get('fasta_sha256'):
            path = Path(str(path) + '.gz')  # Catalog harvesting compresses run-local FASTA.
        stat = path.stat()
        if (stat.st_size, stat.st_mtime_ns) != (reference['size'], reference['mtime_ns']):
            from samovar.genome_index import _file_sha256
            checksum = reference.get('fasta_sha256')
            if checksum and _file_sha256(path, decompress=True) == checksum:
                continue
            raise ValueError(f"Selected regeneration reference changed: {reference['path']}")


def validate_legacy_hybrid_template(rows, settings):
    """Mixed legacy libraries cannot imply a single-library regeneration schema."""
    template = (settings or {}).get('template')
    selected = [row for row in rows if not isinstance(template, str) or row['sample_id'] == template]
    mixed = any(row.get('technology') == 'hybrid' and row.get('hybrid', '').lower() != 'na'
                for row in selected)
    explicit = template.get('libraries', []) if isinstance(template, dict) else []
    if (mixed and not explicit) or any(
        isinstance(item, dict) and (item.get('technology') == 'hybrid' or item.get('reads_generator') == 'hybrid')
        for item in explicit
    ):
        raise ValueError(
            'Legacy mixed hybrid libraries cannot be regenerated automatically. '
            'Use separate samovar generate --generation illumina --reads_generator iss and '
            '--generation ont --reads_generator nanosim invocations in the same output directory, '
            'or set regeneration.template.libraries with a concrete single-library technology '
            'and matching reads_generator (not hybrid). Use --mode benchmark for initial-only analysis.'
        )


def library_templates(config):
    """Initial library schemas and realized fragment weights, without evaluation truth."""
    from samovar.config import load_reads_manifest, iter_generations
    from samovar.seqio import _library_scope, find_fastq_mate, iter_fastq_records, sample_name_from_r1
    from samovar.metagenome_generators import library_template

    path = str(config.get('initial_reads_manifest') or '')
    settings = config.get('regeneration') or {}
    from samovar.regeneration_reference import validate_settings
    validate_settings(settings)
    samples = {}
    profile_samples = set()
    observed = config.get('observed_abundance_dir')
    if observed:
        for table in Path(observed).glob('*.csv'):
            profile_samples.update(str(col)[2:] for col in pd.read_csv(table, nrows=0).columns
                                   if str(col).startswith('N_'))
    records = iter_generations(Path(config.get('run_dir') or Path(path).parent)) if path else []
    if path and Path(path).is_file():
        rows = load_reads_manifest(path)
        validate_legacy_hybrid_template(rows, settings)
        for row in rows:
            if row['mate'] == 'R2' or row.get('hybrid', '').lower() == 'na':
                continue
            params = dict(part.split('=', 1) for part in row.get('settings', '').split(';') if '=' in part)
            matches = [record.get('identity', {}) for record in records
                       if record.get('identity', {}).get('name') in {row['generation_id'], row['library_id']}]
            if not matches:
                matches = [record.get('identity', {}) for record in records
                           if record.get('identity', {}).get('name') == 'default'
                           and row['generation_id'] in {record.get('identity', {}).get('reads_generator'), record.get('identity', {}).get('simulator')}]
            if not matches and len(records) == 1:
                matches = [records[0].get('identity', {})]
            identity = matches[0] if matches else {}
            generator = params.get('reads_generator') or identity.get('metagenome_generator') or identity.get('reads_generator') or config.get('reads_generator') or 'iss'
            if generator == 'hybrid':
                if identity.get('extra_flags') and (not settings.get('template') or settings.get('template') == row['sample_id']):
                    raise ValueError('Hybrid generator flags need explicit per-library regeneration.template')
                generator = 'nanosim' if row['technology'] == 'ont' else 'iss'
            if not settings.get('template') and library_template(generator)['technology'] != row['technology'] and generator in {'iss', 'nanosim', 'ont', 'art', 'wgsim'}:
                raise ValueError(f"Library {row['library_id']} requires an explicit regeneration.template generator for {row['technology']}")
            working = Path(config.get('run_dir') or Path(path).parent) / 'initial_trimmed'
            scope = _library_scope(row['sample_id'], row['library_id'])
            source = find_fastq_mate(working, scope) if working.is_dir() else None
            if source is None and working.is_dir():
                source = find_fastq_mate(working, sample_name_from_r1(row['path']))
            source = source or Path(row['path'])
            weight = sum(1 for _ in iter_fastq_records(source))
            if row['layout'] == 'interleaved' and source == Path(row['path']):
                weight /= 2
            sample = row['sample_id']
            legacy_sample = sample_name_from_r1(row['path'])
            if sample not in profile_samples and legacy_sample in profile_samples:
                sample = legacy_sample
            samples.setdefault(sample, []).append({
                'library_id': row['library_id'], 'technology': row['technology'],
                'layout': 'pe' if row['layout'] == 'interleaved' else row['layout'],
                'hybrid': row.get('hybrid', ''), 'reads_generator': generator,
                'model': params.get('model') or identity.get('model') or config.get('model') or 'hiseq',
                'read_length': (params.get('read_length', identity.get('read_length', config.get('read_length', 150)))
                                if row['technology'] == 'illumina' else
                                int(params.get('read_length') or identity.get('read_length') or config.get('read_length') or 150)),
                'extra_flags': params.get('extra_flags', identity.get('extra_flags', '')),
                'weight': weight, 'pool': row.get('pool', ''),
            })
    template = settings.get('template')
    if isinstance(template, str):
        if template not in samples:
            raise ValueError(f'Unknown regeneration.template sample {template!r}')
    elif template is not None:
        if not isinstance(template, dict) or set(template) != {'libraries'} or not template['libraries']:
            raise ValueError('regeneration.template must name a source sample or contain libraries')
        libraries = []
        for item in template['libraries']:
            required = {'library_id', 'technology', 'layout', 'reads_generator'}
            allowed = required | {'model', 'extra_flags', 'weight', 'hybrid', 'read_length'}
            if not isinstance(item, dict) or not required <= item.keys() or item.keys() - allowed:
                raise ValueError(f'Explicit regeneration libraries require {sorted(required)}')
            if item['layout'] not in {'se', 'pe'}:
                raise ValueError('Regenerated library layout must be se or pe')
            from samovar.reads_generators import resolve_reads_generator
            builtin, generator = resolve_reads_generator(item['reads_generator'])
            if builtin == 'builtin' and (generator == 'hybrid' or library_template(generator)['technology'] != item['technology']):
                raise ValueError('Explicit regeneration generator must produce the declared single-library technology')
            libraries.append({'model': config.get('model') or 'hiseq', 'extra_flags': '',
                              'weight': 1, 'pool': '', 'hybrid': '', **item})
        if len({item['library_id'] for item in libraries}) != len(libraries):
            raise ValueError('Duplicate regeneration library_id')
        samples['__explicit__'] = libraries
    elif not samples:
        if 'ani' in settings or 'silva_16s' in settings:
            raise ValueError('Reference overrides require a reads manifest or explicit regeneration.template.libraries')
        return {}
    weights = settings.get('library_weights')
    for sample, libraries in samples.items():
        libraries.sort(key=lambda item: item['library_id'])
        if weights is not None and (template is None or sample == (template if isinstance(template, str) else '__explicit__')):
            if not isinstance(weights, dict) or set(weights) != {item['library_id'] for item in libraries}:
                raise ValueError('regeneration.library_weights must name every selected library')
            for item in libraries:
                item['weight'] = float(weights[item['library_id']])
        for item in libraries:
            if item['technology'] == 'illumina' and ('read_length' in item or 'read_length' in config):
                length = str(item.get('read_length', config.get('read_length')))
                if not length.isdecimal() or int(length) < 1:
                    raise ValueError(f"Library {item['library_id']} read_length must be a positive integer")
                item['read_length'] = int(length)
            item['weight'] = float(item['weight'])
        if any(not np.isfinite(item['weight']) or item['weight'] < 0 for item in libraries):
            raise ValueError('Regeneration library weights must be finite and nonnegative')
    return samples


def community_libraries(config, samples, community, source=None):
    """Mode-aware lineage and a single compatible sequencing template."""
    selected = config.get('_selected_regeneration_modes') or {}
    mode_name = selected.get(source, config.get('regeneration_mode', 'direct'))
    if selected and source not in selected:
        raise ValueError(f'No selected regeneration mode for annotator {source!r}')
    kind, mode = resolve_regeneration_mode(mode_name)
    template = (config.get('regeneration') or {}).get('template')
    original = sorted(key for key in samples if key != '__explicit__')
    direct = kind == 'builtin' and mode == 'direct'
    parents = [community] if direct else original
    if kind == 'builtin' and mode == 'cat-bootstrap':
        parent = community
        if community not in original:
            stem, _, suffix = community.rpartition('_r')
            if stem in original and suffix.isdigit() and int(suffix) >= 2:
                parent = stem
        if parent not in original and not template:
            raise ValueError(f'No initial library template for bootstrap sample {community!r}')
        parents = [parent]
    if direct and community not in samples and not template:
        raise ValueError(f'Direct community {community!r} has no initial library template')
    selected = [template] if isinstance(template, str) else ['__explicit__'] if template else parents
    choices = [samples[key] for key in selected]
    def schema(libraries):
        return [{key: value for key, value in item.items() if key not in {'weight', 'pool'}} for item in libraries]
    if not choices or any(schema(item) != schema(choices[0]) for item in choices[1:]):
        raise ValueError(f'{mode} combines incompatible initial library templates; set regeneration.template explicitly')
    libraries = [dict(item) for item in choices[0]]
    settings = config.get('regeneration') or {}
    if 'ani' in settings or 'silva_16s' in settings:
        from samovar.reads_generators import resolve_reads_generator
        if any(resolve_reads_generator(lib['reads_generator']) != ('builtin', 'iss') for lib in libraries):
            raise ValueError('Reference overrides require ISS libraries')
        if 'silva_16s' in settings and (len(libraries) != 1 or libraries[0].get('hybrid')):
            raise ValueError('16S regeneration requires one non-hybrid ISS library')
    for index, item in enumerate(libraries):
        item['weight'] = sum(choice[index]['weight'] for choice in choices)
        if not direct:
            item['pool'] = 'synthetic_' + community
    if not sum(item['weight'] for item in libraries):
        if (config.get('regeneration') or {}).get('library_weights') is not None or isinstance(template, dict):
            raise ValueError('Selected regeneration template has no positive library weights')
        for item in libraries:
            item['weight'] = 1  # Empty source libraries still describe valid zero-depth outputs.
    lineage = 'direct' if direct else 'global' if kind == 'builtin' and mode in {'concat', 'concat_weighted'} else 'synthetic'
    return libraries, {'kind': lineage, 'source_samples': parents,
                       'source_pools': sorted({item['pool'] for key in parents if key in samples for item in samples[key] if item['pool']})}


def synthetic_sample_names(
    original: Sequence[str],
    n_samples: Optional[int] = None,
) -> List[str]:
    """Stable sample names for generative regeneration.

    Names are derived from the observed samples. ``N`` only changes how many
    profiles are emitted (truncate, or extra rounds as ``{name}_r2``), never
    switches the scheme to ``synth_1..N``.
    """
    orig: List[str] = []
    seen = set()
    for name in original:
        text = str(name).strip()
        if not text or text in seen:
            continue
        orig.append(text)
        seen.add(text)
    if not orig:
        orig = ["1"]
    if n_samples is None or int(n_samples) <= 0:
        n = len(orig)
    else:
        n = int(n_samples)
    if n <= len(orig):
        return orig[:n]
    names = list(orig)
    round_idx = 2
    i = 0
    while len(names) < n:
        names.append(f"{orig[i % len(orig)]}_r{round_idx}")
        i += 1
        if i % len(orig) == 0:
            round_idx += 1
    return names


def _n_samples_or_observed(data: pd.DataFrame, n_samples: Optional[int]) -> int:
    from samovar.abundance import observed_n_samples

    observed = max(int(observed_n_samples(data)), 1)
    if n_samples is None or int(n_samples) <= 0:
        return observed
    return int(n_samples)


def _correlation_matrix(log_mat: np.ndarray) -> np.ndarray:
    """Row-wise correlation; always finite with 1s on the diagonal."""
    n_taxa = int(log_mat.shape[0]) if log_mat.ndim == 2 else 0
    if n_taxa <= 0:
        return np.zeros((0, 0), dtype=float)
    if n_taxa == 1 or log_mat.shape[1] < 2:
        return np.ones((n_taxa, n_taxa), dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        corr = np.corrcoef(log_mat)
    corr = np.atleast_2d(np.asarray(corr, dtype=float))
    if corr.shape != (n_taxa, n_taxa):
        return np.eye(n_taxa, dtype=float)
    corr = np.nan_to_num(corr, nan=0.0, posinf=0.0, neginf=0.0)
    np.fill_diagonal(corr, 1.0)
    return corr


def _occurrence(vec: np.ndarray, min_value: float = 0.0) -> np.ndarray:
    return np.asarray(vec, dtype=float) > float(min_value)


def _oriented_prob(x: np.ndarray, y: np.ndarray, min_value: float = 0.0) -> float:
    """P(Y|X) as in R ``prob_calc_general(..., probability_calculation='oriented')``."""
    x_on = _occurrence(x, min_value)
    n_x = int(x_on.sum())
    if n_x == 0:
        return 0.0
    return float(_occurrence(y[x_on], min_value).sum() / n_x)


def _fit_gaussian_glm(x: np.ndarray, y: np.ndarray, min_value: float = 0.0):
    """Gaussian GLM ``y ~ x`` on co-occurring samples (R ``glm_calc_general``)."""
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    mask = _occurrence(x, min_value) & _occurrence(y, min_value)
    n = int(mask.sum())
    if n == 0:
        return ("zero",)
    if n == 1:
        xv = float(x[mask][0])
        yv = float(y[mask][0])
        return ("ratio", xv / yv if yv != 0 else 0.0)
    A = np.column_stack([np.ones(n), x[mask]])
    coef, *_ = np.linalg.lstsq(A, y[mask], rcond=None)
    yhat = A @ coef
    ss_res = float(np.sum((y[mask] - yhat) ** 2))
    ymean = float(np.mean(y[mask]))
    ss_tot = float(np.sum((y[mask] - ymean) ** 2))
    rsq = 1e-5 if ss_tot <= 0 else max(1e-5, 1.0 - ss_res / ss_tot)
    return ("ols", float(coef[0]), float(coef[1]), float(rsq))


def _predict_gaussian_glm(fit, xval: float) -> float:
    """R ``get_newval_general`` for mode glm."""
    if fit[0] == "zero":
        return 0.0
    if fit[0] == "ratio":
        return float(fit[1]) * float(xval)
    return max(0.0, float(fit[1]) + float(fit[2]) * float(xval))


def _glm_rsq(fit) -> float:
    if fit[0] == "ols":
        return float(fit[3])
    return 1e-5


def _cluster_taxa(values: np.ndarray, min_cluster_size: int, max_cluster_size: int) -> np.ndarray:
    n_taxa = int(values.shape[0])
    if n_taxa <= 1:
        return np.zeros(n_taxa, dtype=int)
    min_cs = max(1, int(min_cluster_size))
    n_clusters = max(1, n_taxa // min_cs)
    n_clusters = min(n_clusters, n_taxa)
    if max_cluster_size and n_clusters > 0:
        min_needed = int(np.ceil(n_taxa / max(int(max_cluster_size), 1)))
        n_clusters = max(n_clusters, min_needed)
        n_clusters = min(n_clusters, n_taxa)
    if n_clusters <= 1:
        return np.zeros(n_taxa, dtype=int)
    corr = _correlation_matrix(np.log1p(np.maximum(values, 0.0)))
    dist = np.clip(1.0 - np.abs(corr), 0.0, 2.0)
    np.fill_diagonal(dist, 0.0)
    from sklearn.cluster import AgglomerativeClustering

    model = AgglomerativeClustering(
        n_clusters=int(n_clusters), metric="precomputed", linkage="average"
    )
    try:
        return np.asarray(model.fit_predict(dist), dtype=int)
    except Exception:
        return np.zeros(n_taxa, dtype=int)


def _pairwise_glm(values: np.ndarray, min_value: float = 0.0):
    n = values.shape[0]
    fits = [[("zero",) for _ in range(n)] for _ in range(n)]
    rsq = np.zeros((n, n), dtype=float)
    prob = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            if i == j:
                rsq[i, j] = 1.0
                prob[i, j] = 1.0
                continue
            fit = _fit_gaussian_glm(values[i], values[j], min_value)
            fits[i][j] = fit
            rsq[i, j] = _glm_rsq(fit)
            prob[i, j] = _oriented_prob(values[i], values[j], min_value)
    return fits, rsq, prob


def _which_max_from_to(rsq: np.ndarray, done: List[int]) -> Optional[Tuple[int, int]]:
    """R ``which.max.coord``: strongest edge from generated nodes to remaining."""
    n = rsq.shape[0]
    done_set = set(done)
    best = None
    best_val = 0.0
    for i in done:
        for j in range(n):
            if j in done_set:
                continue
            val = float(rsq[i, j])
            if val > best_val:
                best_val = val
                best = (i, j)
    return best


def _generate_cluster(
    values: np.ndarray,
    members: List[int],
    init_local: int,
    init_level: float,
    rng: np.random.Generator,
    noise_scale: float,
) -> Dict[int, float]:
    sub = values[members, :]
    fits, rsq, prob = _pairwise_glm(sub)
    n = len(members)
    abundance = np.zeros(n, dtype=float)
    presence = np.zeros(n, dtype=float)
    abundance[init_local] = max(0.0, float(init_level))
    presence[init_local] = 1.0
    if n == 1:
        return {members[0]: float(abundance[0])}
    edf = prob[prob > 0]
    if edf.size == 0:
        edf = np.array([0.0])
    remaining = [j for j in range(n) if j != init_local]
    draws = rng.choice(edf, size=len(remaining), replace=True)
    for j, thresh in zip(remaining, draws):
        presence[j] = 1.0 if prob[init_local, j] > float(thresh) else 0.0
    done = [init_local] + [j for j in remaining if presence[j] == 0.0]
    rsq_walk = rsq.copy()
    for j in range(n):
        if presence[j] == 0.0:
            rsq_walk[j, :] = 0.0
            rsq_walk[:, j] = 0.0
    while len(done) < n:
        edge = _which_max_from_to(rsq_walk, done)
        if edge is None:
            break
        src, dst = edge
        yval = _predict_gaussian_glm(fits[src][dst], abundance[src])
        yval = max(0.0, yval * (1.0 + float(rng.normal(0.0, noise_scale))))
        if dst in done:
            break
        abundance[dst] = yval
        done.append(dst)
    return {members[i]: float(abundance[i]) for i in range(n)}


def _glm_boil_one(
    values: np.ndarray,
    rng: np.random.Generator,
    min_cluster_size: int = 2,
    max_cluster_size: int = 100,
    noise_scale: float = 0.15,
) -> np.ndarray:
    """One synthetic sample following the R ``samovar_boil`` cluster walk."""
    n_taxa, n_samples = values.shape
    out = np.zeros(n_taxa, dtype=float)
    if n_taxa == 0 or n_samples == 0:
        return out
    labels = _cluster_taxa(values, min_cluster_size, max_cluster_size)
    clusters: Dict[int, List[int]] = {}
    for idx, lab in enumerate(labels):
        clusters.setdefault(int(lab), []).append(idx)
    cluster_ids = sorted(clusters)
    summaries = []
    for cid in cluster_ids:
        members = clusters[cid]
        summaries.append(values[members, :].mean(axis=0) if members else np.zeros(n_samples))
    summary_mat = np.vstack(summaries) if summaries else np.zeros((0, n_samples))
    _, inter_rsq, inter_prob = _pairwise_glm(summary_mat) if len(cluster_ids) else (None, None, None)

    present = np.where(values.sum(axis=1) > 0)[0]
    if present.size == 0:
        return out
    init_sp = int(rng.choice(present))
    pos = values[init_sp, values[init_sp] > 0]
    init_level = float(rng.choice(pos)) if pos.size else 0.0
    init_cluster = int(labels[init_sp])

    cluster_todo = {cid: 0 for cid in cluster_ids}
    cluster_todo[init_cluster] = 1
    if inter_prob is not None and len(cluster_ids) > 1:
        init_ci = cluster_ids.index(init_cluster)
        edf = inter_prob[inter_prob > 0]
        if edf.size == 0:
            edf = np.array([0.0])
        others = [i for i, cid in enumerate(cluster_ids) if cid != init_cluster]
        draws = rng.choice(edf, size=len(others), replace=True)
        for ci, thresh in zip(others, draws):
            cluster_todo[cluster_ids[ci]] = int(inter_prob[init_ci, ci] > float(thresh))

    generated: set = {cid for cid, flag in cluster_todo.items() if flag == 0}
    current_init = init_sp
    current_level = init_level
    current_cluster = init_cluster

    while True:
        todo = [c for c in cluster_ids if c not in generated]
        if not todo:
            break
        if current_cluster not in todo:
            current_cluster = todo[0]
            members = clusters[current_cluster]
            current_init = members[0]
            current_level = float(np.mean(values[current_init]))
        members = clusters[current_cluster]
        init_local = members.index(current_init) if current_init in members else 0
        part = _generate_cluster(
            values, members, init_local, current_level, rng, noise_scale
        )
        for sp, val in part.items():
            out[sp] = val
        generated.add(current_cluster)
        todo = [c for c in cluster_ids if c not in generated]
        if not todo or inter_rsq is None:
            break
        done_idx = [cluster_ids.index(c) for c in cluster_ids if c in generated]
        rsq_walk = inter_rsq.copy()
        for ci, cid in enumerate(cluster_ids):
            if cluster_todo.get(cid, 1) == 0:
                rsq_walk[ci, :] = 0.0
                rsq_walk[:, ci] = 0.0
        edge = _which_max_from_to(rsq_walk, done_idx)
        if edge is None:
            current_cluster = todo[0]
            members = clusters[current_cluster]
            current_init = members[0]
            current_level = float(np.mean(values[current_init]))
            continue
        src_i, dst_i = edge
        src_cid = cluster_ids[src_i]
        dst_cid = cluster_ids[dst_i]
        if dst_cid in generated:
            current_cluster = todo[0]
            continue
        src_mean = float(np.mean([out[s] for s in clusters[src_cid]]))
        src_sum = summary_mat[src_i]
        dst_sum = summary_mat[dst_i]
        fit = _fit_gaussian_glm(src_sum, dst_sum)
        cluster_level = _predict_gaussian_glm(fit, src_mean)
        dst_members = clusters[dst_cid]
        dst_sub = values[dst_members, :]
        col_ok = np.where(dst_sub.sum(axis=0) > 0)[0]
        if col_ok.size:
            pick_col = int(rng.choice(col_ok))
            row_ok = np.where(dst_sub[:, pick_col] > 0)[0]
            local = int(rng.choice(row_ok)) if row_ok.size else 0
        else:
            local = 0
        means = dst_sub.mean(axis=1)
        mean_all = float(np.mean(means)) if means.size else 1.0
        current_init = dst_members[local]
        current_level = (
            float(means[local] / mean_all * cluster_level) if mean_all else cluster_level
        )
        current_cluster = dst_cid
    return np.maximum(out, 0.0)


def stage_regenerate_tables(
    output_dir: Union[str, Path],
    config: Optional[Dict[str, Any]] = None,
) -> Dict[str, pd.DataFrame]:
    """Checkpoint ``regenerate_tables``: observed abundance → regenerated CSVs."""
    from samovar.abundance import (
        has_abundance_tables,
        load_abundance_dir,
        materialize_observed_abundance,
        observed_abundance_dir,
        regenerated_abundance_dir,
        write_abundance_dir,
    )
    from samovar.annotation_qc import filter_classified_abundance_tables

    root = Path(output_dir)
    observed = observed_abundance_dir(root)
    from samovar.abundance import input_to_abundance_tables, load_initial_fragments
    from samovar.table_regenerators import canonical_regeneration_modes

    cfg = dict(config or {})
    modes = cfg.get("table_reads_generators") or cfg.get("table_reads_generator") or cfg.get("regeneration_mode", "direct")
    fragments = None
    if "cat-bootstrap" in canonical_regeneration_modes(modes):
        fragments = load_initial_fragments(root)
    if fragments is not None:
        tables = input_to_abundance_tables(fragments)
    else:
        if not has_abundance_tables(observed):
            materialize_observed_abundance(root)
        tables = load_abundance_dir(observed)
    dest = regenerated_abundance_dir(root)
    reports = root / "initial_reports"
    tables = filter_classified_abundance_tables(
        tables,
        reports_dir=reports if reports.is_dir() else None,
        fatal_if_none=True,
    )
    write_abundance_dir(observed, tables)
    if fragments is not None:
        fragments.abundance_tables = tables
    return regenerate_annotation_tables(observed, dest, cfg, data=fragments, select_best=False)


def main(argv: Optional[List[str]] = None) -> int:
    import argparse

    import yaml

    parser = argparse.ArgumentParser(prog="python -m samovar.regenerate")
    sub = parser.add_subparsers(dest="command", required=True)
    tables = sub.add_parser("tables", help="Regenerate abundance tables for a run directory")
    from samovar.paths import add_output_dir_argument

    add_output_dir_argument(tables, required=True)
    tables.add_argument("--config", default="", help="YAML (annotation2iss / table regen)")
    args = parser.parse_args(argv)
    if args.command == "tables":
        cfg: Dict[str, Any] = {}
        if args.config:
            cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8")) or {}
        written = stage_regenerate_tables(args.output_dir, cfg)
        print(f"Wrote {len(written)} regenerated abundance table(s)")
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())

