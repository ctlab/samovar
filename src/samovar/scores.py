"""Quality scores for taxonomic annotation vs a known true taxid.

Accuracy purity asks: among reads that truly come from one taxid, how much of
that mass did the tool pile onto a single predicted label (the majority call)?
F1 purity keeps that recall and penalises other true taxa that were also
assigned to the same majority label.

``score_rank_fragments`` is the separate Kraken 2 rank count. It does not
replace the per-read accuracy column named ``f1``.
"""

from __future__ import annotations

import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from samovar.annotation_columns import is_feat_column, is_meta_column, select_scoring_annotators


def profile_scores(predicted, reference, predicted_metadata, reference_metadata):
    """Sample-level metrics without manufacturing paired read labels or TNs."""
    from samovar.profiles import compatible, fractions, validate
    from samovar.abundance import n_sample_columns
    predicted, pm = validate(predicted, predicted_metadata)
    reference, rm = validate(reference, reference_metadata)
    compatible(pm, rm)
    if set(n_sample_columns(predicted)) != set(n_sample_columns(reference)):
        raise ValueError("Profile and gold standard sample identities differ")
    # Unresolved native labels are not false species calls. Presence drops
    # them with taxid 0. Quantitative fractions keep their mass.
    pred_full = predicted.set_index("taxid")
    ref_full = reference.set_index("taxid")
    unresolved = [
        idx
        for idx in pred_full.index.union(ref_full.index)
        if str(idx).startswith("unmapped:")
    ]
    pred = pred_full.drop(index=["0", *unresolved], errors="ignore")
    ref = ref_full.drop(index=["0", *unresolved], errors="ignore")
    ids = pred.index.union(ref.index)
    pred, ref = pred.reindex(ids, fill_value=0), ref.reindex(ids, fill_value=0)
    quantitative = rm["kind"] == "abundance"
    if quantitative:
        px = fractions(predicted, pm).set_index("taxid")
        ry = fractions(reference, rm).set_index("taxid")
        quantitative_ids = px.index.union(ry.index)
        px, ry = px.reindex(quantitative_ids, fill_value=0), ry.reindex(quantitative_ids, fill_value=0)
    def ratio(a, b):
        return float(a / b) if b else float("nan")
    rows = []
    for col in n_sample_columns(predicted):
        p, r = pred[col] > 0, ref[col] > 0
        tp, fp, fn = int((p & r).sum()), int((p & ~r).sum()), int((~p & r).sum())
        precision, recall = ratio(tp, tp + fp), ratio(tp, tp + fn)
        f1 = float("nan")
        if precision == precision and recall == recall and precision + recall > 0:
            f1 = ratio(2 * tp, 2 * tp + fp + fn)
        row = dict(sample=col[2:], tp=tp, fp=fp, fn=fn, precision=precision,
                   recall=recall, f1=f1,
                   jaccard=ratio(tp, tp + fp + fn), r2=float("nan"), l1_norm=float("nan"), bray_curtis=float("nan"),
                   reason="")
        reasons = []
        held_unresolved = False
        for frame in (pred_full, ref_full):
            held = frame.index.intersection(unresolved)
            if len(held) and float(frame.loc[list(held), col].fillna(0).sum()) > 0:
                held_unresolved = True
                break
        if held_unresolved:
            reasons.append("unresolved taxa excluded from presence")
        if any(pd.isna(row[key]) for key in ("precision", "recall", "f1", "jaccard")):
            reasons.append("presence metric undefined: zero denominator")
        if quantitative and ry[col].sum() > 0:
            l1 = float((px[col] - ry[col]).abs().sum())
            residual = float(((px[col] - ry[col]) ** 2).sum())
            variance = float(((ry[col] - ry[col].mean()) ** 2).sum())
            r2 = 1 - residual / variance if variance else float("nan")
            row.update(r2=r2, l1_norm=l1, bray_curtis=l1 / float(px[col].sum() + ry[col].sum()))
            if not variance:
                reasons.append("R² undefined: reference abundance has zero variance")
        elif not quantitative:
            reasons.append("presence gold standard; quantitative metrics not defined")
        else:
            reasons.append("empty abundance has no quantitative composition")
        row["reason"] = "; ".join(reasons)
        rows.append(row)
    frame = pd.DataFrame(rows)
    frame["scorer"] = "profile_scores"
    frame["schema"] = PROFILE_SCHEMA
    return frame


def _taxon_helpers():
    from samovar.viz_annotation import is_special_taxon, normalize_taxon_token  # noqa: F401

    return is_special_taxon, normalize_taxon_token


def normalize_series(values):
    from samovar.viz_annotation import normalize_series as _f

    return _f(values)


def special_mask(values):
    from samovar.viz_annotation import special_mask as _f

    return _f(values)

ENSEMBLE_NAME = "SAMOVAR"
COMBINATION_ANNOTATORS = frozenset({"samovar", "consensus"})
PLATFORM_READ_TYPE_RE = re.compile(r"^[a-z][a-z0-9_+-]{1,31}$", re.I)
INVALID_READ_TYPES = frozenset({"", "nan", "none", "na", "all", "0", "unclassified"})

READ_QUALITY_SCHEMA = "read-quality-v2"
PROFILE_SCHEMA = "profile-v2"
LEGACY_CLOSED_SET_F1 = "legacy_closed_set_f1_accuracy"
LEGACY_READ_R2 = "legacy_read_count_r2"
LEGACY_READ_R2_WARNING = "stored read-count R² was not recalculated as a profile metric"
LEGACY_READ_WARNING = (
    "Column f1 is closed-set accuracy (TP/N), not rank F1 or profile set-F1. "
    "The stored value was not recalculated."
)
_PURITY_COLUMNS = ("accuracy_purity", "f1_purity")
_RATE_COLUMNS = ("tpr", "tnr", "fpr", "fnr", "tn_pct", "fn_pct", "fp_pct", "tp_pct")
SCORE_COLUMNS = (
    "annotator",
    "schema",
    "n_reads",
    "n_taxa",
    "accuracy",
    "precision_macro",
    "recall_macro",
    "f1_micro",
    "f1_macro",
    "f1_weighted",
    LEGACY_CLOSED_SET_F1,
)


def normalize_consensus_config(settings=None) -> dict:
    """Validate the consensus decision policy independently of ML prediction."""
    out = {'strategy': 'abstain'}
    if settings is not None:
        if not isinstance(settings, dict) or set(settings) - {'strategy', 'confidence', 'fallback', 'min_confidence'}:
            raise ValueError('consensus must be a mapping with strategy and optional confidence')
        out.update(settings)
    if out['strategy'] not in ('abstain', 'mean', 'local'):
        raise ValueError('Unsupported consensus.strategy; available: abstain, mean, local')
    if out['strategy'] == 'local':
        out.setdefault('fallback', 'mean')
    if out.get('fallback', 'mean') != 'mean':
        raise ValueError('Unsupported consensus.fallback; available: mean')
    minimum = out.get('min_confidence')
    if minimum is None:
        out.pop('min_confidence', None)
    elif (isinstance(minimum, bool) or not isinstance(minimum, (int, float))
          or not np.isfinite(minimum) or not 0 <= minimum <= 1):
        raise ValueError('consensus.min_confidence must be finite in [0, 1] or null')
    elif out['strategy'] == 'abstain':
        raise ValueError('consensus.min_confidence requires mean or local strategy')
    declarations = out.get('confidence', {})
    if not isinstance(declarations, dict):
        raise ValueError('consensus.confidence must map output names to scale/calibration')
    for output, info in declarations.items():
        if (not isinstance(info, dict) or set(info) != {'scale', 'calibration'}
                or info['scale'] not in ('probability', 'percent')
                or not isinstance(info['calibration'], str) or not info['calibration'].strip()):
            raise ValueError(f'Consensus confidence {output!r} requires scale probability/percent and nonempty calibration')
    return out


def _confidence_values(frame, column, declarations):
    info = declarations.get(column, {})
    bound = str(column) + '_confidence'
    values = (pd.to_numeric(frame[bound], errors='coerce').astype(float)
              if info and bound in frame else pd.Series(np.nan, index=frame.index))
    if info.get('scale') == 'percent':
        values = values / 100
    return values.where(np.isfinite(values) & values.between(0, 1))


def _consensus_confidence(frame, columns, policy):
    """Normalize internal confidence and summarize the full sample without truth."""
    samples = (frame['sample'].astype('string').fillna('') if 'sample' in frame
               else pd.Series('', index=frame.index))
    means = np.full((len(frame), len(columns)), np.nan)
    local = np.full_like(means, np.nan)
    calibrations, context = [], []
    for j, col in enumerate(columns):
        info = policy.get('confidence', {}).get(col, {})
        calibrations.append(info.get('calibration', ''))
        values = _confidence_values(frame, col, policy.get('confidence', {}))
        local[:, j] = values.to_numpy(dtype=float, na_value=np.nan)
        full_context = frame.attrs.get('consensus_confidence_context')
        if full_context is not None:
            entries = [row for row in full_context if row['output'] == col]
            summary = pd.DataFrame(entries).set_index('sample') if entries else pd.DataFrame(columns=['mean_confidence'])
            means[:, j] = samples.map(summary['mean_confidence']).to_numpy(dtype=float, na_value=np.nan)
            context.extend(entries)
            continue
        summary = values.groupby(samples, sort=True).agg(['mean', 'count', 'size'])
        means[:, j] = samples.map(summary['mean']).to_numpy(dtype=float, na_value=np.nan)
        for sample, row in summary.iterrows():
            context.append(dict(sample=sample, output=col, scale=info.get('scale', ''),
                                calibration=info.get('calibration', ''),
                                context='sample_before_truth_filter_and_sampling',
                                mean_confidence=row['mean'], n_observed=int(row['count']),
                                n_context=int(row['size']), coverage=row['count'] / row['size']))
    return local, means, np.asarray(calibrations, dtype=object), context


def _summarize_consensus(result, policy):
    """Count assignments on the original rows, not the scored truth subset."""
    result['abstained'] = result['taxID_consensus'].eq('0')
    samples = (result['sample'].astype('string').fillna('') if 'sample' in result
               else pd.Series('', index=result.index))
    # Group only the counts, without copying context metadata for every sample.
    counts = pd.DataFrame({'sample': samples.to_numpy(),
                           'abstained': result['abstained'].to_numpy(),
                           'reason': result['reason'].to_numpy()})
    summary = []
    for sample, group in counts.groupby('sample', sort=True):
        n = len(group)
        abstained = int(group['abstained'].sum())
        row = dict(sample=sample, strategy=policy['strategy'],
                   min_confidence=policy.get('min_confidence'), n_reads=n,
                   n_classified=n - abstained, n_abstained=abstained,
                   coverage=(n - abstained) / n, abstention_rate=abstained / n)
        for reason in ('no_votes', 'unresolved_tie', 'missing_confidence',
                       'incompatible_calibration', 'low_confidence'):
            row['n_' + reason] = int(group['reason'].eq(reason).sum())
        summary.append(row)
    result.attrs['consensus_summary'] = summary
    return result


def resolve_consensus(frame: pd.DataFrame, annotators: Sequence[str], settings=None) -> pd.DataFrame:
    """One decision per read; only classified maximum-count candidates compete.

    Output order never breaks a tie. Confidence is not an extra taxonomic vote
    and evaluation truth is never used to select a prediction.
    """
    policy = normalize_consensus_config(settings)
    is_special_taxon, _ = _taxon_helpers()
    result = frame.loc[:, [c for c in ('seq', 'sample', 'library_id', 'read_id') if c in frame]].copy()
    result['taxID_consensus'] = '0'
    result['strategy'] = policy['strategy']
    result['source'] = 'abstain'
    result['reason'] = 'no_votes'
    result['fallback'] = ''
    result['selected_output'] = ''
    result['confidence'] = np.nan
    result['min_confidence'] = np.nan
    cols = sorted(set(c for c in annotators if c in frame
                             and not is_meta_column(c) and not is_feat_column(c)
                             and not _is_combination(c)
                             and 'confidence' not in str(c).lower()
                             and not str(c).lower().endswith(('_conf', '_abstain_reason'))), key=str)
    if not cols or frame.empty:
        return _summarize_consensus(result, policy)

    k = len(cols)
    toks = np.empty((len(frame), k), dtype=object)
    for j, c in enumerate(cols):
        toks[:, j] = normalize_series(frame[c])
    codes, uniq = pd.factorize(toks.ravel(), use_na_sentinel=False)
    codes = codes.reshape(len(frame), k)
    special = np.array([is_special_taxon(u) for u in uniq], dtype=bool)[codes]
    valid = ~special
    no_classified = ~valid.any(axis=1)
    counts = np.zeros((len(frame), k), dtype=np.int32)
    for j in range(k):
        counts[:, j] = ((codes == codes[:, [j]]) & valid).sum(axis=1)
    counts[~valid] = -1
    best = codes[np.arange(len(frame)), counts.argmax(axis=1)]
    tied = (counts == counts.max(axis=1)[:, None]) & valid
    ambiguous = (tied & (codes != best[:, None])).any(axis=1)
    unique = ~no_classified & ~ambiguous
    result.loc[unique, 'taxID_consensus'] = np.asarray(uniq, dtype=object)[best[unique]]
    result.loc[unique, ['source', 'reason']] = ['vote_count', 'unique_majority']
    result.loc[ambiguous, 'reason'] = 'unresolved_tie'
    if policy['strategy'] in ('mean', 'local'):
        local, means, calibrations, context = _consensus_confidence(frame, cols, policy)
        result.attrs['confidence_context'] = context
        use_mean = np.ones(len(frame), dtype=bool)
        if policy['strategy'] == 'local':
            complete = (~tied | np.isfinite(local)).all(axis=1)
            first = calibrations[tied.argmax(axis=1)]
            calibrated = (first != '') & (~tied | (calibrations == first[:, None])).all(axis=1)
            use_mean = ~complete | ~calibrated
            result.loc[ambiguous & ~complete, 'fallback'] = 'missing_local_confidence'
            result.loc[ambiguous & complete & ~calibrated, 'fallback'] = 'incompatible_local_calibration'
        values = np.where(use_mean[:, None], means, local)
        usable = tied & np.isfinite(values)
        have = usable.any(axis=1)
        first = calibrations[usable.argmax(axis=1)]
        comparable = (~usable | (calibrations == first[:, None])).all(axis=1)
        ranked = np.where(usable, values, -np.inf)
        maximum = ranked.max(axis=1)
        top = usable & (ranked == maximum[:, None])
        output = top.argmax(axis=1)
        selected = codes[np.arange(len(frame)), output]
        same_taxon = (~top | (codes == selected[:, None])).all(axis=1)
        resolved = ambiguous & have & comparable & same_taxon
        result.loc[ambiguous, 'source'] = np.where(use_mean[ambiguous], 'mean_confidence', 'local_confidence')
        result.loc[ambiguous & ~have, 'reason'] = 'missing_confidence'
        result.loc[ambiguous & have & ~comparable, 'reason'] = 'incompatible_calibration'
        if policy.get('min_confidence') is not None:
            minimum = float(policy['min_confidence'])
            result.loc[ambiguous, 'min_confidence'] = minimum
            low = ambiguous & have & comparable & (maximum < minimum)
            resolved &= ~low
            result.loc[low, 'reason'] = 'low_confidence'
        result.loc[resolved, 'taxID_consensus'] = np.asarray(uniq, dtype=object)[selected[resolved]]
        result.loc[resolved, 'reason'] = result.loc[resolved, 'source']
        result.loc[resolved, 'confidence'] = maximum[resolved]
        # The taxon is already resolved. A stable representative only identifies
        # the source when equal-confidence outputs support that same taxon.
        result.loc[resolved, 'selected_output'] = np.asarray(cols, dtype=object)[output[resolved]]
    return _summarize_consensus(result, policy)


def majority_vote(frame: pd.DataFrame, annotators: Sequence[str], *, settings=None) -> pd.Series:
    """Compatibility API for the shared deterministic consensus resolver."""
    return resolve_consensus(frame, annotators, settings)['taxID_consensus']


def _confusion(true: Iterable, pred: Iterable) -> pd.DataFrame:
    _, normalize_taxon_token = _taxon_helpers()
    tmp = pd.DataFrame(
        {
            "true": normalize_series(true),
            "pred": normalize_series(pred),
        }
    )
    if tmp.empty:
        return pd.DataFrame(index=pd.Index([], name="true"), columns=pd.Index([], name="pred"))
    return pd.crosstab(tmp["true"], tmp["pred"]).astype(float)


def _f1_accuracy(true: pd.Series, pred: pd.Series) -> float:
    """Current heatmap F1: P = R = TP/N, so F1 equals per-read accuracy."""
    _, normalize_taxon_token = _taxon_helpers()
    t = normalize_series(true)
    p = normalize_series(pred)
    n = len(t)
    if n == 0:
        return 0.0
    tp = float((t.to_numpy() == p.to_numpy()).sum())
    return float(tp / n)


def _classification_counts(true: Iterable, pred: Iterable) -> tuple:
    """Shared linear-size confusion marginals for PRF and OPAL rates."""
    y = normalize_series(true)
    p = normalize_series(pred)
    if len(y) != len(p):
        raise ValueError("true and pred must have the same number of rows")
    if isinstance(y.dtype, pd.CategoricalDtype) and isinstance(p.dtype, pd.CategoricalDtype):
        uniq = y.cat.categories.union(p.cat.categories, sort=False)
        yc = uniq.get_indexer(y.cat.categories)[y.cat.codes.to_numpy()]
        pc = uniq.get_indexer(p.cat.categories)[p.cat.codes.to_numpy()]
    else:
        codes, uniq = pd.factorize(np.concatenate([y.to_numpy(), p.to_numpy()]))
        yc, pc = codes[:len(y)], codes[len(y):]
    support = np.bincount(yc, minlength=len(uniq)).astype(float)
    predicted = np.bincount(pc, minlength=len(uniq)).astype(float)
    tp = np.bincount(yc[yc == pc], minlength=len(uniq)).astype(float)
    used = (support + predicted) > 0
    return uniq[used], support[used], predicted[used], tp[used]


def standard_classification_metrics(true: Iterable, pred: Iterable) -> Dict[str, float]:
    """sklearn-style single-label scores (macro / weighted / micro / accuracy)."""
    labels, support, predicted, tp = _classification_counts(true, pred)
    n = support.sum()
    if not n:
        return {
            "accuracy": 0.0,
            "precision_macro": 0.0,
            "recall_macro": 0.0,
            "f1_micro": 0.0,
            "f1_macro": 0.0,
            "f1_weighted": 0.0,
        }
    # Marginals and true positives suffice for PRF; avoid a quadratic K×K matrix.
    precision = np.divide(tp, predicted, out=np.zeros_like(tp), where=predicted > 0)
    recall = np.divide(tp, support, out=np.zeros_like(tp), where=support > 0)
    f1 = np.divide(2 * tp, support + predicted, out=np.zeros_like(tp), where=support + predicted > 0)
    accuracy = float(tp.sum() / n)
    return {
        "accuracy": accuracy,
        "precision_macro": float(precision.mean()),
        "recall_macro": float(recall.mean()),
        "f1_micro": accuracy,
        "f1_macro": float(f1.mean()),
        "f1_weighted": float(np.dot(f1, support) / n),
    }


def purity_by_taxon(true: Iterable, pred: Iterable) -> pd.DataFrame:
    """Per-true-taxid majority recall / precision / F1.

    For true taxid ``t`` let ``m(t)`` be the most abundant *classified*
    prediction among reads whose true label is only ``t``. Then

    * recall = n(true=t, pred=m(t)) / n(true=t)
    * precision = n(true=t, pred=m(t)) / n(pred=m(t))
    * F1 = harmonic mean of precision and recall
    """
    is_special_taxon, _ = _taxon_helpers()
    mat = _confusion(true, pred)
    if mat.empty:
        return pd.DataFrame(
            columns=[
                "true",
                "majority_pred",
                "n_true",
                "n_majority",
                "n_predicted_as_majority",
                "recall",
                "precision",
                "f1",
            ]
        )
    pred_totals = mat.sum(axis=0)
    rows = []
    for taxid in mat.index:
        if is_special_taxon(taxid):
            continue
        row = mat.loc[taxid]
        n_true = float(row.sum())
        if n_true <= 0:
            continue
        classified = {
            str(lab): float(val)
            for lab, val in row.items()
            if not is_special_taxon(lab)
        }
        if classified:
            majority = max(classified.items(), key=lambda kv: (kv[1], kv[0]))[0]
            n_maj = classified[majority]
        else:
            majority = "0"
            n_maj = 0.0
        n_pred = float(pred_totals.get(majority, 0.0)) if majority != "0" else 0.0
        recall = n_maj / n_true
        precision = n_maj / n_pred if n_pred > 0 else 0.0
        if precision + recall == 0:
            f1 = 0.0
        else:
            f1 = 2 * precision * recall / (precision + recall)
        rows.append(
            {
                "true": str(taxid),
                "majority_pred": str(majority),
                "n_true": n_true,
                "n_majority": n_maj,
                "n_predicted_as_majority": n_pred,
                "recall": recall,
                "precision": precision,
                "f1": f1,
            }
        )
    return pd.DataFrame(rows)


def accuracy_purity(true: Iterable, pred: Iterable) -> float:
    """Read-weighted majority recall (cluster purity of true taxa).

    ``sum_t n(t, m(t)) / sum_t n(t)`` where ``m(t)`` is the most abundant
    classified prediction among reads from true taxid ``t`` only.
    """
    table = purity_by_taxon(true, pred)
    if table.empty:
        return 0.0
    denom = float(table["n_true"].sum())
    if denom <= 0:
        return 0.0
    return float(table["n_majority"].sum() / denom)


def f1_purity(true: Iterable, pred: Iterable) -> float:
    """Support-weighted F1 of per-taxon majority mapping.

    Recall is accuracy purity of taxid ``t``. Precision divides that majority
    count by every read the tool assigned to ``m(t)``, including reads from
    other true taxa.
    """
    table = purity_by_taxon(true, pred)
    if table.empty:
        return 0.0
    weights = table["n_true"].to_numpy(dtype=float)
    denom = float(weights.sum())
    if denom <= 0:
        return 0.0
    return float(np.dot(table["f1"].to_numpy(dtype=float), weights) / denom)


def adapt_quality_scores(table: pd.DataFrame) -> pd.DataFrame:
    """Read a saved read-quality table without turning its old ``f1`` into set-F1."""
    work = table.copy()
    warnings = []
    if "r2" in work.columns and LEGACY_READ_R2 not in work.columns:
        work = work.rename(columns={"r2": LEGACY_READ_R2})
        warnings.append(LEGACY_READ_R2_WARNING)
    if "f1" in work.columns and LEGACY_CLOSED_SET_F1 not in work.columns:
        work = work.rename(columns={"f1": LEGACY_CLOSED_SET_F1})
        work["schema"] = "legacy-read-quality"
        warnings.append(LEGACY_READ_WARNING)
    if warnings:
        previous = work["warning"].fillna("").astype(str) if "warning" in work else pd.Series("", index=work.index)
        work["warning"] = [
            "; ".join(part for part in (old, *warnings) if part)
            for old in previous
        ]
    return work


def adapt_profile_scores(table: pd.DataFrame) -> pd.DataFrame:
    """Tag unversioned profile scores without changing their stored metrics."""
    work = table.copy()
    if "schema" not in work.columns:
        work["schema"] = ""
    missing = work["schema"].fillna("").astype(str).str.strip().eq("")
    work.loc[missing, "schema"] = "legacy-profile"
    if missing.any():
        work.loc[missing, "warning"] = "unversioned profile metrics were not recalculated"
    return work


def adapt_binning_scores(table: pd.DataFrame) -> pd.DataFrame:
    """Tag unversioned binning scores without changing their stored metrics."""
    work = table.copy()
    if "schema" not in work.columns:
        work["schema"] = ""
    missing = work["schema"].fillna("").astype(str).str.strip().eq("")
    work.loc[missing, "schema"] = "legacy-binning"
    if missing.any():
        work.loc[missing, "warning"] = "unversioned binning metrics were not recalculated"
    return work


def annotation_scores(true: Iterable, pred: Iterable, *, include_opal: bool = False,
                      include_classification: bool = True) -> Dict[str, float]:
    true_s = pd.Series(list(true) if not isinstance(true, pd.Series) else true.reset_index(drop=True))
    pred_s = pd.Series(list(pred) if not isinstance(pred, pd.Series) else pred.reset_index(drop=True))
    n = len(true_s)
    table = purity_by_taxon(true_s, pred_s)
    weight = float(table["n_true"].sum()) if not table.empty else 0.0
    stats = {
        "n_reads": float(n),
        "n_taxa": float(len(table)),
        "accuracy_purity": float(table["n_majority"].sum() / weight) if weight else 0.0,
        "f1_purity": float(np.dot(table["f1"], table["n_true"]) / weight) if weight else 0.0,
    }
    if include_classification:
        stats[LEGACY_CLOSED_SET_F1] = _f1_accuracy(true_s, pred_s)
        stats.update(standard_classification_metrics(true_s, pred_s))
    return stats


def _annotator_token(name: str) -> str:
    return re.sub(r"^taxid[_./]*", "", str(name).strip(), flags=re.I)


def _is_combination(name: str) -> bool:
    return _annotator_token(name).lower() in COMBINATION_ANNOTATORS


def canonical_annotator_name(name: str) -> str:
    """Map majority-vote ``consensus`` onto the SAMOVAR ensemble label."""
    if _is_combination(name):
        return ENSEMBLE_NAME
    return str(name)


def is_platform_read_type(token: str) -> bool:
    """True for hybrid tech labels such as ``illumina`` / ``ont``, not empties or codes."""
    text = str(token).strip().lower()
    if text in INVALID_READ_TYPES or text.isdigit():
        return False
    return bool(PLATFORM_READ_TYPE_RE.match(text))


def has_usable_truth(work: pd.DataFrame, true_col: str = "true") -> bool:
    """True when a ground-truth column has at least one classified taxID."""
    if work is None or work.empty or true_col not in work.columns:
        return False
    is_special_taxon, normalize_taxon_token = _taxon_helpers()
    for val in pd.unique(work[true_col]):
        if not is_special_taxon(normalize_taxon_token(val)):
            return True
    return False


def rows_with_usable_truth(work: pd.DataFrame, true_col: str = "true") -> Optional[pd.DataFrame]:
    if not has_usable_truth(work, true_col):
        return None
    is_special_taxon, normalize_taxon_token = _taxon_helpers()
    mask = ~special_mask(normalize_series(work[true_col]))
    return work.loc[mask].copy()


def tool_annotators(names: Sequence[str]) -> List[str]:
    return [n for n in names if not _is_combination(n)]


def order_annotators(names: Sequence[str]) -> List[str]:
    tools = sorted(tool_annotators(names), key=lambda n: str(n).lower())
    combo = []
    seen = set()
    for name in names:
        label = canonical_annotator_name(name)
        if not _is_combination(label):
            continue
        key = label.lower()
        if key in seen:
            continue
        seen.add(key)
        combo.append(ENSEMBLE_NAME)
    return tools + combo


def _empty_score_row(name: str, n_reads: float, n_taxa: float) -> Dict[str, float]:
    row = {col: np.nan for col in SCORE_COLUMNS}
    row["annotator"] = name
    row["schema"] = READ_QUALITY_SCHEMA
    row["n_reads"] = float(n_reads)
    row["n_taxa"] = float(n_taxa)
    return row


def _pred_counts(pred: pd.Series) -> tuple:
    is_special_taxon, normalize_taxon_token = _taxon_helpers()
    tokens = normalize_series(pred)
    classified = {t for t in pd.unique(tokens) if not is_special_taxon(t)}
    return float(len(tokens)), float(len(classified))


def score_annotators(
    work: pd.DataFrame,
    annotators: Sequence[str],
    true_col: str = "true",
    include_consensus: bool = True,
    opal: bool = False,
    metrics: Optional[Sequence[str]] = None,
    metrics_sample: int = 0,
    seed: int = 0,
    _split_read_types: bool = True,
    consensus=None,
) -> pd.DataFrame:
    """Score each annotator plus optional majority-vote SAMOVAR ensemble.

    When ``SAMOVAR`` is already a column (re-profiled tables), majority vote is
    not added again. When ground truth is missing or all-unclassified,
    truth-dependent read metrics are left as NaN; ``n_reads`` / ``n_taxa`` are
    still filled.

    Profile presence and abundance are not copied here. ``opal`` is accepted
    for existing callers and does not add a second profile table.
    ``accuracy_purity`` and ``f1_purity`` are filled only when ``metrics``
    names them. ``metrics_sample`` above 0 draws a seeded subset and records
    ``n_sampled``; 0 scores every row.
    """
    consensus = normalize_consensus_config(consensus)
    names = [n for n in annotators if str(n).lower() != "read_type" and not is_feat_column(n)]
    names = select_scoring_annotators(work, names)
    tools = tool_annotators(names)
    if (include_consensus and work is not None and len(tools) >= 2
            and not any(_is_combination(n) for n in names)):
        work = work.copy()
        work[ENSEMBLE_NAME] = majority_vote(work, tools, settings=consensus)
        names.append(ENSEMBLE_NAME)
    frame = work
    n_sampled = 0
    if (
        frame is not None
        and metrics_sample
        and int(metrics_sample) > 0
        and len(frame) > int(metrics_sample)
    ):
        frame = frame.sample(n=int(metrics_sample), random_state=int(seed))
        n_sampled = int(metrics_sample)
    elif frame is not None:
        n_sampled = int(len(frame))
    if frame is not None:
        # Normalize categories once; aggregate and per-platform scores reuse codes.
        frame = frame.copy(deep=False)
        for col in [*names, *([true_col] if true_col in frame else [])]:
            if col in frame:
                frame[col] = normalize_series(frame[col].astype("category"))
    scored = rows_with_usable_truth(frame, true_col) if frame is not None else None
    true = scored[true_col] if scored is not None else None
    wanted = None if metrics is None else {
        LEGACY_CLOSED_SET_F1 if str(name) == "f1" else str(name) for name in metrics
    }
    rows = []

    def _add(name: str, pred: pd.Series) -> None:
        if not isinstance(pred.dtype, pd.CategoricalDtype):
            pred = normalize_series(pred.astype("category"))
        label = canonical_annotator_name(name)
        if scored is None or true is None:
            n_reads, n_taxa = _pred_counts(pred)
            row = _empty_score_row(label, n_reads, n_taxa)
            row["n_sampled"] = float(n_sampled)
            rows.append(row)
            return
        aligned = pred.reindex(scored.index)
        if wanted is not None and wanted & set(_PURITY_COLUMNS):
            stats = annotation_scores(true, aligned, include_classification=False)
        else:
            n_reads, n_taxa = _pred_counts(true)
            stats = {"n_reads": n_reads, "n_taxa": n_taxa}
        if wanted is None or LEGACY_CLOSED_SET_F1 in wanted:
            stats[LEGACY_CLOSED_SET_F1] = _f1_accuracy(true, aligned)
        if wanted is None or wanted & {"accuracy", "precision_macro", "recall_macro", "f1_micro", "f1_macro", "f1_weighted"}:
            stats.update(standard_classification_metrics(true, aligned))
        if wanted is not None and wanted & set(_RATE_COLUMNS):
            from samovar.opal import confusion_rates

            stats.update(confusion_rates(true, aligned))
        if wanted is not None:
            for key in list(stats):
                if key not in wanted and key not in {"n_reads", "n_taxa"}:
                    stats[key] = np.nan
        stats["n_sampled"] = float(len(scored) if scored is not None else n_sampled)
        rows.append({"annotator": label, **stats})

    seen_labels = set()
    for name in names:
        if frame is None or name not in frame.columns:
            continue
        label = canonical_annotator_name(name)
        if label.lower() in seen_labels:
            continue
        seen_labels.add(label.lower())
        _add(name, frame[name])

    table = pd.DataFrame(rows)
    if table.empty:
        empty = pd.DataFrame(columns=list(SCORE_COLUMNS) + ["n_sampled"])
        return empty
    for col in list(SCORE_COLUMNS) + ["n_sampled"]:
        if col not in table.columns:
            table[col] = np.nan
    table["schema"] = READ_QUALITY_SCHEMA
    extras = [col for col in (*_PURITY_COLUMNS, *_RATE_COLUMNS) if col in table.columns]
    table = table[list(SCORE_COLUMNS) + extras + ["n_sampled"]]
    ordered = order_annotators(list(table["annotator"]))
    table["annotator"] = pd.Categorical(table["annotator"], categories=ordered, ordered=True)
    table = table.sort_values("annotator").reset_index(drop=True)

    type_col = "read_type" if frame is not None and "read_type" in frame.columns else None
    if _split_read_types and type_col:
        labels = frame[type_col].astype(str).str.strip().str.lower()
        types = sorted({rt for rt in labels.unique() if is_platform_read_type(rt)})
        if len(types) >= 2:
            table["read_type"] = "all"
            parts = [table]
            for rt in types:
                sub = frame.loc[labels == rt]
                if sub.empty:
                    continue
                sub_tab = score_annotators(
                    sub,
                    names,
                    true_col=true_col,
                    include_consensus=include_consensus,
                    opal=opal,
                    metrics=metrics,
                    metrics_sample=0,
                    seed=seed,
                    _split_read_types=False,
                    consensus=consensus,
                )
                if sub_tab.empty:
                    continue
                sub_tab["read_type"] = str(rt)
                parts.append(sub_tab)
            table = pd.concat(parts, ignore_index=True)
    return table


SCORE_DISPLAY = {
    "accuracy": "Accuracy",
    "precision_macro": "P-macro",
    "recall_macro": "R-macro",
    "f1_macro": "F1-macro",
    LEGACY_CLOSED_SET_F1: "Closed-set accuracy",
    "r2": "R²",
    "tnr": "TN rate",
    "fnr": "FN rate",
    "accuracy_purity": "Accuracy purity",
    "f1_purity": "F1 purity",
    "ks_statistic": "KS D",
    "cv_goodness_of_fit": "CV goodness of fit",
    "rank_value": "Rank value",
    "metric": "Score",
    "pvalue": "p-value",
}

OPAL_DISPLAY = {
    "completeness": "Completeness",
    "opal_purity": "Purity (OPAL)",
    "opal_f1": "F1 (OPAL)",
    "jaccard": "Jaccard",
    "l1_norm": "L1 norm",
    "bray_curtis": "Bray–Curtis",
}

BAR_COLORS = {
    "accuracy": "#66A61E",
    "precision_macro": "#E6AB02",
    "recall_macro": "#A6761D",
    "f1_macro": "#1F78B4",
    LEGACY_CLOSED_SET_F1: "#7570B3",
    "r2": "#E7298A",
    "tnr": "#80B1D3",
    "fnr": "#FB8072",
    "accuracy_purity": "#1B9E77",
    "f1_purity": "#D95F02",
    "completeness": "#8DD3C7",
    "opal_purity": "#BEBADA",
    "opal_f1": "#FDB462",
    "jaccard": "#B3DE69",
    "l1_norm": "#FCCDE5",
    "bray_curtis": "#D9D9D9",
    "ks_statistic": "#1B9E77",
    "cv_goodness_of_fit": "#7570B3",
    "rank_value": "#666666",
}


def scores_long(table: pd.DataFrame, display: Optional[Dict[str, str]] = None) -> pd.DataFrame:
    labels = display or SCORE_DISPLAY
    metrics = [c for c in labels if c in table.columns]
    id_vars = ["annotator"] + (["read_type"] if "read_type" in table.columns else [])
    long = table.melt(
        id_vars=id_vars,
        value_vars=metrics,
        var_name="metric",
        value_name="score",
    )
    long["label"] = long["metric"].map(labels)
    return long


_SCORE_SAVE_DPI = 300


def _panel_ylim(vals: np.ndarray) -> tuple:
    finite = vals[np.isfinite(vals)]
    if finite.size == 0:
        return (-0.04, 1.08)
    data_min = float(np.min(finite))
    data_max = float(np.max(finite))
    if data_min >= -0.05 and data_max <= 1.2:
        return (-0.04, 1.08)
    pad = max(0.08, 0.06 * abs(data_max - min(0.0, data_min)))
    return (min(0.0, data_min) - pad, max(data_max, 0.0) + pad)


def save_scores_barplot(
    table: pd.DataFrame,
    path,
    title: Optional[str] = None,
    display: Optional[Dict[str, str]] = None,
    ymax: Optional[float] = None,
) -> None:
    """One panel per metric, exported at 300 dpi."""
    from math import ceil
    from pathlib import Path

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from samovar.viz_annotation import _setup_cns

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if table is None or table.empty:
        return
    if "read_type" in table.columns:
        main = table[table["read_type"].astype(str).str.strip().str.lower() == "all"]
        if not main.empty:
            table = main

    labels = display or SCORE_DISPLAY
    _setup_cns()
    metrics = [m for m in labels if m in table.columns]
    if not metrics:
        return
    _ = ymax
    annotators = [str(a) for a in table["annotator"].tolist()]
    n_ann = max(len(annotators), 1)
    n_met = len(metrics)
    ncols = min(3, n_met)
    nrows = ceil(n_met / ncols)
    panel_w = max(3.4, 0.72 * n_ann + 1.8)
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(panel_w * ncols, 2.85 * nrows + 0.55),
        squeeze=False,
    )
    x = np.arange(n_ann, dtype=float)
    for i, metric in enumerate(metrics):
        ax = axes[i // ncols][i % ncols]
        vals = pd.to_numeric(table[metric], errors="coerce").to_numpy(dtype=float)
        ax.bar(
            x,
            vals,
            width=0.72,
            color=BAR_COLORS.get(metric, "0.5"),
            edgecolor="white",
            linewidth=0.6,
        )
        ax.set_title(labels[metric])
        ax.set_xticks(x)
        ax.set_xticklabels(annotators, rotation=30, ha="right")
        ax.set_xlim(-0.7, n_ann - 0.3)
        ax.set_ylim(*_panel_ylim(vals))
        ax.axhline(0, color="0.55", linewidth=0.7)
        ax.set_axisbelow(True)
        ax.yaxis.grid(True, linestyle=":", linewidth=0.6, color="0.78")
        if i % ncols == 0:
            ax.set_ylabel("Score")
    for j in range(n_met, nrows * ncols):
        axes[j // ncols][j % ncols].set_visible(False)
    fig.suptitle(title or "Annotation quality")
    fig.subplots_adjust(left=0.07, right=0.99, top=0.88, bottom=0.14, hspace=0.38, wspace=0.28)
    fig.savefig(
        path,
        dpi=_SCORE_SAVE_DPI,
        bbox_inches="tight",
        pad_inches=0.25,
        facecolor="white",
        transparent=False,
        edgecolor="none",
    )
    plt.close("all")


def _bar_label(row: Mapping[str, Any], *, phase: bool, sample: bool, truth: bool) -> str:
    parts = [str(row.get("run_name") or "")]
    if phase:
        parts.append(str(row.get("phase") or ""))
    if sample:
        parts.append(str(row.get("sample_id") or ""))
    if truth:
        parts.append(str(row.get("truth_source") or ""))
    return " ".join(part for part in parts if part)


def save_repeat_errorbars(
    rows: Sequence[Mapping[str, Any]],
    path,
    *,
    title: str,
    metrics: Sequence[str],
    labels: Optional[Dict[str, str]] = None,
) -> None:
    """One figure: mean across repeats, with the saved interval as the error bar."""
    from math import ceil
    from pathlib import Path

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from samovar.viz_annotation import _setup_cns

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    chosen = [metric for metric in metrics if any(str(row.get("metric") or "") == metric for row in rows)]
    if not chosen:
        return
    used = [row for row in rows if str(row.get("metric") or "") in chosen]
    phases = {str(row.get("phase") or "") for row in used}
    samples = {str(row.get("sample_id") or "") for row in used}
    truths = {str(row.get("truth_source") or "") for row in used}
    flags = {"phase": len(phases) > 1, "sample": len(samples) > 1, "truth": len(truths) > 1}
    names: List[str] = []
    for row in used:
        label = _bar_label(row, **flags)
        if label and label not in names:
            names.append(label)
    if not names:
        return
    lookup = {
        (_bar_label(row, **flags), str(row.get("metric") or "")): row
        for row in used
    }
    shown = labels or {}
    _setup_cns()
    n_ann = len(names)
    n_met = len(chosen)
    ncols = min(3, n_met)
    nrows = ceil(n_met / ncols)
    panel_w = max(3.4, 0.72 * n_ann + 1.8)
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(panel_w * ncols, 2.85 * nrows + 0.55), squeeze=False,
    )
    x = np.arange(n_ann, dtype=float)
    for i, metric in enumerate(chosen):
        ax = axes[i // ncols][i % ncols]
        means, lows, highs = [], [], []
        for name in names:
            row = lookup.get((name, metric), {})
            mean = _optional_plot_float(row.get("mean"))
            low = _optional_plot_float(row.get("ci_low"))
            high = _optional_plot_float(row.get("ci_high"))
            means.append(0.0 if mean is None else mean)
            if mean is None or low is None or high is None:
                lows.append(0.0)
                highs.append(0.0)
            else:
                lows.append(max(0.0, mean - low))
                highs.append(max(0.0, high - mean))
        vals = np.asarray(means, dtype=float)
        ax.bar(x, vals, width=0.72, color=BAR_COLORS.get(metric, "0.45"), edgecolor="white", linewidth=0.6)
        ax.errorbar(x, vals, yerr=np.vstack([lows, highs]), fmt="none", ecolor="0.15", elinewidth=1, capsize=3)
        ax.set_title(shown.get(metric, metric))
        ax.set_xticks(x)
        ax.set_xticklabels(names, rotation=30, ha="right")
        ax.set_xlim(-0.7, n_ann - 0.3)
        span = np.concatenate([vals - np.asarray(lows), vals + np.asarray(highs)])
        ax.set_ylim(*_panel_ylim(span))
        ax.axhline(0, color="0.55", linewidth=0.7)
        ax.set_axisbelow(True)
        ax.yaxis.grid(True, linestyle=":", linewidth=0.6, color="0.78")
        if i % ncols == 0:
            ax.set_ylabel("Score")
    for j in range(n_met, nrows * ncols):
        axes[j // ncols][j % ncols].set_visible(False)
    fig.suptitle(title)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.88, bottom=0.14, hspace=0.38, wspace=0.28)
    fig.savefig(
        path, dpi=_SCORE_SAVE_DPI, bbox_inches="tight", pad_inches=0.25,
        facecolor="white", transparent=False, edgecolor="none",
    )
    plt.close("all")


def _optional_plot_float(value: Any) -> Optional[float]:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if number != number:
        return None
    return number


def format_f1_caption(f1: float, std: Dict[str, float], rank: Optional[str] = None) -> str:
    """Two-line caption for F1 heatmaps: current formula + standard metrics."""
    tag = f" ({rank})" if rank else ""
    acc = std.get("accuracy", f1)
    tnr = std.get("tnr")
    fnr = std.get("fnr")
    rates = ""
    if tnr is not None and fnr is not None:
        rates = f"   TN rate = {float(tnr):.3f}   FN rate = {float(fnr):.3f}"
    return (
        f"F1 (current){tag} = 2PR/(P+R) = {f1:.3f}   |   P = R = TP/N = accuracy = {acc:.3f}\n"
        f"P-macro = {std.get('precision_macro', float('nan')):.3f}   "
        f"R-macro = {std.get('recall_macro', float('nan')):.3f}   "
        f"F1-macro = {std.get('f1_macro', float('nan')):.3f}   "
        f"F1-weighted = {std.get('f1_weighted', float('nan')):.3f}"
        f"{rates}"
    )


def save_scores_altair(table: pd.DataFrame, path, display: Optional[Dict[str, str]] = None) -> None:
    from pathlib import Path

    path = Path(path)
    if table is None or table.empty:
        return
    try:
        import altair as alt
    except ImportError:
        return
    long = scores_long(table, display=display)
    chart = (
        alt.Chart(long)
        .mark_bar()
        .encode(
            x=alt.X("annotator:N", title="Annotator", sort=list(table["annotator"].astype(str))),
            y=alt.Y("score:Q", title="Score"),
            color=alt.Color("label:N", title="Metric"),
            xOffset="label:N",
            tooltip=["annotator", "label", "score"],
        )
        .properties(title="Annotation quality")
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        chart.save(str(path))
    except Exception:
        try:
            path.with_suffix(".json").write_text(chart.to_json())
        except Exception:
            pass


RANK_SCHEMA = "kraken2-rank-v1"
_RANK_FIELDS = (
    "rank", "schema", "taxonomy", "taxonomy_version", "sample", "tool", "unit",
    "truth_source", "tp", "vp", "fn", "fp", "unscorable", "total",
    "ppv", "sensitivity", "f1", "coverage", "classified_at_rank", "reason",
)
_RANK_MISSING = {"", "nan", "none", "na", "unknown"}
_RANK_UNCLASSIFIED = {"0", "unclassified"}


def _rank_node(tree, value):
    """Taxid on this tree. Unknown tokens stay unknown; ``resolve`` would call them 0."""
    text = "" if value is None else str(value).strip()
    low = text.lower()
    if low in _RANK_MISSING:
        return None
    if low in _RANK_UNCLASSIFIED:
        return 0
    if low in tree.aliases:
        taxid = int(tree.aliases[low])
    else:
        token = text[:-2] if text.endswith(".0") and text[:-2].lstrip("-").isdigit() else text
        if not token.lstrip("-").isdigit():
            return None
        taxid = int(token)
    if taxid == 0:
        return 0
    if taxid not in tree.tree:
        return None
    return taxid


def _at_rank(tree, taxid: int, rank: str) -> int:
    return next((node for node in tree.ancestors_inclusive(taxid) if tree.rank_of(node) == rank), 0)


def classify_call(tree, true, pred, rank: str):
    """Kraken 2 label at ``rank``: tp, vp, fn, fp, or unscorable."""
    true_id = _rank_node(tree, true)
    pred_id = _rank_node(tree, pred)
    if true_id in {None, 0}:
        missing = true_id == 0 or str(true).strip().lower() in _RANK_MISSING
        return "unscorable", "missing truth" if missing else "unknown true lineage"
    if pred_id is None:
        return "unscorable", "unresolved prediction"
    target = _at_rank(tree, true_id, rank)
    if not target:
        return "unscorable", f"true lineage has no {rank}"
    if pred_id == 0:
        return "fn", ""
    if target in tree.ancestors_inclusive(pred_id):
        return "tp", ""
    if pred_id in tree.ancestors_inclusive(true_id):
        return "vp", ""
    return "fp", ""


def _fragment_units(frame, id_col, true_col: str, pred_col: str, sample_col: str):
    from samovar.seqio import strip_mate_suffix

    rows = []
    grouped = {}
    order = []
    for _, row in frame.iterrows():
        sample = "" if sample_col not in frame.columns else str(row[sample_col])
        item = {"sample": sample, "true": row[true_col], "pred": row[pred_col]}
        if not id_col or id_col not in frame.columns:
            rows.append({**item, "unit": "read", "label": None, "reason": ""})
            continue
        text = str(row[id_col]).strip()
        if text.startswith("@"):
            text = text[1:]
        text = text.split()[0] if text else ""
        mate = text[-1] if len(text) >= 2 and text[-2] == "/" and text[-1] in "12" else ""
        base = strip_mate_suffix(text)
        key = ("se", sample, base) if not mate else ("pe", sample, base)
        if key not in grouped:
            order.append(key)
        grouped.setdefault(key, []).append({**item, "mate": mate})
    for key in order:
        bucket = grouped[key]
        mates = {side: sum(item['mate'] == side for item in bucket) for side in ('1', '2')}
        consistent = len({(str(item['true']), str(item['pred'])) for item in bucket}) == 1
        rows.append(_fragment_unit(bucket[0]['sample'], key[0] == 'pe', len(bucket), mates,
                                   bucket[0]['true'], bucket[0]['pred'], consistent))
    return rows


def _fragment_unit(sample, paired, count, mates, truth, pred, consistent):
    reason = ''
    if not paired and count > 1:
        reason = 'duplicate read id'
    elif paired:
        if count != 2 or mates != {'1': 1, '2': 1}:
            reason = 'missing mate' if not all(mates.values()) else 'duplicate read id'
        elif not consistent:
            reason = 'paired mates disagree'
    return dict(sample=sample, unit='fragment' if paired else 'read', true=truth, pred=pred,
                label='unscorable' if reason else None, reason=reason)


def score_rank_fragments(
    frame,
    tree,
    *,
    rank: str,
    pred_col: str,
    tool: str,
    truth_col: str = "true",
    truth_source: str = "reads",
    id_col: str = "seq",
    sample_col: str = "sample",
    taxonomy: str = "ncbi",
    taxonomy_version: str = "",
):
    """One row per sample. A profile table has no read labels and is refused."""
    if truth_col not in frame.columns or pred_col not in frame.columns:
        raise ValueError("profile input has no read-level labels")
    units = _fragment_units(frame, id_col if id_col in frame.columns else None, truth_col, pred_col, sample_col)
    return _score_rank_units(units, tree, rank=rank, tool=tool, truth_source=truth_source,
                             taxonomy=taxonomy, taxonomy_version=taxonomy_version)


def _score_rank_units(units, tree, *, rank, tool, truth_source, taxonomy, taxonomy_version):
    from functools import lru_cache

    classify = lru_cache(maxsize=65536)(lambda true, pred: classify_call(tree, true, pred, rank))
    by_sample = {}
    for unit in units:
        counts, reasons, names = by_sample.setdefault(
            unit['sample'], ({name: 0 for name in ('tp', 'vp', 'fn', 'fp', 'unscorable')}, {}, set()))
        names.add(unit['unit'])
        label, reason = ((unit['label'], unit['reason']) if unit['label'] == 'unscorable'
                         else classify(str(unit['true']), str(unit['pred'])))
        counts[label] += 1
        if reason:
            reasons[reason] = None
    if not by_sample:
        by_sample[''] = ({name: 0 for name in ('tp', 'vp', 'fn', 'fp', 'unscorable')}, {}, set())
    scored = []
    for sample, (counts, reason_set, names) in by_sample.items():
        reasons = list(reason_set)
        unit_name = 'mixed' if len(names) > 1 else (next(iter(names)) if names else 'read')
        total = counts["tp"] + counts["vp"] + counts["fn"] + counts["fp"]
        ppv = counts["tp"] / (counts["tp"] + counts["fp"]) if counts["tp"] + counts["fp"] else None
        sensitivity = counts["tp"] / total if total else None
        if ppv is None or sensitivity is None or ppv + sensitivity == 0:
            f1 = None
        else:
            f1 = 2 * ppv * sensitivity / (ppv + sensitivity)
        coverage = (counts["tp"] + counts["vp"] + counts["fp"]) / total if total else None
        at_rank = (counts["tp"] + counts["fp"]) / total if total else None
        if total == 0:
            reasons.append("no evaluated fragments")
        elif ppv is None:
            reasons.append("undefined PPV: no true or false positive")
        if f1 is None and ppv is not None and sensitivity == 0:
            reasons.append("undefined F1: PPV and sensitivity are zero")
        elif f1 is None and total and ppv is None:
            reasons.append("undefined F1: PPV is undefined")
        elif f1 is None and total == 0:
            reasons.append("undefined F1: no evaluated fragments")
        scored.append({
            "rank": rank,
            "schema": RANK_SCHEMA,
            "taxonomy": taxonomy,
            "taxonomy_version": taxonomy_version,
            "sample": sample,
            "tool": tool,
            "unit": unit_name,
            "truth_source": truth_source,
            "tp": counts["tp"],
            "vp": counts["vp"],
            "fn": counts["fn"],
            "fp": counts["fp"],
            "unscorable": counts["unscorable"],
            "total": total,
            "ppv": "" if ppv is None else ppv,
            "sensitivity": "" if sensitivity is None else sensitivity,
            "f1": "" if f1 is None else f1,
            "coverage": "" if coverage is None else coverage,
            "classified_at_rank": "" if at_rank is None else at_rank,
            "reason": "; ".join(dict.fromkeys(reasons)),
        })
    return scored


def _stream_rank_scores(directory, tree, *, rank, version, scratch):
    import sqlite3
    import tempfile
    from contextlib import closing
    from pathlib import Path
    from samovar.annotation_io import annotation_csv_paths, iter_annotation_chunks
    from samovar.annotation_columns import is_tax_column
    from samovar.seqio import strip_mate_suffix

    paths = annotation_csv_paths(directory)
    if not any('true' in pd.read_csv(path, nrows=0) for path in paths):
        return []
    Path(scratch).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='rank_scores_', dir=scratch) as temporary:
        with closing(sqlite3.connect(str(Path(temporary) / 'fragments.sqlite'))) as db:
            db.execute('PRAGMA cache_size=-8192')
            db.execute('CREATE TABLE calls(tool TEXT,sample TEXT,base TEXT,paired INTEGER,mate TEXT,truth TEXT,pred TEXT,n INTEGER,PRIMARY KEY(tool,sample,base,paired,mate,truth,pred)) WITHOUT ROWID')
            tools, offset = set(), 0
            keep = lambda c: c in {'seq', 'sample', 'true'} or is_tax_column(c)
            for chunk in iter_annotation_chunks(directory, usecols=keep):
                columns = [c for c in chunk if is_tax_column(c)]
                samples = chunk['sample'].astype(str).tolist()
                truths = chunk.get('true', pd.Series('nan', index=chunk.index)).astype('string').fillna('nan').str.replace(r'^([0-9]+)\.0$', r'\1', regex=True).tolist()
                ids = (chunk['seq'].fillna('').astype(str).str.strip().str.lstrip('@').str.split().str[0].fillna('').tolist()
                       if 'seq' in chunk else [str(offset + i) for i in range(len(chunk))])
                identities = [(strip_mate_suffix(v), int(v.endswith(('/1', '/2'))), v[-1] if v.endswith(('/1', '/2')) else '') for v in ids]
                for column in columns:
                    tools.add(column)
                    preds = chunk[column].astype('string').fillna('nan').str.replace(r'^([0-9]+)\.0$', r'\1', regex=True)
                    db.executemany('INSERT INTO calls VALUES(?,?,?,?,?,?,?,1) ON CONFLICT(tool,sample,base,paired,mate,truth,pred) DO UPDATE SET n=n+1',
                                   [(column, sample, *identity, truth, pred)
                                    for sample, identity, truth, pred in zip(samples, identities, truths, preds)])
                offset += len(chunk)
                db.commit()
            rows = []
            for tool in sorted(tools):
                def units():
                    cursor = db.execute("SELECT sample,base,paired,SUM(n),SUM(CASE WHEN mate='1' THEN n ELSE 0 END),SUM(CASE WHEN mate='2' THEN n ELSE 0 END),MIN(truth),MIN(pred),COUNT(DISTINCT truth),COUNT(DISTINCT pred) FROM calls WHERE tool=? GROUP BY sample,base,paired", (tool,))
                    for sample, base, paired, count, left, right, truth, pred, truths, preds in cursor:
                        yield _fragment_unit(sample, paired, count, {'1': left, '2': right}, truth, pred,
                                             truths == 1 and preds == 1)
                rows.extend(_score_rank_units(units(), tree, rank=rank, tool=tool,
                            truth_source='annotation:true', taxonomy='ncbi', taxonomy_version=version))
    return rows


def write_rank_scores(path, rows) -> None:
    import csv
    from pathlib import Path

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=_RANK_FIELDS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def report_rank_fragments(frame, output_dir, *, rank="genus", paired_samples=(), style=None, defer=False, annotation_dir=None):
    """Publish the existing rank scorer once for the annotation stage."""
    import hashlib
    import json
    from pathlib import Path
    from samovar.annotation_columns import tax_annotator_columns
    from samovar.kreport import KReportTaxonomy
    from samovar.taxdump import nodes_dmp

    nodes = nodes_dmp()
    if nodes is None:
        raise FileNotFoundError("Binning scores require configured NCBI nodes.dmp")
    tree = KReportTaxonomy.from_taxdump(nodes)
    version = hashlib.sha256(nodes.read_bytes()).hexdigest()[:12]
    rows = []
    if annotation_dir is not None:
        rows = _stream_rank_scores(annotation_dir, tree, rank=rank, version=version,
                                   scratch=Path(output_dir) / '.tmp')
    else:
        for column in tax_annotator_columns(frame.columns):
            rows.extend(score_rank_fragments(frame, tree, rank=rank, pred_col=column,
                        tool=column, truth_source='annotation:true', taxonomy_version=version))
    for row in rows:
        if row['sample'] in paired_samples and row['unit'] == 'read':
            row['unit'] = 'fragment'
    if not rows:
        return False
    output = Path(output_dir)
    from samovar.score_views import publish_view

    write_rank_scores(output / "binning_scores.csv", rows)
    payload = {"id": "binning_scores", "section_name": "Taxonomic binning",
               "description": "Rank-aware read/fragment scores; unknown truth is unscorable.",
               "plot_type": "table", "data": {str(i): row for i, row in enumerate(rows)}}
    (output / "binning_scores_mqc.json").write_text(json.dumps(payload, indent=2) + "\n")
    publish_view(output, style, 'binning_scores', defer=defer)
    return True


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse
    import hashlib
    from pathlib import Path

    from samovar.kreport import KReportTaxonomy

    parser = argparse.ArgumentParser(prog="samovar.scores")
    parser.add_argument("--table", required=True)
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--rank", required=True)
    parser.add_argument("--pred", required=True)
    parser.add_argument("--true", default="true")
    parser.add_argument("--id", default="seq")
    parser.add_argument("--tool", required=True)
    parser.add_argument("--truth-source", default="reads")
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)
    nodes = Path(args.taxdump)
    nodes_file = nodes if nodes.is_file() else nodes / "nodes.dmp"
    frame = pd.read_csv(args.table, dtype=str, keep_default_na=False)
    rows = score_rank_fragments(
        frame,
        KReportTaxonomy.from_taxdump(nodes),
        rank=args.rank,
        pred_col=args.pred,
        tool=args.tool,
        truth_col=args.true,
        truth_source=args.truth_source,
        id_col=args.id,
        taxonomy="ncbi",
        taxonomy_version=hashlib.sha256(nodes_file.read_bytes()).hexdigest()[:12],
    )
    write_rank_scores(args.output, rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
