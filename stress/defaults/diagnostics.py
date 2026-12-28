"""Audit rounding, source dependence and threshold sensitivity without retraining."""
from itertools import product, combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from pilot import _apply_abundance_scale, _allocate_community_total
from regenerate import _filter_taxa, _abundance_table_from_matrix


def scaling():
    for s, n in product((20, 50, 100, 200, 300), (10, 50, 100, 150, 500, 1000, 10000)):
        frame = pd.DataFrame({"a": np.ones(s)}, index=np.arange(1, s+1))
        selected = _filter_taxa(frame, 0, n, rescale=True, max_genomes=s)
        scaled = _apply_abundance_scale(selected, n, True)
        exported = _abundance_table_from_matrix(scaled, "control")
        control = _allocate_community_total(frame.a, n)
        assert control.sum() == n and control.min() >= 0
        yield dict(richness=s, target=n, minimum=scaled.a.min(), internal=scaled.a.sum(),
                   exported=exported.N_a.sum(), valid=scaled.a.min() >= 0 and
                   scaled.a.sum() == exported.N_a.sum() == n)


def error_transfer(frame):
    """Leave a sample out. Repeated taxa only. Outcomes include abstentions."""
    data = frame[frame.true != 9606]
    for tool in (c for c in data if c.startswith("taxID_") and c != "taxID_SAMOVAR"):
        counts = data.assign(errors=data.rows * data[tool].ne(data.true))
        groups = counts.groupby(["sample", "true"])[["rows", "errors"]].sum().reset_index()
        for sample in groups["sample"].unique():
            train = groups[groups["sample"] != sample]
            totals = train.groupby("true")[["rows", "errors"]].sum()
            baseline = (train.errors.sum()+.5)/(train.rows.sum()+1)
            for _, taxon, n, k in groups[groups["sample"] == sample].itertuples(index=False, name=None):
                if taxon not in totals.index:
                    continue
                known = totals.loc[taxon]
                estimate = (known.errors+.5)/(known.rows+1)
                yield dict(sample=sample, taxon=taxon, tool=tool, n_train=known.rows,
                           n_test=n, observed=k/n, smoothed=estimate, pooled=baseline)


def dependence(frame):
    # A joint hit here means at least one exact native taxid, before any rank projection.
    tools = [c for c in frame if c.startswith("taxID_") and c != "taxID_SAMOVAR"]
    for a in range(1, len(tools)+1):
        for panel in combinations(tools, a):
            for (sample, taxon), part in frame.groupby(["sample", "true"]):
                correct = part[list(panel)].eq(taxon)
                successes = correct.mul(part.rows, axis=0).sum(axis=0)
                n = part.rows.sum()
                observed = part.rows[correct.any(axis=1)].sum()
                yield dict(sample=sample, taxon=taxon, tools=a, panel="+".join(t[6:] for t in panel),
                           fragments=n, any_hit=observed/n, independent=1-np.prod(1-successes/n),
                           smooth_independent=1-np.prod(1-(successes+.5)/(n+1)))


if __name__ == "__main__":
    archive, dest = map(Path, sys.argv[1:])
    dest.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(scaling()).to_csv(dest/"scaling.csv", index=False)
    calls = pd.read_csv(archive/"history/four-calls.csv")
    pd.DataFrame(error_transfer(calls)).to_csv(dest/"transfer.csv", index=False)
    pd.DataFrame(dependence(calls)).to_csv(dest/"dependence.csv", index=False)
    grid = pd.read_csv(archive/"history/rfc2_threshold.csv")
    # Keep all nondominated quality choices at each tree count.
    values = grid[["f1_macro", "completeness", "r2"]].to_numpy()
    grid["pareto"] = [not ((grid.n_estimators.eq(trees).to_numpy()) &
                           (values >= row).all(axis=1) & (values > row).any(axis=1)).any()
                      for trees, row in zip(grid.n_estimators, values)]
    grid.to_csv(dest/"thresholds.csv", index=False)
