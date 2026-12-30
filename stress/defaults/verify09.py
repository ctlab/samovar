"""Verify the released tables against paired predictions and original choices."""
import json
from math import comb
from fractions import Fraction
from pathlib import Path
import os

import numpy as np
import pandas as pd
from calls09 import ROOT, species_map, digest

folder = ROOT/'results'
release = json.loads((folder/'released.json').read_text())
assert release['truth'] == digest(ROOT/'sealed/truth.csv')
assert release['ledger'] == digest(ROOT/'ledger.json')
ledger = json.loads((ROOT/'ledger.json').read_text())
for f, h in ledger['hashes'].items():
    assert digest(ROOT/f) == h
tree, _, species = species_map()
truth = pd.read_csv(ROOT/'sealed/truth.csv', index_col='seq')
order = json.loads((ROOT/'order.json').read_text())
scores = pd.read_csv(folder/'scores.csv')
summary = pd.read_csv(folder/'contrasts.csv')
ranks = pd.read_csv(folder/'ranks.csv')
for panel in ledger['panels']:
    decisions = pd.read_csv(ROOT/panel/'predictions.csv.gz', index_col='seq')
    assert truth.index.equals(decisions.index)
    observed = {}
    for name in decisions:
        direct = decisions[name].map(species)
        counts = direct.eq(truth.true).groupby(truth['sample']).sum()
        reported = scores[(scores.panel == panel) & (scores.tool == name) &
                          (scores['rank'] == 'species')].set_index('sample')
        assert counts.to_dict() == reported.tp.to_dict()
        assert (reported[['tp', 'fp', 'vp', 'fn']].sum(axis=1) == 2000).all()
        observed[name] = counts
    data = pd.DataFrame(observed)
    for row in summary[summary.panel == panel].itertuples():
        delta = data.rfc2 - data[row.baseline]
        assert np.isclose(delta.mean()/2000, row.mean)
        if panel == 'full' and row.baseline in [order[panel][0], 'vote']:
            successes = int((delta > 20).sum())
            assert successes == row.wins
            p = sum(Fraction(comb(32, i), 2**32) for i in range(successes, 33))
            assert Fraction(row.p_exact) == (p if successes > 16 else 1)
            assert int((delta <= -100).sum()) == row.large_losses
    for row in ranks[ranks.group == panel].itertuples():
        x = data.sum() if row.sample == 'global' else data.loc[row.sample]
        assert x[order[panel]].max() == x[row.oracle]
        assert np.isclose(row.regret, (x[row.oracle]-x[row.selected]) /
                          (len(truth) if row.sample == 'global' else 2000))
    print(panel, len(decisions), len(decisions.columns), 'verified', flush=True)
if ROOT.name == 'panel09':
    coverage = pd.read_csv(Path(os.environ['u'])/'coverage.csv')
    subset = coverage[coverage.block.between(6, 9)]
    assert len(subset) == 240 and subset.kraken2_species.sum() == 184
    sparse = pd.read_csv(ROOT/'sparse.csv')
    for key, part in sparse.groupby('panel'):
        assert len(part) == 480 and part['observed'].sum() == 16000
        assert (part.thin <= part.original).all()
