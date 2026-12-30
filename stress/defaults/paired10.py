"""Report uncapped tails and descriptive uncertainty alongside the frozen test."""
from fractions import Fraction
from math import comb
from pathlib import Path
import os

import numpy as np
import pandas as pd

root = Path(os.environ['z'])
x = pd.read_csv(root/'results/scores.csv')
t = x[x['rank'] == 'species'].pivot(index='sample', columns='tool', values='tp')
assert t.shape == (32, 10)
assert list(t.index) == [f'd{chr(65+i//8)}{i%8}' for i in range(32)]
delta = np.column_stack([t.rfc2-t['common-kraken2'], t.rfc2-t.vote])
# Keep each of the four design cells at eight communities. Both contrasts
# use identical indices. No selection or decision uses these intervals.
rng = np.random.Generator(np.random.PCG64(42))
draws = rng.integers(8, size=(10000, 4, 8))*4 + np.arange(4)[None, :, None]
np.save(root/'paired-draws.npy', draws)
boot = delta[draws].mean(axis=(1, 2))/20
rows = []
contrast = pd.read_csv(root/'results/contrasts.csv').set_index('baseline')
for j, name in enumerate(['common-kraken2', 'vote']):
    d = delta[:, j]
    k = int((d > 20).sum())
    raw = Fraction(sum(comb(32, i) for i in range(k, 33)), 2**32)
    assert contrast.loc[name, 'wins'] == k
    assert contrast.loc[name, 'p'] == (float(raw) if k > 16 else 1)
    lo, hi = np.quantile(boot[:, j], [.025, .975], method='linear')
    rows.append(dict(baseline=name, wins=k, exact_tail=str(raw), raw=float(raw),
                     holm=contrast.loc[name, 'holm'], mean_pp=d.mean()/20,
                     median_pp=np.median(d)/20, min_pp=d.min()/20, lost_5pp=int((d <= -100).sum()),
                     low_pp=lo, high_pp=hi))
assert min(r['raw'] for r in rows) > .5 and all(r['holm'] == 1 for r in rows)
pd.DataFrame(rows).to_csv(root/'paired.csv', index=False)
print(pd.DataFrame(rows).to_string(index=False))
