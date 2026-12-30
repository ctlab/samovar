"""Post-release diagnostic of sparse support. Never change the frozen choice."""
import json
import numpy as np
import pandas as pd
from calls09 import ROOT, matrix

assert (ROOT/'results/released.json').is_file()
order = json.loads((ROOT/'order.json').read_text())
support = pd.read_csv(ROOT/'results/support.csv')
scores = pd.read_csv(ROOT/'results/scores.csv')
rows = []
for panel in ['common', 'native', 'six']:
    names = order[panel]
    y = pd.read_csv(ROOT/panel/'train.csv.gz', index_col='seq').true
    calls = matrix(panel, names, 'species')
    assert calls.index.equals(y.index)
    for s, frame in y.groupby(y.index.str[:3]):
        sample = frame.iloc[np.random.default_rng(42).permutation(len(frame))[:1000]]
        hits = calls.loc[sample.index].eq(sample, axis=0).sum()
        pick = min(names, key=lambda x: (-hits[x], x.encode()))
        test = scores[(scores.panel == panel) & (scores['sample'] == s) &
                      (scores['rank'] == 'species')].set_index('tool').loc[names, 'tp']
        xs = support[(support.panel == panel) & (support['sample'] == s) &
                     (support.observed > 0)].copy()
        xs['thin'] = xs.species.map(sample.value_counts()).fillna(0).astype(int)
        for t in xs.itertuples():
            rows.append(dict(panel=panel, sample=s, species=t.species, observed=t.observed,
                             original=t.train, thin=t.thin, selected=pick,
                             regret=(test.max()-test[pick])/2000))
pd.DataFrame(rows).to_csv(ROOT/'sparse.csv', index=False)
print(pd.DataFrame(rows).groupby('panel').thin.agg(['count', lambda v: v.eq(0).sum(),
                                                    lambda v: v.between(1, 4).sum()]))
