"""Summarize repeated forests without treating random seeds as biological samples."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

r = Path(os.environ['r'])
x = pd.concat([pd.read_csv(p) for p in sorted(r.glob('encoding-*-?.csv'))],ignore_index=True)
assert len(x)==44*24 and x.groupby(['sample','indicator','seed','perm']).size().eq(1).all()
assert x.groupby('sample').size().eq(24).all()
assert (x.correct+x.wrong+x.unresolved).eq(2000).all()
assert x[x.indicator].changed.eq(0).all()
ref = x[(x.seed==42)&(x.perm==42)&~x.indicator].groupby('panel').changed.sum()
assert ref.to_dict()=={'aug':713,'fresh':92}
x.to_csv(r/'encoding.csv',index=False)
rows = []
for (panel,cat),data in x.groupby(['panel','indicator']):
    rename = data[data.perm>0].groupby(['seed','perm']).changed.sum()
    random = data[(data.perm==0)&(data.seed!=42)].groupby('seed').seed_delta.sum()
    q = data[data.perm==0]
    rows.append(dict(panel=panel,indicator=cat,n=q['sample'].nunique(),width=q.width.mean(),
                rename_mean=rename.mean(),rename_min=rename.min(),rename_max=rename.max(),
                seed_mean=random.mean(),seed_min=random.min(),seed_max=random.max(),
                **q[['correct','wrong','unresolved','brier','ece','f1','r2','fit_apply_s']].mean().to_dict()))
summary = pd.DataFrame(rows)
summary.to_csv(r/'encoding-summary.csv',index=False)
print(summary.round(6).to_string(index=False))
effects = []
for panel,data in x[x.perm==0].groupby('panel'):
    for metric in ['correct','wrong','unresolved','brier','ece','f1','r2','fit_apply_s']:
        p = data.groupby(['sample','indicator'])[metric].mean().unstack()
        d = (p[True]-p[False]).to_numpy()
        n = len(d)//4
        ix = (4*np.random.default_rng(42).integers(n,size=(10000,4,n))+np.arange(4)[None,:,None])
        lo,hi = np.quantile(d[ix].mean(axis=(1,2)),[.025,.975])
        effects.append(dict(panel=panel,metric=metric,n=len(d),mean=d.mean(),low=lo,high=hi))
pd.DataFrame(effects).to_csv(r/'encoding-deltas.csv',index=False)
