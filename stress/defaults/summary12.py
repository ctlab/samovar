"""Descriptive block bootstrap. Never resample individual pairs as replicates."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

r = Path(os.environ['r'])
rank = pd.read_csv(r/'ranking.csv')
p = pd.read_csv(r/'profiles.csv')
catalog = pd.read_csv(r/'sealed/sources.csv')
summary = []
effects = []
draws = (2*np.random.default_rng(42).integers(6,size=(10000,2,6))+np.arange(2)[None,:,None]).reshape(-1,12)
np.save(r/'draws.npy',draws)
assert p.groupby('method').size().eq(108).all()
assert rank.groupby('rule').size().eq(108).all()
ref = catalog.groupby(['sample','group','identity','alpha','coverage'],as_index=False).agg(
    low=('observed','min'),high=('observed','max'),observed=('observed','mean'),species=('species','size'))
ref.to_csv(r/'conditions.csv',index=False)


def compare(data,key,metric,first,second):
    q = data.pivot(index=['group','sample','coverage','identity','alpha'],columns=key,values=metric)
    diff = q[first]-q[second]
    for scope in ['all','coverage','identity','alpha']:
        for group,x in ([('all',diff)] if scope=='all' else diff.groupby(level=scope)):
            assert x.groupby(level='group').size().nunique()==1
            by = x.groupby(level='group').mean()
            assert len(by)==(6 if scope=='alpha' else 12)
            if x.isna().any():
                lo,hi = np.nan,np.nan
            else:
                index = draws if len(by)==12 else draws[:,:6]//2
                lo,hi = np.quantile(by.to_numpy()[index].mean(axis=1),[.025,.975])
            name = f'{first} minus {second}'
            summary.append(dict(scope=scope,level=group,metric=metric,contrast=name,
                n=by.count(),missing=x.isna().sum(),mean=by.mean(),low=lo,high=hi,
                positive=by.gt(0).sum(),negative=by.lt(0).sum(),ties=by.eq(0).sum(),
                minimum=by.min(),maximum=by.max()))
            if scope=='all':
                for block,val in by.items():
                    effects.append(dict(metric=metric,contrast=name,group=block,effect=val))


for method in ['fixed','matched','raw','resolved']:
    compare(rank,'rule','regret','calibrated',method)
for first,second in [('matched','control'),('matched','vote'),('mixture','matched'),
                     ('indicator_matched','matched'),('indicator_mixture','mixture'),
                     ('indicator_mixture','vote')]:
    for metric in ['f1','r2','common_r2','bray_curtis','correct','wrong','unresolved']:
        compare(p,'method',metric,first,second)
    if second!='vote':
        compare(p,'method','brier',first,second)
pd.DataFrame(summary).to_csv(r/'intervals.csv',index=False)
pd.DataFrame(effects).to_csv(r/'effects.csv',index=False)
p.groupby(['identity','coverage','method'],as_index=False)[
    ['f1','r2','common_r2','bray_curtis','fp','correct','wrong','unresolved','brier','covered_f1','covered_r2']
].mean().to_csv(r/'profile-cells.csv',index=False)
rank.groupby(['identity','coverage','rule'],as_index=False).agg(
    exact=('agreement','sum'),hits=('tied','sum'),mean=('regret','mean'),worst=('regret','max'),
    stability=('stability','mean')).to_csv(r/'selection-cells.csv',index=False)
print(rank.groupby('rule').agg(hits=('tied','sum'),mean=('regret','mean'),worst=('regret','max')))
print(p.groupby('method')[['f1','r2','common_r2','correct','wrong','brier']].mean())
print(len(summary),len(effects))
