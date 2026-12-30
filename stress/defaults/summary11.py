"""Descriptive paired intervals. The resampling unit is always a source group."""
from pathlib import Path
import numpy as np
import pandas as pd
import os

h = Path(os.environ['h'])
z = Path(os.environ['z'])
rows = []
by_sample = []


def compare(panel, metric, name, delta):
    delta = delta.sort_index()
    assert delta.index.is_unique
    missing = delta.isna().sum()
    if missing:
        assert name=='cautious-vote' and metric in ('r2','bray_curtis') and missing==(5 if panel=='cal' else 2)
    for sample, value in delta.items():
        by_sample.append(dict(panel=panel,metric=metric,contrast=name,sample=sample,effect=value))
    if panel=='native':
        delta = delta.groupby(delta.index.str[:2]).mean()
        assert len(delta)==4
        draws = np.random.default_rng(42).integers(4,size=(10000,4))
    else:
        n = len(delta)//4
        assert n in (3,8)
        draws = (np.random.default_rng(42).integers(n,size=(10000,4,n))*4+
                 np.arange(4)[None,:,None]).reshape(10000,-1)
    # No interval for the conditional comparison after a complete abstention.
    lo,hi = (np.nan,np.nan) if missing else np.quantile(delta.to_numpy()[draws].mean(axis=1),[.025,.975])
    rows.append(dict(panel=panel,metric=metric,contrast=name,n=delta.count(),missing=missing,mean=delta.mean(),
        low=lo,high=hi,positive=(delta>0).sum(),negative=(delta<0).sum(),ties=(delta==0).sum(),
        minimum=delta.min(),maximum=delta.max()))


def read(arm,source):
    return pd.read_csv(h/f'{arm}-{source}.csv')


def scoop(arm):
    q = read(arm,'scores')
    assert (q[['tp','vp','fp','fn']].sum(axis=1)==q.total).all()
    for rank in ['species','genus']:
        t = q[(q['rank']==rank)&(q.scope=='all')].pivot(index='sample',columns='tool',values='sensitivity')
        for method in ['rfc2','switch','rank_switch']:
            compare(arm,rank+'_pp',method+'-vote',(t[method]-t.vote)*100)
        for k in sorted(c for c in t if '-' in c):
            for m in ['rfc2','switch','vote']:
                compare(arm,rank+'_pp',m+' vs '+k,(t[m]-t[k])*100)
        if arm=='drop':
            entire = read('base','scores')
            full = entire[entire['rank']==rank].pivot(index='sample',columns='tool',values='sensitivity')
            for method in ['rfc2','switch','rank_switch','vote','priority','lineage']:
                compare(arm,rank+'_pp',method+' with-minus-without',(full[method]-t[method])*100)
        if arm=='host':
            parts = q[q['rank']==rank]
            for metric in ['tp','vp','fp','fn','unscorable']:
                p = parts.pivot(index=['sample','tool'],columns='scope',values=metric)
                assert p['all'].eq(p.host+p.microbial).all()
    if arm=='host':
        return
    if arm=='native':
        return
    t = read(arm,'profiles')
    for metric in ['f1','r2','bray_curtis']:
        p = t[t.truth=='realized'].pivot(index='sample',columns='tool',values=metric)
        if arm=='base':
            for key in ['profile_default','profile_0.90','common-metax','mx90','common-blastn','common-kraken2']:
                compare(arm,metric,key+'-vote',p[key]-p.vote)
        for k in ['switch','rank_switch','rfc2','switch_min2','rank_switch_min2','vote_min2']:
            compare(arm,metric,k+'-vote',p[k]-p.vote)
        if arm=='drop':
            b = read('base','profiles')
            whole = b[b.truth=='realized'].pivot(index='sample',columns='tool',values=metric)
            for k in ['rfc2','switch','rank_switch','vote']:
                compare(arm,metric,k+' with-minus-without',whole[k]-p[k])


for name in ['base','native','drop','host']:
    scoop(name)
for name in ['cal','fresh']:
    ranks = read(name,'ranks')
    regret = ranks.pivot(index='sample',columns='rule',values='regret')
    for base in ['raw','matched','fixed','resolved']:
        compare(name,'regret_pp','calibrated-'+base,regret.calibrated-regret[base])
    t = read(name,'profiles')
    if name=='cal':
        t = pd.concat([t,read('base','profiles')])
    for metric in ['f1','r2','bray_curtis']:
        p = t[t.truth=='realized'].pivot(index='sample',columns='tool',values=metric)
        for k in ['control','mixture','matched','calibrated','cautious','calibrated_min2']:
            compare(name,metric,k+'-vote',p[k]-p.vote)
        compare(name,metric,'mixture-control',p.mixture-p.control)
        compare(name,metric,'calibrated-mixture',p.calibrated-p.mixture)
        if name=='cal':
            equal = read('equal','scores').set_index('sample')[metric]
            compare(name,metric,'equal-control',equal-p.control)
            compare(name,metric,'equal-matched',equal-p.matched)
    b = read(name,'confidence').pivot(index='sample',columns='model',values='brier')
    compare(name,'brier','calibrated-raw',b.adjusted-b.confidence)
common = []
for arm in ['base','drop','cal','fresh']:
    frames = [arm] if arm in ['base','fresh'] else [arm,'base']
    data = pd.concat([pd.read_csv(h/f'{k}-vectors.csv.gz') for k in frames])
    for sample,group in data.groupby('sample'):
        mat = group.pivot_table(index='species',columns='tool',values='fraction',aggfunc='first',fill_value=0)
        gold = mat.pop('realized')
        mat.pop('target')
        scores = 1-mat.sub(gold,axis=0).pow(2).sum()/((gold-gold.mean())**2).sum()
        for k,val in scores.items():
            common.append(dict(arm=arm,sample=sample,tool=k,r2=val,support=len(mat)))
pd.DataFrame(common).to_csv(h/'support.csv',index=False)
pd.DataFrame(rows).to_csv(h/'intervals.csv',index=False)
pd.DataFrame(by_sample).to_csv(h/'paired.csv',index=False)
print(len(rows),len(by_sample))
