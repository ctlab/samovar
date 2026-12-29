"""Cross-family predictions and frozen choice, using only development results."""
from pathlib import Path
import sys
import time
import json

import pandas as pd
import numpy as np
from sklearn.ensemble import ExtraTreesRegressor

LIMITS = np.array([.01,.02,.05])
F = ['log_depth','observed','effective','union','concentration','tv','refusal','var_caller_h']
L = ['loss','rise','drop']


def learn(train, test, features):
    y = train[L+['seconds']].values
    if not features:
        return np.tile(y.mean(axis=0),(len(test),1))
    model = ExtraTreesRegressor(n_estimators=64, min_samples_leaf=3, random_state=72901,n_jobs=1)
    model.fit(train[features],y)
    return model.predict(test[features])


def against(x, baseline):
    result = x.copy()
    for col,name,sign in zip(['accuracy','l1','rare'],L,[1,-1,1]):
        result[name] = sign*(x.cell.map(baseline.set_index('cell')[col])-x[col])
    return result


def compare(x, limits, target):
    rows = []
    for split,(field,cut) in enumerate([('block',6),('shape',1)]):
        for label,features in [('pooled',[]),('size',F[:2]),('context',F)]:
            parts = []
            t = time.perf_counter()
            for _,g in x.groupby(['k','d']):
                train = g[g[field]<cut]
                test = g[g[field]>=cut].copy()
                test[['pl','pr','pd','ps']] = learn(train,test,features)
                parts.append(test)
            e = pd.concat(parts)
            ms = (time.perf_counter()-t)*1000/e.cell.nunique()
            e['split'] = field
            e['model'] = label
            e['eligible'] = (e[L].values<=limits).all(axis=1)
            e['predicted'] = (e[['pl','pr','pd']].values<=limits).all(axis=1)
            e['ms'] = ms
            e['efficient'] = False
            for _,g in e.groupby('cell'):
                a = g[L+['seconds']].values
                keep = ~((a[:,None]<=a).all(axis=2)&(a[:,None]<a).any(axis=2)).any(axis=0)
                e.loc[g.index,'efficient'] = keep
            rows.append(e)
    r = pd.concat(rows)
    r.to_csv(target/'predictions.csv',index=False)
    scores = []
    for (field,model),g in r.groupby(['split','model']):
        err = np.abs(g[['pl','pr','pd','ps']].values-g[L+['seconds']].values).mean(axis=0)
        good = g.efficient & g.eligible & g.d.lt(100000)
        scores.append(dict(split=field,model=model,accuracy_mae=err[0],l1_mae=err[1],
                           rare_mae=err[2],sec_mae=err[3],useful=good.sum(),missed=(good&~g.predicted).sum(),
                           false_safe=(~g.eligible&g.predicted).sum(),ms=g.ms.iloc[0]))
    result = pd.DataFrame(scores)
    print(result.round(5).to_string(index=False))
    result.to_csv(target/'prediction-error.csv',index=False)
    return r[r.split.eq('block')]


def decide(w, target, limits):
    target.mkdir()
    x = pd.concat([pd.read_csv(w/f'grid-{i}/result.csv') for i in range(72)],ignore_index=True)
    assert len(x)==72*22 and x.eval('correct+wrong+abstained==n').all()
    assert x.eval('fit_rows*5==rows*4').all() and (x.allocated==x.recovered+x.extra).all()
    x.to_csv(target/'fits.csv',index=False)
    cached = x[x.generation_sec.isna()]
    base = cached[(cached.rows==cached.d)&(cached.trees==80)&np.isclose(cached.threshold,2/3)]
    assert base.groupby('cell').size().eq(7).all()
    q = against(base,base[base.d.eq(100000)])
    preds = compare(q,limits,target)
    locked = q[q.block>=6].copy()
    arms = []
    for (k,d),g in locked.groupby(['k','d']):
        arms.append(g.assign(policy=f'fixed-{k}-{d}'))
    for model,r in preds.groupby('model'):
        best = r[r.predicted].sort_values(['ps','d','k']).drop_duplicates('cell')
        assert len(best)==36
        arms.append(best.assign(policy=model))
    # Cheap search checks observed support retained by each cap. No truth, no extra fit.
    t = time.perf_counter()
    kept = []
    for cell,g in locked.groupby('cell'):
        calls = pd.read_csv(w/f'grid-{cell}/calls.csv')
        count = pd.concat([calls.groupby(c).rows.sum().drop(0,errors='ignore') for c in calls.columns[:2]],axis=1).fillna(0)
        mass = (count/count.sum()).mean(axis=1).sort_values(ascending=False)
        k = next(k for k in (20,50,100,200,300) if mass.iloc[:k].sum()>=.995 or k==300)
        kept.append(g[g.k.eq(k)&g.d.eq(40000)])
    arms.append(pd.concat(kept).assign(policy='search',ms=(time.perf_counter()-t)*1000/36))
    arms.append(locked[locked.d.eq(100000)].assign(policy='explicit-full'))
    z = pd.concat(arms)
    z['cost'] = z.seconds+z.ms.fillna(0)/1000
    z.to_csv(target/'policies.csv',index=False)
    avg = z.groupby('policy')[L+['cost','d','k']].mean()
    avg['pass'] = (avg[L].values<=limits).all(axis=1)
    print(avg.round(5).to_string())
    avg.to_csv(target/'choice.csv')
    # Only reduce depth for transfer. Fix the high cap first to guard rare labels.
    candidates = avg.loc[['fixed-300-'+str(d) for d in [10000,40000,100000]]]
    chosen = candidates[candidates['pass']].sort_values('d').iloc[0]
    lock = dict(version='07',k=300,d=int(chosen.d),limits=limits.tolist(),seed=42,trees=80,
                threshold=2/3,mode='concat_weighted',qc='',rescale=False,
                fallback='explicit input for missing evidence, unknown indexes or more than 300 calls')
    (target/'policy.json').write_text(json.dumps(lock,indent=2)+'\n')
    print(lock)
    separate = x[x.generation_sec.notna()].copy()
    separate['total'] = separate.seconds + separate.generation_sec
    print(separate.groupby(['d','communities'])[['accuracy','l1','rare','rare_fit','generation_sec','seconds','total']].mean().round(5).to_string())
    for name,g in [('k',base[base.d==40000]),('cat',cached[(cached.d==100000)]),
                   ('forest',cached[(cached.k==300)&(cached.d==40000)&(cached.rows==40000)])]:
        group = {'k':['s','k'],'cat':['d','rows'],'forest':['trees','threshold']}[name]
        summary = g.groupby(group)[['accuracy','l1','rare','rare_fit','recovered','extra','off_source','seconds','importance_ms']].mean()
        print(summary.round(4).to_string())
        summary.to_csv(target/(name+'.csv'))


if __name__=='__main__':
    decide(Path(sys.argv[1]),Path(sys.argv[2]),np.array(list(map(float,sys.argv[3:]))) if len(sys.argv)>3 else LIMITS)
