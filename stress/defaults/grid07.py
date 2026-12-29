"""Development only. Regenerated PE observations are shared only within one cell."""
from pathlib import Path
import hashlib
import os
import resource
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd

from modes07 import context
from panel06 import KRAKEN, BASE, TOOLS, vary, rng, paired, allocate
from samovar.reprofiling import train_models
from samovar.reprofilers import profile_tables_with_model
from samovar.feature_importance import extract_native_importance
from samovar.annotation_columns import IDENTITY_COLUMNS

CAPS = (20, 50, 100, 200, 300)


def catalog(b):
    gen = rng(700+b)
    refs = gen.integers(0,4,(500,12000),dtype='u1')
    refs[140:280] = vary(refs[:140], .97 if b<6 else .99, gen)
    return refs, gen.permutation(500)+20001


def build(w, b):
    refs, ids = catalog(b)
    ranks = np.concatenate([rng(700+b,i).permutation(20) for i in range(7)])
    for cov in (65,100):
        db = w/f'random-{b}-{cov}'
        db.mkdir()
        meta = pd.DataFrame(dict(taxid=ids, sha256=[hashlib.sha256(BASE[x]).hexdigest() for x in refs]))
        for j in (0,1):
            folder = db/str(j)
            (folder/'library').mkdir(parents=True)
            (folder/'taxonomy').mkdir()
            omitted = (ranks%5==j) if b<6 else (ranks%4==j)
            active = (ranks<cov//5) & ~omitted
            inside = np.r_[active, np.ones(360,bool)]
            meta[TOOLS[j]] = inside
            with (folder/'taxonomy/nodes.dmp').open('w') as nodes, (folder/'taxonomy/names.dmp').open('w') as names:
                for t in [1,*ids]:
                    print(t,1,'no rank' if t==1 else 'species',sep='\t|\t',end='\t|\n',file=nodes)
                    print(t,f'id{t}','','scientific name',sep='\t|\t',end='\t|\n',file=names)
            with (folder/'seqid2taxid.map').open('w') as m, (folder/'library/ref.fna').open('wb') as f:
                for t,x in zip(ids[inside],refs[inside]):
                    print(f't{t}\t{t}',file=m)
                    f.write(f'>t{t}\n'.encode()+BASE[x].tobytes()+b'\n')
            subprocess.run([KRAKEN.with_name('kraken2-build'),'--build','--db',folder,'--threads','1'],check=True)
        meta.to_csv(db/'origin.csv',index=False)


def assess(train, test, y, rare, trees=80, threshold=2/3):
    start = time.perf_counter()
    model, _, _, cols = train_models(train, methods='rfc2', random_state=42, abstain=True,
                                    n_estimators=trees, min_confidence=threshold, n_jobs=1, gpu=False)
    assert not set(cols).intersection(IDENTITY_COLUMNS | {'true'})
    assert set(test)==set(TOOLS)
    inputs = test.assign(seq=np.arange(len(test)).astype(str))
    pred = profile_tables_with_model({'panel':inputs},model)['panel_reprofiled']
    assert pred.seq.equals(inputs.seq)
    call = pd.to_numeric(pred.taxid_SAMOVAR).to_numpy()
    assert np.isin(call,[0,*train.true.unique()]).all()
    elapsed = time.perf_counter()-start
    t = time.perf_counter()
    fi, kind = extract_native_importance(model, list(cols))
    assert fi is not None and np.isfinite(fi).all()
    fi_sec = time.perf_counter()-t
    l1 = pd.Series(y).value_counts(normalize=True).sub(pd.Series(call).value_counts(normalize=True),
                                                        fill_value=0).abs().sum()
    c = model.samovar_class_counts_
    return dict(correct=int((y==call).sum()),accuracy=np.mean(y==call),l1=l1,
                wrong=int(((y!=call)&(call!=0)).sum()),abstained=int((call==0).sum()),
                off_source=int((~np.isin(call,[0,*np.unique(y)])).sum()),
                rows=len(train), fit_rows=sum(c.values()), fit_ids=len(c),
                rare_fit=np.isin(rare,list(c)).mean(), rare_cat=np.isin(rare,train.true.unique()).mean(),
                seconds=elapsed, importance_ms=1000*fi_sec, importance_kind=kind,
                importance='|'.join(f'{k}={v:.6f}' for k,v in zip(cols,fi)),
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def simulate(loc, db, refs, ids, count, b, j):
    inv = {t:i for i,t in enumerate(ids)}
    origins = np.repeat([inv[t] for t in count.index],count.to_numpy())
    pool = paired(loc,db,vary(refs,.98,rng(700+b,60,j)),origins,rng(700+b,70,j))
    pool['true'] = ids[origins]
    return pool


def run(w, i, loc):
    b,j = divmod(i,6)
    s = (40,100,140)[j//2]
    skew = j%2
    cov = (65,100)[(b+j//2)%2]
    ani = (94,99)[(b//2+j//2)%2]
    n = (5000,10000)[(b+j)%2]
    db = w/f'random-{b}-{cov}'
    refs, ids = catalog(b)
    manifest = pd.read_csv(db/'origin.csv')
    assert np.array_equal(manifest.taxid,ids)
    source = vary(refs[:s],ani/100,rng(700+b,2))
    order = rng(700+b,3).permutation(s)
    rare = ids[order[-s//5:]]
    weight = (np.argsort(order)+1.)**(-skew)
    labels = rng(700+b,4).choice(s,size=n,p=weight/weight.sum())
    y = ids[labels]
    test = paired(loc,db,source,labels,rng(700+b,5))
    out = w/f'grid-{i}'
    out.mkdir()
    raw = test.value_counts().rename('rows').reset_index()
    raw.to_csv(out/'calls.csv',index=False)
    features = context([raw])
    info = dict(cell=i,block=b,s=s,shape=skew,ani=ani,cov=cov,n=n,identity=(source==refs[:s]).mean(),
                union_coverage=manifest[TOOLS][:s].any(axis=1).mean(), **features)
    designs = [(k,40000) for k in CAPS]+[(300,d) for d in (10000,100000)]
    plans = {a:allocate(loc/f'a{a[0]}-{a[1]}',test,*a) for a in designs}
    z = pd.concat(plans,axis=1).fillna(0).astype(int)
    audit = manifest.set_index('taxid').copy()
    audit['source_count'] = pd.Series(y).value_counts().reindex(ids,fill_value=0)
    audit['parent'] = np.isin(ids,ids[:s])
    audit['rare'] = np.isin(ids,rare)
    audit['sibling'] = np.isin(ids,ids[140:140+s])
    for name in TOOLS:
        audit['obs_'+name] = test[name].value_counts().reindex(ids,fill_value=0)
    for k,d in designs:
        audit[f'k{k}d{d}'] = z[k,d].reindex(ids,fill_value=0)
    audit.to_csv(out/'allocation.csv')
    t = time.perf_counter()
    pool = simulate(loc,db,refs,ids,z.max(axis=1),b,0)
    shared = time.perf_counter()-t
    offsets = pool.groupby('true').cumcount()
    rows = []
    def evaluate(cat, k, d, count, replicates=1, trees=80, threshold=2/3, cost=None):
        result = assess(cat,test,y,rare,trees,threshold)
        row = dict(**info, k=k,d=d,communities=replicates,trees=trees,threshold=threshold,
                   allocated=len(count),recovered=np.isin(ids[:s],count.index).sum(),
                   rare=np.isin(rare,count.index).mean(),extra=(~count.index.isin(ids[:s])).sum(),
                   shared_sec=shared,shared_pairs=len(pool), generation_sec=cost, **result)
        rows.append(row)
        print(i,k,d,len(cat),replicates,trees,threshold,result['accuracy'],flush=True)
    for (k,d),count in plans.items():
        use = offsets < pool.true.map(count).fillna(0)
        cat = pool.loc[use].sample(frac=1,random_state=42).reset_index(drop=True)
        assert cat.true.value_counts().to_dict()==count.to_dict()
        evaluate(cat,k,d,count)
        if k==300:
            for m in (2000,10000,40000):
                if m<d:
                    evaluate(cat.iloc[:m],k,d,count)
            if d==40000:
                for trees,threshold in [(20,2/3),(160,2/3),(80,0.),(80,.9)]:
                    evaluate(cat,k,d,count,trees=trees,threshold=threshold)
                cat.assign().to_csv(out/'cat.csv.gz',index=False)
                test.assign(true=y).to_csv(out/'eval.csv.gz',index=False)
    # Exact per-arm costs on a second draw. Keep D fixed across separate runs.
    for d,repeat in [(10000,1),(40000,1),(40000,2),(40000,4),(100000,1)]:
        t = time.perf_counter()
        count = allocate(loc/f'r{repeat}-{d}',test,300,d//repeat)
        parts = [simulate(loc,db,refs,ids,count,b,r+1) for r in range(repeat)]
        sec = time.perf_counter()-t
        cat = pd.concat(parts).sample(frac=1,random_state=42).reset_index(drop=True)
        assert len(cat)==d
        evaluate(cat,300,d,count,repeat,cost=sec)
    pd.DataFrame(rows).to_csv(out/'result.csv',index=False)


if __name__ == '__main__':
    root, task, number = sys.argv[1:]
    with tempfile.TemporaryDirectory() as loc:
        if task=='build':
            build(Path(root),int(number))
        else:
            run(Path(root),int(number),Path(loc))
