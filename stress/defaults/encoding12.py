"""Audit RFC2 against fixed partitions. No changes to the production estimator."""
from pathlib import Path
import os
import time
import sys
import resource
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.model_selection import train_test_split
from samovar.reprofiling import build_random_forest, _choose_abstention, _apply_abstention
from calibrate11 import names
from calls09 import matrix, ROOT
from profile11 import genome, md, profile_scores

r = Path(os.environ['r'])


def design(a,b,indicator):
    if not indicator:
        return np.column_stack([np.zeros(len(a)),a]),np.column_stack([np.zeros(len(b)),b])
    # Column order is fixed by the fit rows alone, including abstentions.
    blocks = []
    for c in range(a.shape[1]):
        ids = pd.Index(pd.unique(a[:,c]))
        col = ids.get_indexer(np.r_[a[:,c],b[:,c]])
        rows = np.flatnonzero(col>=0)
        blocks.append(sparse.csr_matrix((np.ones(len(rows)),(rows,col[rows])),
                                        shape=(len(col),len(ids))))
    x = sparse.hstack(blocks,format='csr')
    return x[:len(a)].tocsc(),x[len(a):]


def split(labels):
    t = labels.sample(frac=1,random_state=42)
    counts = t.value_counts()
    strat = t if len(counts)>1 and counts.min()>=2 else None
    fit,_ = train_test_split(t.index,test_size=.2,random_state=42,stratify=strat)
    return fit


def forest(x,y,test,seed,empty):
    model = build_random_forest(n_jobs=1,random_state=seed,n_estimators=80,gpu=False)
    model.fit(x,y)
    _choose_abstention(model,y,min_confidence=0)
    p = model.predict_proba(test)
    raw = model.classes_[p.argmax(axis=1)]
    conf = p.max(axis=1)
    proposed = np.array([_apply_abstention(model,label,c)[0] for label,c in zip(raw,conf)])
    # Mirror _profile_frame for queries where no program returned a label.
    conf[empty] = 0
    proposed[empty] = 0
    return np.where(conf>=2/3,proposed,0),proposed,conf


def stats(y,pred,proposal,conf):
    counts = pd.Series(pred[pred!=0]).value_counts()
    gold = genome(y.value_counts(),'X')
    estimate = genome(counts,'X')
    res = profile_scores(estimate,gold,md,md).iloc[0]
    valid = proposal!=0
    p = conf[valid]
    hit = (proposal[valid]==y.to_numpy()[valid]).astype(float)
    err = np.bincount(np.minimum((10*p).astype(int),9),weights=hit-p)
    return dict(correct=int((pred==y.to_numpy()).sum()),wrong=int(((pred!=0)&(pred!=y.to_numpy())).sum()),
                unresolved=int((pred==0).sum()),f1=res.f1,r2=res.r2,proposals=len(p),
                brier=np.mean((hit-p)**2),ece=np.abs(err).sum()/len(p))


def run(start,step,limit):
    truth = pd.read_csv((ROOT if ROOT.name=='fresh' else Path(os.environ['z']))/'sealed/truth.csv',index_col='seq')
    old = pd.read_csv(ROOT/'blind.csv.gz',index_col='seq')
    labels = pd.read_csv(ROOT/'full/train.csv.gz',index_col='seq')
    saved = pd.read_csv(ROOT/'split.csv.gz',index_col='seq').mixture
    test = matrix('test',sorted(names),'pred')
    train = matrix('full',sorted(names),'pred')
    assert labels.index.equals(train.index) and test.index.equals(truth.index)
    records,outputs = [],[]
    for sample in sorted(labels['sample'].unique())[start::step][:limit]:
        y = labels.loc[labels['sample']==sample,'true']
        fit = split(y.iloc[np.arange(len(y))%5!=0])
        assert set(fit)==set(y.index[saved.loc[y.index]==1])
        q = test.loc[test.index.str.startswith(sample)]
        gold = truth.loc[q.index,'true']
        a,b = train.loc[fit].to_numpy(),q.to_numpy()
        ids = np.unique(np.r_[train.loc[y.index].to_numpy(),b])
        keys = ids[ids!=0]
        cache = {}
        ref_f = ref_t = None
        for perm in [0,42,43,44]:
            x,w = a,b
            if perm:
                m = np.r_[0,np.random.default_rng(perm).permutation(keys)]
                x,w = (m[np.searchsorted(np.r_[0,keys],v)] for v in [a,b])
            for indicator in [False,True]:
                clock = time.perf_counter()
                f,t = design(x,w,indicator)
                encode_s = time.perf_counter()-clock
                if indicator and perm:
                    assert (f!=ref_f).nnz==0 and (t!=ref_t).nnz==0
                elif indicator:
                    ref_f,ref_t = f,t
                for seed in [42,43,44]:
                    clock = time.perf_counter()
                    cpu = time.process_time()
                    # Identical indicator matrices produce identical forests.
                    reused = indicator and perm!=0
                    if reused:
                        result = cache[indicator,seed]
                    else:
                        result = forest(f,y.loc[fit],t,seed,(w==0).all(axis=1))
                    elapsed,cpu = time.perf_counter()-clock,time.process_time()-cpu
                    if perm==0:
                        cache[indicator,seed] = result
                    pred,prop,conf = result
                    if not indicator and seed==42 and perm in [0,42]:
                        key = 'mixture' if not perm else 'recoded'
                        assert np.array_equal(pred,old.loc[q.index,key]),(sample,key)
                        if not perm:
                            assert np.allclose(conf,old.loc[q.index,'confidence'])
                    if not reused:
                        outputs.append(pd.DataFrame(dict(seq=q.index,indicator=indicator,seed=seed,perm=perm,
                                                         pred=pred,proposal=prop,confidence=conf)))
                    records.append(dict(panel=ROOT.name,sample=sample,indicator=indicator,seed=seed,perm=perm,
                        width=f.shape[1],n_train=len(fit),encode_s=encode_s,job=os.environ['SLURM_JOB_ID'],
                        fit_apply_s=None if reused else elapsed,cpu_s=None if reused else cpu,
                        hwm_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                        changed=(pred!=cache[indicator,seed][0]).sum(),
                        seed_delta=(pred!=cache[indicator,42][0]).sum() if not perm else None,
                        **stats(gold,pred,prop,conf)))
        print(sample,records[-18]['changed'],records[-21]['width'],flush=True)
    tag = 'smoke' if limit==1 else f'encoding-{ROOT.name}-{start}'
    pd.DataFrame(records).to_csv(r/(tag+'.csv'),index=False)
    pd.concat(outputs).to_csv(r/(tag+'-calls.csv.gz'),index=False)


if __name__=='__main__':
    run(*map(int,sys.argv[1:]))
