"""Contract checks for the experimental representation on an archived mixture."""
from pathlib import Path
import numpy as np
import pandas as pd
from encoding12 import design,forest,split
from calibrate11 import train,names
from calls09 import ROOT

s = 'dA0'
y = pd.read_csv(ROOT/'full/train.csv.gz',index_col='seq',nrows=24000)
assert y['sample'].eq(s).all()


def load(phase,n):
    return pd.DataFrame({k:pd.read_csv(ROOT/phase/k/'normalized.csv.gz',index_col='seq',nrows=n).pred
                         for k in sorted(names)})


x = load('full',24000)
q = load('test',2000)
hold = np.arange(len(y))%5==0
labels = y.loc[~hold,'true']
fit = split(labels)
reference,confidence,_,_ = train(x.loc[labels.index],labels,q,x.loc[hold])
a,b = x.loc[fit].to_numpy(),q.to_numpy()
assert (b==0).all(axis=1).any()
for categorical in [False,True]:
    f,t = design(a,b,categorical)
    call,prop,p = forest(f,labels.loc[fit],t,42,(b==0).all(axis=1))
    if not categorical:
        assert np.array_equal(prop,reference[-2000:]) and np.allclose(p,confidence[-2000:])
    else:
        ids = np.unique(np.r_[a,b])
        assert ids[0]==0
        mapping = np.r_[0,np.random.default_rng(45).permutation(ids[1:])]
        u,v = design(mapping[np.searchsorted(ids,a)],mapping[np.searchsorted(ids,b)],True)
        assert not (u!=f).nnz and not (v!=t).nnz
        replay = forest(u,labels.loc[fit],v,42,(b==0).all(axis=1))
        assert all(np.array_equal(left,right) for left,right in zip(replay,[call,prop,p]))
f,t = design(np.array([[0,1],[9,1]]),np.array([[2,1],[0,2]]),True)
assert t.toarray().tolist()==[[0,0,1],[1,0,0]]
print('RFC2 public path, shared split, permutation replay, missing and unseen categories OK')
