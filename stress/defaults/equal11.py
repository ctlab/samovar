"""Equal training rows and template positions, released panel only."""
import os
from pathlib import Path
import pandas as pd
import numpy as np
from calibrate11 import train, names
from calls09 import ROOT, matrix
from profile11 import genome, md, profile_scores

assert ROOT.name=='aug'
h = Path(os.environ['h'])
x = matrix('full',names,'pred')
q = matrix('test',names,'pred')
y = pd.read_csv(ROOT/'full/train.csv.gz',index_col='seq')
assert y.index.equals(x.index)
frozen = pd.read_csv(ROOT/'blind.csv.gz',index_col='seq')
times = []
frames = []
for sample,a in y.groupby('sample'):
    pos = np.flatnonzero(np.arange(6000)%5!=0)
    level = np.random.default_rng(42).permutation(np.repeat(np.arange(4),1200))
    indices = a.index[pos + level*6000]
    assert (a.loc[indices,'true'].values==a.iloc[pos].true.values).all()
    assert a.loc[indices].level.value_counts().eq(1200).all()
    test = q[q.index.str.startswith(sample)]
    hold = a.index[np.arange(len(a))%5==0]
    assert not len(hold.intersection(indices))
    pred,prob,fit,apply = train(x.loc[indices],y.loc[indices,'true'],test,x.loc[hold])
    values = np.where(prob>=2/3,pred,0)[-len(test):]
    frames.append(pd.Series(values,index=test.index,name='equal'))
    times.append(dict(sample=sample,n=len(indices),fit_s=fit,apply_s=apply,n_apply=len(pred),
                      job=os.environ['SLURM_JOB_ID']))
out = pd.concat(frames)
assert out.index.equals(q.index)
out.to_csv(h/'equal.csv.gz')
pd.DataFrame(times).to_csv(h/'equal-timing.csv',index=False)
gold = pd.read_csv(Path(os.environ['z'])/'sealed/truth.csv',index_col='seq')
assert gold.index.equals(q.index)
rows = []
for sample,a in gold.groupby('sample'):
    t = out.loc[a.index]
    p = genome(t[t!=0].value_counts(),sample)
    ref = genome(a.true.value_counts(),sample)
    s = profile_scores(p,ref,md,md).iloc[0].to_dict()
    rows.append(dict(s,correct=t.eq(a.true).sum(),wrong=(t.ne(a.true)&t.ne(0)).sum(),unresolved=t.eq(0).sum()))
res = pd.DataFrame(rows)
print(res[['correct','wrong','unresolved','f1','r2']].mean())
res.to_csv(h/'equal-scores.csv',index=False)
