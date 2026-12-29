"""Reassign close reference pairs before opening the independent evaluation."""
import sys
import pandas as pd
from pathlib import Path
from origins07 import scan, combine

w = Path(sys.argv[1])
dest = w/'reserved'
p = pd.read_csv(w/'near.csv')
if len(sys.argv)==2:
    dest.mkdir()
    x = pd.read_csv(w/'catalog.csv')
    bad = set(p.left) | set(p.right)
    # Both members of every cross-block similarity hit are excluded from sources.
    excluded = set()
    for r in p.itertuples():
        if r.blockA!=r.blockB:
            excluded.update([r.left,r.right])
    candidates = iter(x.index[(x.block<0) & (x.domain=='Bacteria') & ~x.species.isin(bad)])
    fields = ['block','rank','split','identity','seed']
    for i in x.index[x.species.isin(excluded) & (x.block>=0)]:
        j = next(candidates)
        assert x.loc[i,'domain']==x.loc[j,'domain'] and x.loc[i,['index0','index1']].any()
        print('replace',i,j,x.loc[i,'species'],x.loc[j,'species'])
        x.loc[[i,j],fields] = x.loc[[j,i],fields].to_numpy()
    x.to_csv(dest/'catalog.csv',index=False)
elif sys.argv[2]=='check':
    combine(dest)
    a = pd.read_csv(dest/'distance.csv')
    assert a.all_parent.all()
    near = pd.read_csv(dest/'near.csv')
    assert not ((near.blockA!=near.blockB)&(near.blockA>=0)&(near.blockB>=0)).any()
    assert a.groupby('block').size().tolist()==[60,100,140]*2+[60]*4
    assert a.groupby('block').apply(lambda d:(d.index0 | d.index1).mean(),include_groups=False).tolist()==[1,.65,1,1,.65,1,1,1,1,1]
    print(a.groupby('block')[['index0','index1','fraction','identity_real']].mean())
else:
    scan(dest,int(sys.argv[2]))
