"""Observed resolution times unmodified training precision on older libraries."""
from pathlib import Path
import os
import pandas as pd
import numpy as np

h,z,v = [Path(os.environ[k]) for k in ('h','z','v')]
rows = []
for arm,work,source in [('base',z/'full',z),('native',v/'native',v),('drop',h/'drop/full',z)]:
    if not (work/'predictions.csv.gz').exists():
        continue
    test = pd.read_csv(source/'sealed/truth.csv',index_col='seq')
    train = pd.read_csv(work/'train.csv.gz',index_col='seq')
    single = [k for k in pd.read_csv(work/'predictions.csv.gz',nrows=1) if '-' in k]
    cases = [('single',single)]
    if arm=='native':
        cases.append(('db',['native-kraken2','common-kraken2']))
    for case,tags in cases:
        def collect(folder,data):
            x = pd.DataFrame({k:pd.read_csv(folder/k/'normalized.csv.gz',index_col='seq').species for k in tags})
            assert x.index.equals(data.index) and not x.isna().any().any()
            return x.eq(data.true,axis=0).groupby(data['sample']).sum(),x.ne(0).groupby(data['sample']).sum()
        t,r = collect(work,train)
        hits,coverage = collect(source/'test',test)
        assert t.index.equals(hits.index)
        for rule,score in [('raw',t),('resolved',coverage),('adjusted',coverage*(t+.5)/(r+1))]:
            for sample,s in score.iterrows():
                chosen = sorted(tags,key=lambda k:(-s[k],k))[0]
                correct = hits.loc[sample]
                leader = sorted(tags,key=lambda k:(-correct[k],k))[0]
                order = np.sort(s.to_numpy())
                rows.append(dict(panel=arm,case=case,sample=sample,rule=rule,selected=chosen,leader=leader,
                    agreement=chosen==leader,tied=correct[chosen]==correct.max(),
                    gap_pp=(order[-1]-order[-2])/(1000 if rule=='raw' else 20),
                    regret=(correct.max()-correct[chosen])/20,correct=correct[chosen]))
q = pd.DataFrame(rows)
print(q.groupby(['panel','case','rule'])[['tied','regret','correct']].mean())
q.to_csv(h/'transfer.csv',index=False)
