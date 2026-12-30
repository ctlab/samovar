"""Matched regeneration at four template identities without evaluation labels."""
from pathlib import Path
import os
import hashlib

import numpy as np
import pandas as pd
from origins07 import source, template
from prepare09 import pairs, write, combine

z = Path(os.environ['z'])
h = Path(os.environ['h'])
fresh = os.environ.get('PANEL')=='fresh'
dest = h/('fresh' if fresh else 'aug')/'full'
pool = h/'fresh/pool' if fresh else z/'full'
offset = 1200 if fresh else 0
out = dest/'development'
out.mkdir()
cat = pd.read_csv(z/'catalog.csv',usecols=['acc','species','bases','contigs']).set_index('species',drop=False)
truth, audit = [], []
for j, path in enumerate(sorted(pool.glob('d??/allocation.csv'))):
    sample = path.parent.name
    plan = pd.read_csv(path,index_col='taxid').pairs
    assert plan.sum() == 100000 and plan.index.is_unique
    rng = np.random.default_rng([1911,offset+j])
    # Identical species counts, start coordinates and sequencing-error streams.
    counts = pd.Series(rng.multinomial(6000,plan/plan.sum()),index=plan.index)
    counts = counts[counts>0].sort_index()
    labels = cat.loc[counts.index].copy()
    labels['block'] = 300+offset+j
    labels['seed'] = 4100+offset+j
    perm = rng.permutation(6000)
    def stream():
        for level in (1.,.99,.97,.94):
            labels['identity'] = level
            for tax, rec in labels.iterrows():
                x = template(rec)
                y = source(rec,x)
                observed = 1 - np.count_nonzero(y!=x)/np.count_nonzero(x<4)
                assert abs(observed-level)<.003
                labels.loc[tax,'input_hash'] = hashlib.sha256(y).hexdigest()
                audit.append((sample,level,tax,counts[tax],observed,labels.at[tax,'input_hash']))
            rows = list(pairs(labels,counts,300+offset+j,0,True))
            assert len(rows)==len(perm)
            for i in perm:
                yield rows[i]
    truth.extend(write(out,sample,stream()))
    print(sample,len(counts),flush=True)
df = pd.DataFrame(truth,columns=['seq','sample','true'])
assert len(df)==(12 if fresh else 32)*24000 and df.seq.is_unique
df['level'] = np.tile(np.repeat([100,99,97,94],6000),12 if fresh else 32)
assert (df.true.to_numpy().reshape(-1,4,6000)==df.true.to_numpy().reshape(-1,4,6000)[:,:1]).all()
df.to_csv(dest/'train.csv.gz',index=False)
pd.DataFrame(audit,columns=['sample','level','taxid','n','measured','sha256']).to_csv(dest/'sources.csv',index=False)
combine(out)
