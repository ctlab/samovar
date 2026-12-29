"""Descriptive fixed-depth sensitivity on the locked transfer blocks. No tuning."""
from pathlib import Path
import tempfile
import shutil
import sys

import pandas as pd
import numpy as np
from grid07 import assess, CAPS
from panel06 import allocate, TOOLS
from transfer07 import classify


def replay(w, tmp, b):
    catalog = pd.read_csv(w/'reserved/catalog.csv').set_index('species',drop=False)
    part = catalog[catalog.block.eq(b)]
    rare = part.index[part['rank']>=.8*len(part)]
    db = tmp/'indexes'
    for k in (0,1):
        shutil.copytree(w/'indexes'/str(k),db/str(k))
    rows = []
    for shape in (0,1):
        dest = w/f'transfer-{b}-{shape}'
        df = pd.read_csv(dest/'evaluation.csv')
        test = df.loc[df.index.repeat(df.rows)].reset_index(drop=True)
        y = test.true.values
        assert len(y)==20000
        test = test[TOOLS]
        plans = {k:allocate(tmp/f'a{shape}-{k}',test,k,40000) for k in CAPS}
        z = pd.concat(plans,axis=1).fillna(0).astype(int)
        frame = pd.DataFrame(index=catalog.index)
        frame['requested_source'] = frame.index.isin(part.index)
        frame['realized'] = pd.Series(y).value_counts()
        frame['rare'] = frame.index.isin(rare)
        for t in TOOLS:
            frame[t] = test[t].value_counts()
        frame.join(z).fillna(0).to_csv(dest/'breadth-allocations.csv')
        cat,truth,sim,sec = classify(tmp,db,catalog,z.max(axis=1),b,shape,False)
        cat['true'] = truth
        offset = cat.groupby('true').cumcount()
        for k,plan in plans.items():
            train = cat.loc[offset<cat.true.map(plan).fillna(0)].sample(frac=1,random_state=42).reset_index(drop=True)
            assert train.true.value_counts().to_dict()==plan.to_dict()
            row = assess(train,test,y,rare)
            recovered = np.isin(part.index,plan.index).sum()
            row.update(block=b,shape=shape,s=len(part),k=k,allocated=len(plan),recovered=recovered,
                       extra=len(plan)-recovered,mixed=part.domain.nunique()==2,
                       rare=np.isin(rare,plan.index).mean(),shared_pool=len(cat),shared_sec=sim+sec)
            rows.append(row)
            print(b,shape,k,row['accuracy'],flush=True)
    pd.DataFrame(rows).to_csv(w/f'breadth-{b}.csv', index=False)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as loc:
        replay(Path(sys.argv[1]),Path(loc),int(sys.argv[2]))
