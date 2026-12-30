"""Reconstruct internal train/test indices for regenerated arms from their saved row order."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split

h = Path(os.environ['h'])
assert int(os.environ.get('SAMOVAR_MIN_CLASS_COUNT','0') or '0')<=1
for key in ['aug','fresh']:
    folder = h/key
    y = pd.read_csv(folder/'full/train.csv.gz',index_col='seq')
    selection = pd.read_csv(folder/'selection.csv')
    matched = selection[selection.rule=='calibrated'].set_index('sample').level
    log = []
    for sample,a in y.groupby('sample'):
        held = np.arange(len(a))%5==0
        frame = pd.DataFrame(index=a.index)
        frame['calibration'] = held.astype(int)
        candidates = dict(control=a.index[(a.level==100)&~held],
                          matched=a.index[(a.level==matched[sample])&~held],
                          mixture=a.index[~held])
        if key=='aug':
            pos = np.flatnonzero(np.arange(6000)%5!=0)
            lev = np.random.default_rng(42).permutation(np.repeat(np.arange(4),1200))
            candidates['equal'] = a.index[pos + lev*6000]
        for name,ids in candidates.items():
            series = a.loc[ids,'true'].sample(frac=1,random_state=42)
            strat = series if series.value_counts().min()>=2 and series.nunique()>1 else None
            train,val = train_test_split(series.index,test_size=.2,random_state=42,stratify=strat)
            assert not len(a.index[held].intersection(ids)) and len(train)==len(ids)*.8
            frame[name] = 0
            frame.loc[train,name] = 1
            frame.loc[val,name] = 2
        log.append(frame)
    pd.concat(log).to_csv(folder/'split.csv.gz')
    print(key,len(y))
