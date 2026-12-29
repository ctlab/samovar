"""Compute decisions and select singles from regenerated labels only."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split
from samovar.reprofiling import train_models
from samovar.reprofilers import profile_tables_with_model
from samovar.scores import resolve_consensus
from calls09 import ROOT, LOCK, matrix, species_map


def lineage(calls,tree):
    chosen = 0
    for t in calls:
        if not t or t==chosen:
            continue
        if not chosen or chosen in tree.ancestors_inclusive(t):
            chosen = t
        elif t not in tree.ancestors_inclusive(chosen):
            return 0
    return chosen


def order(series):
    return sorted(series.index,key=lambda k:(-int(series[k]),k.encode()))


def renamed(x):
    return x.rename(columns={key:'taxID_'+key.split('-')[1]+'_0' for key in x})


def predict(test,train,labels,tree,target):
    assert train.index.equals(labels.index) and not train.isna().any().any()
    assert list(test)==list(train) and test.index.is_unique and not test.isna().any().any()
    x = renamed(test)
    out = test.copy()
    out['priority'] = test.replace(0,np.nan).bfill(axis=1).iloc[:,0].fillna(0).astype(int)
    out['vote'] = resolve_consensus(x,list(x),{'strategy':'abstain'}).taxID_consensus.astype(int)
    out['lineage'] = [lineage(row,tree) for row in test.itertuples(index=False,name=None)]
    train = renamed(train).assign(true=labels).sample(frac=1,random_state=42)
    strat = train.true if train.true.value_counts().min()>=2 and train.true.nunique()>1 else None
    fit,val = train_test_split(train.index,test_size=.2,random_state=42,stratify=strat)
    cfg = LOCK['model']
    assert cfg['threshold']=='2/3'
    model,_,_,cols = train_models(train.reset_index(drop=True),methods='rfc2',random_state=cfg['seed'],
        abstain=True,n_estimators=cfg['trees'],min_confidence=2/3,n_jobs=1,gpu=False)
    assert set(cols)=={'length'}|{name.lower().rsplit('_',1)[0] for name in x},cols
    assert {int(k):int(v) for k,v in model.samovar_class_counts_.items()}==train.loc[fit,'true'].value_counts().to_dict()
    target.mkdir()
    pd.Series(train.index.isin(val),index=train.index,name='validation').to_csv(target/'split.csv.gz')
    (target/'features.json').write_text(json.dumps(cols))
    inputs = x.reset_index()
    result = profile_tables_with_model({'profile':inputs},model)['profile_reprofiled']
    assert result.seq.equals(inputs.seq)
    result.to_csv(target/'reprofiled.csv.gz',index=False)
    saved = pd.read_csv(target/'reprofiled.csv.gz')
    assert saved.seq.equals(inputs.seq) and 'true' not in saved
    out['rfc2'] = saved.taxid_SAMOVAR.astype(int).to_numpy()
    assert out.rfc2.isin([0,*labels.unique()]).all()
    assert out.loc[test.eq(0).all(axis=1),'rfc2'].eq(0).all()
    assert not out.isna().any().any()
    return out


def choose(frame,cols,source):
    data = frame[cols]
    rows = []
    for k,row in list(data.iterrows())+[('global',data.sum())]:
        rank = order(row)
        rows.append(dict(group=source,sample=k,selected=rank[0],ordering=' '.join(rank),
                         **{c:int(row[c]) for c in cols}))
    return pd.DataFrame(rows)


def fit(panel):
    frozen = json.loads((ROOT/'order.json').read_text())
    names = frozen[panel]
    tags = names+(['common-kraken2'] if panel=='native' else [])
    root = ROOT/panel
    tree,_,_ = species_map()
    test = matrix('test',tags,'pred')
    train = matrix(panel,tags,'pred')
    projected = matrix(panel,tags,'species')
    y = pd.read_csv(root/'train.csv.gz').set_index('seq').true
    assert train.index.equals(y.index) and projected.index.equals(y.index)
    assert test.groupby(test.index.str[:3]).size().eq(2000).all()
    counts = projected.eq(y,axis=0).groupby(y.index.str[:3]).sum()
    assert set(counts.index)==set(test.index.str[:3])
    selected = [choose(counts,names,panel)]
    if panel=='native':
        selected.append(choose(counts,frozen['database'],'database'))
    pd.concat(selected).to_csv(root/'choices.csv',index=False)
    outputs = []
    for name in counts.index:
        a = train.loc[train.index.str.startswith(name),names]
        b = test.loc[test.index.str.startswith(name),names]
        assert len(a)==100000 and len(b)==2000
        calls = predict(b,a,y.loc[a.index],tree,root/name/'fit')
        outputs.append(calls)
        print(panel,name,'reprofiled',len(calls),flush=True)
    pd.concat(outputs).to_csv(root/'predictions.csv.gz')


if __name__=='__main__':
    fit(sys.argv[1])
