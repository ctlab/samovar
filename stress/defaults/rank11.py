"""Follow-up 1327, 1328 and 1331. Group paired changes by the resolved rank."""
import os
import sys
import json
from pathlib import Path
from functools import lru_cache

import pandas as pd
import numpy as np
from calls09 import species_map, TAX, digest
from samovar.scores import _at_rank, _score_rank_units

root = Path(os.environ['h'])
z = Path(os.environ['z'])
v = Path(os.environ['v'])


def variants(x, tags, project):
    a = x[tags].apply(lambda s: s.map(project)).to_numpy()
    valid = (a!=0).sum(axis=1)
    first = a.max(axis=1)
    conflict = ((a!=0)&(a!=first[:,None])).any(axis=1)
    cat = np.select([valid==0,valid==1,conflict],['none','single','conflict'],default='agree')
    out = x.copy()
    out['switch'] = np.where(conflict,x.rfc2,x.vote)
    out['rank_switch'] = np.where(conflict,x.rfc2,first)
    assert (out.loc[~conflict,'switch']==x.loc[~conflict,'vote']).all()
    return out, cat


def load(arm):
    if arm == 'native':
        y = pd.read_csv(v/'sealed/truth.csv',index_col='seq')
        src = v/'native'
    elif arm == 'host':
        y = pd.read_csv(root/'host/test/truth.csv',index_col='seq')
        src = root/'host/full'
    else:
        y = pd.read_csv(z/'sealed/truth.csv',index_col='seq')
        src = z/'full' if arm=='base' else root/'drop/full'
    x = pd.read_csv(src/'predictions.csv.gz',index_col='seq')
    tags = [c for c in x if '-' in c]
    assert x.index.equals(y.index) and x.index.is_unique
    if arm == 'drop':
        assert 'common-metax' not in x and len(tags)==5
        assert not pd.read_csv(src/'availability.csv').tool.str.contains('metax').any()
        base = pd.read_csv(z/'full/predictions.csv.gz',index_col='seq')
        assert x[tags].equals(base[tags])
        allocations = []
        for sample in sorted(y['sample'].unique()):
            assert 'metax' not in (src/sample/'fit/features.json').read_text()
            def plan(path):
                return pd.read_csv(path/sample/'allocation.csv',index_col='taxid').pairs
            old,new = plan(z/'full'),plan(src)
            assert old.sum()==new.sum()==100000
            a,b = old.align(new,fill_value=0)
            allocations.append(dict(sample=sample,old=len(old),new=len(new),
                removed=len(old.index.difference(new.index)),added=len(new.index.difference(old.index)),
                moved=int((a-b).abs().sum()/2)))
        pd.DataFrame(allocations).to_csv(root/'allocation.csv',index=False)
    if arm == 'host':
        for s in y['sample'].unique():
            file = 'split.csv.gz'
            assert pd.read_csv(z/'full'/s/'fit'/file).equals(pd.read_csv(src/s/'fit'/file))
    return y,x,tags


def report(arm):
    y,x,tags = load(arm)
    tree,_,_ = species_map()
    version = digest(TAX/'nodes.dmp')[:12]
    coverage = pd.read_csv(Path(os.environ['u'])/'coverage.csv').set_index('species').kraken2_species
    scores, changes, strata = [], [], []
    for rank in ['species','genus']:
        @lru_cache(maxsize=None)
        def project(t):
            return _at_rank(tree,int(t),rank) if t else 0
        pred, state = variants(x,tags,project)
        if rank=='species':
            pred[['switch','rank_switch']].to_csv(root/f'{arm}-switch.csv.gz')
        ref = y.true.map(project)
        correct = pred.apply(lambda col: col.map(project).eq(ref)) & np.broadcast_to(ref.ne(0).to_numpy()[:,None], pred.shape)
        subset = {'all':y}
        if arm=='host':
            subset.update(microbial=y[y.true!=9606],host=y[y.true==9606])
        for key,sub in subset.items():
            for method in pred:
                vals = pred.loc[sub.index,method]
                units = (dict(sample=s,unit='fragment',true=t,pred=p,label=None,reason='')
                         for s,t,p in zip(sub['sample'],sub.true,vals))
                metrics = _score_rank_units(units,tree,rank=rank,tool=method,
                              truth_source='simulation',taxonomy='ncbi',taxonomy_version=version)
                assert sum(r['total']+r['unscorable'] for r in metrics)==len(sub)
                scores.extend(dict(row,scope=key) for row in metrics)
        for method in ['rfc2','switch','rank_switch']:
            t = pd.DataFrame(dict(sample=y['sample'],rank=rank,tool=method,group=state,n=1,
                host=y.true.eq(9606),evaluable=ref.ne(0),vote=correct.vote,correct=correct[method],
                gain=~correct.vote & correct[method],loss=correct.vote & ~correct[method],
                abstain=pred[method].eq(0),vote_abstain=pred.vote.eq(0)))
            changes.append(t.groupby(['rank','sample','tool','host','group'],as_index=False).sum())
        if arm=='native':
            for method in pred:
                t=pd.DataFrame(dict(sample=y['sample'],rank=rank,tool=method,
                    covered=y.true.map(coverage),n=1,correct=correct[method],evaluable=ref.ne(0)))
                assert t.covered.notna().all()
                strata.append(t.groupby(['rank','sample','tool','covered'],as_index=False).sum())
    if strata:
        pd.concat(strata).to_csv(root/'coverage.csv',index=False)
    pd.DataFrame(scores).to_csv(root/f'{arm}-scores.csv',index=False)
    c = pd.concat(changes)
    assert ((c.correct-c.vote)==(c.gain-c.loss)).all()
    c.to_csv(root/f'{arm}-changes.csv',index=False)
    print(arm, c[(c['rank']=='species') & (c.tool=='rfc2')].groupby('group').sum(numeric_only=True))


if __name__ == '__main__':
    report(sys.argv[1])
