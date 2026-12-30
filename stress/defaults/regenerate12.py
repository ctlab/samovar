"""Build matched libraries from initial species calls only."""
from pathlib import Path
import hashlib
import os
import sys
import pandas as pd
import numpy as np
from origins07 import template, source
from prepare09 import pairs, write, combine
from calls09 import ROOT, LOCK, matrix, candidates
from samovar.regenerate import stage_regenerate_tables

root = ROOT/'full'
out = root/'development'
catalog = pd.read_csv(Path(os.environ['z'])/'catalog.csv').set_index('species',drop=False)


def pool():
    data = matrix('test',candidates('full'),'species')
    assert len(data)==648000 and data.groupby(data.index.str[:3]).size().eq(6000).all()
    cfg = LOCK['model']
    assert cfg['pooling']=='concat_weighted' and cfg['depth']==100000 and cfg['cap']==200
    audit = []
    for sample,a in data.groupby(data.index.str[:3]):
        folder = root/sample
        src = folder/'initial_abundance'
        src.mkdir(parents=True)
        for i,col in enumerate(a):
            cnt = a.loc[a[col].isin(catalog.index),col].value_counts().sort_index()
            audit.append(dict(sample=sample,tool=col,available=cnt.sum(),resolved=a[col].ne(0).sum()))
            if len(cnt):
                cnt.rename_axis('taxid').rename('N_1').to_csv(src/f'caller{i}.csv')
        table, = stage_regenerate_tables(folder,dict(table_reads_generator=cfg['pooling'],
            N_reads=cfg['depth'],max_genomes=cfg['cap'],seed=42,rescale_abundance=False)).values()
        plan = table.set_index(table.taxid.astype(int)).iloc[:,-1].astype(int)
        assert plan.sum()==100000 and 0<len(plan)<=200 and plan.gt(0).all() and plan.index.is_unique
        plan.rename_axis('taxid').rename('pairs').to_csv(folder/'allocation.csv')
    pd.DataFrame(audit).to_csv(root/'coverage.csv',index=False)
    out.mkdir()


def generate(shard):
    paths = sorted(root.glob('d??/allocation.csv'))
    assert len(paths)==108
    for j in range(shard,108,9):
        path = paths[j]
        sample = path.parent.name
        if (path.parent/'labels.csv.gz').exists():
            continue
        rng = np.random.default_rng([31202,j])
        plan = pd.read_csv(path,index_col='taxid').pairs
        counts = pd.Series(rng.multinomial(4000,plan/plan.sum()),index=plan.index)
        counts = counts[counts>0].sort_index()
        part = catalog.loc[counts.index].copy()
        part['block'] = 4000+j
        part['seed'] = 32000+j
        order = rng.permutation(4000)
        audit = []

        def stream():
            for level in [100,99,97,94]:
                part['identity'] = level/100.
                for tax,row in part.iterrows():
                    x = template(row)
                    y = source(row,x)
                    identity = 1-np.count_nonzero(x!=y)/np.count_nonzero(x<4)
                    assert abs(identity-level/100.)<.003
                    part.loc[tax,'input_hash'] = hashlib.sha256(y).hexdigest()
                    audit.append(dict(sample=sample,level=level,species=tax,n=counts[tax],observed=identity,
                                      sha256=part.loc[tax,'input_hash']))
                rows = list(pairs(part,counts,4000+j,0,True))
                assert len(rows)==4000
                for pos in order:
                    yield rows[pos]
        records = write(out,sample,stream())
        labels = pd.DataFrame(records,columns=['seq','sample','true'])
        labels['level'] = np.repeat([100,99,97,94],4000)
        assert (labels.true.to_numpy().reshape(4,-1)==labels.true.to_numpy()[:4000]).all()
        pd.DataFrame(audit).to_csv(path.parent/'source.csv',index=False)
        labels.to_csv(path.parent/'labels.csv.gz',index=False)
        print(sample,len(counts),flush=True)


def merge():
    labels = pd.concat([pd.read_csv(p) for p in sorted(root.glob('d??/labels.csv.gz'))])
    assert len(labels)==1728000 and labels.seq.is_unique
    labels.to_csv(root/'train.csv.gz',index=False)
    pd.concat([pd.read_csv(p) for p in sorted(root.glob('d??/source.csv'))]).to_csv(
        root/'sources.csv.gz',index=False)
    combine(out)
    print(len(labels))


if __name__=='__main__':
    arg = sys.argv[1]
    if arg.isdigit():
        generate(int(arg))
    else:
        {'pool':pool,'merge':merge}[arg]()
