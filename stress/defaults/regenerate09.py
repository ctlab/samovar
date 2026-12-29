"""Generate per-profile training pairs using only initial calls and the full catalog."""
import sys

import numpy as np
import pandas as pd

from calls09 import ROOT, BASE, LOCK, candidates, matrix
from prepare09 import pairs, write, combine
from panel06 import stage_regenerate_tables


def regenerate(panel, initial, cat):
    root = ROOT/panel
    target = root/'development'
    target.mkdir()
    cfg = LOCK['model']
    assert cfg['pooling']=='concat_weighted' and cfg['depth']==100000 and cfg['cap']==200
    truth,stats = [],[]
    for name,x in initial.groupby(initial.index.str[:3]):
        assert len(x)==2000
        src = root/name/'initial_abundance'
        src.mkdir(parents=True)
        for i,col in enumerate(x):
            valid = x[col].isin(cat.index)
            counts = x.loc[valid,col].value_counts().sort_index()
            stats.append(dict(sample=name,tool=col,available=int(valid.sum()),
                              missing=int((~valid & x[col].ne(0)).sum()),
                              residual=int(x[col].eq(0).sum())))
            if len(counts):
                counts.rename_axis('taxid').rename('N_1').to_csv(src/f'caller{i}.csv')
        table, = stage_regenerate_tables(src.parent,dict(table_reads_generator=cfg['pooling'],
            N_reads=cfg['depth'],max_genomes=cfg['cap'],seed=42,rescale_abundance=False)).values()
        plan = table.set_index(table.taxid.astype(int)).iloc[:,-1].astype(int)
        assert plan.sum()==100000 and 0<len(plan)<=200 and plan.gt(0).all()
        assert plan.index.is_unique and set(plan.index)<=set(cat.index)
        plan.rename_axis('taxid').rename('pairs').to_csv(root/name/'allocation.csv')
        if panel=='full':
            b = 100+8*(ord(name[1])-65)+int(name[2])
            j = ((b-100)//2)%2
        else:
            b,j = int(name[1]),int(name[2])
        rows = list(pairs(cat,plan,b,j,False))
        rng = np.random.default_rng([42,b,j])
        truth.extend(write(target,name,(rows[i] for i in rng.permutation(len(rows)))))
        print(name,len(plan),len(rows),flush=True)
    pd.DataFrame(stats).to_csv(root/'availability.csv',index=False)
    pd.DataFrame(truth,columns=['seq','sample','true']).to_csv(root/'train.csv.gz',index=False)
    combine(target)


if __name__=='__main__':
    panel = sys.argv[1]
    source = ROOT if panel=='full' else BASE
    cat = pd.read_csv(source/'catalog.csv',usecols=['species','acc','bases','contigs']).set_index('species')
    regenerate(panel,matrix('test',candidates(panel),'species'),cat)
