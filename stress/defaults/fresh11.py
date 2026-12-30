"""Separate simulation from blind allocation for the fresh transfer check."""
import os
import sys
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from origins07 import source, template
from prepare09 import replay, write, combine
from hash08 import digest
from calls09 import matrix, candidates, LOCK
from panel06 import stage_regenerate_tables

z = Path(os.environ['z'])
work = Path(os.environ['h'])/'fresh'
base = Path(os.environ['u'])


def simulate():
    bg = pd.read_csv(base/'catalog.csv')
    bg = bg[bg.split=='background'].sort_values('acc')
    assert len(bg)==197
    cat = bg.iloc[np.random.default_rng(301226).permutation(len(bg))[:180]].copy()
    assert len(cat)==cat.species.nunique()==cat.sha256.nunique()==180
    cat = cat.set_index('species',drop=False)
    cat['block'] = np.repeat(np.arange(12),15)
    cat['rank'] = np.tile(np.arange(15),12)
    cat['shape'] = (cat.block//2)%2
    cat['identity'] = np.where(cat.block%2==0,.955,.980)
    cat['seed'] = 301226+cat.block
    cat['sample'] = [f'd{chr(69+b//8)}{b%8}' for b in cat.block]
    out = work/'test/development'
    out.mkdir()
    sealed = work/'sealed'
    sealed.mkdir(mode=0o700)
    truth = []
    for _,row in cat.iterrows():
        x = template(row)
        y = source(row,x)
        obs = 1-(x!=y).sum()/(x<4).sum()
        assert abs(obs-row.identity)<.002 and obs<1
        cat.loc[row.species,'measured'] = obs
        cat.loc[row.species,'input_hash'] = hashlib.sha256(y).hexdigest()
    for b,group in cat.groupby('block'):
        sample = group['sample'].iloc[0]
        block = 800+b
        rows = replay(group.assign(block=block),block,int(group['shape'].iloc[0]))
        truth.extend(write(out,sample,rows))
    combine(out)
    cat.to_csv(sealed/'catalog.csv',index=False)
    pd.DataFrame(truth,columns=['seq','sample','true']).to_csv(sealed/'truth.csv',index=False)
    (work/'seal.sha256').write_text(digest(sealed/'truth.csv')+'\n'+digest(sealed/'catalog.csv')+'\n')
    print(len(truth),len(cat),flush=True)


def allocate():
    ids = pd.read_csv(z/'catalog.csv',usecols=['species']).species
    x = matrix('test',candidates('full'),'species')
    assert len(x)==24000
    cfg = LOCK['model']
    for sample,a in x.groupby(x.index.str[:3]):
        folder = work/'pool'/sample
        src = folder/'initial_abundance'
        src.mkdir(parents=True)
        for i,col in enumerate(a):
            cnt = a.loc[a[col].isin(ids),col].value_counts().sort_index()
            if len(cnt):
                cnt.rename_axis('taxid').rename('N_1').to_csv(src/f'caller{i}.csv')
        table, = stage_regenerate_tables(folder,dict(table_reads_generator=cfg['pooling'],
            N_reads=cfg['depth'],max_genomes=cfg['cap'],seed=42,rescale_abundance=False)).values()
        plan = table.set_index(table.taxid.astype(int)).iloc[:,-1].astype(int)
        assert plan.sum()==100000 and plan.gt(0).all() and plan.index.is_unique
        plan.rename_axis('taxid').rename('pairs').to_csv(folder/'allocation.csv')


if __name__=='__main__':
    {'simulate':simulate,'allocate':allocate}[sys.argv[1]]()
