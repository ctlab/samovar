"""Cross template identity and species membership on paired 80-slot communities."""
import hashlib
import json
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from origins07 import template, source
from prepare09 import pairs, write, combine
from hash08 import digest

root = Path(os.environ['r'])
src = Path(os.environ['z'])
hidden = root/'sealed'
dest = root/'test/development'


def groups():
    catalog = pd.read_csv(src/'catalog.csv')
    pool = pd.read_csv(Path(os.environ['v'])/'sources/screen.csv')
    novel = pool[pool.eligible & ~pool.species.isin(catalog.species) &
                 ~pool.sha256.isin(catalog.sha256)].sort_values('acc')
    covered = catalog[catalog.split=='validation'].sort_values('acc')
    rng = np.random.default_rng(311226)
    x = covered.iloc[rng.permutation(len(covered))].copy()
    y = novel.iloc[rng.permutation(len(novel))[:480]].copy()
    x['slot'] = np.tile(np.arange(80),12)
    # Randomly rotate which member of each abundance quartet is replaced first.
    slot = np.array([4*i+rng.permutation(4)[:2] for i in range(20*12)])%80
    y['slot'] = slot.reshape(12,20,2).transpose(0,2,1).ravel()
    for a,n in [(x,80),(y,40)]:
        a['group'] = np.repeat(np.arange(12),n)
        a['replacement'] = np.tile(np.arange(n)//20+1,12) if n==40 else 0
    q = pd.concat([x,y],ignore_index=True)
    assert q.species.is_unique and q.sha256.is_unique and len(q)==1440
    q['in_catalog'] = q.species.isin(catalog.species)
    q['genus_in_catalog'] = q.genus.isin(catalog.genus)
    return q.set_index('species',drop=False)


def generate(shard):
    q = groups()
    log,truth = [],[]
    for b in range(shard,12,4):
        rng = np.random.default_rng([31201,b])
        alpha = [.65,1.3][b%2]
        weights = (1.+np.arange(80))**(-alpha)
        # One guaranteed pair per slot, then a multinomial allocation.
        n = 1+rng.multinomial(5920,weights/weights.sum())
        part = q.loc[q.group==b].copy()
        counts = pd.Series(n[part.slot],index=part.index)
        part['block'] = 3000+b
        part['seed'] = 31200+b
        order = rng.permutation(6000)
        for i,identity in enumerate([.93,.97,.99]):
            part['identity'] = identity
            for tax,row in part.iterrows():
                x = template(row)
                y = source(row,x)
                valid = x<4
                identical = np.count_nonzero((x==y)&valid)
                ani = identical/valid.sum()
                assert np.array_equal(x==4,y==4) and abs(ani-identity)<.002
                part.loc[tax,'observed'] = ani
                part.loc[tax,'input_hash'] = hashlib.sha256(y).hexdigest()
            pool = {k:[] for k in part.index}
            for record in pairs(part,counts,3000+b,0,True):
                pool[record[0]].append(record)
            for replace in range(3):
                sample = f'd{chr(71+b)}{3*i+replace}'
                chosen = part[part.replacement<=replace].drop_duplicates('slot',keep='last').sort_values('slot')
                assert len(chosen)==80 and chosen.in_catalog.sum()==80-20*replace
                rows = []
                for key,row in chosen.iterrows():
                    assert len(pool[key])==n[row.slot]
                    rows.extend(pool[key])
                    log.append(dict(sample=sample,group=b,slot=row.slot,species=key,acc=row.acc,
                        bases=row.bases,sha256=row.sha256,input_hash=row.input_hash,alpha=alpha,
                        identity=identity,observed=row.observed,coverage=1-replace/4,
                        member=row.in_catalog,genus_member=row.genus_in_catalog,pairs=n[row.slot]))
                truth.extend(write(dest,sample,(rows[j] for j in order)))
            print(b,identity,flush=True)
    pd.DataFrame(truth,columns=['seq','sample','true']).to_csv(hidden/f'part{shard}.csv.gz',index=False)
    pd.DataFrame(log).to_csv(hidden/f'source{shard}.csv',index=False)


def seal():
    q = pd.concat(pd.read_csv(hidden/f'part{i}.csv.gz') for i in range(4)).sort_values('seq')
    c = pd.concat(pd.read_csv(hidden/f'source{i}.csv') for i in range(4)).sort_values(['sample','slot'])
    assert len(q)==648000 and q.seq.is_unique and q.groupby('sample').true.nunique().eq(80).all()
    assert c.groupby(['group','slot']).pairs.nunique().eq(1).all()
    assert c.groupby('species').group.nunique().eq(1).all()
    assert c.groupby(['sample','species']).pairs.sum().equals(
        q.groupby(['sample','true']).size().rename_axis(['sample','species']))
    combine(dest)
    q.to_csv(hidden/'truth.csv.gz',index=False)
    c.to_csv(hidden/'sources.csv',index=False)
    sealed = {k:digest(hidden/k) for k in ('truth.csv.gz','sources.csv')}
    (root/'seal.json').write_text(json.dumps(sealed))
    print(len(q),len(c),len(sealed))


if __name__=='__main__':
    if sys.argv[1]=='seal':
        seal()
    else:
        generate(int(sys.argv[1]))
