"""Replay the Series 07 sequence stream with the Series 08 disjoint sample keys."""
from pathlib import Path
import hashlib
import json
import os

import numpy as np
import pandas as pd

from hash08 import digest
from origins07 import template, source
from panel06 import BASE, vary


def pairs(catalog, counts, b, j, initial):
    for tax,n in counts.sort_index().items():
        rec = catalog.loc[tax]
        x = template(rec)
        if initial:
            assert rec.block==b
            x = source(rec,x)
            assert hashlib.sha256(x).hexdigest()==rec.input_hash
        gen = np.random.default_rng([72901,b,j,tax,0 if initial else 1])
        remaining = int(n)
        while remaining:
            starts = gen.integers(0,len(x)-319,4096)
            y = x[starts[:,None]+np.arange(320)]
            y = y[(y<4).all(axis=1)]
            if not len(y):
                raise ValueError(f'No callable window in {tax}')
            seq = vary(np.stack([y[:,:126],3-y[:,194:][:,::-1]]),.995,gen)
            m = min(len(y),remaining)
            a,c = BASE[seq[:,:m]].view('S126').reshape(2,m)
            for left,right in zip(a,c):
                yield tax,left,right
            remaining -= m


def write(folder, name, rows):
    truth = []
    with (folder/f'{name}.1.fq').open('xb') as a, (folder/f'{name}.2.fq').open('xb') as b:
        for i,(tax,x,y) in enumerate(rows):
            uid = f'{name}q{i:04d}'
            for stream,seq in [(a,x),(b,y)]:
                assert len(seq)==126
                stream.write(b'@'+uid.encode()+b'\n'+bytes(seq)+b'\n+\n'+b'I'*126+b'\n')
            truth.append((uid,name,tax))
    return truth


def combine(folder):
    with (folder/'queries.fa').open('xb') as qs:
        for mate in [1,2]:
            with (folder/f'all.{mate}.fq').open('xb') as out:
                for f in sorted(folder.glob(f'd*.{mate}.fq')):
                    data = f.read_bytes()
                    out.write(data)
                    lines = data.splitlines()
                    for uid,s in zip(lines[::4],lines[1::4]):
                        qs.write(b'>'+uid[1:]+f'/{mate}\n'.encode()+s+b'\n')
    (folder.parent/'inputs.json').write_text(json.dumps({f.name:digest(f) for f in sorted(folder.iterdir())},indent=2))


def replay(cat,b,j):
    part = cat[cat.block.eq(b)]
    w = (1.+part['rank'])**(-j)
    n = np.random.default_rng([72901,b,j]).multinomial(20000,w/w.sum())
    pool = list(pairs(cat,pd.Series(n,index=part.index),b,j,True))
    assert len(pool)==20000
    return [pool[t] for t in np.random.default_rng([82901,b,j]).permutation(len(pool))[:2000]]


if __name__=='__main__':
    base = Path(os.environ['u'])
    dest = Path(os.environ['v'])
    lock = json.loads((base/'design-lock.json').read_text())
    assert digest(base/'catalog.csv')==lock['catalog']
    assert digest(base/'distance.csv')==lock['partition']
    cat = pd.read_csv(base/'catalog.csv').set_index('species',drop=False)
    cat['input_hash'] = pd.read_csv(base/'distance.csv').set_index('species').input_hash
    audit = dest/'audit'
    audit.mkdir()
    write(audit,'d00',replay(cat,0,0))
    for f in audit.iterdir():
        assert digest(f)==digest(base/'development'/f.name)
    print('d00 sequence replay passed',flush=True)
    target = dest/'test/development'
    target.mkdir(parents=True)
    sealed = dest/'sealed'
    sealed.mkdir(mode=0o700)
    truth = []
    for b in lock['future']:
        group = cat[cat.block.eq(b)]
        assert len(group)==60 and group.split.eq('future').all() and group.identity.lt(1).all()
        for j in (0,1):
            truth.extend(write(target,f'd{b}{j}',replay(cat,b,j)))
            print(b,j,flush=True)
    combine(target)
    pd.DataFrame(truth,columns=['seq','sample','true']).to_csv(sealed/'truth.csv',index=False)
    (dest/'seal.sha256').write_text(digest(sealed/'truth.csv')+'\n')
