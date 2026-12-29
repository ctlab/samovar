"""Reproduce the already disclosed Series 07 pairs and subsample without using labels."""
import hashlib
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
import pandas as pd

from transfer07 import classify


def prepare(w, root, tmp):
    cat = pd.read_csv(w/'reserved/catalog.csv').set_index('species',drop=False)
    audit = pd.read_csv(w/'reserved/distance.csv').set_index('species')
    cat['input_hash'] = audit.input_hash
    assert cat.groupby('split').size().to_dict()==dict(background=197,transfer=600,future=240)
    assert cat.species.is_unique and cat.sha256.is_unique and audit.input_hash.is_unique
    near = pd.read_csv(w/'reserved/near.csv')
    assert (near.blockA==near.blockB).all()
    db = tmp/'indexes'
    for k in (0,1):
        shutil.copytree(w/'indexes'/str(k),db/str(k))
    target = root/'development'
    target.mkdir()
    truth = []
    design = []
    for b in range(6):
        group = cat[cat.block.eq(b)]
        assert group.split.eq('transfer').all()
        for shape in (0,1):
            weights = (1.+group['rank'])**(-shape)
            counts = pd.Series(np.random.default_rng([72901,b,shape]).multinomial(
                20000,weights/weights.sum()),index=group.index)
            calls,y,_,_ = classify(tmp,db,cat,counts,b,shape,True)
            earlier = pd.read_csv(w/f'transfer-{b}-{shape}/evaluation.csv')
            keys = list(earlier.columns[:-1])
            assert calls.assign(true=y).value_counts().sort_index().equals(earlier.set_index(keys).rows.sort_index())
            key = f'd{b}{shape}'
            keep = np.random.default_rng([82901,b,shape]).permutation(len(y))[:2000]
            ids = [f'{key}q{a:04d}' for a in range(len(keep))]
            truth.extend(zip(ids,[key]*len(ids),y[keep]))
            for side in (1,2):
                lines = (tmp/f'{side}.fa').read_bytes().splitlines()
                with (target/f'{key}.{side}.fq').open('xb') as fd:
                    for uid,pos in zip(ids,keep):
                        assert lines[pos*2]==b'>'+str(pos).encode()
                        seq = lines[pos*2+1]
                        fd.write(b'@'+uid.encode()+b'\n'+seq+b'\n+\n'+b'I'*len(seq)+b'\n')
            design.append(dict(sample=key,block=b,shape=shape,n=len(ids),sources=len(group),
                               realized=len(set(y[keep])),host=0,repeat=1,identity=group.identity.iloc[0]))
            print(key,len(ids),flush=True)
    for i in [1,2]:
        with (target/f'all.{i}.fq').open('xb') as dest:
            for f in sorted(target.glob(f'd*.{i}.fq')):
                dest.write(f.read_bytes())
    with (target/'queries.fa').open('wb') as dest:
        for i in [1,2]:
            lines = (target/f'all.{i}.fq').read_bytes().splitlines()
            for id_,seq in zip(lines[::4],lines[1::4]):
                dest.write(b'>'+id_[1:]+b'/'+str(i).encode()+b'\n'+seq+b'\n')
    pd.DataFrame(truth,columns=['seq','sample','true']).to_csv(root/'dev-truth.csv',index=False)
    pd.DataFrame(design).to_csv(root/'design.csv',index=False)
    pd.DataFrame([(f.name,hashlib.sha256(f.read_bytes()).hexdigest()) for f in sorted(target.iterdir())],
                 columns=['name','sha256']).to_csv(root/'inputs.csv',index=False)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as loc:
        prepare(Path(sys.argv[1]),Path(sys.argv[2]),Path(loc))
