"""Lock disjoint assemblies and reproduce the masked sample geometry."""
from pathlib import Path
import hashlib
import os
import sys

import numpy as np
import pandas as pd
from origins07 import template, source
from prepare09 import replay, write, combine
from hash08 import digest
from references08 import write as reference_fasta

ROOT = Path(os.environ['z'])


def catalog():
    old = pd.read_csv(Path(os.environ['u'])/'catalog.csv')
    x = pd.read_csv(Path(os.environ['v'])/'sources/screen.csv')
    eligible = x.loc[x.eligible].sort_values('acc')
    chosen = eligible.iloc[np.random.default_rng(291226).permutation(len(eligible))[:960]].copy()
    assert len(chosen)==960
    chosen['block'] = np.repeat(np.arange(32),30)
    chosen['rank'] = np.tile(np.arange(30),32)
    chosen['identity'] = np.where(chosen.block%2==0,.94,.99)
    chosen['shape'] = (chosen.block//2)%2
    chosen['seed'] = 291226+chosen.block
    chosen['split'] = 'validation'
    old['block'] = -1
    old['split'] = 'background'
    cols = list(old.columns[:19])+['shape']
    old['shape'] = -1
    cat = pd.concat([old[cols],chosen[cols]],ignore_index=True)
    for field in ['species','sha256','acc']:
        assert cat[field].is_unique
    assert cat.groupby('split').size().to_dict()=={'background':1037,'validation':960}
    cat.to_csv(ROOT/'catalog.csv',index=False)
    reference_fasta(ROOT,cat,Path('../samovar/genomes/taxdump'),expected=1997)


def inputs():
    cat = pd.read_csv(ROOT/'catalog.csv').set_index('species',drop=False)
    sel = cat[cat.split.eq('validation')]
    dest = ROOT/'test/development'
    dest.mkdir(parents=True)
    sealed = ROOT/'sealed'
    sealed.mkdir(mode=0o700)
    truth,obs = [],[]
    for block,part in sel.groupby('block'):
        assert len(part)==30
        for t,r in part.iterrows():
            x = template(r)
            y = source(r,x)
            ok = x<4
            ident = (y[ok]==x[ok]).mean()
            assert abs(ident-r.identity)<.002 and ident<1
            cat.loc[t,'input_hash'] = hashlib.sha256(y).hexdigest()
            obs.append((t,block,ident,ok.sum()/r.bases,cat.loc[t,'input_hash']))
        # Offset the random streams from every previous block.
        b = 100+int(block)
        tmp = cat.loc[part.index].copy()
        tmp['block'] = b
        rows = replay(tmp,b,int(part['shape'].iloc[0]))
        truth.extend(write(dest,f'd{chr(65+block//8)}{block%8}',rows))
        print(block,len(rows),flush=True)
    combine(dest)
    pd.DataFrame(truth,columns=['seq','sample','true']).to_csv(sealed/'truth.csv',index=False)
    (ROOT/'seal.sha256').write_text(digest(sealed/'truth.csv')+'\n')
    audit = pd.DataFrame(obs,columns=['species','block','identity','callable','hash'])
    assert audit['hash'].is_unique
    audit.to_csv(ROOT/'identity.csv',index=False)


if __name__=='__main__':
    {'catalog':catalog,'inputs':inputs}[sys.argv[1]]()
