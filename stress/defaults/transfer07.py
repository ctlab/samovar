"""Frozen comparison on held-out accession-derived templates. One block per Slurm job."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd
import yaml

from grid07 import assess
from modes07 import context
from origins07 import template, source
from panel06 import BASE, TOOLS, KRAKEN, allocate, vary


def settings(w, cases):
    result = []
    for case in cases:
        run = w/case/'run'
        stages = yaml.safe_load((run/'.hydra/config.yaml').read_text())['stage_configs']
        cfg = {}
        for stage, names in [('annotation2iss','N_reads max_genomes seed table_reads_generator rescale_abundance'),
                             ('reprofiling','reprofiler feature_importance cores'),('qc','qc_initial qc_generated')]:
            used = yaml.safe_load((run/'.log/configs'/f'config_{stage}.yaml').read_text())
            for key in names.split():
                assert used[key]==stages[stage][key]
                cfg[key] = used[key]
        assert cfg['table_reads_generator']=='concat_weighted' and cfg['seed']==42
        assert cfg['reprofiler']=='rfc2' and cfg['cores']==1 and cfg['feature_importance']=='builtin'
        assert not any(cfg[k] for k in ['qc_initial','qc_generated','rescale_abundance'])
        result.append(dict(case=case,**cfg))
    return pd.DataFrame(result)


def classify(tmp, db, catalog, count, b, j, initial):
    # One stream per taxon. A shorter arm uses a prefix of exactly the same fragments.
    r1,r2 = tmp/'1.fa',tmp/'2.fa'
    actual = []
    ids = []
    t = time.perf_counter()
    with r1.open('wb') as a, r2.open('wb') as c:
        for tax,n in count.sort_index().items():
            rec = catalog.loc[tax]
            x = template(rec)
            if initial:
                assert rec.split=='transfer' and rec.block==b
                x = source(rec,x)
                assert hashlib.sha256(x).hexdigest()==rec.input_hash
            gen = np.random.default_rng([72901,b,j,tax,0 if initial else 1])
            emitted = 0
            while emitted<n:
                m = min(n-emitted,4096)
                starts = gen.integers(0,len(x)-319,4096)
                y = x[starts[:,None]+np.arange(320)]
                y = y[(y<4).all(axis=1)]
                if not len(y):
                    raise ValueError(f'No callable window in {tax}')
                seq = vary(np.stack([y[:,:126],3-y[:,194:][:,::-1]]),.995,gen)
                m = min(len(y),m)
                for dest,part in zip((a,c),seq):
                    chunk = BASE[part[:m]].view('S126').ravel()
                    dest.writelines(b'>'+str(len(ids)+i).encode()+b'\n'+s+b'\n' for i,s in enumerate(chunk))
                emitted += m
                ids.extend([tax]*m)
            actual.append(emitted)
    assert sum(actual)==count.sum()
    sim = time.perf_counter()-t
    calls = {}
    t = time.perf_counter()
    for i,tool in enumerate(TOOLS):
        raw = tmp/'out'
        subprocess.run([KRAKEN,'--db',db/str(i),'--threads','1','--paired','--output',raw,r1,r2],check=True)
        col = pd.read_csv(raw,sep='\t',header=None,usecols=[1,2])
        assert np.array_equal(col[1],np.arange(len(ids)))
        calls[tool] = col[2].replace(1,0).to_numpy()
        assert np.isin(calls[tool],[0,*catalog.index]).all()
    return pd.DataFrame(calls),np.array(ids),sim,time.perf_counter()-t


def go(w,b,tmp,cases):
    lock = json.loads(Path(__file__).with_name('policy07.json').read_text())
    cfg = settings(w,cases)
    arms = list(zip(cfg.max_genomes.astype(int),cfg.N_reads))
    assert arms==[(100,1000000),(200,100000),(300,10000),(300,10000),(300,1000000)]
    assert arms[2]==(lock['k'],lock['d'])
    arms = [arms[0],arms[1],arms[2],arms[4]]
    root = w/'reserved'
    catalog = pd.read_csv(root/'catalog.csv').set_index('species',drop=False)
    audit = pd.read_csv(root/'distance.csv').set_index('species')
    catalog['input_hash'] = audit.input_hash
    part = catalog[catalog.block.eq(b)]
    assert len(part)==[60,100,140][b%3] and audit.loc[part.index].all_parent.all()
    db = tmp/'indexes'
    for k in (0,1):
        shutil.copytree(w/'indexes'/str(k),db/str(k))
        inside = set(pd.read_table(db/str(k)/'seqid2taxid.map',header=None)[1])
        assert inside==set(catalog.index[catalog[f'index{k}']])
    for shape in (0,1):
        dest = w/f'transfer-{b}-{shape}'
        dest.mkdir()
        cfg.to_csv(dest/'settings.csv',index=False)
        weight = (1.+part['rank'])**(-shape)
        rare = part.index[part['rank']>=.8*len(part)]
        count = pd.Series(np.random.default_rng([72901,b,shape]).multinomial(20000,weight/weight.sum()),index=part.index)
        test,y,gen,ann = classify(tmp,db,catalog,count,b,shape,True)
        assert np.array_equal(pd.Series(y).value_counts().reindex(part.index,fill_value=0),count)
        test.assign(true=y).value_counts().rename('rows').reset_index().to_csv(dest/'evaluation.csv',index=False)
        raw = test.value_counts().rename('rows').reset_index()
        info = context([raw])
        print('observed',b,shape,info,flush=True)
        plans = {(k,d):allocate(tmp/f'a{shape}-{k}-{d}',test,k,d) for k,d in arms}
        pd.concat(plans,axis=1).fillna(0).to_csv(dest/'allocation.csv')
        results = []
        # Rotate order across blocks. Generate and annotate each arm independently for timing.
        for r in range(len(arms)):
            k,d = arms[(b+shape+r)%len(arms)]
            plan = plans[k,d]
            pool,true,sim,sec = classify(tmp,db,catalog,plan,b,shape,False)
            pool['true'] = true
            assert pool.true.value_counts().to_dict()==plan.to_dict()
            train = pool.sample(frac=1,random_state=42).reset_index(drop=True)
            out = assess(train,test,y,rare)
            assert out['fit_rows']==d*4//5
            out.update(block=b,shape=shape,s=len(part),identity=audit.loc[part.index].identity_real.mean(),
                       coverage=(part.index0|part.index1).mean(),k=k,d=d,initial_sec=gen+ann,
                       generation_sec=sim,annotation_sec=sec,total=sim+sec+out['seconds'],allocated=len(plan),
                       rare=np.isin(rare,plan.index).mean(),recovered=np.isin(part.index,plan.index).sum(),
                       left=(test[TOOLS[0]]==y).mean(),right=(test[TOOLS[1]]==y).mean(),**info)
            results.append(out)
            print('finished',b,shape,k,d,out['accuracy'],out['total'],flush=True)
            pd.DataFrame(results).to_csv(dest/'metrics.csv',index=False)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as loc:
        go(Path(sys.argv[1]),int(sys.argv[-1]),Path(loc),sys.argv[2:-1])
