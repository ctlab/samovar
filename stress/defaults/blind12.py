"""Freeze Series 12 decisions before opening any evaluation labels."""
import json
import os
import time
from pathlib import Path
import numpy as np
import pandas as pd
from calls09 import ROOT, matrix, digest
from calibrate11 import names, select, levels
from fit09 import renamed
from encoding12 import split, design, forest
from samovar.scores import resolve_consensus


def run():
    initial = matrix('test',names,'pred')
    species = matrix('test',names,'species')
    train = matrix('full',names,'pred')
    proj = matrix('full',names,'species')
    labels = pd.read_csv(ROOT/'full/train.csv.gz',index_col='seq')
    assert labels.index.equals(train.index) and labels.index.equals(proj.index)
    assert initial.index.equals(species.index) and len(initial)==648000 and len(train)==1728000
    calls,scores,times,partitions = [],[],[],[]
    for idx,(s,y) in enumerate(labels.groupby('sample')):
        test = initial.loc[initial.index.str.startswith(s)]
        query = species.loc[test.index]
        matched,dist,pred = select(query,proj.loc[y.index],y)
        assert len(y)==16000 and len(test)==6000
        # The bootstrap only probes sensitivity to sampling query calls.
        # Precision and the simulated resolution vectors stay fixed.
        z = query.ne(0).to_numpy(dtype=np.int8)
        sim = proj.loc[y.index]
        lookup = {}
        for level in levels:
            sl = y.level==level
            block = sim.loc[sl]
            lookup[level] = (block.ne(0).mean().to_numpy(),
                ((block.eq(y.loc[sl,'true'],axis=0).sum()+.5)/(block.ne(0).sum()+1)).to_numpy())
        rng = np.random.default_rng([31204,idx])
        boot = z[rng.integers(len(z),size=(300,len(z)))].mean(axis=1)
        ix = np.abs(boot[:,None,:]-np.array([lookup[k][0] for k in levels])).mean(axis=2).argmin(axis=1)
        values = boot*np.array([lookup[k][1] for k in levels])[ix]
        for rule,estimate in pred.items():
            ordered = sorted(estimate.index,key=lambda k:(-estimate[k],k))
            stability = None
            if rule in ('calibrated','resolved'):
                positions = [names.index(k) for k in sorted(names)]
                winners = (values if rule=='calibrated' else boot)[:,positions].argmax(axis=1)
                stability = np.mean(winners==sorted(names).index(ordered[0]))
            scores.append(dict(sample=s,rule=rule,level=matched,selected=ordered[0],
                ordering=' '.join(ordered),gap=estimate[ordered[0]]-estimate[ordered[1]],stability=stability,
                **{f'dist_{k}':v for k,v in dist.items()},**estimate.to_dict()))
        x = renamed(test)
        out = pd.DataFrame(index=test.index)
        out['vote'] = resolve_consensus(x,list(x),{'strategy':'abstain'}).taxID_consensus.astype(int)
        part = pd.DataFrame(index=y.index)
        held = np.arange(len(y))%5==0
        part['held'] = held.astype(int)
        for tag,group in [('control',[100]),('matched',[matched]),('mixture',levels)]:
            subset = y.loc[~held & y.level.isin(group),'true']
            fit = split(subset)
            part[tag] = 0
            part.loc[subset.index,tag] = 2
            part.loc[fit,tag] = 1
            a = train.loc[fit,sorted(names)].to_numpy()
            b = test[sorted(names)].to_numpy()
            for categorical in [False,True]:
                key = ('indicator_' if categorical else '')+tag
                tic = time.perf_counter()
                f,t = design(a,b,categorical)
                call,proposal,p = forest(f,subset.loc[fit],t,42,(b==0).all(axis=1))
                times.append(dict(sample=s,model=key,n_fit=len(fit),width=f.shape[1],
                                  elapsed=time.perf_counter()-tic))
                out[key] = call
                out[key+'_proposal'] = proposal
                out[key+'_confidence'] = p
        assert out.notna().all().all() and part.loc[held].drop(columns='held').eq(0).all().all()
        calls.append(out)
        partitions.append(part)
        print(s,matched,flush=True)
    total = pd.concat(calls)
    assert total.index.equals(initial.index)
    total.to_csv(ROOT/'blind.csv.gz')
    pd.concat(partitions).to_csv(ROOT/'split.csv.gz')
    pd.DataFrame(scores).to_csv(ROOT/'selection.csv',index=False)
    pd.DataFrame(times).to_csv(ROOT/'timing.csv',index=False)
    files = ['blind.csv.gz','selection.csv','timing.csv','split.csv.gz','full/train.csv.gz',
             'full/sources.csv.gz','full/coverage.csv','full/inputs.json','test/inputs.json','seal.json']
    files += [f'{phase}/{k}/normalized.csv.gz' for k in names for phase in ('test','full')]
    scripts = ['design12.md','encoding12.py','blind12.py','calibrate11.py','simulate12.py','regenerate12.py']
    with (ROOT/'blind.json').open('x') as stamp:
        json.dump(dict(job=os.environ['SLURM_JOB_ID'],
                       code={k:digest(Path(__file__).with_name(k)) for k in scripts},
                       hashes={k:digest(ROOT/k) for k in files}),stamp,indent=2)


if __name__=='__main__':
    run()
