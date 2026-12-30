"""Join the frozen outputs to the hidden source table and compute paired outcomes."""
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
from calls09 import ROOT as r, matrix, species_map, digest
from calibrate11 import names
from profile11 import genome, md, profile_scores, lengths


def release():
    ledger = json.loads((r/'blind.json').read_text())
    assert ledger['job']!=os.environ['SLURM_JOB_ID']
    for k,value in ledger['hashes'].items():
        assert digest(r/k)==value,k
    for k,value in ledger['code'].items():
        assert digest(Path(__file__).with_name(k))==value
    for k,value in json.loads((r/'seal.json').read_text()).items():
        assert digest(r/'sealed'/k)==value
    labels = pd.read_csv(r/'sealed/truth.csv.gz',index_col='seq')
    catalog = pd.read_csv(r/'sealed/sources.csv')
    indexed = set(lengths)
    assert catalog.species.isin(indexed).equals(catalog.member)
    for k,n in catalog[['species','bases']].drop_duplicates().itertuples(index=False,name=None):
        assert lengths.setdefault(k,n)==n
    choices = pd.read_csv(r/'selection.csv')
    raw = pd.read_csv(r/'blind.csv.gz',index_col='seq')
    single = matrix('test',names,'species')
    assert labels.index.equals(raw.index) and labels.index.equals(single.index)
    _,_,species = species_map()
    raw['vote'] = raw.vote.map(species)
    predictions = single.join(raw,validate='1:1')
    methods = [k for k in predictions if not k.endswith(('_proposal','_confidence'))]
    ranks,metrics,vectors,parts = [],[],[],[]
    for s,y in labels.groupby('sample'):
        a = predictions.loc[y.index]
        cat = catalog[catalog['sample']==s].set_index('species')
        assert len(y)==6000 and len(cat)==80 and set(cat.index)==set(y.true)
        seen = y.true.isin(indexed)
        meta = {k:cat[k].iloc[0] for k in ['group','identity','alpha','coverage']}
        meta['mass'] = seen.mean()
        gold = genome(y.true.value_counts(),s)
        valid = genome(y.loc[seen,'true'].value_counts(),s)
        correct = a[names].eq(y.true,axis=0).sum()
        leader = sorted(names,key=lambda k:(-correct[k],k))[0]
        for row in choices[choices['sample']==s].itertuples(index=False):
            winner = row.selected
            ranks.append(dict(sample=s,rule=row.rule,level=row.level,selected=winner,
                leader=leader,agreement=winner==leader,tied=correct[winner]==correct.max(),
                gap=row.gap,stability=row.stability,correct=correct[winner],best=correct.max(),
                regret=(correct.max()-correct[winner])/60,**meta))
        profile = {'truth':gold}
        for method in methods:
            x = a[method]
            assert x.isin([0,*indexed]).all()
            counts = x[x>0].value_counts()
            estimate = genome(counts,s)
            profile[method] = estimate
            row = profile_scores(estimate,gold,md,md).iloc[0].to_dict()
            if not row['tp']:
                row['f1'] = 0.
            if not len(counts):
                row.update(reason='empty',r2=np.nan,bray_curtis=np.nan,l1_norm=np.nan)
            subtotal = profile_scores(estimate,valid,md,md).iloc[0] if len(counts) else None
            brier,ece = np.nan,np.nan
            if method+'_proposal' in a:
                prop = a[method+'_proposal']
                ok = prop!=0
                confidence = a.loc[ok,method+'_confidence'].to_numpy()
                err = prop[ok].eq(y.true[ok]).to_numpy()-confidence
                if len(err):
                    brier = np.mean(err**2)
                    ece = np.abs(np.bincount(np.minimum((confidence*10).astype(int),9),weights=err)).sum()/len(err)
            for key,mask in [('covered',seen),('absent',~seen)]:
                xx = x[mask]
                right = int(xx.eq(y.true[mask]).sum())
                parts.append(dict(sample=s,method=method,source=key,n=len(xx),correct=right,
                            wrong=int(xx.ne(0).sum())-right,unresolved=int(xx.eq(0).sum()),**meta))
                if key=='absent':
                    assert right==0
            metrics.append(dict(row,method=method,correct=x.eq(y.true).sum(),
                wrong=(x.ne(0)&x.ne(y.true)).sum(),unresolved=x.eq(0).sum(),
                brier=brier,ece=ece,covered_f1=subtotal.f1 if subtotal is not None else 0,
                covered_r2=subtotal.r2 if subtotal is not None else np.nan,**meta))
        common = pd.DataFrame({k:df.set_index('taxid')['N_'+s] for k,df in profile.items()}).fillna(0)
        ref = common.truth
        for row in metrics[-len(methods):]:
            p = common[row['method']]
            row['common_r2'] = 1-((ref-p)**2).sum()/((ref-ref.mean())**2).sum() if p.sum() else np.nan
        for k,df in profile.items():
            vectors.extend((s,k,t,val) for t,val in df.itertuples(index=False,name=None))
    scores = pd.DataFrame(metrics)
    ranking = pd.DataFrame(ranks)
    assert len(scores)==108*len(methods) and len(ranking)==540
    assert (scores.correct+scores.wrong+scores.unresolved).eq(6000).all()
    scores.to_csv(r/'profiles.csv',index=False)
    ranking.to_csv(r/'ranking.csv',index=False)
    pd.DataFrame(parts).to_csv(r/'membership.csv',index=False)
    pd.DataFrame(vectors,columns=['sample','method','species','fraction']).to_csv(r/'vectors.csv.gz',index=False)
    (r/'release.json').write_text(json.dumps(dict(job=os.environ['SLURM_JOB_ID'],freeze=ledger['job'],
                                     ledger=digest(r/'blind.json'),seal=digest(r/'seal.json'))))
    print(ranking.groupby(['coverage','rule'])[['tied','regret']].mean())
    print(scores.groupby(['coverage','method'])[['f1','r2','common_r2']].mean())


if __name__=='__main__':
    release()
