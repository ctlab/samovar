"""Per-profile SAMOVAR scores in genome equivalents. No pooled zero padding."""
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from calls09 import species_map
from samovar.profiles import change_basis, metadata
from samovar.scores import profile_scores

h = Path(os.environ['h'])
z = Path(os.environ['z'])
cat = pd.read_csv(z/'catalog.csv').set_index('species')
lengths = cat.bases.to_dict()
md = metadata(dict(basis='organisms',unit='fraction',normalization='classified'))



def genome(values, sample, native=False):
    col = 'N_'+sample
    x = values[values>0].rename_axis('taxid').rename(col).reset_index()
    if native:
        assert len(x)==0 or abs(x[col].sum()-100)<.01, (sample,x[col].sum())
        if len(x):
            x[col] /= x[col].sum()
        return x
    if len(x)==0:
        return x
    out,_ = change_basis(x,metadata(), 'organisms',lengths)
    independent = values/values.index.map(lengths).to_numpy()
    assert np.allclose(independent/independent.sum(),out[col])
    return out


def evaluate(arm):
    fresh = arm=='fresh'
    truth = pd.read_csv((h/'fresh' if fresh else z)/'sealed/truth.csv',index_col='seq')
    design = pd.read_csv(h/'fresh/sealed/catalog.csv').set_index('species') if fresh else cat
    _,_,species = species_map()
    if arm in ('base','drop'):
        source = z if arm=='base' else h/'drop'
        pred = pd.read_csv(source/'full/predictions.csv.gz',index_col='seq')
        pred = pred.join(pd.read_csv(h/f'{arm}-switch.csv.gz',index_col='seq'),validate='1:1')
    elif arm in ('cal','fresh'):
        pred = pd.read_csv(h/f'{arm}-calls.csv.gz',index_col='seq')
        if fresh:
            profiles = pd.read_csv(h/'fresh-native.csv')
    else:
        raise ValueError(arm)
    if arm=='base':
        diag = pd.read_csv(h/'diagnostic.csv.gz',index_col='seq')
        assert diag['default'].equals(pred['common-metax'])
        pred = pred.join(diag.drop(columns='default').rename(columns={'0.95':'mx95','0.90':'mx90'}))
        profiles = pd.read_csv(h/'native.csv')
        assert set(profiles['rank'])=={'species'}
    assert pred.index.equals(truth.index) and not pred.isna().any().any()
    pred = pred.apply(lambda c:c.map(species))
    rows, vectors, fragments = [], [], []
    for sample,y in truth.groupby('sample'):
        block = (ord(sample[1])-(69 if fresh else 65))*8+int(sample[2])
        community = design[design.block==block]
        assert len(community)==(15 if fresh else 30) and set(y.true)==set(community.index)
        target = (1.+community['rank'])**(-int(community['shape'].iloc[0]))
        realized = y.true.value_counts()
        reference = {key:genome(q,sample) for key,q in [('realized',realized),('target',target)]}
        calls = pred.loc[y.index]
        choices = {}
        for tag in calls:
            a = calls[tag]
            counts = a[a!=0].value_counts()
            correct = a.eq(y.true).sum()
            fragments.append(dict(sample=sample,tool=tag,total=len(y),correct=correct,
                wrong=int(a.ne(0).sum()-correct),unresolved=int(a.eq(0).sum())))
            choices[tag] = (counts,False,a.eq(0).mean())
            if tag in ('vote','rfc2','switch','rank_switch','calibrated','mixture','matched','common-kraken2'):
                retained = counts[counts>=2]
                choices[tag+'_min2'] = (retained,False,1-retained.sum()/len(y))
        if arm=='base' or fresh:
            modes = [('default','common-metax')] if fresh else [('default','common-metax'),('0.95','mx95'),('0.90','mx90')]
            for key,caller in modes:
                data = profiles[(profiles['sample']==sample)&(profiles['mode']==key)]
                assert data.taxid.is_unique
                choices['profile_'+key] = (data.set_index('taxid').abundance,True,calls[caller].eq(0).mean())
        for tool,(vals,native,unresolved) in choices.items():
            estimate = genome(vals,sample,native)
            for ref, gold in reference.items():
                scores = profile_scores(estimate,gold,md,md).iloc[0].to_dict()
                if not len(estimate):
                    scores.update(f1=0,r2=np.nan,l1_norm=np.nan,bray_curtis=np.nan,reason='empty prediction')
                if scores['tp']==0:
                    scores['f1']=0.
                if len(estimate):
                    assert np.isclose(scores['l1_norm'],2*scores['bray_curtis'])
                rows.append(dict(scores,tool=tool,truth=ref,arm=arm,native=native,
                    unassigned=unresolved,identity=community.identity.iloc[0],shape=community['shape'].iloc[0]))
            for t,value in estimate.itertuples(index=False,name=None):
                vectors.append((sample,tool,int(t),value))
        for ref, gold in reference.items():
            vectors.extend((sample,ref,int(t),value) for t,value in gold.itertuples(index=False,name=None))
    out = pd.DataFrame(rows)
    out.to_csv(h/f'{arm}-profiles.csv',index=False)
    pd.DataFrame(vectors,columns=['sample','tool','species','fraction']).to_csv(h/f'{arm}-vectors.csv.gz',index=False)
    pd.DataFrame(fragments).to_csv(h/f'{arm}-fragments.csv',index=False)
    print(out[out.truth=='realized'].groupby('tool')[['f1','r2','bray_curtis','fp','unassigned']].mean().round(5))


if __name__=='__main__':
    evaluate(sys.argv[1])
