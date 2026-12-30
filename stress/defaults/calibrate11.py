"""Blind tool ranking and SAMOVAR prediction on regenerated examples only."""
from pathlib import Path
import json
import os
import time
import numpy as np
import pandas as pd
from sklearn.isotonic import IsotonicRegression
from samovar.reprofiling import train_models
from samovar.reprofilers import profile_tables_with_model
from calls09 import ROOT, matrix, digest
from fit09 import renamed

levels = [100,99,97,94]
names = json.loads((Path(os.environ['z'])/'order.json').read_text())['full']


def select(query, simulated, y):
    coverage = query.ne(0).mean()
    rates, quality, error = {}, {}, {}
    for level in levels:
        table = simulated.loc[y.level==level]
        tp = table.eq(y.loc[table.index,'true'],axis=0).sum()
        rates[level] = tp/len(table)
        quality[level] = (tp+.5)/(table.ne(0).sum()+1)
        error[level] = (table.ne(0).mean()-coverage).abs().mean()
    matched = min(levels,key=error.get)
    return matched, error, dict(raw=rates[100], resolved=coverage,
        matched=rates[matched], calibrated=coverage*quality[matched],
        fixed=pd.Series({k:float(k==names[0]) for k in names}))


def train(x, y, test, held):
    start = time.perf_counter()
    train = renamed(x).assign(true=y).sample(frac=1,random_state=42).reset_index(drop=True)
    model,_,_,cols = train_models(train,methods='rfc2',abstain=True,n_estimators=80,
        min_confidence=0,random_state=42,n_jobs=1,gpu=False)
    assert 'true' not in cols and 'sample' not in cols and len(cols)==7
    assert 'seq' not in cols and model.samovar_abstain_
    elapsed = time.perf_counter()-start
    combined = pd.concat([held,test],ignore_index=True)
    raw = renamed(combined).reset_index(names='seq')
    start = time.perf_counter()
    out = profile_tables_with_model({'profile':raw},model)['profile_reprofiled']
    duration = time.perf_counter()-start
    assert len(out)==len(combined) and out.seq.equals(raw.seq)
    return out.taxid_SAMOVAR.astype(int).to_numpy(),out.taxid_SAMOVAR_confidence.to_numpy(),elapsed,duration


def experiment():
    samples = 12 if ROOT.name=='fresh' else 32
    query = matrix('test',names,'pred')
    query_species = matrix('test',names,'species')
    train_x = matrix('full',names,'pred')
    train_s = matrix('full',names,'species')
    labels = pd.read_csv(ROOT/'full/train.csv.gz',index_col='seq')
    assert labels.index.equals(train_x.index) and labels.index.equals(train_s.index)
    assert len(labels)==24000*samples and len(query)==2000*samples
    assert query.index.equals(query_species.index)
    outcomes, scores, times, calibrations = [],[],[],[]
    for sample,y in labels.groupby('sample'):
        test = query[query.index.str.startswith(sample)]
        x = train_x.loc[y.index]
        matched, distances, predictions = select(query_species.loc[test.index],train_s.loc[y.index],y)
        for rule,values in predictions.items():
            ordered = sorted(values.index,key=lambda k:(-values[k],k.encode()))
            scores.append(dict(sample=sample,rule=rule,level=matched,selected=ordered[0],
                ordering=' '.join(ordered),gap=values[ordered[0]]-values[ordered[1]],
                **{f'dist_{k}':v for k,v in distances.items()},**values.to_dict()))
        # The same position and its three counterparts never straddle
        # the outer calibration split. No evaluation labels are visible.
        withheld = np.arange(len(y))%5==0
        assert withheld.sum()==4800 and y.level.value_counts().eq(6000).all()
        out = pd.DataFrame(index=test.index)
        for label,levels_used in [('control',[100]),('matched',[matched]),('mixture',levels),
                                  ('recoded',levels)]:
            use = ~withheld & y.level.isin(levels_used)
            a,b,c = x.loc[use],test,x.loc[withheld]
            if label=='recoded':
                ids = np.unique(pd.concat([x,test]).to_numpy())
                ids = ids[ids!=0]
                mapping = dict(zip(ids,np.random.default_rng(42).permutation(ids)))
                mapping[0] = 0
                def recode(df):
                    return df.apply(lambda col: col.map(mapping))
                a,b,c = recode(a),recode(b),recode(c)
            call, conf, elapsed, apply = train(a,y.loc[use,'true'],b,c)
            times.append(dict(sample=sample,model=label,n=len(a),fit_s=elapsed,
                apply_s=apply,n_apply=len(call),job=os.environ['SLURM_JOB_ID']))
            q = call[-len(test):]
            p = conf[-len(test):]
            out[label] = np.where(p>=2/3,q,0)
            if label=='mixture':
                held = call[:-len(test)]
                ok = held!=0
                assert ok.any()
                calibration = IsotonicRegression(y_min=0,y_max=1,out_of_bounds='clip')
                calibration.fit(conf[:-len(test)][ok],(held==y.loc[withheld,'true'].to_numpy())[ok].astype(float))
                adj = calibration.predict(p)
                out['calibrated'] = np.where(adj>=2/3,q,0)
                out['cautious'] = np.where(adj>=.999,q,0)
                out['proposal'] = q
                out['confidence'] = p
                out['adjusted'] = adj
                for xx,yy in zip(calibration.X_thresholds_,calibration.y_thresholds_):
                    calibrations.append((sample,xx,yy))
        outcomes.append(out)
        print(sample,matched,predictions['calibrated'].idxmax(),flush=True)
    merged = pd.concat(outcomes)
    assert merged.index.equals(query.index) and merged.notna().all().all()
    merged.to_csv(ROOT/'blind.csv.gz')
    pd.DataFrame(scores).to_csv(ROOT/'selection.csv',index=False)
    pd.DataFrame(times).to_csv(ROOT/'timing.csv',index=False)
    pd.DataFrame(calibrations,columns=['sample','raw','adjusted']).to_csv(ROOT/'isotonic.csv',index=False)
    files = ['blind.csv.gz','selection.csv','timing.csv','isotonic.csv','full/inputs.json',
             'full/train.csv.gz','full/sources.csv']
    files += [f'{phase}/{tag}/normalized.csv.gz' for tag in names for phase in ('full','test')]
    if ROOT.name=='fresh':
        files += ['seal.sha256','test/inputs.json']
    with (ROOT/'blind.json').open('x') as stamp:
        json.dump(dict(job=os.environ['SLURM_JOB_ID'],code=digest(Path(__file__)),
            protocol=digest(Path(__file__).with_name('transfer11.md')),
            hashes={k:digest(ROOT/k) for k in files}),stamp,indent=2)


if __name__=='__main__':
    experiment()
