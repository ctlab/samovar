"""Score frozen decisions. Read hidden labels only after checking the ledger."""
import os
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import kendalltau
from calls09 import ROOT, matrix, digest
from calibrate11 import names
from fit09 import renamed
from samovar.scores import resolve_consensus

h = Path(os.environ['h'])
z = Path(os.environ['z'])
fresh = ROOT.name=='fresh'
arm = 'fresh' if fresh else 'cal'
ledger = json.loads((ROOT/'blind.json').read_text())
assert ledger['job']!=os.environ['SLURM_JOB_ID']
for k, checksum in ledger['hashes'].items():
    assert digest(ROOT/k)==checksum
assert digest(Path(__file__).with_name('calibrate11.py'))==ledger['code']
assert digest(Path(__file__).with_name('transfer11.md'))==ledger['protocol']
if fresh:
    assert [digest(ROOT/'sealed'/k) for k in ['truth.csv','catalog.csv']]==(ROOT/'seal.sha256').read_text().splitlines()
truth = pd.read_csv((ROOT if fresh else z)/'sealed/truth.csv',index_col='seq')
calls = pd.read_csv(ROOT/'blind.csv.gz',index_col='seq')
chosen = pd.read_csv(ROOT/'selection.csv')
singles = matrix('test',names,'species')
assert calls.index.equals(truth.index) and singles.index.equals(truth.index)
observed = singles.eq(truth.true,axis=0).groupby(truth['sample']).sum()
rows, calibration, bins = [], [], []
for s,frame in truth.groupby('sample'):
    a = calls.loc[frame.index]
    hit = observed.loc[s]
    order = sorted(hit.index,key=lambda k:(-hit[k],k.encode()))
    for r in chosen[chosen['sample']==s].itertuples(index=False):
        vals = chosen.loc[(chosen['sample']==s)&(chosen.rule==r.rule),names].iloc[0]
        rows.append(dict(sample=s,rule=r.rule,level=r.level,selected=r.selected,leader=order[0],
                         agreement=r.selected==order[0],tied=hit[r.selected]==hit.max(),
                         tau=kendalltau(hit,vals).statistic if r.rule!='fixed' else np.nan,
                         gap=r.gap,correct=hit[r.selected],optimal=hit.max(),
                         regret=(hit.max()-hit[r.selected])/20,delta=(hit[r.selected]-hit[names[0]])/20))
    ok = a.proposal.ne(0)
    valid = a.loc[ok]
    actual = valid.proposal.eq(frame.loc[ok,'true']).astype(int)
    for k in ['confidence','adjusted']:
        probability = valid[k]
        err = 0
        for num,part in probability.groupby((probability*10).astype(int).clip(upper=9)):
            success = actual.loc[part.index]
            bins.append(dict(sample=s,model=k,bin=num,n=len(part),p=part.mean(),accuracy=success.mean()))
            err += abs(success.sum()-part.sum())
        calibration.append(dict(sample=s,model=k,n=len(valid),brier=((actual-probability)**2).mean(),
            ece=err/len(valid),accuracy=actual.mean(),mean=probability.mean(),
            changed=a.mixture.ne(a.recoded).sum()))
result = pd.DataFrame(rows)
assert len(result)==5*len(observed)
result.to_csv(h/f'{arm}-ranks.csv',index=False)
pd.DataFrame(calibration).to_csv(h/f'{arm}-confidence.csv',index=False)
pd.DataFrame(bins).to_csv(h/f'{arm}-bins.csv',index=False)
outputs = calls.drop(columns=['proposal','confidence','adjusted'])
if fresh:
    raw = matrix('test',names,'pred')
    x = renamed(raw)
    outputs['vote'] = resolve_consensus(x,list(x),{'strategy':'abstain'}).taxID_consensus.astype(int)
    outputs = outputs.join(raw)
    native = []
    for sample in sorted(observed.index):
        for line in (ROOT/f'test/common-metax/{sample}.profile.txt').read_text().splitlines():
            fields = line.split('\t')
            assert fields[2]=='species'
            native.append(dict(sample=sample,mode='default',taxid=int(fields[1]),abundance=float(fields[5])))
    pd.DataFrame(native).to_csv(h/'fresh-native.csv',index=False)
outputs.to_csv(h/f'{arm}-calls.csv.gz')
(h/f'{arm}-release.json').write_text(json.dumps(dict(job=os.environ['SLURM_JOB_ID'],
    freeze=ledger['job'],ledger=digest(ROOT/'blind.json'),truth=digest((ROOT if fresh else z)/'sealed/truth.csv'))))
print(result.groupby('rule')[['agreement','tied','correct','regret','delta']].mean())
