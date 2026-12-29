"""Freeze the design before scoring. Select only on complete development calls."""
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
from fractions import Fraction

import numpy as np
import pandas as pd
from hash08 import digest, files

TOOLS = ['metax','kraken2','kaiju','krakenuniq','blastn','bowtie2']
SKIP = {'common-kaiju':'No assembly-linked protein release',
        'native-bowtie2':'Host-only index'}
ELIGIBLE = sorted(set(p+'-'+t for p in ['common','native'] for t in TOOLS)-set(SKIP))
BASE = Path(__file__).parent


def freeze(path, payload):
    with path.open('x') as out:
        payload['created_utc'] = datetime.now(timezone.utc).isoformat()
        json.dump(payload,out,sort_keys=True,indent=2)
        out.write('\n')
    print(path.name,digest(path))


def design(root,db,w):
    cat = pd.read_csv(w/'reserved/catalog.csv')
    dev = cat[cat.split.eq('transfer')]
    future = cat[cat.split.eq('future')]
    assert len(dev)==600 and len(future)==240 and cat.species.is_unique
    for field in ['species','sha256','acc']:
        assert not set(dev[field])&set(future[field])
    assert pd.read_csv(w/'reserved/near.csv').eval('blockA==blockB').all()
    schedule = pd.read_csv(root/'design.csv')
    assert set(schedule['sample'])=={f'd{i}{j}' for i in range(6) for j in (0,1)}
    assert schedule.groupby('block').n.sum().tolist()==[4000]*6
    refs = pd.read_csv(root/'reference-audit.csv')
    assert len(refs)==refs.tool.nunique()==5 and refs.records.eq(1778).all()
    assert refs.membership_sha256.eq(digest(root/'membership.tsv')).all()
    for f in pd.read_csv(root/'inputs.csv').itertuples():
        assert digest(root/'development'/f.name)==f.sha256
    for row in (root/'taxonomy.sha256').read_text().splitlines():
        sha,name = row.split()
        assert digest(Path('../samovar/genomes/taxdump')/name)==sha
    config = {}
    manifest = []
    for tag in ELIGIBLE:
        folder = root/tag
        exe = json.loads((folder/'binary.json').read_text())
        version = (folder/'version.txt').read_text().strip().splitlines()[:1]
        assert version
        tab = pd.read_csv(root/f'{tag}.hash.csv')
        paths = files(root,db,tag)
        check = root if tag.startswith('common') else db
        assert set(tab.file)==set(str(f.relative_to(check)) for f in paths)
        for t in tab.itertuples():
            st = (check/t.file).stat()
            assert (t.bytes,t.mtime_ns)==(st.st_size,st.st_mtime_ns)
        manifest.append(tab)
        cmds = [json.loads(v) for v in (folder/'runs.jsonl').read_text().splitlines()]
        assert len(cmds)==(12 if tag.endswith('metax') else 1)
        assert all(v['exit']==0 for v in cmds)
        assert all(digest(Path(v['command'][0]))==exe['sha256'] for v in cmds)
        assert len(tab) and tab.sha256.str.fullmatch('[a-f0-9]{64}').all()
        main = Path(cmds[0]['command'][0])
        companion = {'krakenuniq':'classify','kraken2':'classify','metax':'maCMD',
                     'bowtie2':'bowtie2-align-l'}.get(tag.split('-')[1])
        if companion:
            exe['companion'] = {companion:digest(main.with_name(companion))}
        if tag.endswith('bowtie2'):
            version[0] = version[0].split('/')[-1]
        config[tag] = dict(program=exe,version=version,
                           index=digest(root/f'{tag}.hash.csv'),
                           invocation=digest(folder/'runs.jsonl'))
    assert all(c['program']['config']==tag for tag,c in config.items())
    pd.concat(manifest).to_csv(root/'manifest.csv',index=False)
    code = [*BASE.glob('*08.py'), BASE/'design08.md',BASE/'decisions08.md',
            BASE.parent/'ds/independent_validation.md',BASE.parent/'ds/independent_validation_check.py',
            Path('pyproject.toml'),Path('src/samovar/scores.py'),Path('src/samovar/reprofiling.py'),Path('src/samovar/profiles.py'),
            Path('src/samovar/kreport.py'),BASE/'transfer07.py',BASE/'catalog07.py']
    freeze(root/'design-lock.json',dict(version='08',commit=subprocess.check_output(
        ['git','rev-parse','HEAD'],text=True).strip(),config=config,unavailable=SKIP,
        development=list(range(6)),future=[6,7,8,9],decision='descriptive only',
        candidates=ELIGIBLE,catalog=digest(w/'reserved/catalog.csv'),
        partition=digest(w/'reserved/distance.csv'),seed=82901,per_profile=2000,
        code={f.name:digest(f) for f in code},
        numpy=np.__version__,pandas=pd.__version__,python=sys.version,protocol='v2',
        future_keys=[dict(block=i,shape=j,repeat=1) for i in range(6,10) for j in [0,1]],
        inputs={k:digest(root/k) for k in [
            'membership.tsv','reference-audit.csv','design.csv','inputs.csv','coverage.csv','taxonomy.sha256','manifest.csv','dev-truth.csv']}))


def select(root):
    design = json.loads((root/'design-lock.json').read_text())
    for f in BASE.glob('*08.py'):
        assert design['code'][f.name]==digest(f)
    for k,h in design['inputs'].items():
        assert digest(root/k)==h
    rows = []
    all_scores = []
    all_profiles = []
    choices = {}
    receipts = {}
    for group in ['common','native']:
        means = {}
        for name in TOOLS:
            key = group+'-'+name
            rec = dict(panel=group,tool=name,config=key,expected=12)
            if key in SKIP:
                rows.append(dict(**rec,attempted=0,complete=0,status=SKIP[key]))
                continue
            p = root/key
            score = pd.read_csv(p/'scores.csv')
            all_scores.append(score)
            species = score[score['rank'].eq('species')].set_index('sample')
            profile = pd.read_csv(p/'profiles.csv').set_index('sample')
            all_profiles.append(profile.reset_index().assign(config=key))
            assert set(species.index)==set(profile.index)==set(pd.read_csv(root/'design.csv')['sample'])
            assert len(species)==len(profile)==12
            assert species.total.eq(2000).all() and species.unscorable.sum()==0
            assert species.eval('tp+fp+fn+vp==total').all()
            means[key] = sum(Fraction(int(r.tp),int(r.total)) for r in species.itertuples())/12
            genus = score[score['rank'].eq('genus')]
            sec = sum(json.loads(v)['elapsed'] for v in (p/'runs.jsonl').read_text().splitlines())
            receipts[key] = {f.name:digest(f) for f in sorted(p.iterdir()) if f.is_file()}
            rows.append(dict(**rec,attempted=12,complete=12,status='complete',
                sensitivity=float(means[key]),ppv=pd.to_numeric(species.ppv).mean(),f1=pd.to_numeric(species.f1).mean(),
                defined_ppv=species.ppv.notna().sum(),defined_f1=species.f1.notna().sum(),
                classified=species.coverage.mean(),at_rank=species.classified_at_rank.mean(),genus=genus.sensitivity.mean(),
                genus_n=genus.total.sum(),tp=species.tp.sum(),fp=species.fp.sum(),
                vp=species.vp.sum(),fn=species.fn.sum(),bc=profile.bray_curtis.mean(),seconds=sec))
        assert len(means)==5
        choices[group]=dict(single=min(means,key=lambda key:(-means[key],key.encode())),
                            inputs=sorted(means),exact_means={k:str(v) for k,v in means.items()})
    pd.concat(all_scores).to_csv(root/'scores.csv',index=False)
    pd.concat(all_profiles).to_csv(root/'profiles.csv',index=False)
    s = pd.DataFrame(rows)
    print(s.round(5).to_string(index=False))
    s.to_csv(root/'comparison.csv',index=False)
    freeze(root/'analysis-lock.json',dict(version='08',design=digest(root/'design-lock.json'),
        results=digest(root/'comparison.csv'),choices=choices,ledger=receipts,
        vote=dict(strategy='abstain',ties=0,confidence=False),model=dict(name='rfc2',trees=80,
            threshold='2/3',seed=42,cores=1,cap=200,depth=100000,pooling='concat_weighted',
            rescale=False,qc='off',export='off'),primary='kraken2-rank-v1 species sensitivity',
        planned_contrasts=4,threshold='1/100',future_status='sealed; descriptive only'))


if __name__=='__main__':
    root = Path(os.environ['u'])
    if sys.argv[1]=='design':
        design(root,Path(os.environ['db']),Path(os.environ['w']))
    elif sys.argv[1]=='select':
        select(root)
    else:
        raise ValueError(sys.argv[1])
