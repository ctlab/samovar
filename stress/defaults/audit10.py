"""Verify the second matched collection, including its derived proteins."""
from pathlib import Path
import json
import os
import pandas as pd
from audit08 import audit
from hash08 import digest, files

z = Path(os.environ['z'])
cat = pd.read_csv(z/'catalog.csv')
assert len(cat)==cat.species.nunique()==1997
audit(z,1997,int(cat.contigs.sum()),int(cat.bases.sum()))
x = pd.read_csv(z/'kaiju/proteins.csv')
assert set(x.species)==set(cat.species) and x.groupby('species').proteins.sum().gt(0).all()
assert x.bases.sum()==cat.bases.sum() and len(x)==cat.contigs.sum()
kaiju = json.loads((z/'kaiju/hashes.json').read_text())
for name in ['kaiju_db.fmi','nodes.dmp','proteins.csv']:
    assert digest(z/'kaiju'/name)==kaiju[name]
summary = {'kaiju':kaiju,'catalog':digest(z/'catalog.csv'),'membership':digest(z/'membership.tsv')}
for key in ['kraken2','krakenuniq','metax','blastn','bowtie2']:
    paths = sorted(files(z,None,'common-'+key))
    assert paths
    summary[key] = {p.name:dict(bytes=p.stat().st_size,sha256=digest(p)) for p in paths}
    print(key,len(paths),flush=True)
with (z/'indexes.json').open('x') as out:
    json.dump(summary,out,indent=2,sort_keys=True)
