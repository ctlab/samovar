"""Replay the panel without Metax and without reading its outputs."""
import json
import os
from pathlib import Path
import pandas as pd
from calls09 import ROOT, BASE, matrix, candidates
from regenerate09 import regenerate

source = Path(os.environ['z'])
names = [n for n in candidates('full') if n != 'common-metax']
assert ROOT.name == 'drop' and len(names) == 5
assert not any('metax' in p.name for d in ('test','full') for p in (ROOT/d).iterdir())
# Reselect using only the five independent development predictions.
dev = pd.read_csv(BASE/'dev-truth.csv',index_col='seq').true
scores = {}
for k in names:
    calls = pd.read_csv(source/'dev'/k/'normalized.csv.gz',index_col='seq').species
    assert calls.index.equals(dev.index)
    scores[k] = int(calls.eq(dev).sum())
order = sorted(names, key=lambda k: (-scores[k], k))
with (ROOT/'order.json').open('x') as out:
    json.dump(dict(full=order,scores=scores), out, indent=2)
cat = pd.read_csv(source/'catalog.csv',usecols=['species','acc','bases','contigs']).set_index('species')
regenerate('full',matrix('test',names,'species'),cat)
