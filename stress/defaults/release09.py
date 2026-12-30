"""Export portable results and a ledger without host paths or command lines."""
import json
import os
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

import pandas as pd
from hash08 import digest

root = Path(os.environ['v'])
full = root.name == 'panel10'
data = json.loads((root/'ledger.json').read_text())
released = json.loads((root/'results/released.json').read_text())
assert released['ledger'] == digest(root/'ledger.json')
assert released['truth'] == digest(root/'sealed/truth.csv')
files = ['ledger.json', 'seal.sha256', 'sealed/truth.csv', 'order.json',
         'test/inputs.json', 'kaiju/proteins.csv', 'kaiju/hashes.json']
if full:
    files += ['catalog.csv', 'identity.csv', 'reference-audit.csv', 'membership.tsv', 'indexes.json']
else:
    files += ['kaiju/subset.json', 'power.csv', 'null.csv',
              'native/native-krakenuniq/assemblies.json', 'native/native-kraken2.hash.csv',
              'test/native-kraken2.hash.csv']
files += [str(p.relative_to(root)) for p in (root/'results').iterdir() if p.is_file()]
for group in data['panels']:
    files += [f'{group}/{name}' for name in ['predictions.csv.gz', 'choices.csv',
              'availability.csv', 'inputs.json']]
    for s in data['samples']:
        files += [f'{group}/{s}/allocation.csv', f'{group}/{s}/fit/features.json',
                  f'{group}/{s}/fit/split.csv.gz', f'{group}/{s}/fit/reprofiled.csv.gz']
rows = []
for key, summary in data['runs'].items():
    meta = json.loads((root/key/'binary.json').read_text())
    runs = [json.loads(r) for r in (root/key/'runs.jsonl').read_text().splitlines()]
    assert len(runs) == summary['launches'] and all(r['exit'] == 0 for r in runs)
    rows.append(dict(config=key, job=meta['slurm'], threads=meta['cpus'],
                     seconds=sum(r['elapsed'] for r in runs), calls=len(runs), binary=meta['sha256']))
with ZipFile(root/'release.zip', 'x', ZIP_DEFLATED, compresslevel=3) as out:
    out.writestr('runtime.csv', pd.DataFrame(rows).to_csv(index=False))
    for f in sorted(files):
        if f in data['hashes']:
            assert digest(root/f) == data['hashes'][f]
        out.write(root/f, f)
print('zip', len(files)+1, digest(root/'release.zip'))
