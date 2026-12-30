"""Package public scores, decision logs and checksums, excluding private paths and raw reads."""
from pathlib import Path
import os
import json
import zipfile
import hashlib
import pandas as pd
from hash08 import digest

root = Path(os.environ['h'])
out = root/'release.zip'
tables = ['equal-scores.csv','equal.csv.gz','equal-timing.csv','resources.csv','invocations.csv','accounting.tsv','replay.csv','support.csv','filter.csv',
          'native.csv','transfer.csv','intervals.csv','paired.csv','coverage.csv','diagnostic.csv.gz',
          'blast.csv.gz','allocation.csv','fresh-native.csv']
for arm in ['base','native','host','drop']:
    tables += [f'{arm}-{kind}' for kind in ['scores.csv','changes.csv','switch.csv.gz']]
for arm in ['base','drop','cal','fresh']:
    tables += [f'{arm}-{kind}' for kind in ['profiles.csv','vectors.csv.gz','fragments.csv']]
for arm in ['cal','fresh']:
    tables += [f'{arm}-{kind}' for kind in ['bins.csv','confidence.csv','ranks.csv','release.json','calls.csv.gz']]
tables += ['fresh/sealed/truth.csv','fresh/sealed/catalog.csv','host/test/truth.csv',
           'host/test/inputs.json','host/full/predictions.csv.gz','drop/order.json',
           'drop/full/predictions.csv.gz','drop/full/choices.csv','drop/full/availability.csv',
           'drop/full/train.csv.gz','drop/full/inputs.json']
for mode in ['default','0.95','0.90']:
    files = sorted((root/mode).glob('d??.json'))
    assert len(files)==32
    tables.extend(p.relative_to(root).as_posix() for p in files)
for pattern,n in [('drop/full/d??/fit/features.json',32),('drop/full/d??/fit/split.csv.gz',32),
                  ('drop/full/d??/fit/reprofiled.csv.gz',32),('drop/full/d??/allocation.csv',32),
                  ('fresh/pool/d??/allocation.csv',12),('drop/full/common-*/normalized.csv.gz',5),
                  ('host/test/common-*/normalized.csv.gz',6)]:
    files = sorted(root.glob(pattern))
    assert len(files)==n,(pattern,len(files))
    tables.extend(p.relative_to(root).as_posix() for p in files)
for arm in ['aug','fresh']:
    ledger = json.loads((root/arm/'blind.json').read_text())
    tables.extend([f'{arm}/blind.json',f'{arm}/split.csv.gz'])
    for name,val in ledger['hashes'].items():
        assert digest(root/arm/name)==val
        tables.append(f'{arm}/{name}')
assert len(tables)==len(set(tables))
assert len(pd.read_csv(root/'replay.csv'))==144
assert len(pd.read_csv(root/'transfer.csv'))==240
summary = {}
with zipfile.ZipFile(out,'w') as archive:
    for name in sorted(tables):
        path = root/name
        assert path.stat().st_size>0
        if path.suffix!='.gz':
            data = path.read_bytes()
            assert all(x not in data for x in (b'/mnt/', b'/nfs/', b'/home/', b'/tmp/')),name
        summary[name] = digest(path)
        archive.write(path,name,compress_type=zipfile.ZIP_STORED if name.endswith('.gz') else zipfile.ZIP_DEFLATED)
    archive.writestr('manifest.json',json.dumps(summary,indent=2))
with zipfile.ZipFile(out) as archive:
    assert archive.testzip() is None
    for name,val in summary.items():
        assert hashlib.sha256(archive.read(name)).hexdigest()==val
print(len(tables),out.stat().st_size,digest(out))
