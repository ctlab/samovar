"""Make a compact, path-free evidence archive and a per-profile run ledger."""
from pathlib import Path
import json
import os
import csv
import zipfile

from hash08 import digest
from lock08 import ELIGIBLE, SKIP


def pack(root):
    lock = json.loads((root/'analysis-lock.json').read_text())
    design = json.loads((root/'design-lock.json').read_text())
    samples = list(csv.DictReader((root/'design.csv').open()))
    with zipfile.ZipFile(root/'records.zip','x',zipfile.ZIP_DEFLATED) as out, \
            (root/'status.csv').open('x') as table:
        writer = csv.writer(table)
        writer.writerow(['config','sample','status','pairs','job','scope','elapsed_seconds',
                         'cpus','version','raw_sha256','decisions_sha256'])
        for key in sorted(ELIGIBLE+list(SKIP)):
            if key in SKIP:
                for s in samples:
                    writer.writerow([key,s['sample'],SKIP[key],s['n']]+['']*7)
                continue
            folder = root/key
            info = design['config'][key]
            exe = info['program']
            rec = lock['ledger'][key]
            for f in ('decisions.csv.gz','scores.csv','profiles.csv'):
                assert digest(folder/f)==rec[f]
                out.write(folder/f,key+'/'+f)
            times = [json.loads(x)['elapsed'] for x in (folder/'runs.jsonl').read_text().splitlines()]
            separate = key.endswith('metax')
            assert len(times)==(12 if separate else 1)
            for i,s in enumerate(samples):
                name = s['sample']
                raw = name+'.classify.txt' if separate else 'calls'
                writer.writerow([key,name,'complete',s['n'],exe['slurm'],'sample' if separate else 'batch',
                                 times[i if separate else 0],exe['cpus'],info['version'][0],rec[raw],
                                 rec['decisions.csv.gz']])
                if separate:
                    for suffix in ['profile.txt','classify.txt']:
                        f = name+'.'+suffix
                        assert digest(folder/f)==rec[f]
                        out.write(folder/f,key+'/'+f)
        for f in ['all.1.fq','all.2.fq']:
            out.write(root/'development'/f,'development/'+f)
    print('records.zip',digest(root/'records.zip'))


if __name__=='__main__':
    pack(Path(os.environ['u']))
