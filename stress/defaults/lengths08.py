"""Audit the CLI fixtures before QC and compare byte digests after resume."""
from collections import Counter
import csv
from pathlib import Path
import json
import sys
import pandas as pd
from samovar.seqio import iter_fastq_records
from hash08 import digest


def rows(root, array):
    for i in range(6):
        base = root/f'cli-{array}-{i}/run'
        folder = base/'regenerated'
        hashes = {line.split()[1]:line.split()[0] for line in (base/'checks').read_text().splitlines()}
        for name,checksum in hashes.items():
            assert digest(folder/name)==checksum
        plan = json.loads((folder/'.regeneration.json').read_text())
        lib, = plan['communities'][0]['libraries']
        assert lib['requested_read_length']==lib['read_length']==[100,150,100,150,100,100][i]
        with (folder/'reads_manifest.tsv').open() as f:
            manifest = list(csv.DictReader(f,delimiter='\t'))
        assert len(manifest)==(2 if i<4 else 1)
        for rec in manifest:
            mate = rec['mate'] or 'SE'
            path = Path(rec['path'])
            observed = Counter(str(len(s.strip())) for _,s,_,_ in iter_fastq_records(path))
            assert observed==lib['read_length_counts'][mate]
            assert sum(observed.values())==lib['realized_fragments']>0
            length, = map(int,observed)
            assert length==(126 if lib['reads_generator']=='iss' else 150)
            log = (root/f'iss8-{array}-{i}.log').read_text()
            assert ('simulator profile takes precedence' in log)==(length!=lib['requested_read_length'])
            yield dict(case=i,generator=lib['reads_generator'],seed=lib['seed'],layout=lib['layout'],
                       requested=lib['requested_read_length'],observed=length,mate=mate,
                       fragments=lib['realized_fragments'],sha256=hashes[path.name])


if __name__=='__main__':
    root = Path(sys.argv[1])
    table = pd.DataFrame(rows(root,sys.argv[2]))
    print(table.to_string(index=False))
    assert len(table)==10
    table.to_csv(root/'lengths.csv',index=False)
