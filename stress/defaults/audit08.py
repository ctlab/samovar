"""Verify every common reference ID directly in the index or build map."""
import csv
import os
import subprocess
from pathlib import Path
from references08 import tool
from hash08 import digest


def audit(root, taxa=1037, contigs=1778, bases_total=4802915463):
    assert (root/'kraken2/hash.k2d').stat().st_size>1_000_000_000
    table = list(csv.reader((root/'membership.tsv').open(),delimiter='\t'))
    expected = {name:int(tax) for name,tax,acc,bases in table}
    assert len(expected)==len(table)==contigs and len(set(expected.values()))==taxa
    assert sum(int(x[-1]) for x in table)==bases_total
    with (root/'reference-audit.csv').open('w') as f:
        writer = csv.writer(f)
        writer.writerow(['tool','source','records','taxa','membership_sha256'])
        for key in ['kraken2','krakenuniq','metax','blastn','bowtie2']:
            folder = root/key
            if key.startswith('kraken'):
                path = folder/'seqid2taxid.map.orig'
                if not path.exists():
                    path = folder/'seqid2taxid.map'
                source = path.name
                rows = list(csv.reader(path.open(),delimiter='\t'))
                calls = {x[0]:int(x[1]) for x in rows}
                assert len(calls)==len(rows) and calls==expected
                assert (folder/'library/added'/('community.fna' if key=='kraken2' else 'community.fa')).samefile(root/'community.fa')
                names = list(calls)
            elif key=='metax':
                source = 'community.ann'
                records = (folder/source).read_text().splitlines()
                names = [s.split()[1] for s in records[1::2]]
                assert [int(s.split()[1]) for s in records[2::2]]==[int(x[-1]) for x in table]
            else:
                if key=='blastn':
                    cmd = [tool('blastdbcmd'),'-db',folder/'ref','-entry','all','-outfmt','%t']
                    source = 'blastdbcmd'
                else:
                    source = 'bowtie2-inspect'
                    cmd = [source,'--names',folder/'ref']
                names = subprocess.check_output(cmd,text=True).splitlines()
            assert len(names)==len(expected) and set(names)==set(expected),(key,len(names),names[:1])
            writer.writerow([key,source,len(names),len(set(expected.values())),digest(root/'membership.tsv')])
            print(key,'pass')


if __name__=='__main__':
    audit(Path(os.environ['u']))
