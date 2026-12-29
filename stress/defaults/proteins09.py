"""Build the matched Kaiju library from the exact Series 08 nucleotide input."""
import csv
import hashlib
import json
import os
from pathlib import Path
import tempfile
from collections import Counter

import pandas as pd
from Bio.SeqIO.FastaIO import SimpleFastaParser
from samovar.assembly_profiling import run_prodigal
from samovar.build_database import kaiju_protein_id, build_database_kaiju
from hash08 import digest
from references08 import tool


def prepare(root, target, scratch, threads):
    cat = pd.read_csv(root/'catalog.csv').set_index('species')
    assert len(cat)==cat.index.nunique() and len(cat) in (1037,1997)
    expected = list(csv.reader((root/'membership.tsv').open(),delimiter='\t'))
    fasta = scratch/'source'
    fasta.mkdir()
    checks = {t:hashlib.sha256() for t in cat.index}
    with (root/'community.fa').open() as f:
        for i,((title,seq),row) in enumerate(zip(SimpleFastaParser(f),expected,strict=True)):
            name,num,acc,size = row
            tax = int(num)
            assert name==title and cat.loc[tax,'acc']==acc and len(seq)==int(size)
            checks[tax].update(seq.encode()+b'\n')
            with (fasta/f'{tax}.fa').open('a') as dest:
                dest.write(f'>c{i}\n{seq}\n')
    assert all(h.hexdigest()==cat.loc[t,'sha256'] for t,h in checks.items())
    print('validated',len(expected),len(checks),flush=True)
    calls = run_prodigal(str(fasta),str(scratch/'cds'),threads=threads,
                         exe=tool('prodigal'),extra=['-q'])
    counts = Counter()
    with (target/'library.faa').open('x') as out:
        for tax in sorted(checks):
            with (calls/f'{tax}.faa').open() as inp:
                for desc,seq in SimpleFastaParser(inp):
                    name = desc.split()[0]
                    j = int(name.split('_')[0][1:])
                    assert int(expected[j][1])==tax
                    aa = seq.rstrip('*')
                    assert aa and set(aa)<=set('ACDEFGHIKLMNPQRSTVWYX')
                    out.write(f'>{kaiju_protein_id(str(tax),name)}\n{aa}\n')
                    counts[j] += 1
    assert {int(expected[j][1]) for j in counts}==set(checks)
    with (target/'proteins.csv').open('x') as out:
        w = csv.writer(out)
        w.writerow(['contig','species','acc','bases','proteins'])
        for j,row in enumerate(expected):
            w.writerow([*row,counts[j]])
    print('proteins',sum(counts.values()),'contigs with predictions',len(counts),flush=True)


if __name__=='__main__':
    root = Path(os.environ['u'])
    dest = Path(os.environ['v'])/'kaiju'
    threads = int(os.environ['SLURM_CPUS_PER_TASK'])
    if not (dest/'proteins.csv').exists():
        dest.mkdir()
        with tempfile.TemporaryDirectory() as loc:
            prepare(root,dest,Path(loc),threads)
    build_database_kaiju(str(dest),threads,True)
    (dest/'kaiju_db_refseq.fmi').symlink_to('kaiju_db.fmi')
    (dest/'nodes.dmp').symlink_to(Path('../samovar/genomes/taxdump/nodes.dmp').resolve())
    hashes = {k:digest(Path(tool(k))) for k in ('prodigal','kaiju-mkbwt','kaiju-mkfmi','kaiju')}
    for k in ['kaiju_db.fmi','proteins.csv','nodes.dmp']:
        hashes[k] = digest(dest/k)
    (dest/'hashes.json').write_text(json.dumps(hashes,indent=2))
    print(hashes)
