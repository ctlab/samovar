"""One checked nucleotide collection for all common-index builders."""
from pathlib import Path
import hashlib
import os
import shutil
import subprocess
import sys
import pandas as pd

from catalog07 import sequences
from samovar.paths import resolve_executable


def tool(key):
    return str(resolve_executable(key,tool_key=key))


def write(root, catalog, tax, expected=1037):
    assert catalog.species.is_unique and catalog.sha256.is_unique and len(catalog)==expected
    have = set(catalog.species)
    with (tax/'nodes.dmp').open() as f:
        for line in f:
            i,_,rank = line.split('\t|\t',3)[:3]
            if rank=='species':
                have.discard(int(i))
    assert not have, have
    with (root/'community.fa').open('xb') as fasta,(root/'membership.tsv').open('x') as out:
        for r in catalog.itertuples():
            h = hashlib.sha256()
            for n, seq in enumerate(sequences(r.acc)):
                name = f'{r.acc}|{r.species}|{r.species}|s{r.species}_{n}|{r.bases}'
                h.update(seq+b'\n')
                fasta.write(b'>'+name.encode()+b'\n'+seq+b'\n')
                print(name,r.species,r.acc,len(seq),sep='\t',file=out)
            assert h.hexdigest()==r.sha256
    print(len(catalog),catalog.bases.sum(),catalog.contigs.sum())


def build(root, tax, key):
    d = root/key
    d.mkdir()
    fa = root/'community.fa'
    cpus = os.environ.get('SLURM_CPUS_PER_TASK','8')
    os.environ['OMP_NUM_THREADS'] = cpus
    if key in ['krakenuniq','kraken2']:
        lib = d/'library'/'added'
        lib.mkdir(parents=True)
        (lib/('community.fna' if key=='kraken2' else 'community.fa')).hardlink_to(fa)
        (d/'taxonomy').mkdir()
        for name in ['nodes.dmp','names.dmp']:
            shutil.copyfile(tax/name,d/'taxonomy'/name)
        with (root/'membership.tsv').open() as f, (lib/'community.map' if key=='krakenuniq' else d/'seqid2taxid.map').open('w') as dest:
            for line in f:
                print(*line.strip().split('\t')[:3 if key=='krakenuniq' else 2],sep='\t',file=dest)
        if key=='krakenuniq':
            from samovar.build_database import build_database_krakenunique
            return build_database_krakenunique(str(d),int(cpus))
        cmd = [Path(tool(key)).with_name('kraken2-build'),'--build','--db',d,'--threads',cpus]
    elif key=='metax':
        exe = tool(key)
        os.environ['PATH'] = str(Path(exe).parent)+':'+os.environ['PATH']
        cmd = [exe,'index','--outdir',d,'--threads',cpus,fa]
    elif key=='blastn':
        cmd = [tool('makeblastdb'),'-in',fa,'-dbtype','nucl','-out',d/'ref']
    elif key=='bowtie2':
        cmd = [tool('bowtie2-build'),'--threads',cpus,fa,d/'ref']
    else:
        raise ValueError(key)
    print(cmd,flush=True)
    subprocess.run(cmd,check=True)


if __name__=='__main__':
    old, root, tax, action = sys.argv[1:]
    if action=='write':
        write(Path(root),pd.read_csv(Path(old)/'reserved/catalog.csv'),Path(tax))
    else:
        build(Path(root),Path(tax),action)
