"""Pin public, accession-labelled processed assemblies and source partitions."""
from pathlib import Path
import gzip
import hashlib
import re
import sys
import subprocess
import tempfile

import pandas as pd
import numpy as np
from Bio.SeqIO.FastaIO import SimpleFastaParser

from panel06 import KRAKEN

PHYLA = 'Acidobacteriota Planctomycetota Verrucomicrobiota Thermodesulfobacteriota Deinococcota Thermotogota Chloroflexota Myxococcota'
CLASSES = 'Cytophagia Chitinophagia Sphingobacteriia Flavobacteriia'
ORDERS = ('Rhodobacterales Chromatiales Rhodospirillales Sphingomonadales Caulobacterales Nitrosomonadales '
          'Rhodocyclales Kitasatosporales Oceanospirillales Alteromonadales Acetobacterales Methylococcales Cellvibrionales')


def fasta(acc):
    return Path('../samovar/genomes/processed')/(acc+'.fa.gz')


def sequences(acc):
    with gzip.open(fasta(acc), 'rt') as f:
        for _, seq in SimpleFastaParser(f):
            yield seq.upper().encode()


def inspect(acc):
    h = hashlib.sha256()
    n = 0
    count = 0
    for seq in sequences(acc):
        n += len(seq)
        h.update(seq + b'\n')
        count += 1
    return n, count, h.hexdigest()


def select(root):
    fields = 'acc original species domain phylum cl order family genus name size'.split()
    df = pd.read_table(root/'lineages.tsv', names=fields, keep_default_na=False)
    mask = ((df.domain == 'Archaea') |
            ((df.domain == 'Bacteria') & (df.phylum.isin(PHYLA.split()) |
             df.cl.isin(CLASSES.split()) | df.order.isin(ORDERS.split()))))
    x = df[mask & (df.species > 0) & (df['size'] > 100000)].sort_values('acc')
    x = x[x.acc.str.fullmatch(r'GC[AF]_\d+\.\d+')].copy()
    print('eligible', len(x), flush=True)
    x[['bases','contigs','sha256']] = [inspect(a) for a in x.acc]
    bad = x.duplicated('sha256', keep=False) | (x.bases == 0)
    x[bad].to_csv(root/'excluded.csv', index=False)
    x = x.loc[~bad].drop_duplicates('species').sample(frac=1, random_state=72901).reset_index(drop=True)
    print(x.domain.value_counts(), flush=True)
    x['block'] = -1
    x['rank'] = -1
    for b, s in enumerate([60,100,140]*2 + [60]*4):
        for d in ['Archaea','Bacteria']:
            na = s//10 if b%2 else 0
            k = na if d == 'Archaea' else s-na
            ix = x[(x.domain==d) & (x.block==-1)].index[:k]
            assert len(ix)==k
            x.loc[ix,'block'] = b
        x.loc[x.block==b, 'rank'] = np.random.default_rng(72901+b).permutation(s)
    x['split'] = np.select([x.block<0,x.block<6],['background','transfer'],'future')
    x['identity'] = np.where(x.block%2, .94, .99)
    x.loc[x.block<0, 'identity'] = np.nan
    x['seed'] = 72901+x.block
    for j in (0,1):
        active = (x.block%3!=1) | (x['rank']%20<13)
        x[f'index{j}'] = (x.split!='transfer') | (active & (x['rank']%5!=j))
    assert x.species.is_unique and x.sha256.is_unique and len(x)>900
    x.to_csv(root/'catalog.csv', index=False)
    print(x.groupby('block')[['index0','index1']].sum())


def build(root, j):
    df = pd.read_csv(root/'catalog.csv')
    out = root/'indexes'/str(j)
    out.mkdir(parents=True, exist_ok=False)
    if j<2:
        df = df[df[f'index{j}']]
    with tempfile.TemporaryDirectory() as loc:
        db = Path(loc)
        (db/'taxonomy').mkdir()
        (db/'library').mkdir()
        with (db/'taxonomy/nodes.dmp').open('w') as nodes, (db/'taxonomy/names.dmp').open('w') as names:
            for t in [1,*df.species]:
                print(t, 1, 'no rank' if t == 1 else 'species', sep='\t|\t', end='\t|\n', file=nodes)
                print(t, f'id{t}', '', 'scientific name', sep='\t|\t', end='\t|\n', file=names)
        with (db/'seqid2taxid.map').open('w') as m, (db/'library/ref.fna').open('wb') as f:
            for r in df.itertuples():
                h = hashlib.sha256()
                for n, seq in enumerate(sequences(r.acc)):
                    h.update(seq+b'\n')
                    print(f't{r.species}_{n}\t{r.species}',file=m)
                    f.write(f'>t{r.species}_{n}\n'.encode()+seq+b'\n')
                assert h.hexdigest()==r.sha256
        subprocess.run([KRAKEN.with_name('kraken2-build'),'--build','--db',db,'--threads','8'],check=True)
        import shutil
        for name in ['hash.k2d','opts.k2d','taxo.k2d','seqid2taxid.map']:
            shutil.copyfile(db/name,out/name)


if __name__ == '__main__':
    root = Path(sys.argv[1])
    if len(sys.argv)==2:
        select(root)
    else:
        build(root, int(sys.argv[2]))
