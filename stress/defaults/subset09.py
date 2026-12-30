"""Recover the smaller index from per-assembly calls in the superset."""
import gzip
import json
import os
from collections import Counter
from pathlib import Path

import pandas as pd
from hash08 import digest
from references08 import tool


def subset(base, large, target):
    species = pd.read_csv(base/'catalog.csv').set_index('species')
    parent = pd.read_csv(large/'catalog.csv').set_index('species')
    assert len(species) == 1037 and len(parent) == 1997
    cols = ['sha256', 'acc', 'bases', 'contigs']
    assert species[cols].equals(parent.loc[species.index, cols])
    # Prodigal was called on each assembly independently. The identical
    # input order guarantees that the numeric contig IDs also coincide.
    prefix = (base/'membership.tsv').read_bytes()
    assert (large/'membership.tsv').read_bytes().startswith(prefix)
    upstream = large/'kaiju'
    expected = json.loads((upstream/'hashes.json').read_text())
    assert digest(Path(tool('prodigal'))) == expected['prodigal']
    assert digest(upstream/'proteins.csv') == expected['proteins.csv']
    meta = pd.read_csv(upstream/'proteins.csv')
    keep = meta.loc[meta.species.isin(species.index)]
    assert len(keep) == len(prefix.splitlines()) == 1778
    assert list(keep.index) == list(range(len(keep)))
    assert keep.groupby('species').proteins.sum().gt(0).all()
    ids = meta.species.to_numpy()
    counts = Counter()
    seen = Counter()
    target.mkdir(exist_ok=True)
    lib = upstream/'library.faa.gz'
    with gzip.open(lib, 'rb') as src, (target/'library.faa').open('xb') as dest:
        selected = False
        for line in src:
            if line.startswith(b'>'):
                chrom, ordinal, label = line[1:].strip().split(b'_')
                i = int(chrom[1:])
                assert chrom.startswith(b'c') and int(label) == ids[i]
                counts[i] += 1
                assert int(ordinal) == counts[i]
                selected = i < len(keep)
                if selected:
                    seen[i] += 1
            if selected:
                dest.write(line)
    assert [counts[i] for i in meta.index] == meta.proteins.tolist()
    assert [seen[i] for i in keep.index] == keep.proteins.tolist()
    receipt = dict(source=digest(lib), source_table=expected['proteins.csv'],
                   fasta=digest(target/'library.faa'), proteins=sum(seen.values()),
                   membership=digest(base/'membership.tsv'))
    print(receipt, flush=True)
    (target/'subset.json').write_text(json.dumps(receipt, indent=2))
    keep.to_csv(target/'proteins.csv', index=False)


if __name__ == '__main__':
    subset(Path(os.environ['u']), Path(os.environ['z']), Path(os.environ['v'])/'kaiju')
