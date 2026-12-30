"""Add a fixed host control to an unchanged subset of each evaluation sample."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from Bio.SeqIO.FastaIO import SimpleFastaParser
from prepare09 import write, combine
from panel06 import BASE, vary
from origins07 import CODES
from hash08 import digest

z = Path(os.environ['z'])
dest = Path(os.environ['h'])/'host/test'
data = dest/'development'
data.mkdir()
host = Path('data/test_genomes/host/9606.fna')
with host.open() as f:
    source = CODES[np.frombuffer(b'N'.join(seq.upper().encode() for _,seq in SimpleFastaParser(f)), 'u1')]
original = pd.read_csv(z/'sealed/truth.csv')
truth = []
for j,(sample,frame) in enumerate(original.groupby('sample')):
    rng = np.random.default_rng([9411,j])
    reads = []
    for mate in [1,2]:
        lines = (z/f'test/development/{sample}.{mate}.fq').read_bytes().splitlines()
        assert [x[1:].decode() for x in lines[::4]] == frame.seq.tolist()
        reads.append(lines[1::4])
    rows = list(zip(frame.true,*reads))[:1700]
    starts = rng.integers(0,len(source)-319,2000)
    y = source[starts[:,None]+np.arange(320)]
    y = y[(y<4).all(axis=1)][:300]
    assert len(y)==300
    seq = vary(np.stack([y[:,:126],3-y[:,194:][:,::-1]]),.995,rng)
    a,b = BASE[seq].view('S126').reshape(2,300)
    rows.extend(zip([9606]*300,a,b))
    truth.extend(write(data,sample,rows))
combine(data)
assert len(truth)==64000
pd.DataFrame(truth,columns=['seq','sample','true']).to_csv(dest/'truth.csv', index=False)
print(digest(host),len(source),len(truth))
