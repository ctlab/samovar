"""Sequential PE replay on the registered toy indexes. No training here."""
from pathlib import Path
import tempfile
import subprocess
import sys
import re
import hashlib

import numpy as np
import pandas as pd

from samovar.paths import resolve_executable
from samovar.scores import majority_vote
from samovar.tool_spec import scheduler_threads


def measure(reads, db, tmp):
    files = []
    for mate in (1, 2):
        path = tmp/f'm{mate}.fq'
        with next(reads.glob(f'*R{mate}.fastq')).open() as source, path.open('w') as dest:
            keys = []
            for i in range(1000000):
                k = source.readline().strip().split('/')[0]
                if i % 20:
                    for _ in range(3):
                        source.readline()
                    continue
                keys.append(k)
                dest.write(f'@q{i}/{mate}\n')
                for _ in range(3):
                    dest.write(source.readline())
        if files:
            assert keys == original
        original = keys
        files.append(path)
    y = np.array([int(re.search('taxid:([0-9]+)', k)[1]) for k in keys])
    print(len(set(keys)), np.unique(y, return_counts=True))
    assert len(set(keys)) == len(y) and len(set(y)) == 3
    for repeat, budgets in enumerate(((1, 4, 12), (12, 4, 1))):
        for budget in budgets:
            calls = {}
            elapsed = 0
            peak = 0
            for name in ['kaiju', 'kraken2']:
                threads = scheduler_threads(name, budget)
                exe = resolve_executable(name, tool_key=name)
                folder = db/(name+'_db')
                out = tmp/'calls'
                if name == 'kaiju':
                    cmd = [exe, '-x', '-z', str(threads), '-t', folder/'nodes.dmp', '-f', folder/'kaiju_db.fmi',
                           '-i', files[0], '-j', files[1], '-o', out]
                else:
                    cmd = [exe, '--threads', str(threads), '--db', folder, '--paired', '--output', out, *files]
                subprocess.run(['/usr/bin/time', '-f', '%e %M', '-o', tmp/'cost', *cmd], check=True)
                sec, rss = (tmp/'cost').read_text().split()
                elapsed += float(sec)
                peak = max(peak, int(rss))
                z = pd.read_csv(out, sep='\t', header=None, usecols=[1, 2], dtype=str)
                z.index = z[1].str.extract('^q([0-9]+)(?:/[12])?$', expand=False).astype(int)
                print(name,len(z),z.index.nunique(),z.index.min(),z.index.max(),z.head(2))
                assert np.array_equal(z.sort_index().index, np.arange(len(y)))
                calls[name] = z[2].sort_index().astype(int).to_numpy()
                yield dict(rep=repeat, budget=budget, tool=name, threads=threads, seconds=sec,
                           peak_kib=rss, correct=int((calls[name]==y).sum()), n=len(y),
                           digest=hashlib.sha256(calls[name].tobytes()).hexdigest())
            vote = majority_vote(pd.DataFrame(calls), list(calls)).astype(int).to_numpy()
            yield dict(rep=repeat, budget=budget, tool='vote', threads=budget, seconds=elapsed,
                       peak_kib=peak, correct=int((vote==y).sum()), n=len(y),
                       digest=hashlib.sha256(vote.tobytes()).hexdigest())


if __name__ == '__main__':
    import samovar
    print(samovar.__file__)
    with tempfile.TemporaryDirectory() as loc:
        df = pd.DataFrame(measure(Path(sys.argv[1]), Path(sys.argv[2]), Path(loc)))
    df.to_csv(sys.argv[3], index=False)
    print(df.drop(columns='digest'))
