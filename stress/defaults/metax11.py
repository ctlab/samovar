"""Paired filter diagnostic on the frozen Metax alignments."""
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from references08 import tool
from hash08 import digest

root = Path(os.environ['h'])
src = Path(os.environ['z'])/'test/common-metax'
exe = Path(tool('metax')).resolve()
assert digest(exe) == json.loads((src/'binary.json').read_text())['sha256']
params = sys.argv[1]
runs = [json.loads(row) for row in (src/'runs.jsonl').read_text().splitlines()]
dest = root/params
dest.mkdir(exist_ok=True)
for record in runs:
    args = record['command']
    sample = Path(args[args.index('--outprefix')+1]).name
    sam = src/(sample+'.sam')
    out = dest/sample
    if out.with_suffix('.json').exists():
        continue
    args[args.index('--outprefix')+1] = str(out)
    args[args.index('--threads')+1] = os.environ['SLURM_CPUS_PER_TASK']
    args.extend(['--reuse-sam',str(sam),'--verbose'])
    if params != 'default':
        args.extend(['--identity',params])
    started = time.monotonic()
    with out.with_suffix('.txt').open('w') as stream:
        subprocess.run(args,cwd=dest,stdout=stream,stderr=subprocess.STDOUT,check=True)
    elapsed = time.monotonic()-started
    hashes = {}
    for ext in ('.profile.txt','.classify.txt'):
        new = out.with_suffix(ext)
        hashes[ext] = digest(new)
        if params=='default':
            old = src/new.name
            assert sorted(old.read_text().splitlines()) == sorted(new.read_text().splitlines()),new
    out.with_suffix('.json').write_text(json.dumps(dict(elapsed=elapsed,
        sam=digest(sam),sha256=hashes,job=os.environ['SLURM_JOB_ID'])))
    print(params,sample,round(elapsed,2),flush=True)
