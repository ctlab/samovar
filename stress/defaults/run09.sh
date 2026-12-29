#!/bin/bash
set -eu
d="$v/$1"
tag=$2
export u="$d"
if [[ $tag == native-kraken2 ]]; then
 python -u stress/defaults/stage08.py
elif [[ $tag == common-kraken2 ]]; then
 PYTHONPATH=$PWD/stress/defaults:$PYTHONPATH python -u - <<'PY'
import tempfile,shutil
from references08 import tool
from hash08 import digest
from pathlib import Path
import subprocess,os,json,time
p=Path(os.environ['u'])
loc=tempfile.TemporaryDirectory()
cache=Path(loc.name)
for src in (p/'kraken2').glob('*.k2d'):
    shutil.copyfile(src,cache/src.name)
    assert digest(src)==digest(cache/src.name)
out=p/'common-kraken2'
out.mkdir()
exe=Path(tool('kraken2')).resolve()
command=[str(exe),'--memory-mapping','--db',str(cache),'--paired','--threads','4','--output',str(out/'calls')]+[str(p/'development'/f'all.{i}.fq') for i in [1,2]]
(out/'binary.json').write_text(json.dumps(dict(config='common-kraken2',sha256=digest(exe),cpus='4',slurm=os.environ['SLURM_JOB_ID'])))
t=time.monotonic()
subprocess.run(command,check=True)
(out/'runs.jsonl').write_text(json.dumps(dict(command=command,exit=0,elapsed=time.monotonic()-t))+'\n')
loc.cleanup()
PY
else
 python -u stress/defaults/singles08.py "$tag"
fi
