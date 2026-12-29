"""Stage the large Kraken index on local scratch while calculating the lock hashes."""
from pathlib import Path
import tempfile
import shutil
import os
import csv
import hashlib
import time

from hash08 import files
from singles08 import run, NATIVE

root = Path(os.environ['u'])
db = Path(os.environ['db'])
tag = 'native-kraken2'
with tempfile.TemporaryDirectory() as loc:
    local = Path(loc)
    out = local/NATIVE['kraken2']
    out.mkdir(parents=True)
    assert shutil.disk_usage(out).free>550_000_000_000
    start = time.monotonic()
    with (root/f'{tag}.hash.csv').open('x') as table:
        writer = csv.writer(table)
        writer.writerow(['config','file','bytes','mtime_ns','sha256'])
        for path in sorted(files(root,db,tag)):
            print(path.name,flush=True)
            st = path.stat()
            h = hashlib.sha256()
            with path.open('rb') as f, (out/path.name).open('xb') as g:
                while data:=f.read(8<<20):
                    g.write(data)
                    h.update(data)
            assert st.st_mtime_ns==path.stat().st_mtime_ns
            assert st.st_size==(out/path.name).stat().st_size>0
            writer.writerow([tag,str(path.relative_to(db)),st.st_size,st.st_mtime_ns,h.hexdigest()])
            table.flush()
            print(time.monotonic()-start,flush=True)
    run(tag,root,local,None,root/tag)
