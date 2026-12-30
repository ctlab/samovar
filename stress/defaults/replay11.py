"""Measure the boundaries in fit09 using a scratch copy and verify every decision."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import resource
import time
import pandas as pd
import fit09 as f

h = Path(os.environ["h"])
z = Path(os.environ["z"])
tree, _, _ = f.species_map()
stages = []


def timed(function, stage):
    def invoke(*args, **kwargs):
        start = time.monotonic()
        cpu = time.process_time()
        value = function(*args, **kwargs)
        stages.append(dict(panel=panel, sample=sample, stage=stage, elapsed=time.monotonic()-start,
                           cpu=time.process_time()-cpu, threads=1, job=os.environ['SLURM_JOB_ID'],
                           process_hwm_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                           rows=len(args[0]['profile']) if stage=='apply' else len(args[0])))
        return value
    return invoke


f.train_models = timed(f.train_models, 'train')
f.profile_tables_with_model = timed(f.profile_tables_with_model, 'apply')
for panel, source in [('base',z), ('drop',h/'drop'), ('native',Path(os.environ['v']))]:
    path = source/('native' if panel=='native' else 'full')
    ref = pd.read_csv(path/'predictions.csv.gz',index_col='seq')
    tags = [c for c in ref if '-' in c]
    ref_train = pd.read_csv(path/'train.csv.gz',index_col='seq')
    x = pd.DataFrame({k:pd.read_csv(path/k/'normalized.csv.gz',index_col='seq').pred for k in tags})
    assert x.index.equals(ref_train.index)
    for sample,y in ref_train.groupby(ref_train.index.str[:3]):
        with TemporaryDirectory() as scratch:
            test = ref.loc[ref.index.str.startswith(sample)]
            tmp = Path(scratch)/'fit'
            out = f.predict(test[tags],x.loc[y.index],y.true,tree,tmp)
            pd.testing.assert_frame_equal(test,out,check_dtype=False)
            size = sum(p.stat().st_size for p in tmp.iterdir())
            for row in stages[-2:]:
                row['scratch_output_bytes'] = size
    print(panel,len(ref))
pd.DataFrame(stages).to_csv(h/'replay.csv',index=False)
