"""Crossed table audit. The pooled target is the mean of classified source fractions."""
from pathlib import Path
import tempfile
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import ks_2samp

from adaptive import FEATURES, describe
from samovar.regenerate import stage_regenerate_tables


def context(samples, known=True):
    ids = sorted(set.union(*(set(s.iloc[:, :2].values.ravel()) for s in samples)) - {0})
    counts = np.array([[s.groupby(c).rows.sum().reindex([0, *ids], fill_value=0)
                        for c in s.columns[:2]] for s in samples])
    if not known:
        return {'status': 'unknown_index'}
    if not counts[:, :, 1:].sum(axis=-1).all():
        return {'status': 'no_evidence'}
    f = dict(zip(FEATURES, describe(counts)))
    f.update(depth=counts[:, 0].sum(axis=1).mean(), refusal=1-f['classified'],
             union=len(ids), status='ok', var_caller_h=np.nan)
    p = counts[:, :, 1:] / counts[:, :, 1:].sum(axis=2, keepdims=True)
    h = -(p*np.log(np.maximum(p, 1e-300))).sum(axis=-1)
    f.update(var_caller_h=h.var(axis=1).mean(), tv=np.abs(p[:, 0]-p[:, 1]).sum(axis=1).mean()/2)
    if len(samples) == 1:
        f.update(sd_log_depth=np.nan, sd_sample_h=np.nan, between_samples=np.nan)
    f['var_sample_h'] = f['sd_sample_h']**2
    return f


def run(base, old):
    for b in range(1 if old else 6):
        for offset in (0, 8):
            # Two shapes crossed with two identities, same union coverage.
            frames = [pd.read_csv(base/f'cell-{16*b+offset+j}/profiles.csv') for j in (1, 3, 5, 7)]
            inputs = []
            for name in frames[0].columns[:2]:
                x = pd.concat([frame.groupby(name).rows.sum().drop(0, errors='ignore')
                               for frame in frames], axis=1).fillna(0).astype(int)
                x.columns = [f'N_{i+1}' for i in range(len(frames))]
                inputs.append(x.rename_axis('taxid'))
            start = pd.concat(inputs, axis=1).fillna(0)
            target = (start/start.sum()).mean(axis=1)
            for mode in ['concat_weighted', 'concat', 'direct', 'bootstrap', 'vae', 'glm', 'camisim-table']:
                for seed in [11, 42, 75]:
                    for scale in [False, True]:
                        with tempfile.TemporaryDirectory() as loc:
                            src = Path(loc)/'initial_abundance'
                            src.mkdir()
                            for j, x in enumerate(inputs):
                                x.to_csv(src/f'caller{j}.csv')
                            t = time.perf_counter()
                            cfg = dict(table_reads_generator=mode, seed=seed, max_genomes=300,
                                       N_reads=10000, rescale_abundance=scale)
                            out = stage_regenerate_tables(loc, cfg)
                            sec = time.perf_counter()-t
                            z = pd.concat([v.set_index(v.taxid.astype(int)).filter(regex='^N_')
                                           for v in out.values()], axis=1).reindex(target.index).fillna(0)
                            assert z.shape[1] and (z.sum()>0).all() and (z>=0).all().all()
                            q = z/z.sum()
                            pooled = q.mean(axis=1)
                            if not old and mode.startswith('concat'):
                                assert z.shape[1] == 1 and z.sum().iloc[0] == 10000
                            yield dict(block=b, panel=offset, mode=mode, seed=seed, scale=scale,
                                       n=z.shape[1], min_total=z.sum().min(), max_total=z.sum().max(),
                                       missed=int((z.sum(axis=1)==0).sum()), seconds=sec,
                                       bc=(pooled-target).abs().sum()/2, ks=ks_2samp(pooled,target,
                                       method='asymp').statistic,
                                       source_bc=np.abs((start/start.sum()).values-pooled.values[:, None]).sum(axis=0).mean()/2)


if __name__ == '__main__':
    import samovar
    print(samovar.__file__)
    base, dest = map(Path, sys.argv[1:3])
    old = sys.argv[3] == 'old'
    assert old == Path(samovar.__file__).resolve().is_relative_to(base/'src')
    if not old:
        rows = []
        for i in range(96):
            s = pd.read_csv(base/f'cell-{i}/profiles.csv')
            for n in (10, 500, 5000, 20000):
                draws = np.random.default_rng(i).multivariate_hypergeometric(s.rows, n)
                rows.append(dict(cell=i, n=n, **context([s.assign(rows=draws)])))
            if i%16 == 15:
                pool = [pd.read_csv(base/f'cell-{i-j}/profiles.csv') for j in (0, 2, 4, 6)]
                rows.append(dict(cell=i, n=80000, **context(pool)))
        assert context([s], False)['status'] == 'unknown_index'
        assert context([s.assign(rows=0)])['status'] == 'no_evidence'
        pd.DataFrame(rows).to_csv(dest/'contexts.csv', index=False)
    df = pd.DataFrame(run(base, old))
    df.to_csv(dest/f'modes-{sys.argv[3]}.csv', index=False)
    print(df.groupby(['mode','scale'])[['n','min_total','max_total','bc','ks','missed']].mean())
