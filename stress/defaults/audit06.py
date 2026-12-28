"""Audit provenance, matched input blocks and Slurm costs for panel 06."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

from compare06 import compare, LOSS


def audit(w, out, accounting, dev):
    metrics = pd.read_csv(out/'metrics.csv')
    jobs = pd.read_csv(accounting, sep='|')
    rows = []
    for i, g in metrics.groupby("index"):
        p = w/f"cell-{i}"
        first = g.iloc[0]
        manifest = pd.read_csv(w/f'db-{int(first.block)}-{int(first.coverage)}'/'origin.csv')
        truth = pd.read_csv(p/'truth.csv')
        profiles = pd.read_csv(p/'profiles.csv')
        assert profiles.rows.sum() == 20000
        called = set(profiles.iloc[:, :2].values.ravel()) - {0}
        assert len(called) <= 200
        assert called.issubset(set(manifest.taxid))
        assert np.array_equal(truth.in_union, manifest.iloc[:len(truth), 2:].any(axis=1))
        assert round(truth.in_union.mean()*100) == first.coverage
        if i % 4:
            paired = pd.read_csv(w/f"cell-{i-i%4}"/"truth.csv")
            assert paired[['taxid', 'frequency', 'rare']].equals(truth[['taxid', 'frequency', 'rare']])
        if i % 8 >= 4:
            other = pd.read_csv(w/f"cell-{i-4}"/"truth.csv")
            assert other[['source_sha256','taxid']].equals(truth[['source_sha256','taxid']])
        job = (24168 if i in (0, 11) else 24170) if i < 16 else 24181
        batch = jobs[jobs.JobID == f'{job}_{i}.batch'].iloc[0]
        assert batch.State == 'COMPLETED' and batch.ExitCode == '0:0'
        rows.append(dict(index=i, block=first.block, id=batch.JobID, wall=batch.Elapsed,
                         cpu=batch.TotalCPU, rss=batch.MaxRSS, unique_calls=len(called),
                         identity=truth.identity.mean(), training_pool=first.pool_pairs,
                         input_sec=first.initial_sec, shared_sec=first.shared_sec))
    cells = pd.DataFrame(rows)
    cells.to_csv(out/'provenance.csv', index=False)
    print(cells.groupby('block').agg({'unique_calls':'max', 'training_pool':'sum',
                                      'input_sec':'mean','shared_sec':'mean'}))
    q = metrics[metrics.block == 0] if dev else metrics[metrics.block != 0]
    by, score, matched = compare(q, [.01, .02, .05])
    factors = ['input_pairs','richness','skew','ani','coverage']
    columns = ['accuracy', 'rare', 'l1', 'left', 'right', 'seconds','cpu'] + LOSS
    frames = []
    for factor in factors:
        profile = matched.groupby([factor,'cap','depth'])[columns].mean().reset_index()
        frames.append(profile.rename(columns={factor:'value'}).assign(factor=factor))
    table = pd.concat(frames, ignore_index=True)
    table.to_csv(out/'contrasts.csv', index=False)
    if not dev:
        cond = matched.groupby(['cap','depth','ani','coverage'])[columns].mean()
        cond.to_csv(out/'identity_coverage.csv')
        print(cond.loc[(200,1000000)])
        print(table[(table.factor == 'richness') & (table.depth == 1000000)].to_string(index=False))
        counts = matched.groupby(['cap','depth'])[LOSS].agg(['min','max'])
        counts.to_csv(out/'extremes.csv')
        assert len(metrics) == 672 and len(q)==480
    else:
        assert len(metrics)==192


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--development', action='store_true')
    a = parser.parse_args()
    o = a.root/('dev' if a.development else 'summary')
    audit(a.root, o, o/'resources.psv', a.development)
