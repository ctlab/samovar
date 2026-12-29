"""Evaluate the fidelity and elapsed time of the three separate budget controls."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

from choice07 import against, L, LIMITS


def summaries(x, limits):
    for family, subset in [('first', x.block < 6), ('second', x.block >= 6)]:
        group = x[subset]
        assert group.cell.nunique() == 36 and len(group) == 36 * 22
        cached = group.generation_sec.isna()
        normal = group.trees.eq(80) & np.isclose(group.threshold, 2 / 3)
        cap = group[cached & normal & group.rows.eq(40000) & group.d.eq(40000)]
        cat = group[cached & group.d.eq(100000)]
        timed = group[~cached]
        for kind, table, ref in [('depth/draws', timed, timed.d.eq(100000)),
                                 ('prefix', cat, cat.rows.eq(100000)),
                                 ('cap', cap, cap.k.eq(300))]:
            assert table.loc[ref].cell.nunique() == 36
            q = against(table, table[ref])
            q['fit_drop'] = q.cell.map(table.loc[ref].set_index('cell').rare_fit) - q.rare_fit
            q['elapsed'] = q.seconds + q.generation_sec.fillna(0)
            for (k, d, rows, reps), arm in q.groupby(['k', 'd', 'rows', 'communities']):
                assert len(arm) == arm.cell.nunique() == 36
                m = arm.groupby('block')[L].mean()
                yield dict(family=family, kind=kind, k=k, d=d, rows=rows, draws=reps,
                           passes=(m.mean().values <= limits).all(),
                           passing_blocks=(m.values <= limits).all(axis=1).sum(),
                           **m.mean().to_dict(), fit_drop=arm.fit_drop.mean(),
                           seconds=arm.elapsed.mean(), highwater_mib=arm.peak_kib.max() / 1024)


if __name__ == '__main__':
    source = Path(sys.argv[1])
    thresholds = np.array(list(map(float, sys.argv[2:]))) if len(sys.argv)>2 else LIMITS
    assert thresholds.shape == (3,) and np.isfinite(thresholds).all() and (thresholds >= 0).all()
    result = pd.DataFrame(summaries(pd.read_csv(source/'selection/fits.csv'), thresholds))
    assert len(result) == 28
    result.to_csv(source/'saturation.csv', index=False)
    print(result.round(5).to_string(index=False))
