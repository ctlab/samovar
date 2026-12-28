"""Audit panel completeness and compute paired block-level decisions."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

KEY = ["index", "input_pairs"]
FACTORS = ["block", "richness", "skew", "ani", "coverage"]
ARMS = {(200, 1000000), (200, 100000), (200, 10000),
        (100, 1000000), (50, 1000000), (100, 100000)}
LOSS = ["accuracy_loss", "l1_increase", "rare_loss"]


def read_cells(root, blocks):
    rows = []
    hashes = set()
    for block in blocks:
        catalogs = [pd.read_csv(root/f'db-{block}-{c}'/'origin.csv') for c in [65, 100]]
        assert catalogs[0].sha256.equals(catalogs[1].sha256)
        assert not hashes.intersection(catalogs[0].sha256)
        hashes.update(catalogs[0].sha256)
        assert len(hashes) == 340*(block+1)
        for i in range(16*block, 16*block+16):
            path = root/f'cell-{i}'
            data = pd.read_csv(path/'metrics.csv')
            truth = pd.read_csv(path/'truth.csv')
            plan = pd.read_csv(path/'allocations.csv', header=[0, 1, 2], index_col=0)
            assert data['index'].eq(i).all() and data.block.eq(block).all()
            assert len(data[FACTORS].drop_duplicates()) == 1
            r = data.iloc[0]
            assert len(truth) == r.richness and truth.frequency.sum() == 20000
            assert truth.in_union.sum()*100 == r.coverage*r.richness
            assert abs(truth.identity.mean()-r.ani/100)<.002
            assert truth.rare.sum()*5 == len(truth)
            assert np.array_equal(truth.taxid, catalogs[0].taxid[:len(truth)])
            assert set(data.input_pairs) == ({20000, 5000} if block == 0 else {20000})
            assert not data.duplicated(KEY+['cap','depth']).any()
            for _, g in data.groupby('input_pairs'):
                assert set(zip(g.cap, g.depth)) == ARMS
            for row in data.itertuples():
                counts = plan[(str(row.input_pairs), str(row.cap), str(row.depth))]
                assert counts.sum() == row.actual == row.depth
                assert (counts > 0).sum() == row.represented <= row.cap
                rate = truth.loc[truth.rare, 'taxid'].isin(counts[counts>0].index).mean()
                assert np.isclose(rate, row.rare)
                assert np.isclose(row.accuracy, row.correct/row.input_pairs)
                assert 0 <= row.l1 <= 2.000001 and 0 <= row.accuracy <= 1
                assert row.fit_rows == int(.8*row.actual)
            rows.append(data)
    df = pd.concat(rows, ignore_index=True)
    assert len(df[FACTORS].drop_duplicates()) == 16*len(blocks)
    return df


def compare(df, limits):
    ref = df.loc[(df.cap == 200) & (df.depth == 1000000)]
    metrics = ['accuracy', 'l1', 'rare', 'seconds', 'cpu']
    match = df.merge(ref[KEY+metrics], on=KEY, suffixes=('', '_ref'), validate='many_to_one')
    match['accuracy_loss'] = match.accuracy_ref-match.accuracy
    match['l1_increase'] = match.l1-match.l1_ref
    match['rare_loss'] = match.rare_ref-match.rare
    group = ['cap', 'depth']
    by = match.groupby(['block']+group)[metrics+LOSS+['represented']].mean().reset_index()
    mean = by.groupby(group).mean().drop(columns='block')
    for col in LOSS:
        mean[col+'_min'] = by.groupby(group)[col].min()
        mean[col+'_max'] = by.groupby(group)[col].max()
    mean['eligible'] = (mean[LOSS] <= limits).all(axis=1)
    # This frontier concerns incremental fitting costs with cached calls.
    values = mean[LOSS+['cpu','seconds']].to_numpy()
    mean['frontier'] = [not ((values <= x).all(axis=1) & (values < x).any(axis=1)).any()
                        for x in values]
    return by, mean.reset_index(), match


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--limits', nargs=3, type=float, default=[.01, .02, .05],
                   metavar=('ACCURACY_LOSS', 'L1_INCREASE', 'RARE_LOSS'))
    p.add_argument('--development', action='store_true')
    a = p.parse_args()
    if not np.isfinite(a.limits).all() or min(a.limits) < 0:
        p.error('Limits must be finite and nonnegative')
    data = read_cells(a.root, range(1 if a.development else 6))
    use = data.query('block == 0 and input_pairs == 20000' if a.development else 'block > 0')
    by, means, paired = compare(use, a.limits)
    out = a.output
    out.mkdir(exist_ok=False)
    (out/'limits.json').write_text(json.dumps(dict(zip(LOSS, a.limits)), indent=2))
    data.to_csv(out/'metrics.csv', index=False)
    by.to_csv(out/'blocks.csv', index=False)
    means.to_csv(out/'decisions.csv', index=False)
    paired.groupby(FACTORS[1:]+['cap','depth'])[LOSS].mean().to_csv(out/'strata.csv')
    print(means.to_string(index=False))
