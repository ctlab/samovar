"""Representation in the shuffled CAT before the potentially stratified train/test split."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom


def estimate(w):
    x = pd.read_csv(w/'selection/fits.csv')
    for cell, fits in x.groupby('cell'):
        z = pd.read_csv(w/f'grid-{cell}/allocation.csv')
        assert z.rare.sum()*5 == z.parent.sum()
        bank = z.k300d100000
        assert bank.sum()==100000
        for arm in fits[fits.generation_sec.isna() & fits.d.eq(100000)].itertuples():
            count = bank[z.rare].to_numpy()
            expected = hypergeom.sf(0,arm.d,count,arm.rows).mean()
            assert 0 <= expected <= arm.rare+1e-10
            yield dict(cell=cell, block=arm.block, s=arm.s, shape=arm.shape, rows=arm.rows,
                       allocated=arm.rare, predicted=expected, observed=arm.rare_cat, fitted=arm.rare_fit,
                       residual=arm.rare_cat-expected, absolute=abs(arm.rare_cat-expected))


if __name__=='__main__':
    root = Path(sys.argv[1])
    out = pd.DataFrame(estimate(root))
    assert len(out)==288 and np.allclose(out.query('rows==100000').residual,0)
    out.to_csv(root/'representation.csv',index=False)
    print(out.groupby(['rows','shape'])[['predicted','observed','fitted','absolute']].mean().round(6))
    print(out.groupby('rows')[['predicted','observed','fitted','absolute']].mean().round(6))
