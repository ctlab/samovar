"""Paired descriptive checks on the transfer fragments. No fitting or arm selection."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np


def checks(w):
    for b in range(6):
        for j in [0,1]:
            loc = w/f'transfer-{b}-{j}'
            t = pd.read_csv(loc/'evaluation.csv')
            m = pd.read_csv(loc/'metrics.csv')
            a, c = t.iloc[:,0], t.iloc[:,1]
            record = dict(block=b, shape=j, n=t.rows.sum())
            for name, calls in [('A',a),('B',c),('AB',a.where(a.ne(0),c)),('BA',c.where(c.ne(0),a))]:
                record[name] = t.loc[calls.eq(t.true),'rows'].sum()/record['n']
            assert np.allclose(m.left,record['A']) and np.allclose(m.right,record['B'])
            for row in m.itertuples():
                record[f'k{row.k}d{row.d}'] = row.accuracy
            yield record


if __name__ == '__main__':
    root = Path(sys.argv[1])
    v = pd.DataFrame(checks(root))
    v.to_csv(root/'baselines.csv',index=False)
    print(v.round(5).to_string(index=False))
    print(v.mean())
    ref = v.k300d1000000
    for name in ['A','B','AB','BA','k300d10000','k200d100000','k100d1000000']:
        u = ref-v[name]
        print(name, u.gt(0).sum(), u.min(), u.mean(), u.max())
