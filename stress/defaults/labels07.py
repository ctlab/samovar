"""Account for every source and every extra label at fixed depth (D=40,000)."""
from pathlib import Path
import sys
import pandas as pd

CAPS = [20, 50, 100, 200, 300]


def trace(catalog, sources, in_db, observed, plans, alt, meta):
    for k in CAPS:
        hit = plans[k].gt(0)
        higher = plans.loc[:,k:].gt(0).any(axis=1)
        assert not (hit & ~observed).any() and not (observed & ~in_db).any()
        reason = pd.Series('outside', index=catalog.index)
        reason.loc[sources & ~in_db] = 'parent_missing'
        reason.loc[sources & in_db & ~observed] = 'no_call'
        reason.loc[sources & observed & ~higher] = 'no_positive_budget'
        reason.loc[sources & ~hit & higher] = 'only_at_larger_cap'
        reason.loc[sources & hit] = 'retained'
        reason.loc[hit & ~sources] = 'extra'
        z = catalog.loc[reason.ne('outside'), ['rare']].copy()
        z['status'] = reason
        z['count'] = plans[k]
        z['source'] = sources
        z['assigned_to'] = alt
        assert z.source.sum()==sources.sum()==meta['s']
        assert z['count'].sum()==40000 and hit.sum()<=k
        yield z.rename_axis('taxid').reset_index().assign(**meta,k=k)


def dev(w):
    for cell in range(72):
        z = pd.read_csv(w/f'grid-{cell}/allocation.csv',index_col=0)
        available = z.filter(regex='^taxID_').any(axis=1)
        seen = z.filter(regex='^obs_taxID_').gt(0).any(axis=1)
        plans = pd.DataFrame({k:z[f'k{k}d40000'] for k in CAPS})
        alt = pd.Series('other',index=z.index)
        alt.loc[z.sibling]='sibling'
        alt.loc[z.parent]='source'
        yield from trace(z,z.parent,available,seen,plans,alt,dict(cell=cell,s=z.parent.sum()))


def transfer(w):
    cat = pd.read_csv(w/'reserved/catalog.csv',index_col='species')
    available = cat.index0 | cat.index1
    for b in range(6):
        for j in (0,1):
            z = pd.read_csv(w/f'transfer-{b}-{j}/breadth-allocations.csv',index_col=0)
            assert z.index.equals(cat.index)
            seen = z.filter(regex='^taxID_').gt(0).any(axis=1)
            plans = pd.DataFrame({k:z[str(k)] for k in CAPS})
            src = z.requested_source
            alt = cat.domain.where(~src,'source')
            yield from trace(z,src,available,seen,plans,alt,dict(cell=2*b+j,s=src.sum()))


if __name__ == '__main__':
    root = Path(sys.argv[1])
    for name, run in [('development',dev),('transfer',transfer)]:
        result = pd.concat(run(root),ignore_index=True)
        assert not result.duplicated(['cell','k','taxid']).any()
        result.to_csv(root/f'labels-{name}.csv.gz',index=False)
        summary = result.groupby(['s','cell','k','status']).size().unstack(fill_value=0)
        print(name)
        print(summary.groupby(['s','k']).mean().round(3).to_string())
