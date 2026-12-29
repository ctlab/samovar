"""Verify complete, paired evidence before estimating mean losses."""
from pathlib import Path
import json
import sys
import zipfile

import numpy as np
import pandas as pd

from choice07 import against, L

ARMS = {(100,1000000),(200,100000),(300,10000),(300,1000000)}


def intervals(x, limits):
    for base in [(300,1000000),(100,1000000),(200,100000)]:
        q = against(x,x[(x.k==base[0])&(x.d==base[1])])
        for (k,d),g in q.groupby(['k','d']):
            means = g.groupby('block')[L].mean().to_numpy()
            assert means.shape==(6,3) and np.isfinite(means).all()
            sample = np.random.default_rng(72901).integers(0,6,(10000,6))
            lower,upper = np.quantile(means[sample].mean(axis=1),[.025,.975],axis=0)
            row = dict(base_k=base[0],base_d=base[1],k=k,d=d,
                       eligible=(means.mean(axis=0)<=limits).all(),
                       upper_within=(upper<=limits).all(),
                       passing_cells=(g[L].values<=limits).all(axis=1).sum())
            for key,mu,lo,hi in zip(L,means.mean(axis=0),lower,upper):
                row.update({key:mu,key+'_lo':lo,key+'_hi':hi,key+'_worst':g[key].max()})
            yield row


def verify(w, target, limits):
    panel = pd.read_csv(w/'reserved/distance.csv')
    assert panel.input_hash.is_unique and panel.all_parent.all() and not panel.exact.any()
    catalog = pd.read_csv(w/'reserved/catalog.csv')
    assert catalog.species.is_unique and catalog.sha256.is_unique and len(catalog)==1037
    assert catalog[['index0','index1']].sum().tolist()==[857,857]
    summary, breadth = [],[]
    for b in range(6):
        group = panel[panel.block==b]
        assert group.split.eq('transfer').all()
        assert len(group)==[60,100,140][b%3] and group.species.is_unique
        assert set(group.species)==set(catalog.loc[catalog.block.eq(b),'species'])
        rare = group.loc[group['rank']>=.8*len(group),'species']
        r = pd.read_csv(w/f'breadth-{b}.csv')
        assert len(r)==10 and not r.duplicated(['shape','k']).any()
        assert r.eval('allocated==recovered+extra').all() and r.rows.eq(40000).all()
        breadth.append(r)
        for j in (0,1):
            path = w/f'transfer-{b}-{j}'
            arms = pd.read_csv(path/'metrics.csv')
            assert len(arms)==4 and set(zip(arms.k,arms.d))==ARMS
            assert arms.block.eq(b).all() and arms['shape'].eq(j).all()
            assert arms.eval('correct+wrong+abstained==20000').all()
            assert np.allclose(arms.correct/20000,arms.accuracy)
            assert arms.eval('rows==d and fit_rows*5==rows*4').all()
            assert (arms.total>arms.seconds).all()
            test = pd.read_csv(path/'evaluation.csv')
            assert test.rows.sum()==20000 and test.true.isin(group.species).all()
            for col in ['left','right']:
                t = [c for c in test if c.startswith('taxID_'+col)][0]
                assert np.allclose(arms[col],test.loc[test[t]==test.true,'rows'].sum()/20000)
            z = pd.read_csv(path/'allocation.csv',index_col=0,header=[0,1])
            for a in arms.itertuples():
                q = z[str(a.k),str(a.d)]
                assert q.sum()==a.d and (q>0).sum()==a.allocated<=a.k
                assert (group.species.isin(q.index[q>0])).sum()==a.recovered
                assert np.isclose(rare.isin(q.index[q>0]).mean(),a.rare)
            extra = pd.read_csv(path/'breadth-allocations.csv',index_col=0)
            assert set(extra.index)==set(catalog.species)
            assert set(extra.index[extra.requested_source])==set(group.species)
            assert set(extra.index[extra.rare])==set(rare)
            pd.testing.assert_series_equal(extra.realized, test.groupby('true').rows.sum().reindex(
                extra.index,fill_value=0),check_dtype=False,check_names=False)
            check = r[r['shape'].eq(j)]
            assert set(check.k)=={20,50,100,200,300}
            for a in check.itertuples():
                q = extra[str(a.k)]
                assert q.sum()==40000 and (q>0).sum()==a.allocated<=a.k
                assert (q[extra.requested_source]>0).sum()==a.recovered
                assert np.isclose((q[extra.rare]>0).mean(),a.rare)
                assert a.correct+a.wrong+a.abstained==20000 and a.fit_rows==32000
            arms['cell'] = 2*b+j
            arms['manual'] = (arms['union']>300)|arms.status.ne('ok')
            summary.append(arms)
    x = pd.concat(summary,ignore_index=True)
    y = pd.concat(breadth,ignore_index=True)
    result = pd.DataFrame(intervals(x,limits))
    target.mkdir(exist_ok=False)
    x.to_csv(target/'transfer.csv',index=False)
    y.to_csv(target/'breadth.csv',index=False)
    result.to_csv(target/'paired.csv',index=False)
    avg = x.groupby(['k','d'])[['accuracy','l1','rare','rare_fit','allocated','recovered','generation_sec',
        'annotation_sec','seconds','total','off_source','wrong','abstained','manual']].mean()
    avg.to_csv(target/'means.csv')
    print(avg.round(5).to_string())
    print(result.round(5).to_string(index=False))
    print(x[x.k.eq(300)&x.d.eq(10000)][['block','shape','union','effective','accuracy','left','right','rare','manual']].round(5).to_string(index=False))
    print(y.groupby(['s','mixed','k'])[['accuracy','l1','rare','recovered','extra']].mean().round(4).to_string())
    with zipfile.ZipFile(target/'evidence.zip','w',zipfile.ZIP_DEFLATED) as z:
        for pattern in ['transfer-*/*.csv','breadth-*.csv','transfer7-*.log','broad7-*.log','accounting.tsv','saturation.csv']:
            for path in sorted(w.glob(pattern)):
                z.write(path,path.relative_to(w))
    print(len(z.namelist()),'items')


if __name__=='__main__':
    policy = json.loads(Path(__file__).with_name('policy07.json').read_text())
    margins = np.array(list(map(float,sys.argv[3:])) if len(sys.argv)>3 else policy['limits'])
    assert margins.shape==(3,) and np.isfinite(margins).all() and (margins>=0).all()
    verify(Path(sys.argv[1]),Path(sys.argv[2]),margins)
