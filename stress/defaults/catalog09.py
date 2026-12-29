"""Audit previously unused source species before fixing any validation labels."""
import gzip
import hashlib
import os
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import sparse
from catalog07 import sequences
from origins07 import CODES, sketch


def screen(base,old,index,out):
    cat = pd.read_csv(old/'catalog.csv')
    x = pd.read_table(base/'lineages.tsv',names=list(cat.columns[:11]),keep_default_na=False)
    ok = (x.domain.isin(['Archaea','Bacteria']) & (x['size']>100000) &
          x.acc.str.fullmatch(r'GC[AF]_\d+\.\d+') & (x.species>0) &
          ~x.species.isin(cat.species) & ~x.acc.isin(cat.acc))
    # One deterministic assembly per new label, never chosen by a benchmark result.
    x = x[ok].sort_values('acc').drop_duplicates('species').iloc[index::8].copy()
    rows = []
    with gzip.open(out/f'new{index}.gz','wb') as f:
        for r in x.itertuples():
            seqs = list(sequences(r.acc))
            h = hashlib.sha256()
            for seq in seqs:
                h.update(seq+b'\n')
            raw = b'N'.join(seqs)
            s = sketch(CODES[np.frombuffer(raw,'u1')])
            rows.append((sum(map(len,seqs)),len(seqs),h.hexdigest(),len(s)))
            f.write(b' '.join([str(r.species).encode(),*sorted(s)])+b'\n')
    x[['bases','contigs','sha256','anchors']] = rows
    x.to_csv(out/f'new{index}.csv',index=False)
    print(len(x),x.bases.sum())


def merge(base,old,out):
    cat = pd.read_csv(old/'catalog.csv')
    x = pd.concat([pd.read_csv(out/f'new{i}.csv') for i in range(8)],ignore_index=True)
    assert x.species.is_unique and not set(cat.species)&set(x.species)
    keys,values,steps,words = [],[],[0],{}
    for path in [*sorted((base/'reserved').glob('sketch*.gz')),*sorted(out.glob('new*.gz'))]:
        with gzip.open(path,'rb') as f:
            for line in f:
                k,*tokens = line.split()
                if int(k)<0:
                    continue
                keys.append(int(k))
                values.extend(words.setdefault(t,len(words)) for t in tokens)
                steps.append(len(values))
    assert len(set(keys))==len(keys)==len(cat)+len(x)
    a = sparse.csr_matrix((np.ones(len(values),dtype='i4'),values,steps),shape=(len(keys),len(words)))
    n = np.asarray(a.sum(1)).ravel()
    related = set()
    links = []
    for i in range(0,len(keys),128):
        b = a[i:i+128]
        cross = (b@a.T).toarray()
        sim = cross/np.maximum(1,n[i:i+128,None]+n[None,:]-cross)
        for j,k in zip(*np.where(sim>.25)):
            if i+j<k:
                related.update([keys[i+j],keys[k]])
                links.append((keys[i+j],keys[k],sim[j,k]))
    pd.DataFrame(links,columns=['a','b','jaccard']).to_csv(out/'links.csv',index=False)
    x['near'] = x.species.isin(related)
    x['duplicate'] = x.duplicated('sha256',keep=False)|x.sha256.isin(cat.sha256)
    x['eligible'] = (~x.near & ~x.duplicate & x.anchors.ge(100))
    x.to_csv(out/'screen.csv',index=False)
    print(x.groupby(['domain','eligible']).bases.agg(['count','sum']))
    print('genera',x.loc[x.eligible,'genus'].nunique(),'related pairs',len(links))


if __name__=='__main__':
    args = [Path(os.environ[k]) for k in ('w','u')]
    dest = Path(os.environ['v'])/'sources'
    if sys.argv[1]=='merge':
        merge(*args,dest)
    else:
        screen(*args,int(sys.argv[1]),dest)
