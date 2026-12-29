"""Reference audit independent of classifier results. Read-only shared inputs."""
from pathlib import Path
import sys
import re
import hashlib
import gzip

import numpy as np
import pandas as pd
from scipy import sparse
from catalog07 import sequences, fasta
from panel06 import BASE, vary

CODES = np.full(256,4,dtype='u1')
CODES[BASE] = np.arange(4)


def template(row):
    seq = b'N'.join(sequences(row.acc))
    assert len(seq)==row.bases+row.contigs-1
    return CODES[np.frombuffer(seq,'u1')]


def source(row, x):
    y = x.copy()
    ok = x<4
    y[ok] = vary(x[ok],row.identity,np.random.default_rng([row.seed,row.species]))
    return y


def sketch(x):
    seq = b'ACGTN'
    s = np.frombuffer(seq,'u1')[x].tobytes()
    # Deterministic oriented 25-mers beginning with a fixed six-base anchor.
    return {m[1] for m in re.finditer(b'(?=(AGTCTA[ACGT]{19}))',s)}


def scan(w, i):
    df = pd.read_csv(w/'catalog.csv')
    rows = []
    with gzip.open(w/f'sketch{i}.gz','wb') as stream:
        for r in df.iloc[i::12].itertuples():
            x = template(r)
            h = hashlib.sha256(x).hexdigest()
            k = sketch(x)
            stream.write(b' '.join([str(r.species).encode(),*sorted(k)])+b'\n')
            if r.block<0:
                continue
            y = source(r,x)
            count = (x<4).sum()
            obs = 1-(x!=y).sum()/count
            assert abs(obs-r.identity)<.002
            rows.append(dict(species=r.species,callable=count,fraction=count/r.bases,
                             identity_real=obs,exact=obs==1,reference_hash=h,
                             input_hash=hashlib.sha256(y).hexdigest()))
            stream.write(b' '.join([str(-r.species).encode(),*sorted(sketch(y))])+b'\n')
    pd.DataFrame(rows).to_csv(w/f'dist{i}.csv',index=False)


def combine(w):
    catalog = pd.read_csv(w/'catalog.csv')
    audit = pd.concat([pd.read_csv(w/f'dist{i}.csv') for i in range(12)])
    assert audit.input_hash.is_unique and not set(audit.input_hash)&set(audit.reference_hash)
    keys, values, steps, words = [],[],[0],{}
    for i in range(12):
        for line in gzip.open(w/f'sketch{i}.gz','rb'):
            k,*tokens = line.split()
            keys.append(int(k))
            values.extend(words.setdefault(t,len(words)) for t in tokens)
            steps.append(len(values))
    m = sparse.csr_matrix((np.ones(len(values),np.int32),values,steps))
    lookup = {k:i for i,k in enumerate(keys)}
    ref = m[[lookup[t] for t in catalog.species]]
    query = m[[lookup[-t] for t in audit.species]]
    overlap = (ref@ref.T).toarray()
    mass = np.asarray(ref.sum(1))
    matches = overlap/np.maximum(mass+mass.T-overlap,1)
    a,b = np.where(np.triu(matches,1)>.25)
    pairs = pd.DataFrame(dict(left=catalog.species.values[a],right=catalog.species.values[b],
                              blockA=catalog.block.values[a], blockB=catalog.block.values[b],
                              jaccard=matches[a,b]))
    pairs.to_csv(w/'near.csv',index=False)
    print(pairs.head(16),flush=True)
    shared = (query@ref.T).toarray()
    tot = np.asarray(query.sum(1))+np.asarray(ref.sum(1)).T-shared
    sim = shared/np.maximum(tot,1)
    for name in ['all','index0','index1']:
        use = sim.copy()
        if name!='all':
            use[:,~catalog[name].to_numpy()] = -1
        score = use.max(axis=1)
        nearest = catalog.species.to_numpy()[use.argmax(axis=1)]
        audit[name+'_best'] = np.where((score>0)&((use==score[:,None]).sum(1)==1),nearest,0)
        audit[name+'_jaccard'] = score
        audit[name+'_parent'] = audit.species==audit[name+'_best']
    report = catalog.merge(audit,validate='1:1')
    assert len(report)==840
    report.to_csv(w/'distance.csv',index=False)
    print(report.groupby('split')[['identity_real','fraction','exact','all_parent','index0_parent','index1_parent']].mean().to_string())


def native(w, db):
    from samovar.genome_index import genome_data_map
    df = pd.read_csv(w/'catalog.csv')
    data = genome_data_map()
    print('indexed accessions',len(data))
    df['local_record'] = df.acc.isin(data)
    df['proteome_by_taxid'] = [Path(f'../samovar/genomes/proteomes/{i}.faa.gz').is_file() for i in df.original]
    ann = next((db/'metax/metax-abfph_cc-v_ccs-refseq_202509').glob('*.ann'))
    df['metax'] = df.acc.isin(set(re.findall(r'GC[AF]_\d+\.\d+',ann.read_text())))
    for d in ['pracken_2025oct','standard_8GB_2025oct']:
        path = db/'kraken2'/d
        tax = {int(row.split('\t')[4]) for row in (path/'inspect.txt').read_text().splitlines() if row.count('\t')>=5}
        df[d+'_species'] = df.species.isin(tax)
        found = set()
        pattern = re.compile(rb'GC[AF]_\d+\.\d+')
        with (path/'library_report.tsv').open('rb') as f:
            for line in f:
                found.update(pattern.findall(line.rsplit(b'\t',1)[-1]))
        df[d+'_accession'] = df.acc.isin({a.decode() for a in found})
        print(d,len(found),flush=True)
    uniq = db/'krakenuniq/femoflor_big/seqid2taxid.map'
    df['uniq_taxid'] = df.original.isin(set(pd.read_table(uniq,header=None)[1]))
    df.to_csv(w/'native.csv',index=False)
    print(df.iloc[:,-8:].sum())


if __name__=='__main__':
    w = Path(sys.argv[1])
    if sys.argv[2]=='native':
        native(w,Path(sys.argv[3]))
    elif sys.argv[2]=='scan':
        scan(w,int(sys.argv[3]))
    else:
        combine(w)
