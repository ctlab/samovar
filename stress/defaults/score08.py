"""Verify output IDs, collapse alignments and score paired fragments with SAMOVAR."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from samovar.kreport import KReportTaxonomy
from samovar.scores import _score_rank_units, _at_rank, profile_scores

from hash08 import digest
from singles08 import NATIVE


def uniq_map(folder):
    old = folder/'seqid2taxid.map.orig'
    if not old.exists():
        return {}
    base = pd.read_table(old,header=None,usecols=[0,1]).set_index(0)[1]
    cur = pd.read_table(folder/'seqid2taxid.map',header=None,usecols=[0,1]).set_index(0)[1]
    assert set(base.index)==set(cur.index)
    match = dict(zip(cur.values,base.reindex(cur.index)))
    assert all(match[k]==v for k,v in zip(cur.values,base.reindex(cur.index)))
    return match


def direct(tag, path, ids, folder):
    name = tag.split('-')[1]
    mapped = uniq_map(folder) if name=='krakenuniq' else {}
    found = {}
    if name=='metax':
        files = sorted(path.glob('d*.classify.txt'))
        assert {f.name.split('.')[0] for f in files}=={k[:3] for k in ids}
    else:
        files = [path/'calls']
    for f in files:
        if name=='metax':
            log = f.with_name(f.name.split('.')[0]+'.log').read_text()
            reported, = re.findall(r'Number of taxonomically classified reads: (\d+)',log)
            assert 'Taxonomy profiling finished.' in log
            before = len(found)
        else:
            assert f.stat().st_size>0
        with f.open() as handle:
            for i,line in enumerate(handle):
                fields = line.rstrip('\n').split('\t')
                if name=='metax':
                    if i==0 and not fields[1].isdigit():
                        continue
                    ident,call = fields[:2]
                else:
                    ident,call = fields[1:3]
                uid = re.sub('/[12]$','',ident.split()[0])
                assert uid in ids and uid not in found,(f,uid)
                if name=='metax':
                    assert f.name.startswith(uid[:3]+'.')
                found[uid] = int(mapped.get(int(call),int(call)))
        if name=='metax':
            assert len(found)-before==int(reported)
    if name!='metax':
        assert set(found)==ids,(len(found),len(ids))
    return found


def alignments(tag,path,ids,species):
    candidates = defaultdict(lambda:defaultdict(dict))
    seen = set()
    with (path/'calls').open() as handle:
        for line in handle:
            if tag=='common-bowtie2':
                if line.startswith('@'):
                    continue
                q = line.strip().split('\t')
                uid = q[0]
                flag = int(q[1])
                assert uid in ids
                seen.add(uid)
                if flag & 4 or not flag & 64:
                    continue
                assert flag & 2 and q[6]=='='
                tax = int(q[2].split('|')[1])
                vals = {c.split(':')[0]:c.split(':')[-1] for c in q[11:]}
                score = int(vals['AS'])+int(vals['YS'])
                mate = 'pair'
            else:
                query,seqid,stax,score,title = line.rstrip('\n').split('\t',4)
                uid,mate = query.rsplit('/',1)
                assert uid in ids and mate in ('1','2')
                if tag=='common-blastn':
                    tax = int(next(x for x in (seqid,title) if x.startswith(('GCA_','GCF_'))).split('|')[1])
                else:
                    ranks = {species(int(v)) for v in stax.split(';')}
                    if len(ranks)!=1:
                        continue
                    tax, = ranks
                score = float(score)
            by_mate = candidates[uid][tax]
            by_mate[mate] = max(score,by_mate.get(mate,-np.inf))
    if tag=='common-bowtie2':
        assert seen==ids
    calls = {}
    for uid,options in candidates.items():
        scores = {tax:sum(mates.values()) for tax,mates in options.items()}
        top = max(scores.values())
        best = [k for k,v in scores.items() if v==top]
        calls[uid] = best[0] if len(best)==1 else 0
    return calls


def evaluate(root,db,tax,tags):
    tree = KReportTaxonomy.from_taxdump(tax)
    version = digest(tax/'nodes.dmp')[:12]
    merged = {}
    for line in (tax/'merged.dmp').open():
        a,b = line.split('|')[:2]
        merged[int(a)] = int(b)

    @lru_cache(maxsize=None)
    def species(t):
        node = merged.get(t,t)
        if node and node not in tree.tree:
            raise ValueError(f'No taxonomic conversion for {t}')
        return _at_rank(tree,node,'species') if node else 0

    truth = pd.read_csv(root/'dev-truth.csv')
    ids = set(truth.seq)
    assert len(ids)==len(truth)==24000
    assert all(species(t)==t for t in truth.true.unique())
    for tag in tags:
        key = tag.split('-')[1]
        folder = db/NATIVE[key] if tag.startswith('native') else root/key
        path = root/tag
        runs = [json.loads(row) for row in (path/'runs.jsonl').read_text().splitlines()]
        assert len(runs)==(12 if key=='metax' else 1) and not any(r['exit'] for r in runs)
        if key in ['blastn','bowtie2']:
            found = alignments(tag,path,ids,species)
        else:
            found = direct(tag,path,ids,folder)
        print(tag,'reported',len(found),'nonzero',sum(t!=0 for t in found.values()),flush=True)
        assert set(found)<=ids
        x = truth.copy()
        x['call'] = x.seq.map(lambda k: int(found.get(k,0)))
        x['pred'] = x.call.map(lambda t:merged.get(t,t))
        x['species'] = x.pred.map(species)
        x[['sample','seq','call','pred','species']].to_csv(path/'decisions.csv.gz',index=False)
        scored = []
        for rank in ['species','genus']:
            units = (dict(sample=s,unit='fragment',true=t,pred=p,label=None,reason='')
                     for s,t,p in zip(x['sample'],x.true,x.pred))
            scored.extend(_score_rank_units(units,tree,rank=rank,tool=tag,
                truth_source='simulation',taxonomy='ncbi',taxonomy_version=version))
        y = pd.DataFrame(scored)
        main = y[y['rank']=='species']
        assert len(main)==12 and main.total.eq(2000).all() and main.unscorable.sum()==0
        assert main.tp.sum()==(x.true==x.species).sum()
        y.to_csv(path/'scores.csv',index=False)
        def profile(column):
            counts = pd.crosstab(x[column],x['sample']).rename_axis('taxid')
            return counts.add_prefix('N_').reset_index()
        md = dict(normalization='all',basis='reads',rank='species')
        out = profile_scores(profile('species'),profile('true'),md,md)
        assert len(out)==12 and np.allclose(out.l1_norm,2*out.bray_curtis)
        out.to_csv(path/'profiles.csv',index=False)
        print(tag,'verified',flush=True)


if __name__=='__main__':
    evaluate(Path(os.environ['u']),Path(os.environ['db']),
             Path('../samovar/genomes/taxdump'),sys.argv[1:])
