"""Convert the frozen single outputs without access to the evaluation truth."""
import json
from functools import lru_cache
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from hash08 import digest
from score08 import direct, alignments, NATIVE
from samovar.kreport import KReportTaxonomy
from samovar.scores import _at_rank

BASE = Path(os.environ['u'])
ROOT = Path(os.environ['v'])
DB = Path(os.environ['db'])
TAX = Path('../samovar/genomes/taxdump')
LOCK = json.loads((BASE/'analysis-lock.json').read_text())
DESIGN = json.loads((BASE/'design-lock.json').read_text())
assert digest(BASE/'analysis-lock.json')=='5d4c756b915c9d9f6a7306f25def8b9d884e44603f257ad53ff293230d654831'
assert LOCK['design']==digest(BASE/'design-lock.json')


def candidates(panel):
    if panel in ('six','full'):
        return sorted(candidates('common')+['common-kaiju'])
    return LOCK['choices'][panel]['inputs']


def species_map():
    tree = KReportTaxonomy.from_taxdump(TAX)
    merged = {}
    for line in (TAX/'merged.dmp').open():
        a,b = line.split('|')[:2]
        merged[int(a)] = int(b)

    @lru_cache(maxsize=None)
    def species(t):
        node = merged.get(t,t)
        if node and node not in tree.tree:
            raise ValueError(f'No taxonomic conversion for {t}')
        return _at_rank(tree,node,'species') if node else 0
    return tree,merged,species


def verify(tag,folder):
    runs = [json.loads(v) for v in (folder/'runs.jsonl').read_text().splitlines()]
    assert all(r['exit']==0 for r in runs)
    exe = json.loads((folder/'binary.json').read_text())
    program = DESIGN['config']['native-kaiju' if tag=='common-kaiju' else tag]['program']
    assert exe['sha256']==program['sha256']
    for name,h in program.get('companion',{}).items():
        assert digest(Path(runs[0]['command'][0]).with_name(name))==h
    return len(runs)


def assembly_ids(folder):
    """Confirm intermediate assembly IDs against every underlying sequence."""
    from score08 import uniq_map
    leaves = uniq_map(folder)
    assert leaves
    hashes = pd.read_csv(BASE/'native-krakenuniq.hash.csv')
    for f in ('taxDB', 'seqid2taxid.map', 'seqid2taxid.map.orig'):
        expected, = hashes.loc[hashes.file.str.endswith('/'+f), 'sha256']
        assert digest(folder/f) == expected
    parents = {}
    assemblies = {}
    with (folder/'taxDB').open() as src:
        for line in src:
            key, parent, _, kind = line.rstrip('\n').split('\t', 3)
            if kind == 'sequence' and int(key) in leaves:
                parents[int(key)] = int(parent)
            elif kind == 'assembly':
                assemblies[int(key)] = int(parent)
    assert set(parents) == set(leaves)
    resolved = {}
    for key, label in leaves.items():
        parent = parents[key]
        assert assemblies[parent] == label
        resolved[parent] = label
    return resolved


def convert(group,tags):
    root = ROOT/group
    inp = root/'development'
    if group=='dev':
        assert inp.resolve()==(BASE/'development').resolve()
        hashes = pd.read_csv(BASE/'inputs.csv').set_index('name').sha256.to_dict()
    else:
        hashes = json.loads((root/'inputs.json').read_text())
    for name,h in hashes.items():
        assert digest(inp/name)==h
    keys = [r[1:].strip() for i,r in enumerate((inp/'all.1.fq').open()) if i%4==0]
    ids = set(keys)
    assert len(keys)==len(ids)>0
    tree,merged,species = species_map()
    for tag in tags:
        key = tag.split('-')[1]
        folder = DB/NATIVE[key] if tag.startswith('native') else root/key
        path = root/tag
        n = verify(tag,path)
        assert n==(len({x[:3] for x in ids}) if key=='metax' else 1)
        if key in ['blastn','bowtie2']:
            found = alignments(tag,path,ids,species)
        else:
            found = direct(tag,path,ids,folder)
        if tag == 'native-krakenuniq':
            assemblies = assembly_ids(folder)
            changed = {k: assemblies[k] for k in set(found.values()) if k in assemblies}
            print('validated assemblies', len(assemblies), 'mapped calls',
                  sum(t in changed for t in found.values()), flush=True)
            (path/'assemblies.json').write_text(json.dumps(changed, sort_keys=True))
            found = {q: changed.get(t, t) for q, t in found.items()}
        assert set(found)<=ids
        x = pd.DataFrame(dict(seq=keys))
        x['sample'] = x.seq.str[:3]
        x['pred'] = x.seq.map(found).fillna(0).astype('int64').map(lambda t:merged.get(t,t))
        x['species'] = x.pred.map(species)
        x.to_csv(path/'normalized.csv.gz',index=False)
        print(group,tag,len(x),digest(path/'normalized.csv.gz'),flush=True)


def matrix(group,tags,column):
    columns = {}
    for tag in tags:
        s = pd.read_csv(ROOT/group/tag/'normalized.csv.gz',usecols=['seq',column]).set_index('seq')[column]
        assert s.index.is_unique and s.notna().all()
        if columns:
            assert s.index.equals(next(iter(columns.values())).index)
        columns[tag] = s
    return pd.DataFrame(columns)


def order():
    from fractions import Fraction
    y = pd.read_csv(BASE/'dev-truth.csv').set_index('seq').true
    if ROOT.name=='panel10':
        data = matrix('dev',candidates('full'),'species')
        assert data.index.equals(y.index) and len(y)==24000
        scores = {k:Fraction(int(data[k].eq(y).sum()),len(y)) for k in data}
        keys = sorted(scores,key=lambda k:(-scores[k],k.encode()))
        frozen = dict(full=keys,scores={k:str(s) for k,s in scores.items()},
                      rules=digest(Path(__file__).with_name('design10.md')),
                      indexes=digest(ROOT/'indexes.json'))
        print(frozen)
        with (ROOT/'order.json').open('x') as out:
            json.dump(frozen,out,indent=2)
        return
    x = matrix('dev',['common-kaiju'],'species').iloc[:,0]
    assert x.index.equals(y.index) and len(x)==24000
    scores = {k:Fraction(s) for p in LOCK['choices'].values() for k,s in p['exact_means'].items()}
    scores['common-kaiju'] = Fraction(int(x.eq(y).sum()),len(y))
    frozen = {}
    for panel in ['common','native','six']:
        keys = sorted(candidates(panel),key=lambda k:(-scores[k],k.encode()))
        if panel!='six':
            assert keys[0]==LOCK['choices'][panel]['single']
        frozen[panel] = keys
    frozen['database'] = sorted(['native-kraken2','common-kraken2'],key=lambda k:(-scores[k],k.encode()))
    frozen['scores'] = {k:str(t) for k,t in scores.items()}
    frozen['kaiju'] = digest(ROOT/'kaiju/hashes.json')
    frozen['rules'] = digest(Path(__file__).with_name('design09.md'))
    print(frozen)
    with (ROOT/'order.json').open('x') as out:
        json.dump(frozen,out,indent=2)


if __name__=='__main__':
    group = sys.argv[1]
    convert(group,sys.argv[2:])
    if group=='dev':
        order()
