"""Audit only accessible releases. No substitution of taxonomy hits for accessions."""
from pathlib import Path
import subprocess
import re
import os
import pandas as pd
from references08 import tool
from hash08 import digest
from singles08 import NATIVE


def member_taxa(tax, candidates):
    merged = {}
    for line in (tax/'merged.dmp').open():
        a,b = line.split('|')[:2]
        merged[int(a)] = int(b)
    parent = {}
    species = set()
    for line in (tax/'nodes.dmp').open():
        t,p,r = line.split('\t|\t',3)[:3]
        parent[int(t)] = int(p)
        if r=='species':
            species.add(int(t))
    found = set()
    unresolved = set()
    for t in candidates:
        node = merged.get(t,t)
        if node not in parent:
            unresolved.add(t)
        while node in parent and node!=1 and node not in species:
            node = parent[node]
        if node in species:
            found.add(node)
    print('taxids, species, unresolved',len(candidates),len(found),len(unresolved))
    return found


def overlap(root, db, tax, w):
    catalog = pd.read_csv(w/'reserved/catalog.csv')
    x = catalog.loc[:,['species','acc','block','split']]
    x['common'] = True
    folder = db/NATIVE['metax']
    ann = next(folder.glob('*.ann'))
    x['metax_accession'] = x.acc.isin(set(re.findall(r'GC[AF]_\d+\.\d+',ann.read_text())))
    folder = db/NATIVE['kraken2']
    calls = set()
    for line in (folder/'inspect.txt').open():
        a = line.split('\t')
        if len(a)>5 and int(a[1].strip())>0:
            calls.add(int(a[4]))
    x['kraken2_species'] = x.species.isin(calls)
    folder = db/NATIVE['krakenuniq']
    table = pd.read_table(folder/'seqid2taxid.map.orig',header=None)
    x['krakenuniq_species'] = x.species.isin(member_taxa(tax,set(table[1])))
    folder = db/NATIVE['blastn']
    out = root/'blast-taxa.txt'
    with out.open('wb') as f:
        subprocess.run([tool('blastdbcmd'),'-db',folder/'ref_prok_rep_genomes',
                        '-entry','all','-outfmt','%T'],stdout=f,check=True)
    ids = {int(s) for s in out.read_text().splitlines() if s.isdigit() and int(s)>0}
    assert ids
    x['blastn_species'] = x.species.isin(member_taxa(tax,ids))
    x['kaiju_accession'] = None
    x['bowtie2_microbial'] = None
    x.to_csv(root/'coverage.csv',index=False)
    print(x.groupby('split').sum(numeric_only=True))
    with (root/'taxonomy.sha256').open('w') as f:
        for name in ['nodes.dmp','names.dmp','merged.dmp']:
            print(digest(tax/name),name,file=f)


if __name__=='__main__':
    overlap(Path(os.environ['u']),Path(os.environ['db']),
            Path('../samovar/genomes/taxdump'),Path(os.environ['w']))
