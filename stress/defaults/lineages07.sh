#!/bin/bash
set -eu
cd ../samovar/genomes
python -u - <<'PY'
from pathlib import Path
import collections, gzip,os,re
a=Path('processed')
ids={}
for f in a.glob('GC*.fa.gz'):
 if f.is_file() and f.stat().st_size>0:
  try: h=gzip.open(f).readline().decode()
  except (OSError, EOFError, UnicodeError): continue
  m=re.search(r'taxid:(\d+)',h)
  if m: ids[f.name.split('.fa')[0]]=int(m[1])
print('IDs',len(ids),len(set(ids.values())))
parents={};ranks={}
for l in open('taxdump/nodes.dmp'):
 i,pa,r,*_=l.split('\t|\t');parents[int(i)]=int(pa);ranks[int(i)]=r
def clade(i):
 while i in parents and i!=1:
  yield i;i=parents[i]
names={}
keep={k for i in ids.values() for k in clade(i)}
for l in open('taxdump/names.dmp'):
 i,nm,_,r=l.split('\t|\t')
 if int(i) in keep and 'scientific name' in r:names[int(i)]=nm
with open(os.environ['w']+'/lineages.tsv','w') as f:
 for acc,i in ids.items():
  g={ranks[k]:k for k in clade(i)}
  print(acc,i,g.get('species',0),*[names.get(g.get(r),'-') for r in ('domain','phylum','class','order','family','genus','species')],(a/(acc+'.fa.gz')).stat().st_size,sep='\t',file=f)
PY
cut -f4,5 $w/lineages.tsv | sort | uniq -c |sort -rn|head -30
