"""Independent checks of native Metax filtering and BLASTN pair aggregation."""
import json
from pathlib import Path
import os
import re
from collections import defaultdict
import pandas as pd
from hash08 import digest

root = Path(os.environ['h'])
z = Path(os.environ['z'])
y = pd.read_csv(z/'sealed/truth.csv',index_col='seq')
pred = pd.read_csv(z/'full/predictions.csv.gz',index_col='seq')
assert pred.index.equals(y.index)
meta = []
profiles = []
calls = {}
for level in ['default','0.95','0.90']:
    source = root/level
    answers = {}
    for sample, frame in y.groupby('sample'):
        report = (source/f'{sample}.txt').read_text()
        assert digest(z/f'test/common-metax/{sample}.sam') == json.loads((source/f'{sample}.json').read_text())['sam']
        def get(s):
            return int(re.findall(s+r': (\d+)',report)[-1])
        def lines(s):
            return [r.split('\t') for r in (source/f'{sample}.{s}.txt').read_text().splitlines() if r]
        assert get('Total number of reads') == 2000
        observed = {row[0]:int(row[1]) for row in lines('classify')}
        assert len(observed)==get('Number of taxonomically classified reads')==len(lines('classify'))
        assert set(observed)<=set(frame.index)
        answers.update(observed)
        mx = lines('profile')
        for r in mx:
            profiles.append(dict(sample=sample,mode=level,taxon=r[0],taxid=int(r[1]),rank=r[2],
                                 count=float(r[3]),depth=float(r[4]),abundance=float(r[5])))
        meta.append(dict(sample=sample,mode=level,aligned=get('Number of aligned reads'),
                         candidates=get('Reads with candidate taxon assignments before coverage filtering'),
                         classified=len(observed),profile_taxa=len(mx),
                         correct=sum(frame.at[i,'true']==t for i,t in observed.items())))
    calls[level] = pd.Series(answers).reindex(y.index,fill_value=0)
assert calls['default'].equals(pred['common-metax'])
pd.DataFrame(profiles).to_csv(root/'native.csv', index=False)
pd.DataFrame(meta).to_csv(root/'filter.csv',index=False)
print(pd.DataFrame(meta).groupby('mode').sum(numeric_only=True))
by_read = defaultdict(lambda: [dict(),dict()])
with (z/'test/common-blastn/calls').open() as f:
    for line in f:
        read, ref, _, score, title = line.rstrip().split('\t',4)
        assert title == ref
        q,mate = read.rsplit('/',1)
        tax = int(ref.split('|')[1])
        m = by_read[q][int(mate)-1]
        m[tax] = max(m.get(tax,0),float(score))
assert set(by_read)<=set(y.index)


def winner(hits):
    if not hits:
        return 0
    best = max(hits.values())
    top = [t for t,val in hits.items() if val==best]
    return top[0] if len(top)==1 else 0


rows = []
for key,row in y.iterrows():
    a,b = by_read[key]
    scores = {k:a.get(k,0)+b.get(k,0) for k in a.keys()|b.keys()}
    chosen = winner(scores)
    assert chosen==pred.at[key,'common-blastn']
    strict = winner(a) if winner(a)==winner(b) else 0
    rows.append(dict(seq=key,sample=row['sample'],truth=row.true,called=chosen,strict=strict,
                     one_mate=bool(a)^bool(b),tie=bool(scores) and not chosen,
                     support=int(chosen in a)+int(chosen in b)))
audit = pd.DataFrame(rows).set_index('seq')
calls['two_mates'] = audit.strict
print('two mates',audit.strict.eq(y.true).sum(),'single mate',audit.one_mate.sum(),
      'one supporting top',audit.support.eq(1).sum(),'ties',audit.tie.sum())
audit.to_csv(root/'blast.csv.gz')
pd.DataFrame(calls).to_csv(root/'diagnostic.csv.gz')
