"""Inspect realized libraries, not just requested depth and read length."""
from pathlib import Path
import tempfile
import time
import sys
import re
import json
import os

import yaml
import pandas as pd
import numpy as np

from samovar.seqio import iter_fastq_records, fastq_record_id
from samovar.qc import trim_stage

CLI_ARRAY = int(os.environ.get("SAMOVAR_CLI_ARRAY", "24569"))


def records(folder):
    ident = None
    files = sorted(folder.glob('*.fastq'))
    assert len(files) in (1,2),folder
    for m, f in enumerate(files):
        rows = list(iter_fastq_records(f))
        keys = [fastq_record_id(h) for h, *_ in rows]
        if m:
            assert keys==ident
        else:
            ident = keys
        assert len(set(keys))==len(keys) and all(len(s.strip())==len(q.strip()) for _,s,_,q in rows)
    return ident, np.mean([len(s.strip()) for _,s,_,q in rows]),len(files)


def run(w, cases):
    for i in cases:
        base = w/f'cli-{CLI_ARRAY}-{i}'/'run'
        folder = base/'regenerated'
        if not (folder/'reads_manifest.tsv').is_file():
            raise ValueError(f'No library {i}')
        man = pd.read_table(folder/'reads_manifest.tsv')
        plan = json.loads((folder/'.regeneration.json').read_text())
        lib = plan['communities'][0]['libraries'][0]
        keys, length, mates = records(folder)
        assert len(man)==mates and man.library_id.unique().tolist()==['short']
        assert len(keys)>0 and (mates==2)==(man.layout.iloc[0]=='pe')
        ids = pd.Series([int(re.search('taxid:([0-9]+)',k)[1]) for k in keys],index=keys)
        assert set(ids)=={562,4932,2886930}
        for stage in ['initial','generated']:
            for damaged in [False,True]:
                for tool in ['', 'fastp']:
                    with tempfile.TemporaryDirectory() as loc:
                        d = Path(loc)
                        src = d/('initial' if stage=='initial' else 'regenerated')
                        src.mkdir()
                        for m,f in enumerate(sorted(folder.glob('*.fastq'))):
                            dest = src/f'A_full_R{m+1}.fastq'
                            if not damaged:
                                dest.symlink_to(f.resolve())
                            else:
                                with dest.open('w') as stream:
                                    for j,(h,s,_,q) in enumerate(iter_fastq_records(f)):
                                        seq = s.strip()
                                        quality = '!'*len(seq) if j%10==0 or ids.iloc[j]==2886930 else q.strip()
                                        stream.write(f'{h.strip()}\n{seq}\n+\n{quality}\n')
                        t = time.perf_counter()
                        trim_stage(d,stage,{'qc_'+stage:tool,'cores':1})
                        elapsed = time.perf_counter()-t
                        keep,mean,m = records(d/(src.name+'_trimmed'))
                        assert m==mates and set(keep)<=set(keys)
                        if not tool:
                            assert keep==keys
                        obs = ids.loc[keep].value_counts(normalize=True)
                        yield dict(case=i,stage=stage,tool=tool or 'identity',damaged=damaged,
                                   layout=man.layout.iloc[0],generator=lib['reads_generator'],
                                   length=lib['read_length'],seed=lib['seed'],realized=length,
                                   post_length=mean,before=len(keys),after=len(keep),
                                   rare_before=(ids==2886930).sum(),rare_after=int((ids.loc[keep]==2886930).sum()),
                                   l1_requested=obs.sub(pd.Series({562:.6,4932:.35,2886930:.05}),fill_value=0).abs().sum(),
                                   l1_shift=obs.sub(ids.value_counts(normalize=True),fill_value=0).abs().sum(),
                                   seconds=elapsed)


def config(w):
    rows = []
    for i in (6,7,8):
        d = w/f'cli-{CLI_ARRAY}-{i}'/'run'
        hydra = yaml.safe_load((d/'.hydra/config.yaml').read_text())['stage_configs']
        z = {}
        for stage,keys in [('annotation2iss','N_reads max_genomes read_length seed rescale_abundance table_reads_generator'),
                           ('qc','qc_initial qc_generated'),('reprofiling','reprofiler feature_importance cores')]:
            cfg = yaml.safe_load((d/'.log/configs'/f'config_{stage}.yaml').read_text())
            for k in keys.split():
                assert cfg[k]==hydra[stage][k],(i,k)
                z[k] = cfg[k]
        cat = pd.read_csv(d/'initial_annotations/combined_annotation_table.csv')
        keep,*_ = records(d/'initial_trimmed')
        assert len(cat)==len(keep) and cat.seq.is_unique
        assert z['N_reads']==(1000000 if i==6 else 100000) and z['max_genomes']==(100 if i==6 else 200)
        rows.append(dict(case=i,retained=len(cat),**z))
    pd.DataFrame(rows).to_csv(w/'settings.csv',index=False)


def correction(w):
    from samovar.abundance_correctors import fit_taxon_efficiency, apply_taxon_efficiency
    from samovar.abundance import input_to_abundance_tables
    from samovar.parse_annotators import Annotation
    for i in range(72):
        root = w/f'grid-{i}'
        train = pd.read_csv(root/'cat.csv.gz')
        test = pd.read_csv(root/'eval.csv.gz')
        truth = test.pop('true').value_counts(normalize=True)
        rates = fit_taxon_efficiency(train)
        raw = input_to_abundance_tables(Annotation.from_long_table(test.assign(sample='1',seq=test.index.astype(str))))
        assert rates and set(raw)==set(rates)
        for method, tables in [('raw',raw),('logistic',apply_taxon_efficiency(raw,rates))]:
            for tool,tbl in tables.items():
                mass = tbl.set_index(tbl.taxid.astype(int)).filter(regex='^N_').sum(axis=1)
                if method=='raw':
                    assert mass.sum()==len(test)
                delta = (mass/mass.sum()).sub(truth,fill_value=0)
                yield dict(cell=i,tool=tool,method=method,l1=delta.abs().sum(),
                           zero=mass.get(0,0)/mass.sum(),mass=mass.sum())


if __name__=='__main__':
    w = Path(sys.argv[1])
    v = sys.argv[2]
    if v=='correct':
        x = pd.DataFrame(correction(w))
        print(x.groupby(['tool','method']).l1.mean())
    else:
        if v=='now':
            config(w)
        x = pd.DataFrame(run(w,[int(i) for i in sys.argv[3:]]))
        print(x.groupby(['case','tool','damaged'])[['length','realized','before','after','rare_after','seconds']].mean().to_string())
    x.to_csv(w/f'control-{v}.csv',index=False)
