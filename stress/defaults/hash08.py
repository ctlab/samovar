"""Hash immutable payloads in byte order. Do not copy any shared index."""
from pathlib import Path
import hashlib
import sys
import os
import csv


def files(root, db, tag):
    group, tool = tag.split('-')
    if group=='common':
        d = root/tool
        if tool=='kraken2':
            return list(d.glob('*.k2d'))+[d/'seqid2taxid.map']
        if tool=='bowtie2':
            return list(d.glob('*.bt2*'))
        if tool=='metax':
            return [p for p in d.iterdir() if p.suffix in {'.pac','.ann','.amb','.sa','.bwt','.json'}]
        if tool=='blastn':
            return list(d.glob('ref*.n??'))
        if tool=='krakenuniq':
            return [d/f for f in ('database.kdb','database.idx','taxDB','seqid2taxid.map')]
    if tool=='kraken2':
        d = db/'kraken2/pracken_2025oct'
        return list(d.glob('*.k2d'))+[d/'nodes.dmp',d/'names.dmp',d/'inspect.txt']
    if tool=='metax':
        d = db/'metax/metax-abfph_cc-v_ccs-refseq_202509'
        return list(d.glob('abfph*'))+[d/'metax_db.json',d/'taxonomy/nodes.dmp',d/'taxonomy/names.dmp']
    if tool=='kaiju':
        d = db/'kaiju/refseq_2024aug'
        return [d/f for f in ('kaiju_db_refseq.fmi','nodes.dmp','names.dmp')]
    if tool=='blastn':
        return list((db/'blastn/refseq_rep_genomes').glob('ref_prok_rep_genomes*.n??'))
    if tool=='krakenuniq':
        d = db/'krakenuniq/femoflor_big'
        return [d/f for f in ('database.kdb','database.idx','taxDB','seqid2taxid.map.orig','seqid2taxid.map')]
    raise ValueError(tag)


def digest(f):
    with f.open('rb') as handle:
        return hashlib.file_digest(handle,'sha256').hexdigest()


if __name__=='__main__':
    root, db = Path(os.environ['u']),Path(os.environ['db'])
    for tag in sys.argv[1:]:
        paths = files(root,db,tag)
        assert paths
        with (root/f'{tag}.hash.csv').open('x') as out:
            writer = csv.writer(out)
            writer.writerow(['config','file','bytes','mtime_ns','sha256'])
            for f in sorted(paths):
                st = f.stat()
                print(tag,f.name,st.st_size,flush=True)
                result = digest(f)
                assert st.st_mtime_ns==f.stat().st_mtime_ns and st.st_size==f.stat().st_size>0
                writer.writerow([tag,str(f.relative_to(root if tag.startswith('common-') else db)),
                                 st.st_size,st.st_mtime_ns,result])
                out.flush()
