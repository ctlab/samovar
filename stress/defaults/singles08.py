"""Run a frozen single configuration. No access to truth in this module."""
from pathlib import Path
import json
import os
import subprocess
import sys
import time

from references08 import tool
from hash08 import digest

NATIVE = {
    'kraken2':'kraken2/pracken_2025oct', 'krakenuniq':'krakenuniq/femoflor_big',
    'blastn':'blastn/refseq_rep_genomes', 'metax':'metax/metax-abfph_cc-v_ccs-refseq_202509',
    'kaiju':'kaiju/refseq_2024aug',
}


def run(tag, root, db, tax, out):
    panel, key = tag.split('-')
    native = panel=='native'
    d = db/NATIVE[key] if native else root/key
    out.mkdir()
    inputs = root/'development'
    exe = Path(tool(key)).resolve()
    cpus = '1' if key=='krakenuniq' else os.environ['SLURM_CPUS_PER_TASK']
    os.environ['OMP_NUM_THREADS'] = cpus
    os.environ['PATH'] = str(exe.parent)+':'+os.environ['PATH']
    version = '-version' if key=='blastn' else '-h' if key=='kaiju' else '--version'
    v = subprocess.run([exe,version],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=60)
    (out/'version.txt').write_text(v.stdout)
    assert exe.is_file() and v.stdout.strip()
    meta = dict(config=tag,binary=exe.name,sha256=digest(exe),cpus=cpus,slurm=os.getenv('SLURM_JOB_ID'))
    (out/'binary.json').write_text(json.dumps(meta,sort_keys=True))

    def execute(args):
        cmd = [str(exe),*map(str,args)]
        print(cmd,flush=True)
        started = time.monotonic()
        result = subprocess.run(cmd,cwd=out)
        with (out/'runs.jsonl').open('a') as f:
            print(json.dumps(dict(command=cmd,elapsed=time.monotonic()-started,
                                  exit=result.returncode)),file=f)
        result.check_returncode()

    r1,r2 = inputs/'all.1.fq',inputs/'all.2.fq'
    raw = out/'calls'
    if key=='kraken2':
        execute([*(['--memory-mapping'] if native else []),'--db',d,'--paired','--threads',cpus,'--output',raw,r1,r2])
        assert raw.is_file() and raw.stat().st_size>0
    elif key=='kaiju':
        execute(['-t',d/'nodes.dmp','-f',d/'kaiju_db_refseq.fmi','-z',cpus,
                 '-i',r1,'-j',r2,'-o',raw])
    elif key=='krakenuniq':
        lib = Path(sys.prefix)/'lib'
        if (lib/'libgomp.so.1').exists():
            os.environ['LD_LIBRARY_PATH'] = str(lib)+':'+os.environ.get('LD_LIBRARY_PATH','')
        execute(['--preload','--db',d,'--paired','--threads',cpus,'--report-file',out/'report.tsv',
                 '--output',raw,r1,r2])
        assert raw.is_file() and raw.stat().st_size>0
    elif key=='bowtie2':
        execute(['-x',d/'ref','-1',r1,'-2',r2,'--no-mixed','--no-discordant',
                 '-k','2','--seed','42','-p',cpus,'-S',raw])
    elif key=='blastn':
        base = d/('ref_prok_rep_genomes' if native else 'ref')
        execute(['-task','megablast','-db',base,'-query',inputs/'queries.fa','-num_threads',cpus,
                 '-max_target_seqs','20','-max_hsps','1','-outfmt','6 qseqid sseqid staxids bitscore stitle',
                 '-out',raw])
    elif key=='metax':
        for f in sorted(inputs.glob('d*.1.fq')):
            sample = f.name.split('.')[0]
            execute(['profile','--db',d/'metax_db.json','--dmp-dir',d/'taxonomy' if native else tax,
                     '--in-seq',str(f)+','+str(inputs/f'{sample}.2.fq'),'--is-paired',
                     '--sequencer','Illumina','--outprefix',out/sample,'--threads',cpus])
    else:
        raise ValueError(tag)


if __name__=='__main__':
    base = Path(os.environ['u'])
    run(sys.argv[1],base,Path(os.environ['db']),Path('../samovar/genomes/taxdump').resolve(),
        base/(sys.argv[1]+(sys.argv[2] if len(sys.argv)>2 else '')))
