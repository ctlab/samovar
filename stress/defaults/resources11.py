"""Assemble an auditable Slurm ledger. Never add nested or reused stages twice."""
from pathlib import Path
import json
import os
import pandas as pd

h, z, v, u = [Path(os.environ[k]) for k in ('h','z','v','u')]
logs = {}
for d in [h,z,v]:
    for file in d.glob('*-*.log'):
        key = file.stem.split('-')[-1]
        if key.isdigit() and key!=os.environ['SLURM_JOB_ID']:
            logs[key] = d.name
fields = 'JobID,JobName,ElapsedRaw,AllocCPUS,TotalCPU,MaxRSS,MaxDiskRead,MaxDiskWrite,State,ExitCode,ReqMem'
data = (h/'accounting.tsv').read_text()
jobs = {}
for line in data.splitlines():
    d = dict(zip(fields.split(','),line.split('|')))
    jobs[d['JobID']] = d
rows = {}
previous = pd.read_csv(u/'status.csv').drop_duplicates('config').set_index('config').version.to_dict()
previous['common-kaiju'] = 'Kaiju 1.10.1'
index = json.loads((z/'indexes.json').read_text())
sizes = {f'common-{k}':sum(x['bytes'] for x in group.values()) for k,group in index.items() if isinstance(group,dict) and k!='kaiju'}
sizes['common-kaiju'] = sum((z/'kaiju'/file).stat().st_size for file in ('kaiju_db.fmi','nodes.dmp'))
for file in u.glob('native-*.hash.csv'):
    sizes[file.name.split('.')[0]] = int(pd.read_csv(file).bytes.sum())
failure = {'27912':'Empty profiles at 0.999. Retain undefined R2 and Bray-Curtis, report conditional n without interval.',
           '25592':'Inventory column 11 missing. Corrected in 25593.',
           '26182':'Literal brace expansion in lint path. Retried in 26185.',
           '27943':'Preview ledger lacked pending jobs. Include only recorded steps.','27933':'Missing sacct on worker. Export scheduler data separately.','27931':'Ledger draft treated Kaiju hash strings as file records. Read FMI and taxonomy sizes directly.','25591':'Kaiju build hit time limit. Separately completed 1997-species build 25665.',
           '25647':'Native KrakenUniq synthetic ID conversion. Partial normalization, retries 26581 and 26586.',
           '26581':'Same conversion still missing. Corrected mapping verified by 26586.'}


def seconds(x):
    days,_,t = x.rpartition('-')
    return 86400*int(days or 0)+sum(float(v)*60**i for i,v in enumerate(reversed(t.split(':'))))


for key,panel in logs.items():
    if key not in jobs:
        continue
    a = jobs[key]
    b = jobs.get(key+'.batch',{})
    cpu = b.get('TotalCPU') or a['TotalCPU']
    rows[key] = dict(panel=panel,job=key,name=a['JobName'],state=a['State'],exit=a['ExitCode'],
        elapsed_s=a['ElapsedRaw'],cpus=a['AllocCPUS'],cpu_s=seconds(cpu) if cpu else None,
        maxrss=b.get('MaxRSS'),read=b.get('MaxDiskRead'),write=b.get('MaxDiskWrite'),
        requested=a['ReqMem'],note=failure.get(key),stage='support',tmp_peak_bytes=None)
    if a['JobName'].startswith('b10'):
        tag = 'common-'+a['JobName'][3:]
        rows[key].update(stage='index',tool=tag,index_bytes=sizes[tag],references=1997,
                         version=previous.get(tag),reuse='once')
    if a['JobName'].startswith(('norm','calls9','ku9fix')) or 'norm' in a['JobName']:
        rows[key].update(stage='normalize',reuse='saved raw')
    if a['JobName'].startswith(('make','aug11','drop11','freshaug','fresh-allocation','freshregen')):
        rows[key].update(stage='regenerate',reuse='saved calls')
    if a['JobName'].startswith(('fit','dropfit','hostfit','cal11','calfresh','freshcal')):
        rows[key].update(stage='fit+apply',reuse='saved matrices')
    if key=='25591':
        rows[key].update(stage='index',tool='common-kaiju',references=1037)
    if key=='28049':
        rows[key].update(stage='fit+apply',pairs=153600,threads=1,reuse='balanced subset')
    if key=='27924':
        rows[key].update(stage='timing replay only',reuse='saved matrices')
for key,phase,num in [('25689','regenerate',3200000),('25697','fit+apply',3200000),
                       ('27793','regenerate',3200000),('27817','fit+apply',3200000),
                       ('27830','fit+apply',3200000),('27809','regenerate',768000),
                       ('27889','allocate',24000),('27890','regenerate',288000),
                       ('27900','fit+apply',768000),('27901','fit+apply',288000),
                       ('25625','regenerate',800000),('25684','fit+apply',800000)]:
    if key not in rows:
        continue
    rows[key].update(stage=phase,pairs=num,threads=1,reuse='saved matrices')
for key,mode in zip(['27799','27800','27801'],['default','0.95','0.90']):
    runs = [json.loads(p.read_text()) for p in (h/mode).glob('d??.json')]
    assert len(runs)==32 and all(r['job']==key for r in runs)
    rows[key].update(stage='refilter',tool='common-metax',version=previous['common-metax'],
        pairs=64000,threads=rows[key]['cpus'],program_s=sum(r['elapsed'] for r in runs),
        reuse='same SAM',input_bytes=sum(p.stat().st_size for p in (z/'test/common-metax').glob('d??.sam')))
cmds = []
for group,root in [('previous',v),('reference',z),('five',h/'drop'),('spike',h/'host'),
                   ('cal',h/'aug'),('fresh',h/'fresh')]:
    for phase in ('dev','test','full','native','common','six'):
        work = root/phase
        if work.is_symlink() or not work.exists():
            continue
        for file in sorted(work.glob('*-*/binary.json')):
            folder = file.parent
            if folder.is_symlink():
                continue
            desc = json.loads(file.read_text())
            key = str(desc['slurm'])
            if key not in rows:
                continue
            tag = folder.name
            raw = folder/'runs.jsonl'
            if not raw.is_file() or rows[key]['state']!='COMPLETED':
                continue
            calls = [json.loads(line) for line in raw.read_text().splitlines()]
            inputs = work/'development'
            pairs = len(list(inputs.glob('d??.1.fq')))*(
                2000 if phase in ['dev','test'] else 24000 if group in ['cal','fresh'] else 100000)
            if tag.endswith('blastn'):
                total = (inputs/'queries.fa').stat().st_size
            else:
                total = sum((inputs/f'all.{i}.fq').stat().st_size for i in [1,2])
            nidx = sizes.get(tag)
            if group=='previous' and tag.startswith('common-'):
                old = u/(tag+'.hash.csv')
                nidx = int(pd.read_csv(old).bytes.sum()) if old.exists() else None
            rows[key].update(stage='annotate',arm=group,phase=phase,tool=tag,threads=desc['cpus'],
                 version=previous.get(tag),binary=desc['sha256'],reuse='index',input_bytes=total,pairs=pairs,
                 index_bytes=nidx,staged_tmp_bytes=sum(p.stat().st_size for p in (work/'kraken2').glob('*.k2d')) if tag=='common-kraken2' else nidx if tag=='native-kraken2' else None,
                 program_s=sum(x['elapsed'] for x in calls),invocations=len(calls))
            for i,r in enumerate(calls):
                cmds.append(dict(job=key,invocation=i,elapsed_s=r['elapsed'],exit=r['exit'],tool=tag))
for key, count in {25619:24000,25620:16000,25621:16000,25622:16000,25645:800000,25646:800000,
                   25647:800000,26581:800000,26586:800000,25686:24000,25687:64000,25696:3200000,
                   27816:3200000,27818:768000,27829:64000,27888:24000,27897:288000,
                   25623:800000,25624:800000,25682:800000,25683:800000}.items():
    rows[str(key)].update(pairs=count,threads=1)
for key,rec in rows.items():
    if rec['stage']=='index' and rec.get('references')==1997:
        rec['input_bytes'] = (z/'community.fa').stat().st_size
    if rec['stage']=='normalize':
        rec.update(threads=1)
    if rec['stage'] in ('regenerate','fit+apply','allocate','normalize','timing replay only'):
        rec['version'] = '0.18.4' if rec['panel']=='panel11' else '0.18.3'
df = pd.DataFrame(rows.values()).sort_values('job')
if 'arm' in df:
    q = df[df.stage=='annotate']
    print(q.groupby(['arm','phase']).agg({'job':'size','elapsed_s':lambda x:sum(map(int,x)),'pairs':'min'}))
    print(q[q.version.isna()].tool.unique())
print(df[df.state!='COMPLETED'][['job','name','state']])
df.to_csv(h/'resources.csv',index=False)
pd.DataFrame(cmds).to_csv(h/'invocations.csv',index=False)
