"""Panel 06. Random strings, synthetic taxonomy and two registered Kraken 2 runs."""
from pathlib import Path
import hashlib
import json
import os
import resource
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd

from samovar.paths import resolve_executable
from samovar.regenerate import stage_regenerate_tables

TOOLS = ['taxID_left_0', 'taxID_right_1']
ARMS = [(200, 1000000), (200, 100000), (200, 10000),
        (100, 1000000), (50, 1000000), (100, 100000)]
BASE = np.frombuffer(b'ACGT', dtype='u1')
KRAKEN = Path(resolve_executable('kraken2', tool_key='kraken2')).resolve()


def rng(*keys):
    return np.random.default_rng([260628, *keys])


def vary(x, identity, gen):
    y = x.copy()
    mask = gen.random(y.shape) >= identity
    y[mask] = (y[mask] + gen.integers(1, 4, size=mask.sum())) % 4
    return y


def catalog(block):
    gen = rng(block, 0)
    refs = gen.integers(0, 4, (340, 12000), dtype='u1')
    refs[1:140:2] = vary(refs[:140:2], .97, gen)
    return refs, gen.permutation(340) + 10001


def build(root, block, coverage):
    refs, ids = catalog(block)
    root.mkdir(parents=True, exist_ok=False)
    # Each twenty-label chunk has the same coverage. Missing siblings
    # can still generate a wrong call to a retained family member.
    order = np.concatenate([rng(block, 1, i).permutation(20)+i for i in range(0, 140, 20)])
    ranks = np.argsort(order) % 20
    active = ranks < coverage//5
    meta = pd.DataFrame(dict(taxid=ids, sha256=[hashlib.sha256(BASE[x]).hexdigest() for x in refs]))
    for j in range(2):
        included = np.r_[active & ((ranks % 5) != j), np.ones(200, bool)]
        meta[TOOLS[j]] = included
        db = root / str(j)
        (db/'taxonomy').mkdir(parents=True)
        (db/'library').mkdir()
        with (db/'taxonomy/nodes.dmp').open('w') as nodes, (db/'taxonomy/names.dmp').open('w') as names:
            for t in [1, *ids]:
                print(t, 1, 'no rank' if t == 1 else 'species', sep='\t|\t', end='\t|\n', file=nodes)
                print(t, f'id{t}', '', 'scientific name', sep='\t|\t', end='\t|\n', file=names)
        with (db/'seqid2taxid.map').open('w') as m, (db/'library/ref.fna').open('wb') as f:
            for t, x in zip(ids[included], refs[included]):
                print(f't{t}\t{t}', file=m)
                f.write(f'>t{t}\n'.encode() + BASE[x].tobytes() + b'\n')
        subprocess.run([KRAKEN.with_name('kraken2-build'), '--build', '--db', db, '--threads', '1'], check=True)
    for s in (40, 140):
        assert meta[TOOLS][:s].any(axis=1).sum()*100 == coverage*s
    meta.to_csv(root/'origin.csv', index=False)
    print(root, KRAKEN, flush=True)


def paired(root, db, templates, labels, gen):
    n = len(labels)
    r1, r2 = root/'a.fa', root/'b.fa'
    with r1.open('wb') as a, r2.open('wb') as b:
        for i in range(0, n, 10000):
            part = labels[i:i+10000]
            starts = gen.integers(0, templates.shape[1]-320+1, len(part))
            for dest, offset in [(a, 0), (b, 194)]:
                x = templates[part[:, None], starts[:, None]+offset+np.arange(126)]
                if offset:
                    x = 3-x[:, ::-1]
                seqs = BASE[vary(x, .995, gen)].view('S126').ravel()
                dest.writelines(b'>'+str(i+k).encode()+b'\n'+seq+b'\n' for k, seq in enumerate(seqs))
    calls = {}
    for j, tool in enumerate(TOOLS):
        result = root/'out'
        subprocess.run([KRAKEN, '--db', db/str(j), '--threads', '1', '--paired',
                        '--output', result, r1, r2], check=True)
        df = pd.read_csv(result, sep='\t', header=None, usecols=[1, 2])
        assert np.array_equal(df[1], np.arange(n))
        print(tool, "root_to_zero", int((df[2] == 1).sum()), flush=True)
        calls[tool] = df[2].replace(1, 0).to_numpy()
    return pd.DataFrame(calls)


def allocate(root, calls, cap, depth):
    src = root/'initial_abundance'
    src.mkdir(parents=True)
    for j, tool in enumerate(TOOLS):
        frame = calls[tool].value_counts().drop(0, errors='ignore').sort_index()
        frame.rename_axis('taxid').rename('N_1').to_csv(src/f'caller{j}.csv')
    cfg = dict(table_reads_generator="concat_weighted", N_reads=depth, max_genomes=cap, seed=42)
    tables = stage_regenerate_tables(root, cfg)
    table, = tables.values()
    counts = table.set_index(table.taxid.astype(int)).iloc[:, -1]
    assert counts.sum() == depth and len(counts) <= cap and counts.gt(0).all() and counts.index.is_unique
    return counts


def fit(train, test, y, labels, rare, counts):
    from samovar.reprofiling import train_models
    from samovar.reprofilers import profile_tables_with_model
    from samovar.annotation_columns import IDENTITY_COLUMNS

    model, _, _, cols = train_models(train, methods="rfc2", random_state=42, abstain=True,
                                      n_estimators=80, n_jobs=1, gpu=False)
    assert not set(cols).intersection(IDENTITY_COLUMNS | {'true'})
    x = test.assign(seq=test.index.astype(str))
    pred = profile_tables_with_model({'panel': x}, model)['panel_reprofiled']
    assert pred.seq.equals(x.seq)
    call = pd.to_numeric(pred.taxid_SAMOVAR).to_numpy()
    assert np.isin(call, [0, *labels]).all() and len(call) == len(y)
    delta = pd.Series(y).value_counts(normalize=True).sub(
        pd.Series(call).value_counts(normalize=True), fill_value=0)
    return dict(correct=int((call == y).sum()), accuracy=np.mean(call == y),
                abstained=int((call == 0).sum()), l1=delta.abs().sum(),
                rare=np.isin(rare, counts.index).mean(), represented=len(counts),
                fit_rows=sum(model.samovar_class_counts_.values()))


def trial(w, index, loc, save):
    block, c = divmod(index, 16)
    s = (40, 140)[c//8]
    skew = (c//4) % 2
    ani = (94, 99)[(c//2) % 2]
    coverage = (65, 100)[c % 2]
    db = w/f'db-{block}-{coverage}'
    refs, ids = catalog(block)
    manifest = pd.read_csv(db/'origin.csv')
    assert np.array_equal(ids, manifest.taxid)
    assert [hashlib.sha256(BASE[x]).hexdigest() for x in refs] == manifest.sha256.tolist()
    source = vary(refs[:s], ani/100, rng(block, 2))
    match = (source == refs[:s]).mean(axis=1)
    assert abs(match.mean()-ani/100) < .002
    order = rng(block, 3).permutation(s)
    p = (np.argsort(order)+1.)**(-skew)
    labels = rng(block, 4).choice(s, size=20000, p=p/p.sum())
    y = ids[labels]
    rare = ids[order[-s//5:]]
    t = time.perf_counter()
    test = paired(loc, db, source, labels, rng(block, 5))
    initial_sec = time.perf_counter()-t
    assert np.isin(test, [0, *ids]).all()
    print('non_source_calls', int((~np.isin(test, [0, *ids[:s]])).sum()), flush=True)
    test.value_counts().rename('rows').reset_index().to_csv(save/'profiles.csv', index=False)
    pd.DataFrame(dict(taxid=ids[:s], identity=match, frequency=np.bincount(labels, minlength=s),
                      rare=np.isin(ids[:s], rare), in_union=manifest[TOOLS][:s].any(axis=1),
                      source_sha256=[hashlib.sha256(BASE[x]).hexdigest() for x in source])).to_csv(
                          save/'truth.csv', index=False)
    inputs = [20000, 5000] if block == 0 else [20000]
    plans = {}
    for n in inputs:
        for k, d in ARMS:
            plans[n, k, d] = allocate(loc/f'a{n}-{k}-{d}', test.iloc[:n], k, d)
    plan = pd.concat(plans, axis=1).fillna(0).astype(int).sort_index()
    plan.to_csv(save/'allocations.csv')
    maxima = plan.max(axis=1)
    inverse = {v: i for i, v in enumerate(ids)}
    origins = np.repeat([inverse[v] for v in maxima.index], maxima.to_numpy())
    simulated = vary(refs, .98, rng(block, 6))
    t = time.perf_counter()
    pool = paired(loc, db, simulated, origins, rng(block, 7))
    pool['true'] = ids[origins]
    assert np.isin(pool[TOOLS], [0, *ids]).all()
    shared_sec = time.perf_counter()-t
    offsets = pool.groupby('true').cumcount().to_numpy()
    rows = []
    for (n, k, d), counts in plans.items():
        t = time.perf_counter()
        cpu = time.process_time()
        use = offsets < pool.true.map(counts).fillna(0).to_numpy()
        train = pool.loc[use].sample(frac=1, random_state=42).reset_index(drop=True)
        assert train.true.value_counts().to_dict() == counts.to_dict() and len(train) == d
        result = fit(train, test.iloc[:n], y[:n], ids, rare, counts)
        row = dict(index=index, block=block, richness=s, skew=skew, ani=ani, coverage=coverage,
                   input_pairs=n, cap=k, depth=d, actual=len(train), identity=match.mean(),
                   union_mass=manifest[TOOLS][:s].any(axis=1).to_numpy()[labels[:n]].mean(),
                   left=(test.iloc[:n, 0].to_numpy() == y[:n]).mean(),
                   right=(test.iloc[:n, 1].to_numpy() == y[:n]).mean(),
                   initial_sec=initial_sec, shared_sec=shared_sec, pool_pairs=len(pool),
                   cpu=time.process_time()-cpu, seconds=time.perf_counter()-t,
                   peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, **result)
        rows.append(row)
        print(index, n, k, d, result, round(row['seconds'], 2), flush=True)
    pd.DataFrame(rows).to_csv(save/'metrics.csv', index=False)


if __name__ == '__main__':
    import samovar
    w = Path(sys.argv[1])
    i = int(os.environ['SLURM_ARRAY_TASK_ID'])
    print(sys.executable, samovar.__file__, pd.__version__, np.__version__, flush=True)
    assert Path(samovar.__file__).resolve().is_relative_to(Path.cwd()/'src')
    if sys.argv[2] == 'build':
        for cov in (65, 100):
            build(w/f'db-{i}-{cov}', i, cov)
    else:
        folder = w/f'cell-{i}'
        folder.mkdir(exist_ok=False)
        with tempfile.TemporaryDirectory() as loc:
            trial(w, i, Path(loc), folder)
