"""Conditional fragment composition contrasts on archived initial annotations only."""
import hashlib
import itertools
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from samovar.kreport import KReportTaxonomy
from samovar.scores import score_rank_fragments

ARCHIVE = Path('tests_outs/solve-task-173-oEsFYR')
TREE = Path('examples_outdir/toy/.database/kaiju_db/nodes.dmp')
MIX = Path('tests_outs/solve-task-1106/pooling-example')
PAIRS = [''.join(p) for p in itertools.product('ACGT', repeat=2)]
NAMES = ['GC', 'TV'] + ['di_' + k for k in PAIRS]
FILES = {}
B = 9999


def pin(path):
    FILES[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    return FILES[str(path)]


def fastq(path, mate):
    pin(path)
    with path.open() as stream:
        for name in stream:
            seq, plus, quality = (next(stream).strip() for _ in range(3))
            key = name.split()[0]
            assert key.startswith('@') and key.endswith('/' + str(mate))
            assert plus.startswith('+') and len(seq) == len(quality)
            yield key[1:-2], seq.upper()


def features(pair):
    seq = '|'.join(pair)
    n = sum(seq.count(base) for base in 'ACGT')
    d = dict.fromkeys(PAIRS, 0)
    for i in range(len(seq) - 1):
        token = seq[i:i+2]
        if token in d:
            d[token] += 1
    if not sum(d.values()):
        return None
    freq = np.array(list(d.values())) / sum(d.values())
    assert n and np.isclose(freq.sum(), 1)
    return [int(n != len(seq)-1), (seq.count('G') + seq.count('C')) / n,
            abs(freq - 1/16).sum() / 2, *freq]


def load(root, split, samples, seen, tree):
    cat = root / 'initial_annotations/combined_annotation_table.csv'
    pin(cat)
    frame = pd.read_csv(cat)
    frame = frame[frame['sample'].isin(samples)].copy()
    assert len(frame) == (8000 if root == MIX else 12000)
    paired = {}
    for sample in samples:
        mates = (fastq(root / 'initial' / f'{sample}_full_R{m}.fastq', m) for m in (1, 2))
        for (i, a), (j, b) in zip(*mates, strict=True):
            assert i == j and (sample, i) not in paired
            paired[sample, i] = (a, b)
    keep = []
    undefined = 0
    comp = []
    for r in frame.itertuples():
        assert int(re.search(r'taxid:(\d+)', r.read_id)[1]) == r.true
        pair = paired.pop((r.sample, r.read_id))
        rc = tuple(s.translate(str.maketrans('ACGT', 'TGCA'))[::-1] for s in pair)
        key = min(sorted(pair), sorted(rc))
        digest = hashlib.sha256('|'.join(key).encode()).digest()
        if digest not in seen:
            values = features(pair)
            if values is None:
                undefined += 1
                continue
            seen.add(digest)
            keep.append(r.Index)
            comp.append(values)
    assert not paired
    print(split, 'undefined', undefined, 'duplicates', len(frame)-len(keep)-undefined, flush=True)
    frame = frame.loc[keep].reset_index(drop=True)
    frame[['ambiguous', *NAMES]] = np.array(comp)
    frame['panel'] = split
    # In these panels all nonzero calls are exact truth or the high ancestor 33154.
    for tool in ['taxID_kraken2_1', 'taxID_kaiju_0']:
        if tool not in frame:
            continue
        assert (frame[tool].eq(frame.true) | frame[tool].isin([0, 33154])).all()
        scores = score_rank_fragments(frame, tree, rank='species', pred_col=tool, tool=tool,
                                      truth_source='initial:ISS', taxonomy_version=FILES[str(TREE)][:12])
        for row in scores:
            block = frame[frame['sample'] == int(row['sample'])]
            assert row['total'] == len(block) and not row['unscorable']
            assert row['tp'] == block[tool].eq(block.true).sum()
    return frame


def test(frame, tool, population, names=NAMES):
    rng = np.random.default_rng(42)
    fail = frame[tool].ne(frame.true)
    raw = frame.loc[fail, names].mean() - frame.loc[~fail, names].mean()
    total = np.zeros(len(names))
    perm = np.zeros((B, len(names)))
    weight = variable = nfail = 0
    strata = []
    for (sample, truth, amb), s in frame.groupby(['sample', 'true', 'ambiguous']):
        f = fail.loc[s.index].to_numpy()
        n, m = len(f), int(f.sum())
        strata.append(dict(sample=sample, truth=truth, ambiguous=amb, n=n, failures=m))
        if not 0 < m < n:
            continue
        variable += n
        nfail += m
        x = s[names].to_numpy()
        x -= x.mean(axis=0)
        total += x[f].sum(axis=0)
        weight += m * (n-m) / n
        for j in range(B):
            perm[j] += x[rng.choice(n, m, replace=False)].sum(axis=0)
    result = pd.DataFrame(dict(feature=names, n=len(frame), failures=fail.sum(),
                               variable=variable, variable_failures=nfail, naive=raw.to_numpy(),
                               difference=np.nan, p=np.nan, holm=np.nan))
    if weight:
        p = (1 + (abs(perm) >= abs(total)-1e-12).sum(axis=0)) / (B+1)
        order = np.argsort(p)
        adjusted = np.empty_like(p)
        adjusted[order] = np.minimum(1, np.maximum.accumulate(p[order]*np.arange(len(p), 0, -1)))
        result['difference'], result['p'], result['holm'] = total/weight, p, adjusted
    info = dict(panel=frame.panel.iloc[0], population=population, tool=tool)
    return result.assign(**info), pd.DataFrame(strata).assign(**info)


def main(out):
    assert __debug__ and pin(TREE) == '1628c2df2eadbaa3fe68c7959fc1aa52e6f5d4895fb4a9fe74b0afd61ab30092'
    tree = KReportTaxonomy.from_taxdump(TREE)
    seen, seen_mix = set(), set()
    output = []
    for root, split, samples, ids in [(ARCHIVE/'run', 'A', range(1, 5), seen),
                                      (ARCHIVE/'replica/run', 'B', range(1, 5), seen),
                                      (MIX, 'odd', [1, 3], seen_mix), (MIX, 'even', [2, 4], seen_mix)]:
        frame = load(root, split, samples, ids, tree)
        for host, group in frame.groupby(frame.true.eq(9606)):
            for tool in ['taxID_kraken2_1', 'taxID_kaiju_0']:
                if tool in group:
                    label = 'host' if host else 'microbial'
                    output.append(test(group, tool, label))
                    clean = group[group.ambiguous.eq(0)]
                    if not clean.empty:
                        output.append(test(clean, tool, label + '_ACGT'))
    out.mkdir(parents=True, exist_ok=False)
    for name, tables in zip(['contrasts', 'strata'], zip(*output)):
        pd.concat(tables).to_csv(out / f'{name}.csv', index=False)
    pd.Series(FILES).to_csv(out / 'sha256.csv', header=['sha256'])


if __name__ == '__main__':
    main(Path(sys.argv[1]))
