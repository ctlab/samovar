"""Conditional test of graph degree on saved SAMOVAR fragment calls."""
import sys
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

import composition as comp


def blocks(seq):
    return re.findall("[ACGT]+", seq)


def graph(pairs, k):
    """Bit masks deduplicate edges and retain terminal nodes and isolated k-mers."""
    edges = defaultdict(int)
    complement = str.maketrans("ACGT", "TGCA")
    bits = {c: 1 << j for j, c in enumerate("ACGT")}
    for pair in pairs:
        for mate in pair:
            for segment in blocks(mate):
                for s in (segment, segment.translate(complement)[::-1]):
                    end = len(s) - k
                    for i in range(end + 1):
                        left = bits[s[i-1]] if i else 0
                        right = bits[s[i+k]] << 4 if i < end else 0
                        edges[s[i:i+k]] |= left | right
    for node, mask in edges.items():
        edges[node] = mask.bit_count()
    return edges


def score(pair, edges, k):
    values = []
    for mate in pair:
        for s in blocks(mate):
            for i in range(len(s) - k + 1):
                degree = edges.get(s[i:i+k])
                if degree is not None:
                    values.append(degree)
    if not values:
        return np.nan, np.nan
    return max(values), sum(values) / len(values)


def paired(root, split, samples, seen, tree):
    frame = comp.load(root, split, samples, seen, tree)
    pairs = {}
    for sample in samples:
        mates = (comp.fastq(root / 'initial' / f'{sample}_full_R{m}.fastq', m) for m in (1, 2))
        for (i, a), (j, b) in zip(*mates, strict=True):
            assert i == j
            pairs[sample, i] = (a, b)
    frame['reads'] = [pairs[r.sample, r.read_id] for r in frame.itertuples()]
    return frame


def main(out):
    assert __debug__ and comp.pin(comp.TREE) == '1628c2df2eadbaa3fe68c7959fc1aa52e6f5d4895fb4a9fe74b0afd61ab30092'
    tiny = graph([('CAAC', 'NAAG'), ('CAAC', 'AANT')], 2)
    assert tiny['AA'] == tiny['TT'] == 3 and tiny['CA'] == 1
    assert np.isnan(score(('NN', 'N'), tiny, 2)[0]) and 'NN' not in tiny
    tree = comp.KReportTaxonomy.from_taxdump(comp.TREE)
    results, strata, counts = [], [], []
    names = ['maximum', 'mean']
    for data in [[(comp.ARCHIVE/'run', 'A', range(1, 5)), (comp.ARCHIVE/'replica/run', 'B', range(1, 5))],
                 [(comp.MIX, 'odd', [1, 3]), (comp.MIX, 'even', [2, 4])]]:
        seen = set()
        train, valid = [paired(*spec, seen, tree) for spec in data]
        for k in (21, 15, 31):
            edges = graph(train.reads, k)
            n = len(edges)
            print(train.panel.iloc[0], k, n, flush=True)
            for frame in (train, valid):
                frame[names] = [score(pair, edges, k) for pair in frame.reads]
                assert len(edges) == n
                for host, group in frame.groupby(frame.true.eq(9606)):
                    population = 'host' if host else 'microbial'
                    sample = group.dropna(subset=names)
                    for tool in ['taxID_kraken2_1', 'taxID_kaiju_0']:
                        if tool not in group:
                            continue
                        counts.append(dict(panel=group.panel.iloc[0], k=k, nodes=n, population=population,
                                           tool=tool, n=len(group), covered=len(sample),
                                           total_failures=group[tool].ne(group.true).sum(),
                                           covered_failures=sample[tool].ne(sample.true).sum()))
                        if not sample.empty:
                            r, s = comp.test(sample, tool, population, names=names)
                            results.append(r.assign(k=k))
                            strata.append(s.assign(k=k))
            del edges
    out.mkdir(parents=True, exist_ok=False)
    pd.DataFrame(counts).to_csv(out/'coverage.csv', index=False)
    pd.concat(results).to_csv(out/'contrasts.csv', index=False)
    pd.concat(strata).to_csv(out/'strata.csv', index=False)
    pd.Series(comp.FILES).to_csv(out/'sha256.csv', header=['sha256'])


if __name__ == '__main__':
    main(Path(sys.argv[1]))
