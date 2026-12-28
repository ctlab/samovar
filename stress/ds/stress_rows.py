"""Model-only sensitivity to training rows. No reads, reference genomes or database access."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from samovar.kreport import KReportTaxonomy
from samovar.reprofilers import profile_tables_with_model
from samovar.reprofiling import train_models
from samovar.scores import majority_vote, score_rank_fragments

TOOLS = ['taxID_left_0', 'taxID_right_1']
BUDGETS = [2**k for k in range(7, 15)]
SEEDS = [101, 102, 103, 104, 201, 202, 203, 204]


def draw(rng, classes, skew, n, samples):
    weights = np.arange(1, classes + 1, dtype=float) ** -skew
    label = rng.choice(classes, n, p=weights / weights.sum())
    table = pd.DataFrame({'sample': np.arange(n) % samples + 1, 'true': label + 101, 'length': 126})
    for j, tool in enumerate(TOOLS):
        weak = label % 2 == j
        u = rng.random(n)
        missing = u < np.where(weak, .10, .06)
        wrong = u < np.where(weak, .30, .12)
        neighbor = (label + (1 if j else -1)) % classes
        table[tool] = np.where(missing, 0, np.where(wrong, neighbor, label) + 101)
    return table


def trial(classes, skew, seed):
    train, test = np.random.SeedSequence([seed, classes, skew]).spawn(2)
    pool = draw(np.random.default_rng(train), classes, skew, BUDGETS[-1], 1)
    panel = draw(np.random.default_rng(test), classes, skew, 4096, 4)
    tree = KReportTaxonomy({101 + j: (1, 'species') for j in range(classes)})
    x = panel[TOOLS + ['length']].assign(seq=panel.index.astype(str))
    rows = []

    def score(tool, calls, budget=0, fitted=0):
        df = panel[['sample', 'true']].assign(seq=x.seq, call=calls.to_numpy())
        sample_rows = score_rank_fragments(df, tree, rank='species', pred_col='call', tool=tool,
                                           truth_source='simulation', taxonomy_version=f'star-v1-{classes}')
        assert len(sample_rows) == 4 and all(s['total'] == 1024 and not s['unscorable'] for s in sample_rows)
        assert sum(s['tp'] for s in sample_rows) == (df.call.astype(int) == df.true).sum()
        for row in sample_rows:
            row.update(unit='fragment', taxonomy='synthetic', classes=classes, skew=skew, seed=seed,
                       budget=budget, fit_rows=fitted)
        rows.extend(sample_rows)

    for name in TOOLS:
        score(name, x[name])
    score('priority', x[TOOLS[0]].where(x[TOOLS[0]].ne(0), x[TOOLS[1]]))
    score('vote', majority_vote(x[TOOLS], TOOLS))
    for n in BUDGETS:
        model, _, _, cols = train_models(pool.iloc[:n].copy(), methods='rfc2', random_state=42,
                                         abstain=True, n_estimators=80, n_jobs=1, gpu=False)
        assert not {'true', 'sample', 'seq'}.intersection(cols)
        pred = profile_tables_with_model({'panel': x}, model)['panel_reprofiled']
        assert pred.seq.equals(x.seq)
        score('RFC2', pred.taxid_SAMOVAR, n, sum(model.samovar_class_counts_.values()))
    return rows


def summarize(output):
    data = pd.concat([pd.read_csv(output / f'{seed}.csv') for seed in SEEDS])
    key = ['classes', 'skew', 'seed', 'tool', 'budget']
    assert not data.duplicated(key + ['sample']).any()
    assert len(data) == 6 * len(SEEDS) * (4 + len(BUDGETS)) * 4
    means = data.groupby(key)[['sensitivity', 'coverage', 'f1']].mean().reset_index()
    means.to_csv(output / 'means.csv', index=False)
    results = []
    for (classes, skew), part in means.query('tool == "RFC2"').groupby(['classes', 'skew']):
        pivot = part.pivot(index='seed', columns='budget', values='sensitivity')
        assert pivot.shape == (8, 8) and not pivot.isna().any().any()
        loss = pivot.rsub(pivot[BUDGETS[-1]], axis=0)
        eligible = [n for n in BUDGETS[:-2] if loss.loc[101:104, n:].max().max() <= .01]
        n = min(eligible) if eligible else None
        check = loss.loc[201:204, n:].max().max() if n else None
        results.append(dict(classes=classes, skew=skew, candidate=n, validation_loss=check,
                            confirmed=bool(n and check <= .01), full=pivot.iloc[4:, -1].mean()))
    pd.DataFrame(results).to_csv(output / 'plateau.csv', index=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--seed', type=int, choices=SEEDS)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    if args.seed:
        records = []
        for k in (6, 24, 60):
            for exponent in (0, 1):
                records.extend(trial(k, exponent, args.seed))
        pd.DataFrame(records).to_csv(args.output / f'{args.seed}.csv', index=False)
    else:
        summarize(args.output)
