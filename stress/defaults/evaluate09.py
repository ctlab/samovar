"""Freeze complete unlabelled predictions, then evaluate the two registered designs."""
from pathlib import Path
from fractions import Fraction
import json
import sys
import os

import numpy as np
import pandas as pd
from scipy.stats import kendalltau
from samovar.scores import _score_rank_units, profile_scores

from calls09 import ROOT, BASE, TAX, matrix, species_map, verify, digest
from fit09 import order
from power09 import tail

FULL = ROOT.name == 'panel10'
PANELS = ['full'] if FULL else ['common', 'native', 'six']
SAMPLES = ([f'd{chr(65+i//8)}{i%8}' for i in range(32)] if FULL else
           [f'd{b}{j}' for b in range(6, 10) for j in range(2)])
LEDGER = ROOT/'ledger.json'
HERE = Path(__file__).parent
KEYS = pd.Index([f'{s}q{i:04d}' for s in SAMPLES for i in range(2000)], name='seq')


def predictions(panel):
    x = pd.read_csv(ROOT/panel/'predictions.csv.gz', index_col='seq')
    assert x.index.equals(KEYS) and x.notna().all().all() and (x >= 0).all().all()
    return x


def records():
    order_lock = json.loads((ROOT/'order.json').read_text())
    refs = ['order.json', 'seal.sha256', 'test/inputs.json']
    refs += ['catalog.csv', 'indexes.json', 'identity.csv'] if FULL else ['kaiju/hashes.json']
    scripts = ['fit09.py', 'calls09.py', 'regenerate09.py', 'prepare09.py', 'power09.py',
               'score08.py', 'evaluate09.py', 'design09.md', 'design10.md', 'panel10.py']
    rules = {s: digest(HERE/s) for s in scripts}
    assert order_lock['rules'] == rules['design10.md' if FULL else 'design09.md']
    if FULL:
        assert order_lock['indexes'] == digest(ROOT/'indexes.json')
    else:
        assert order_lock['kaiju'] == digest(ROOT/'kaiju/hashes.json')
    if not FULL:
        for phase in ('test', 'native'):
            name = f'{phase}/native-kraken2.hash.csv'
            refs.append(name)
            cols = ['file', 'bytes', 'sha256']
            assert pd.read_csv(ROOT/name)[cols].equals(pd.read_csv(BASE/'native-kraken2.hash.csv')[cols])
            for tag in ('common-kraken2', 'native-kraken2'):
                cmd = json.loads((ROOT/phase/tag/'runs.jsonl').read_text())['command']
                assert '--paired' in cmd and '--memory-mapping' in cmd
                assert cmd[cmd.index('--threads')+1] == '4'
    evidence = {}
    for panel in PANELS:
        names = order_lock[panel]
        extra = ['common-kraken2'] if panel == 'native' else []
        root = ROOT/panel
        pred = predictions(panel)
        assert list(pred) == names + ['priority', 'vote', 'lineage', 'rfc2']
        assert pred[names].equals(matrix('test', names, 'pred'))
        refs.extend(f'{panel}/{k}' for k in ('predictions.csv.gz', 'choices.csv',
                    'inputs.json', 'availability.csv', 'train.csv.gz'))
        choices = pd.read_csv(root/'choices.csv')
        groups = [panel] + (['database'] if extra else [])
        assert set(choices.group) == set(groups)
        for group in groups:
            c = choices[choices.group == group].set_index('sample')
            assert sorted(c.index) == SAMPLES + ['global']
            counts = c[order_lock[group]].astype(int)
            assert counts.loc['global'].equals(counts.loc[SAMPLES].sum())
            for s, row in counts.iterrows():
                assert ' '.join(order(row)) == c.at[s, 'ordering']
                assert order(row)[0] == c.at[s, 'selected']
        train = pd.read_csv(root/'train.csv.gz', index_col='seq')
        assert train.index.is_unique and len(train) == len(SAMPLES)*100000
        for s in SAMPLES:
            folder = root/s/'fit'
            split = pd.read_csv(folder/'split.csv.gz', index_col='seq').validation
            assert split.index.is_unique and len(split) == 100000 and split.sum() == 20000
            assert split.index.str.startswith(s).all()
            allocation = pd.read_csv(root/s/'allocation.csv', index_col='taxid').pairs
            assert train.loc[split.index, 'true'].value_counts().to_dict() == allocation.to_dict()
            saved = pd.read_csv(folder/'reprofiled.csv.gz', index_col='seq')
            assert saved.taxid_SAMOVAR.astype(int).equals(pred.loc[pred.index.str.startswith(s), 'rfc2'])
            refs.append(f'{panel}/{s}/allocation.csv')
            refs.extend(f'{panel}/{s}/fit/{f}' for f in ('split.csv.gz', 'features.json', 'reprofiled.csv.gz'))
        for tag in names + extra:
            for phase in ('test', panel):
                key = f'{phase}/{tag}'
                if key in evidence:
                    continue
                folder = ROOT/key
                launches = verify(tag, folder)
                assert launches == (len(SAMPLES) if tag.endswith('-metax') else 1)
                raw = sorted(folder.glob('d*.classify.txt')) if tag.endswith('-metax') else [folder/'calls']
                assert len(raw) == launches
                evidence[key] = dict(exit=0, launches=launches, raw={p.name: digest(p) for p in raw})
                refs.extend(f'{key}/{f}' for f in ('binary.json', 'runs.jsonl', 'normalized.csv.gz'))
    return dict(panels=PANELS, samples=SAMPLES, exclusions=[], missing=[], runs=evidence,
                development=digest(BASE/'analysis-lock.json'), scripts=rules,
                numpy=np.__version__, hashes={k: digest(ROOT/k) for k in sorted(set(refs))})


def freeze():
    data = records()
    with LEDGER.open('x') as out:
        json.dump(dict(data, job=os.environ['SLURM_JOB_ID']), out, indent=2)
    print('frozen', digest(LEDGER), flush=True)


def sign_test(counts, n=32):
    assert len(counts) == 2 and all(0 <= v <= n for v in counts.values())
    raw = {k: tail(n, v) if 2*v > n else Fraction(1) for k, v in counts.items()}
    last = Fraction(0)
    out = {}
    for i, key in enumerate(sorted(raw, key=lambda k: (raw[k], k))):
        last = min(Fraction(1), max(last, (2-i)*raw[key]))
        out[key] = dict(wins=counts[key], p_exact=str(raw[key]), p=float(raw[key]),
                        holm_exact=str(last), holm=float(last), reject=last <= Fraction(1, 20))
    return out


def describe(panel, table, names, draws):
    rules = ['priority', 'vote', 'lineage']
    best = order(table[rules].sum())[0]
    rows, differences = [], []
    counts = {}
    for tag in names + rules:
        delta = table.rfc2 - table[tag]
        diff = delta/2000
        block = diff if FULL else diff.groupby(diff.index.str[:2]).mean()
        assert len(block) == (32 if FULL else 4)
        wins = int((delta > 20).sum())
        if tag in (names[0], 'vote'):
            counts[tag] = wins
        info = dict(panel=panel, baseline=tag, fixed=tag == names[0], simple_best=tag == best,
                    mean=block.mean(), median=block.median(), minimum=block.min(),
                    losses=int((block < 0).sum()), large_losses=int((block <= -.05).sum()),
                    units=len(block), profiles_above=wins, profiles_at=int((delta == 20).sum()))
        if not FULL and panel != 'six' and tag in counts:
            info['lower'] = np.prod(1+block)**.25 / (80**.25) - 1
        if not FULL and block.nunique() > 1:
            est = block.to_numpy()[draws].mean(axis=1)
            info['q025'], info['q975'] = np.quantile(est, [.025, .975], method='linear')
        rows.append(info)
        differences += [dict(panel=panel, baseline=tag, block=k, difference=v)
                        for k, v in block.items()]
    if FULL:
        tested = sign_test(counts)
        joint = int(((table.rfc2-table[names[0]] > 20) & (table.rfc2-table.vote > 20)).sum())
        for row in rows:
            if row['baseline'] in tested:
                row.update(tested[row['baseline']], joint=joint)
    return rows, differences


def ranking(group, names, table, choices):
    out = []
    c = choices[choices.group == group].set_index('sample')
    for s in SAMPLES + ['global']:
        observed = table.loc[s, names] if s != 'global' else table[names].sum()
        predicted = c.loc[s, names].astype(int)
        leader = order(observed)[0]
        pick = c.at[s, 'selected']
        fixed = names[0]
        denom = 2000*(len(SAMPLES) if s == 'global' else 1)
        tau = (kendalltau(predicted, observed).statistic
               if min(predicted.nunique(), observed.nunique()) > 1 else np.nan)
        out.append(dict(group=group, sample=s, fixed=fixed, selected=pick, oracle=leader,
                        agreement=pick == leader, tied_best=observed[pick] == observed[leader],
                        tau=tau, selected_sens=observed[pick]/denom, fixed_sens=observed[fixed]/denom,
                        oracle_sens=observed[leader]/denom, regret=(observed[leader]-observed[pick])/denom,
                        vs_fixed=(observed[pick]-observed[fixed])/denom,
                        predicted_order=c.at[s, 'ordering'], observed_order=' '.join(order(observed))))
    return out


def score():
    data = json.loads(LEDGER.read_text())
    job = data.pop('job')
    assert job != os.environ['SLURM_JOB_ID'] and data == records()
    truth = ROOT/'sealed/truth.csv'
    assert digest(truth) == (ROOT/'seal.sha256').read_text().strip()
    y = pd.read_csv(truth, index_col='seq')
    assert y.index.equals(KEYS) and (y['sample'] == y.index.str[:3]).all()
    tree, _, species = species_map()
    assert y.true.map(species).equals(y.true)
    version = digest(TAX/'nodes.dmp')[:12]
    lock = json.loads((ROOT/'order.json').read_text())
    nt = 32 if FULL else 4
    draws = np.random.Generator(np.random.PCG64(42)).integers(nt, size=(10000, nt))
    out = ROOT/'results'
    out.mkdir()
    if not FULL:
        np.save(out/'draws.npy', draws)
    scores, profiles, contrasts, blocks, ranks, support = [], [], [], [], [], []
    results = {}
    for panel in PANELS:
        x = predictions(panel)
        root = ROOT/panel
        names = lock[panel]
        for tag in x:
            correct = x[tag].map(species)
            by_rank = []
            for rank in ('species', 'genus'):
                units = (dict(sample=s, unit='fragment', true=t, pred=p, label=None, reason='')
                         for s, t, p in zip(y['sample'], y.true, x[tag]))
                by_rank.extend(_score_rank_units(units, tree, rank=rank, tool=tag,
                               truth_source='simulation', taxonomy='ncbi', taxonomy_version=version))
            scored = pd.DataFrame(by_rank).assign(panel=panel)
            main = scored.loc[scored['rank'] == 'species'].set_index('sample')
            assert sorted(main.index) == SAMPLES and main.total.eq(2000).all()
            assert main.unscorable.sum() == 0
            assert main.tp.to_dict() == correct.eq(y.true).groupby(y['sample']).sum().to_dict()
            def profile(v):
                return pd.crosstab(v, y['sample']).rename_axis('taxid').add_prefix('N_').reset_index()
            md = dict(normalization='all', basis='reads', rank='species')
            summary = profile_scores(profile(correct), profile(y.true), md, md)
            assert len(summary) == len(SAMPLES) and np.allclose(summary.l1_norm, 2*summary.bray_curtis)
            profiles.append(summary.assign(panel=panel, tool=tag))
            scores.append(scored)
            results[tag] = main.tp
        table = pd.DataFrame(results).loc[SAMPLES]
        rows, paired = describe(panel, table, names, draws)
        contrasts += rows
        blocks += paired
        choices = pd.read_csv(root/'choices.csv')
        ranks += ranking(panel, names, table, choices)
        if panel == 'native':
            ranks += ranking('database', lock['database'], table, choices)
        for s in SAMPLES:
            train = pd.read_csv(root/s/'allocation.csv', index_col='taxid').pairs
            test = y.loc[y['sample'] == s, 'true'].value_counts()
            for tax in sorted(set(test.index) | set(train.index)):
                support.append(dict(panel=panel, sample=s, species=tax,
                                    train=train.get(tax, 0), observed=test.get(tax, 0)))
        print(panel, 'complete', len(x), flush=True)
    for key, frame in [('scores', pd.concat(scores)), ('profiles', pd.concat(profiles)),
                       ('contrasts', pd.DataFrame(contrasts)), ('blocks', pd.DataFrame(blocks)),
                       ('ranks', pd.DataFrame(ranks)), ('support', pd.DataFrame(support))]:
        frame.to_csv(out/f'{key}.csv', index=False)
    (out/'released.json').write_text(json.dumps(dict(job=os.environ['SLURM_JOB_ID'],
        freeze_job=job, ledger=digest(LEDGER), truth=digest(truth)), indent=2))


def check():
    assert not any(v['reject'] for v in sign_test({'a': 22, 'b': 22}).values())
    assert all(v['reject'] for v in sign_test({'a': 23, 'b': 22}).values())
    assert sign_test({'a': 23, 'b': 16})['b']['p'] == 1
    assert sign_test({'a': 32, 'b': 21})['b']['reject'] is False
    if FULL:
        table = pd.DataFrame({'a': 979, 'vote': 980, 'priority': 981, 'lineage': 983,
                              'rfc2': 1000}, index=SAMPLES)
        table.loc[SAMPLES[0], 'rfc2'] = 879
        rows, _ = describe('full', table, ['a'], None)
        assert rows[0]['wins'] == 31 and rows[2]['wins'] == 0
        assert rows[0]['large_losses'] == 1 and rows[0]['joint'] == 0
        assert rows[0]['reject'] and not rows[2]['reject']
    print('decision checks passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    {'freeze': freeze, 'score': score, 'check': check}[sys.argv[1]]()
