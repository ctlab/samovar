"""Measure RFC2 sensitivity to the original regenerated CAT row budget (internal toy)."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
import yaml

from samovar.annotation_columns import IDENTITY_COLUMNS, tax_annotator_columns
from samovar.kreport import KReportTaxonomy
from samovar.reprofilers import profile_tables_with_model
from samovar.reprofiling import train_models
from samovar.scores import majority_vote, score_rank_fragments
from samovar.version import get_version

SEEDS = (11, 23, 37, 47, 59)


def score(panel, calls, tree, version, tool, **details):
    if len(calls) != len(panel) or calls.isna().any():
        raise ValueError('Incomplete prediction panel')
    frame = panel[['seq', 'sample', 'true']].assign(call=calls.to_numpy())
    rows = score_rank_fragments(frame, tree, rank='species', pred_col='call', tool=tool,
                                truth_source='initial:ISS:parse-genome', taxonomy_version=version)
    for row in rows:
        if row['total'] != 3000 or row['unscorable']:
            raise ValueError(f'Not a comparable panel: {row}')
        # Input CAT contains one row per paired-end fragment, not two mate rows.
        row.update(unit='fragment', **details)
    return rows


def evaluate(run, output, nodes):
    tree = KReportTaxonomy.from_taxdump(nodes)
    initial = run / 'initial_annotations/combined_annotation_table.csv'
    original = run / 'regenerated_annotations/combined_annotation_table.csv'
    cfg = run / '.log/configs/config_annotation2iss.yaml'
    gen = run / '.generate/configs/iss_config.yaml'
    regen, inputs = (yaml.safe_load(path.read_text()) for path in (cfg, gen))
    if (regen['N_reads'], regen['regeneration_mode'], inputs['total_reads'], inputs['n_samples']) != (
            3000, 'concat_weighted', 3000, 4):
        raise ValueError('Unexpected internal toy configuration')
    hashes = {p.name if p in (nodes, cfg, gen) else p.parent.name:
              hashlib.sha256(p.read_bytes()).hexdigest() for p in (initial, original, nodes, cfg, gen)}
    version = hashes[nodes.name][:12]
    panel, cat = (pd.read_csv(path, dtype={'sample': str}) for path in (initial, original))
    tools = tax_annotator_columns(panel.columns)
    if len(tools) != 2 or panel['sample'].nunique() != 4:
        raise ValueError('Expected two callers and four initial samples')
    for table in (panel, cat):
        if (table[['seq', 'sample', 'true']].isna().any().any() or table['true'].eq(0).any()
                or table.duplicated(['sample', 'seq']).any() or table.seq.str.endswith(('/1', '/2')).any()):
            raise ValueError('Expected unique, labelled, combined fragments')
    output.mkdir(parents=True, exist_ok=False)
    rows = []
    for tool in tools:
        rows.extend(score(panel, panel[tool], tree, version, tool))
    rows.extend(score(panel, majority_vote(panel[tools], tools), tree, version, 'consensus'))
    # Prevent provenance encoded in ISS IDs from entering inference, even indirectly.
    features = [c for c in panel if c in tools or c.startswith('feat_') or c in ('length', 'read_type')]
    x = panel[features].assign(seq=panel.index.astype(str))
    cat = cat[['sample', 'true', *features]]
    n = len(cat)
    meta = dict(sha256=hashes, samovar=get_version(), sklearn=sklearn.__version__, numpy=np.__version__,
                pandas=pd.__version__, features=features, initial_seed=inputs['seed'],
                regeneration_seed=regen['seed'], train_rows=n, source='original',
                initial_counts=panel.groupby(['sample', 'true']).size().unstack(fill_value=0).to_dict(),
                regenerated_counts=cat.groupby(['sample', 'true']).size().unstack(fill_value=0).to_dict())
    (output / 'metadata.json').write_text(json.dumps(meta, indent=2, default=str) + '\n')
    budgets = [2**k for k in range(2, 14) if 2**k < n]
    for seed in (None, *SEEDS):
        order = np.arange(n) if seed is None else np.random.default_rng(seed).permutation(n)
        for size in ([n] if seed is None else budgets):
            # Preserve original order, including the RFC2 grouped holdout convention.
            sub = cat.iloc[np.sort(order[:size])].reset_index(drop=True)
            if set(sub['sample']) != set(cat['sample']):
                raise ValueError(f'Sample lost at seed={seed}, rows={size}')
            try:
                model, _, _, cols = train_models(sub, methods='rfc2', random_state=42, abstain=True,
                                                  n_estimators=80, n_jobs=1, gpu=False)
            except ValueError as exc:
                if 'should be greater or equal to the number of classes' not in str(exc):
                    raise
                for sample in sorted(panel['sample'].unique()):
                    rows.append(dict(tool='RFC2', sample=sample, budget=size, permutation=seed or 0,
                                     training_taxa=sub.true.nunique(), fit_error=str(exc)))
                print('Unfittable', seed, size, exc, flush=True)
                continue
            if set(cols).intersection(IDENTITY_COLUMNS | {'true'}):
                raise ValueError('Label or identity among fitted predictors')
            pred = profile_tables_with_model({'panel': x}, model)['panel_reprofiled']
            if not pred.seq.equals(x.seq):
                raise ValueError('Changed fragment order')
            rows.extend(score(panel, pred.taxid_SAMOVAR, tree, version, 'RFC2',
                              budget=size, permutation=seed or 0, training_taxa=sub.true.nunique(),
                              fit_rows=int(model.estimators_[0].tree_.weighted_n_node_samples[0])))
            print(seed, size, flush=True)
    results = pd.DataFrame(rows)
    results.to_csv(output / 'scores.csv', index=False)
    fitted = results.loc[results.tool == 'RFC2'].copy()
    fitted['f1'] = pd.to_numeric(fitted.f1.replace('', np.nan), errors='raise')
    macro = fitted.groupby(['budget', 'permutation']).f1.agg(lambda s: s.mean(skipna=False) if len(s) == 4 else np.nan)
    curve = macro.groupby('budget').agg(['min', 'mean', 'max', 'count'])
    if not pd.notna(macro.loc[n, 0]):
        raise ValueError('Full CAT F1 not defined')
    curve['attempts'] = macro.groupby('budget').size()
    curve.loc[curve['count'] != curve['attempts'], ['min', 'mean', 'max']] = np.nan
    curve['worst_loss'] = macro.loc[n, 0] - curve['min']
    curve['passes_tail'] = curve.worst_loss.fillna(float('inf'))[::-1].cummax() <= 0.01
    curve.to_csv(output / 'curve.csv')
    print(curve)
    good = curve.iloc[:-2].query('passes_tail')
    print('First qualifying tested budget:', int(good.index[0]) if len(good) else 'not observed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('nodes', type=Path)
    args = parser.parse_args()
    evaluate(args.run, args.output, args.nodes)
