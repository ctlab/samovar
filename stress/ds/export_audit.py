"""Export numeric controls with one checkout; score with the same profile-v2 reader."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

import pandas as pd


# These are arbitrary identifiers in the two-leaf test catalog, not real taxa.
IDS = ['101', '102']
META = dict(kind='abundance', unit='counts', basis='reads', taxonomy='ncbi',
            rank='species', normalization='all')


def catalog(root):
    root.mkdir()
    (root / 'nodes.dmp').write_text(
        '1\t|\t1\t|\tno rank\t|\n101\t|\t1\t|\tspecies\t|\n102\t|\t1\t|\tspecies\t|\n')
    (root / 'names.dmp').write_text(''.join(
        f'{i}\t|\t{label}\t|\t\t|\tscientific name\t|\n' for i, label in [(1, 'root'), (101, 'A'), (102, 'B')]))
    (root / 'taxdump.version').write_text('audit-v1\n')


def hashes(root):
    return {f: hashlib.sha256((root / f).read_bytes()).hexdigest()
            for f in ('nodes.dmp', 'names.dmp', 'taxdump.version')}


def export(root):
    from samovar.abundance_correctors import run_export
    from samovar.parse_annotators import Annotation
    from samovar.taxdump import taxdump_version_label
    from samovar.version import get_version

    dump = root / 'dump'
    catalog(dump)
    meta = dict(META, release=taxdump_version_label(dump), files=hashes(dump), exporter=get_version())
    (root / 'metadata.json').write_text(json.dumps(meta, sort_keys=True, indent=2))
    cal = pd.DataFrame({'seq': [f'c{i}' for i in range(40)], 'sample': 'cal',
                        'true': ['101'] * 20 + ['102'] * 20,
                        'taxID_dummy_0': ['101'] * 15 + ['102'] * 25})
    observed = pd.DataFrame({'seq': [f'q{i}' for i in range(40)],
                             'sample': ['shift'] * 20 + ['exact'] * 20,
                             'taxID_dummy_0': ['101'] * 9 + ['102'] * 11 + ['101'] * 6 + ['102'] * 14})
    for method in ('identity', 'logistic'):
        config = dict(to=['abundance', 'cami'], taxonomy='ncbi', taxdump=str(dump))
        if method == 'logistic':
            config['reference'] = Annotation.from_long_table(cal.copy())
        run_export(method, Annotation.from_long_table(observed.copy()), root / method, config)
    if not (root / 'logistic/taxon_efficiency.json').is_file():
        raise RuntimeError('No correction was fitted')


def score(root):
    from samovar.profiles import fractions, load_profile
    from samovar.scores import profile_scores

    meta = json.loads((root / 'metadata.json').read_text())
    exporter = meta.pop('exporter')
    if meta != dict(META, release='audit-v1', files=hashes(root / 'dump')):
        raise ValueError('Catalog or profile metadata changed')
    # Neither held-out target is passed to the exporter or its calibration.
    truth = pd.DataFrame({'taxid': IDS, 'N_shift': [12, 8], 'N_exact': [6, 14]})
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['exporter', 'method', 'sample', 'schema', 'csv_bray_curtis', 'cami_species_mass_pct',
                  'max_abs_serialization_error_pp', 'cami_status'])
    for method in ('identity', 'logistic'):
        folder = root / method
        table, info = load_profile(folder / 'abundance/dummy.csv', META)
        stats = profile_scores(table, truth, info, META)
        expected = fractions(table, info).set_index('taxid') * 100
        path = folder / 'cami/dummy.profile'
        lines = path.read_text().splitlines()
        if lines.count('@TaxonomyID:ncbi') != len(stats) or lines.count('@Version:0.10.0') != len(stats):
            raise ValueError('Unexpected CAMI taxonomy or number of samples')
        # Read before validation so an overfull profile is measurable, not silently rescaled.
        values = {}
        for line in lines:
            if line.startswith('@SampleID:'):
                sample = line.split(':', 1)[1]
                if sample in values:
                    raise ValueError('Duplicate sample')
                values[sample] = {}
            elif line and not line.startswith(('#', '@')):
                fields = line.split('\t')
                if fields[1] == META['rank']:
                    if fields[0] in values[sample]:
                        raise ValueError('Duplicate row')
                    values[sample][fields[0]] = float(fields[-1])
        if set(values) != set(stats['sample']):
            raise ValueError('Sample mismatch')
        for row in stats.itertuples():
            col = values[row.sample]
            if set(col) != set(IDS):
                raise ValueError('Unexpected species keys')
            error = max(abs(col[t] - expected.at[t, 'N_' + row.sample]) for t in IDS)
            status = 'match' if error <= 0.0000005 + 1e-12 else 'drift'
            out.writerow([exporter, method, row.sample, row.schema, f'{row.bray_curtis:.8f}',
                          f'{sum(col.values()):.6f}', f'{error:.9f}', status])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['export', 'score'])
    parser.add_argument('folder', type=Path)
    args = parser.parse_args()
    root = args.folder.resolve()
    if args.action == 'export':
        root.mkdir()
        (root / 'install.json').write_text('{}')
    os.environ.update(SAMOVAR_CONFIG=str(root / 'install.json'), SAMOVAR_TAXDUMP=str(root / 'dump'),
                      SAMOVAR_CACHE_DIR=str(root / 'cache'), SAMOVAR_OFFLINE='1')
    (export if args.action == 'export' else score)(root)
