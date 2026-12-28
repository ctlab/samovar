"""Measure label transfer by the real combiner using only synthetic text keys."""

import argparse
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def measure(binary, root, case, use_table):
    reports = root / 'reports'
    reports.mkdir()
    # One reported row per surviving fragment. The mapping is pre-filter and
    # has two mate keys per fragment, including the removed fourth fragment.
    tokens = ['fragA|requested:10|taxid:101|', 'fragB|taxid:102|', 'fragC|taxid:101|', 'fragD|taxid:102|']
    if case == 'requested_only':
        tokens[0] = 'fragA|requested:10|taxid:10|'
    if case in ('anonymous', 'lost'):
        tokens[1] = 'fragB'
    actual = ['101', '102', '101', '102']
    expected = dict(zip(tokens[:3], actual[:3]))
    report = reports / 'sample_0_dummy.custom_dummy.out'
    report.write_text(''.join(f'{key}\t999\n' for key in expected))
    out = root / 'out'
    args = [str(binary), '-i', str(reports), '-o', str(out), '-s', '1']
    if use_table:
        mapping = root / 'truth.tsv'
        with mapping.open('w') as stream:
            stream.write('seq\ttaxid\n')
            for key, label in zip(tokens, actual):
                if (case == 'lost' and key == tokens[1]) or (case == 'partial' and key == tokens[0]):
                    continue
                for mate in (1, 2):
                    stream.write(f'{key}/{mate}\t{label}\n')
        args += ['--truth-table', str(mapping)]
    subprocess.run(args, check=True, stdout=subprocess.DEVNULL)
    with (out / 'sample_0.annotation.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    if sorted(row['seq'] for row in rows) != sorted(expected):
        raise ValueError('Lost, duplicated or resurrected fragment')
    missing = sum(row['true'] in ('', '0') for row in rows)
    matches = sum(row['true'] == expected[row['seq']] for row in rows)
    return matches, len(rows) - missing - matches, missing


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('combiner', type=Path)
    args = parser.parse_args()
    result = csv.writer(sys.stdout, lineterminator='\n')
    result.writerow(['case', 'mode', 'match', 'wrong', 'missing'])
    for case in ('baseline', 'requested_only', 'anonymous', 'partial', 'lost'):
        for mode in ('parse-genome', 'ground-truth-table'):
            with TemporaryDirectory() as work:
                counts = measure(args.combiner.resolve(), Path(work), case, mode == 'ground-truth-table')
                result.writerow([case, mode, *counts])
