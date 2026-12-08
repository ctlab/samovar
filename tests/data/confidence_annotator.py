#!/usr/bin/env python3
"""Contract fixture: two independent taxonomic outputs and a GC feature."""

import argparse
import csv
from pathlib import Path

from samovar.seqio import fastq_record_id, iter_fastq_records


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', required=True)
    parser.add_argument('-I', default='')
    parser.add_argument('-d', default='')
    parser.add_argument('-o', required=True)
    parser.add_argument('-t', type=int, default=1)
    args = parser.parse_args(argv)
    Path(args.o).parent.mkdir(parents=True, exist_ok=True)
    with open(args.o, 'w', newline='') as handle:
        out = csv.writer(handle, delimiter='\t')
        out.writerow(['seq', 'taxID_A', 'taxID_B', 'feat_gc',
                      'taxID_A_confidence', 'taxID_B_confidence', 'feat_gc_confidence'])
        for index, (header, sequence, _, _) in enumerate(iter_fastq_records(args.i)):
            seq = sequence.strip().upper()
            gc = (seq.count('G') + seq.count('C')) / max(1, len(seq))
            out.writerow([fastq_record_id(header), 562, 4932, gc,
                          .9 if index % 2 == 0 else '', .6, 1.0])
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
