"""Optional reference choices for library-aware regeneration."""
from pathlib import Path

import numpy as np

from samovar.seqio import iter_seqio_fasta


def validate_settings(settings):
    from samovar.parse_annotators import NCBI_RANK_ORDER

    if not isinstance(settings, dict) or set(settings) - {'template', 'library_weights', 'ani', 'silva_16s'}:
        raise ValueError('regeneration accepts template, library_weights, ani and silva_16s')
    if 'ani' in settings:
        policy = settings['ani']
        if not isinstance(policy, dict) or not policy or set(policy) - {'default', 'by_rank'}:
            raise ValueError('regeneration.ani requires default or by_rank')
        ranks = policy.get('by_rank', {})
        if not isinstance(ranks, dict) or set(ranks) - set(NCBI_RANK_ORDER):
            raise ValueError('regeneration.ani.by_rank requires canonical NCBI rank names')
        targets = list(ranks.values())
        if 'default' in policy:
            targets.append(policy['default'])
        if not targets or any(type(x) not in (int, float) or not 0 < x <= 1 for x in targets):
            raise ValueError('Regeneration ANI targets must be fractions in (0, 1]')
    if 'silva_16s' in settings:
        if 'ani' in settings:
            raise ValueError('Genome ANI cannot be inferred from a 16S marker')
        source = settings['silva_16s']
        if (not isinstance(source, dict) or set(source) != {'release', 'mapping'}
                or not isinstance(source['release'], str) or not source['release'].strip()
                or not isinstance(source['mapping'], str) or not source['mapping'].strip()):
            raise ValueError('silva_16s requires a release string and local mapping TSV')


def marker_paths(source, requested, actual=None):
    """Select one mapped, ungapped marker FASTA per requested taxon."""
    import csv

    path = Path(source['mapping'])
    paths = {}
    with path.open() as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        if reader.fieldnames not in (['requested_taxid', 'fasta'], ['requested_taxid', 'actual_taxid', 'fasta']):
            raise ValueError('16S mapping requires requested_taxid and fasta columns')
        for row in reader:
            key = row['requested_taxid']
            if key not in requested:
                continue
            if key in paths or not row['fasta']:
                raise ValueError(f'Expected one 16S representative for taxid {key}')
            fasta = (path.parent / row['fasta']).resolve()
            records = iter_seqio_fasta(fasta)
            record = next(records, None)
            if (not record or next(records, None) is not None or not len(record.seq)
                    or set(str(record.seq).upper()) - set('ACGTN')):
                raise ValueError(f'Expected one ungapped DNA marker in {fasta}')
            from samovar.genome_index import resolve_reference_taxid
            taxid = resolve_reference_taxid(fasta, mapped_taxid=row.get('actual_taxid'))
            if actual is not None:
                actual[key] = taxid
            paths[key] = str(fasta)
    missing = set(requested) - paths.keys()
    if missing:
        raise ValueError(f'Missing 16S representative for {sorted(missing)}')
    return paths


def simulate_reference(path, dest, requested, policy, seed):
    """Draw independent substitutions before sequencing. Never edit the original."""
    from samovar.genome_index import _file_sha256
    from samovar.parse_annotators import taxid_ncbi_rank
    from samovar.regenerate import rng_for

    rank = taxid_ncbi_rank(requested)
    ranks = policy.get('by_rank', {})
    target = ranks.get(rank, policy.get('default'))
    if target is None:
        raise ValueError(f'No regeneration ANI for taxid {requested} (rank {rank})')
    rng = rng_for(seed, 'regeneration.ani', requested)
    bases = np.frombuffer(b'ACGT', dtype=np.uint8)
    indices = np.full(256, -1, dtype=np.int8)
    indices[bases] = np.arange(4)
    changed = total = 0
    with dest.open('w') as stream:
        for record in iter_seqio_fasta(path):
            stream.write('>' + record.description + '\n')
            for start in range(0, len(record.seq), 65536):
                seq = np.frombuffer(bytes(record.seq[start:start+65536]).upper(), dtype=np.uint8).copy()
                codes = indices[seq]
                valid = codes >= 0
                mask = valid & (rng.random(len(seq)) < 1 - target)
                n = int(mask.sum())
                seq[mask] = bases[(codes[mask] + rng.integers(1, 4, size=n)) % 4]
                stream.write(seq.tobytes().decode('ascii') + '\n')
                changed += n
                total += int(valid.sum())
    if not total:
        raise ValueError(f'No callable bases in {path}')
    return dict(method='iid_substitution_v1', requested_rank=rank, target_ani=target,
                source='by_rank' if rank in ranks else 'default', substitutions=changed,
                callable_bases=total, realized_identity=1 - changed / total,
                simulated_fasta_sha256=_file_sha256(dest))

def validate_exec_references(root):
    """Check selected simulation references even when all generation checkpoints exist."""
    import json
    from samovar.genome_index import _file_sha256

    plan_path = Path(root) / 'regenerated/.regeneration.json'
    if not plan_path.is_file():
        return
    plan = json.loads(plan_path.read_text())
    settings = plan.get('configuration', {}).get('regeneration') or {}
    source = settings.get('silva_16s')
    if not source and 'ani' not in settings:
        return
    if source and _file_sha256(Path(source['mapping'])) != plan.get('mapping_sha256'):
        raise ValueError('16S reference mapping changed after simulation')
    for record in plan['references'].values():
        path = Path(record['path'])
        if not path.is_file() and not source:
            path = Path(str(path) + '.gz')
        if _file_sha256(path, decompress=True) != record['fasta_sha256']:
            raise ValueError('Regeneration reference changed after simulation')
