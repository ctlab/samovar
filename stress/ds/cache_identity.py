"""Offline cache and taxdump identity measurements. See cache_identity.md."""

import csv
import gzip
import hashlib
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory


def digest(data):
    return hashlib.sha256(data).hexdigest()


def measure_taxdump(root, output):
    from samovar.taxdump import taxdump_version_label, usable_taxdump_dir

    versions = ('2024-01-01', '2025-01-01')
    catalog = {}
    for i, stamp in enumerate(versions):
        folder = root / stamp
        folder.mkdir()
        (folder / 'taxdump.version').write_text(stamp)
        (folder / 'nodes.dmp').write_text('1|1|no rank|\n' + f'{i + 2}|1|species|\n')
        catalog['ncbi:' + stamp] = {'type': 'database', 'path': str(folder), 'version': stamp}
    original = root / versions[0] / 'nodes.dmp'
    expected = digest(original.read_bytes())
    replacement = (root / versions[1] / 'nodes.dmp').read_bytes()
    for case in ('baseline', 'switch_primary', 'remove_original', 'replace_same_label'):
        primary = versions[0] if case == 'baseline' else versions[1]
        if case == 'remove_original':
            original.unlink()
        elif case == 'replace_same_label':
            original.write_bytes(replacement)
        cfg = {'genomes': {'taxdump': str(root / primary)}, 'databases': {'taxdump': catalog}}
        for policy, version in [('default', ''), ('pin', versions[0])]:
            folder = usable_taxdump_dir(cfg, version=version)
            if folder is None:
                output.writerow(['nodes', case, policy, '', '', 'missing'])
                continue
            actual = digest((folder / 'nodes.dmp').read_bytes())
            output.writerow(['nodes', case, policy, taxdump_version_label(folder), actual,
                             'match' if actual == expected else 'changed'])


def measure_cache(root, output):
    from samovar.genome_cache import find_library_genome, reuse_enabled, seed_run_genomes
    from samovar.genome_index import stage_into_dir

    library = root / 'shared'
    library.mkdir()
    source = library / '101.fa.gz'
    first = gzip.compress(b'>stub\nAC\n', mtime=0)
    second = gzip.compress(b'>stub\nCA\n', mtime=0)
    source.write_bytes(first)
    (library / '102.fa.gz').write_bytes(second)
    if not reuse_enabled():
        raise RuntimeError('Expected reuse by default')
    view = root / 'run' / '.genomes'
    seed_run_genomes(view)
    if view.exists() and any(view.iterdir()):
        raise RuntimeError('Implicit import of the shared library')
    selected = stage_into_dir(source, view)
    if list(view.iterdir()) != [selected] or selected.read_bytes() != first:
        raise RuntimeError('Expected only the selected reference in the run view')
    link = 'symlink' if selected.is_symlink() else 'hardlink' if selected.samefile(source) else 'copy'
    for case, data in [('warm', first), ('missing', None), ('corrupt', b'not gzip'), ('changed', second)]:
        if data is None:
            source.unlink()
        elif case != 'warm':
            pending = library / 'incoming'
            pending.write_bytes(data)
            pending.replace(source)
        for policy, path in [('lookup', find_library_genome('101')), (link, selected)]:
            if path is None or not path.is_file():
                output.writerow(['cache', case, policy, '', '', 'missing'])
                continue
            raw = path.read_bytes()
            state = 'match' if raw == first else 'changed' if raw == second else 'invalid'
            output.writerow(['cache', case, policy, path.name, digest(raw), state])


def main():
    with TemporaryDirectory() as work:
        root = Path(work)
        # Do not let the caller's catalog, run or environment populate this fixture.
        for name in list(os.environ):
            if name.startswith('SAMOVAR_'):
                del os.environ[name]
        config = root / 'install.json'
        config.write_text('{}')
        os.environ.update(SAMOVAR_CONFIG=str(config), SAMOVAR_OFFLINE='1',
                          SAMOVAR_DATABASE=str(root / 'database'), SAMOVAR_GENOMES=str(root / 'raw'),
                          SAMOVAR_PROCESSED_GENOMES=str(root / 'shared'))
        output = csv.writer(sys.stdout, lineterminator='\n')
        output.writerow(['artifact', 'case', 'policy', 'label', 'sha256', 'identity'])
        measure_taxdump(root, output)
        measure_cache(root, output)


if __name__ == '__main__':
    main()
