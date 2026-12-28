"""Replay allocation only, with the historical checkout first on PYTHONPATH."""
from pathlib import Path
import tempfile
import sys

import pandas as pd
import samovar
from samovar.regenerate import stage_regenerate_tables


def replay(root):
    for index in (0, 11):
        folder = root/f'cell-{index}'
        frame = pd.read_csv(folder/'profiles.csv')
        current = pd.read_csv(folder/'allocations.csv', header=[0, 1, 2], index_col=0)
        for k, d in [(50, 1000000), (100, 1000000), (200, 1000000), (200, 10000), (200, 100000)]:
            with tempfile.TemporaryDirectory() as loc:
                src = Path(loc)/'initial_abundance'
                src.mkdir()
                for j, name in enumerate(frame.columns[:2]):
                    counts = frame.groupby(name).rows.sum().drop(0, errors='ignore')
                    counts.rename_axis('taxid').rename('N_1').to_csv(src/f'caller{j}.csv')
                config = dict(regeneration_mode='concat_weighted', N_reads=d, max_genomes=k, seed=42)
                tables = stage_regenerate_tables(loc, config)
                table, = tables.values()
                old = table.set_index(table.taxid.astype(int)).iloc[:, -1]
                new = current[('20000', str(k), str(d))]
                yield dict(index=index, cap=k, depth=d, old_total=old.sum(), new_total=new.sum(),
                           old_ids=(old > 0).sum(), new_ids=(new > 0).sum(),
                           difference=old.sub(new, fill_value=0).abs().sum())


if __name__ == '__main__':
    base = Path(sys.argv[1])
    print(samovar.__file__)
    assert Path(samovar.__file__).resolve().is_relative_to(base/'src')
    result = pd.DataFrame(replay(base))
    print(result)
    result.to_csv(base/'history.csv', index=False)
