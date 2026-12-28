"""Measure both caps and realized counts through SAMOVAR's table stage on Slurm."""
import argparse
from itertools import product
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from adaptive import calls, community, describe, FEATURES
from samovar.regenerate import stage_regenerate_tables


def run(root, seed):
    root.mkdir(parents=True, exist_ok=False)
    for s, shape in product((20, 100, 300), ("flat", "tail", "dominant", "lognormal")):
        state = community(31000 + seed, s, shape)
        p = state[0].mean(axis=0)
        rare = np.argsort(p)[:s//5]
        ids = np.random.default_rng(seed).permutation(2*s) + 1
        for depth in (500, 5000):
            x = calls(state, depth, 32000 + seed)
            features = dict(zip(FEATURES, describe(x)))
            for k, d in product((20, 50, 100, 200, 300, 500), (10000, 100000, 1000000)):
                folder = root / f"{s}-{shape}-{depth}-{k}-{d}"
                src = folder / "initial_abundance"
                src.mkdir(parents=True)
                for j in range(3):
                    frame = pd.DataFrame(x[:, j, 1:].T, columns=["N_1", "N_2", "N_3", "N_4"])
                    frame.insert(0, "taxid", ids)
                    frame = frame.loc[frame.iloc[:, 1:].sum(axis=1) > 0].sort_values("taxid")
                    frame.to_csv(src / f"caller{j}.csv", index=False)
                cfg = dict(table_reads_generator="concat_weighted", N_reads=d, max_genomes=k, seed=seed)
                start = time.perf_counter()
                tables = stage_regenerate_tables(folder, cfg)
                elapsed = time.perf_counter() - start
                assert len(tables) == 1
                table = next(iter(tables.values()))
                assert len(table.columns) == 2 and table.taxid.is_unique
                out = table.set_index(table.taxid.astype(int)).iloc[:, -1]
                assert out.sum() == d and len(out) <= k and (out > 0).all()
                assert out.index.isin(ids).all()
                m = out.reindex(ids, fill_value=0).to_numpy()
                q = m[:s] / d
                h = hypergeom.sf(0, d, m[:s], 1024)
                yield dict(seed=seed, richness=s, shape=shape, input_depth=depth, cap=k,
                           requested=d, realized=int(out.sum()), allocated=len(out),
                           true_ids=int((q > 0).sum()), spurious=int((m[s:] > 0).sum()),
                           unsupported_mass=p[q == 0].sum(), rare_recall=(q[rare] > 0).mean(),
                           spurious_mass=1-q.sum(), l1=np.abs(p-q).sum()+m[s:].sum()/d,
                           prefix_mass=p @ h, stage_seconds=elapsed, **features)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("seed", type=int)
    args = parser.parse_args()
    result = pd.DataFrame(run(args.output, args.seed))
    assert len(result) == 432
    result.to_csv(args.output / "summary.csv", index=False)
    print(result.groupby(["cap", "requested"])[["true_ids", "rare_recall", "l1"]].mean())
