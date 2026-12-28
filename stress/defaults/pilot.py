"""Run small, sequence-free diagnostics on archived SAMOVAR revision 03 tables."""
import argparse
import hashlib
import itertools
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import hypergeom

# Use the release's actual table operations without importing Unix-only CLI modules.
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src/samovar"))
from regenerate import cap_matrix_taxa, _allocate_community_total, _apply_abundance_scale


def support(w, total, budget):
    """Probability that each taxon occurs in a uniform CAT prefix."""
    if not 0 < budget <= total or np.any(w < 0) or w.sum() != total:
        raise ValueError("Invalid budget or counts")
    return hypergeom.sf(0, total, w, budget)


def allocation(frame, tools, k, depth, weighted):
    sources = []
    for tool in tools:
        counts = frame.loc[frame[tool] != 0].groupby([tool, "sample"]).rows.sum().unstack(fill_value=0)
        counts = cap_matrix_taxa(counts, k)
        sources.append(counts.div(counts.sum()).dropna(axis=1))
    # Numeric taxid order for deterministic tie breaks in this reconstruction.
    pool = pd.concat(sources, axis=1, ignore_index=True).fillna(0).sort_index()
    weights = pool.sum(axis=1) if weighted else pd.Series(1., index=pool.index)
    kept = cap_matrix_taxa(weights.to_frame("w"), k).w
    return _allocate_community_total(kept, depth)


def replay(path):
    frame = pd.read_csv(path)
    tools = [c for c in frame if c.startswith("taxID_") and c != "taxID_SAMOVAR"]
    if frame.rows.sum() != 32000 or len(tools) != 4:
        raise ValueError("Unexpected revision 03 panel")
    truth = frame.groupby("true").rows.sum().drop(9606)
    for size in range(1, 5):
        for panel in itertools.combinations(tools, size):
            for weighted, k in itertools.product((True, False), (5, 10, 16, 20, 32, 50, 100, 200, 300, 500)):
                counts = allocation(frame, panel, k, 10000, weighted)
                mass = counts.reindex(truth.index, fill_value=0).to_numpy()
                for budget in (128, 1024, 10000):
                    p = support(counts.to_numpy(), 10000, budget)
                    seen = pd.Series(p, index=counts.index).reindex(truth.index, fill_value=0)
                    yield dict(panel="+".join(x[6:] for x in panel), tools=size, weighted=weighted,
                               cap=k, budget=budget, available=(counts > 0).sum(),
                               exact_ids=(mass > 0).sum(), exact_total=len(truth),
                               supported_fraction=seen.dot(truth) / truth.sum(),
                               exact_allocation=mass.sum()/10000, host=counts.get(9606, 0)/10000)


def curves(data):
    data = data.loc[data.tool == "RFC2"]
    if len(data) != 384 or data.duplicated(["classes", "skew", "seed", "budget"]).any():
        raise ValueError("Expected 384 unique RFC2 fits")
    for (s, skew), part in data.groupby(["classes", "skew"]):
        def panel(seeds):
            table = part.pivot(index="seed", columns="budget", values="sensitivity").loc[seeds]
            if table.isna().any().any() or list(table.columns) != [2**i for i in range(7, 15)]:
                raise ValueError("Incomplete paired curve")
            return table
        dev, test = panel(range(101, 105)), panel(range(201, 205))
        b = dev.columns.to_numpy()
        y = dev.mean().to_numpy()
        # Working hypothesis: monotone saturating response. Allow a negative result.
        def predict(theta):
            a, gain, scale = theta
            return a + (1-a)*gain*b/(b+scale)
        fit = least_squares(lambda theta: predict(theta)-y, [.5, .5, 512],
                            bounds=([0, 0, 1], [1, 1, 1e6]))
        pred = predict(fit.x)
        def loss(table):
            return table.iloc[:, -1].to_numpy()[:, None] - table.to_numpy()
        candidates = [i for i in range(len(b)-2) if loss(dev)[:, i:].max() <= .01]
        start = candidates[0] if candidates else None
        for seed, row in test.iterrows():
            for i, budget in enumerate(b):
                yield dict(classes=s, skew=skew, seed=seed, budget=budget, observed=row[budget],
                           predicted=pred[i], constant=y.mean(), development=y[i],
                           candidate=b[start] if start is not None else np.nan,
                           tail_loss=loss(test)[:, start:].max() if start is not None else np.nan)


def numerical_checks():
    rng = np.random.default_rng(42)
    for s, skew in itertools.product((20, 50, 100, 200, 300), (0, 1)):
        p = np.arange(1., s+1)**(-skew)
        p /= p.sum()
        for k, depth in itertools.product((20, 50, 100, 200, 300), (1000, 10000)):
            table = cap_matrix_taxa(pd.DataFrame({"n": p}), k)
            counts = _allocate_community_total(table.n, depth).to_numpy()
            # Independent null check for the rescale branch.
            scaled = _apply_abundance_scale(table*depth, depth, True)
            assert scaled.n.sum() == depth and scaled.n.min() >= 0
            for b in (128, 512):
                predicted = support(counts, depth, b) @ p[:len(counts)]
                samples = rng.multivariate_hypergeometric(counts, b, size=400)
                observed = (samples > 0) @ p[:len(counts)]
                se = observed.std(ddof=1)/np.sqrt(len(observed))
                yield dict(richness=s, skew=skew, cap=k, depth=depth, budget=b,
                           expected=predicted, simulated=observed.mean(), mc_se=se)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    calls = args.archive / "history/four-calls.csv"
    files = [args.archive/f"budget/tables/{seed}.csv" for seed in (*range(101,105), *range(201,205))]
    rows = pd.concat(map(pd.read_csv, files), ignore_index=True)
    if not (rows.total == 1024).all():
        raise ValueError("Sample denominators changed")
    scores = rows.groupby(["classes", "skew", "seed", "budget", "tool"]).sensitivity.agg(["mean","size"])
    if not scores["size"].eq(4).all():
        raise ValueError("Incomplete sample panel")
    outputs = {"cat": pd.DataFrame(curves(scores["mean"].rename("sensitivity").reset_index())),
               "replay": pd.DataFrame(replay(calls)), "occupancy": pd.DataFrame(numerical_checks())}
    args.output.mkdir(parents=True, exist_ok=False)
    for key, result in outputs.items():
        result.to_csv(args.output/f"{key}.csv", index=False, float_format="%.12g")
    with (args.output/"inputs.sha256").open("w") as f:
        for path in [calls, *files]:
            print(hashlib.sha256(path.read_bytes()).hexdigest(), path.relative_to(args.archive).as_posix(), file=f)


if __name__ == "__main__":
    main()
