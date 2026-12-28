"""A profile-conditioned menu of regeneration budgets. Synthetic pilot only.

Each row of the candidate matrix is (requested cap, requested fragments).
Scores quantify expected represented source mass under a sampling model.
No read-level accuracy, runtime or recommended production default is implied.
"""
from itertools import product
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

GRID = np.array(list(product([20, 50, 100, 200, 300], [500, 2000, 10000])))
FEATURES = ["log_depth", "sd_log_depth", "classified", "observed", "shannon",
            "sd_sample_h", "sd_caller_h", "effective", "concentration",
            "abundance_variance", "between_samples", "caller_tv"]


def describe(counts):
    """Samples x callers x aligned IDs, including unclassified in column zero."""
    x = np.asarray(counts, dtype=float)
    if x.ndim != 3 or min(x.shape) < 1 or x.shape[-1] < 2:
        raise ValueError("Expected complete sample and caller panels")
    if (x < 0).any() or not np.isfinite(x).all():
        raise ValueError("Invalid counts")
    totals = x.sum(axis=-1)
    if not np.all(totals == totals[:, :1]):
        raise ValueError("Callers must share the original fragment denominator")
    called = x[:, :, 1:].sum(axis=-1)
    if (called == 0).any():
        raise ValueError("No classified evidence in a profile")
    p = x[:, :, 1:] / called[:, :, None]
    h = -(p*np.log(np.maximum(p, 1e-300))).sum(axis=-1)
    pooled = p.mean(axis=1)
    depth = np.log(totals[:, 0])
    # Compute within-profile variance over present taxa only. Extra zero columns
    # (including unknown reference IDs) must not leak simulated richness.
    richness = (p > 0).sum(axis=-1)
    concentration = (p*p).sum(axis=-1)
    v = concentration/richness - 1/richness**2
    tv = np.abs(p-pooled[:, None, :]).sum(axis=-1)/2
    return np.array([depth.mean(), depth.std(), (called/totals).mean(), richness.mean(),
                     h.mean(), h.mean(axis=1).std(), h.std(axis=1).mean(),
                     np.exp(h).mean(), concentration.mean(), v.mean(),
                     pooled.var(axis=0).sum(), tv.mean()])


def community(seed, s, shape):
    rng = np.random.default_rng(seed)
    ranks = np.arange(1., s+1)
    weights = {"flat": np.ones(s), "tail": 1/ranks, "dominant": 1/ranks**2,
               "lognormal": np.exp(rng.normal(0, 1.5, s))}[shape]
    # Draw once per block. Every depth uses the same latent profiles and error law.
    center = rng.permutation(weights/weights.sum())
    samples = center * np.exp(rng.normal(0, rng.choice([.15, .8]), (4, s)))
    samples /= samples.sum(axis=1, keepdims=True)
    miss = rng.uniform(.03, .25, (3, s))
    fail = rng.beta(1, 8, s)[None, :] + rng.uniform(0, .08, (3, s))
    return samples, miss, fail


def paired_composition():
    """Same IDs, source error probabilities and perturbations within each replicate."""
    for seed in range(10):
        for shape in ("flat", "tail", "dominant", "lognormal"):
            # community() consumes the lognormal draw for every shape.
            state = community(71000+seed, 100, shape)
            for depth in (500, 5000, 50000):
                counts = calls(state, depth, 72000+seed)
                q = score(counts, state[0].mean(axis=0), 73000+seed)
                for (k, d), response in zip(GRID, q):
                    yield dict(pair=seed, shape=shape, mean_depth=depth, cap=k,
                               fragments=d, supported=response)


def calls(state, depth, seed):
    truth, miss, fail = state
    rng = np.random.default_rng(seed)
    out = []
    for p, ratio in zip(truth, [.5, 1., 1., 1.5]):
        n = rng.multinomial(round(depth*ratio), p)
        lost = rng.binomial(n, miss)
        wrong = rng.binomial(n-lost, np.clip(fail, 0, 1))
        # One spurious label per source taxon. Same set across callers.
        out.append(np.column_stack([lost.sum(axis=1), n-lost-wrong, wrong]))
    return np.array(out)


def score(counts, truth, seed=998):
    """Conditional occupancy under iid sampling after two caps, separate from CLI rounding."""
    x = counts[:, :, 1:].astype(float)
    # Break ties independently of which IDs represent true taxa.
    order_ids = np.random.default_rng(seed).permutation(x.shape[-1])
    x = x[:, :, order_ids]
    mass = np.pad(truth, (0, len(order_ids)-len(truth)))[order_ids]
    order = np.argsort(-x.sum(axis=0), axis=1, kind="stable")
    ranks = np.argsort(order, axis=1)
    ans = []
    for cap in np.unique(GRID[:, 0]):
        cut = x * (ranks < cap)[None, :, :]
        if (cut.sum(axis=-1) == 0).any():
            raise ValueError("Cap removed all evidence from a source column")
        w = (cut/cut.sum(axis=-1, keepdims=True)).mean(axis=(0, 1))
        w[np.argsort(-w, kind="stable")[cap:]] = 0
        w /= w.sum()
        for d in GRID[GRID[:, 0] == cap, 1]:
            ans.append(mass @ (1-(1-w)**d))
    return np.array(ans)


def frontier(scores):
    """Nondomination at smaller or equal K and D. All budget pairs are unique."""
    cheaper = (GRID[:, None, :] <= GRID[None, :, :]).all(axis=-1)
    np.fill_diagonal(cheaper, False)
    return ~(cheaper & (scores[:, None] >= scores[None, :])).any(axis=0)


def predict(x, y, target, neighbors=7):
    """Same neighbors for every action. No outcomes or labels from target."""
    mu, sd = x.mean(axis=0), x.std(axis=0)
    active = sd > 1e-10
    def z(t):
        return (t-mu)[:, active]/sd[active]
    dist = cdist(z(target), z(x))
    nearest = np.argsort(dist, axis=1, kind="stable")[:, :neighbors]
    return y[nearest].mean(axis=1), np.take_along_axis(dist, nearest, axis=1).mean(axis=1)


def experiment():
    meta, features, scores = [], [], []
    for group, (s, shape, repeat) in enumerate(product(
            (20, 50, 100, 200, 300), ("flat", "tail", "dominant", "lognormal"), range(6))):
        state = community(41000+group, s, shape)
        for i, depth in enumerate((500, 5000, 50000)):
            table = calls(state, depth, 81000+3*group+i)
            features.append(describe(table))
            scores.append(score(table, state[0].mean(axis=0), 91000+group))
            meta.append((group, s, shape, depth, "fit" if repeat < 4 else "check"))
    frame = pd.DataFrame(meta, columns=["block","S","shape","mean_depth","split"])
    x, y = np.array(features), np.array(scores)
    train = frame.split.eq("fit").to_numpy()
    yhat, dist = predict(x[train], y[train], x[~train])
    simple = x[:, [FEATURES.index("observed"), FEATURES.index("log_depth")]]
    small, _ = predict(simple[train], y[train], simple[~train])
    mean = y[train].mean(axis=0)
    output = []
    for j, idx in enumerate(np.flatnonzero(~train)):
        for a, (k, d) in enumerate(GRID):
            output.append(dict(block=meta[idx][0], mean_depth=meta[idx][3], cap=k, fragments=d,
                               expected=y[idx,a], adaptive=yhat[j,a], fixed=mean[a], simple=small[j,a],
                               neighbor_distance=dist[j], predicted_frontier=frontier(yhat[j])[a],
                               actual_frontier=frontier(y[idx])[a]))
    return frame.join(pd.DataFrame(x, columns=FEATURES)), pd.DataFrame(output)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    root.mkdir(exist_ok=False, parents=True)
    profiles, results = experiment()
    profiles.to_csv(root/"profiles.csv", index=False)
    pd.DataFrame(paired_composition()).to_csv(root/"paired.csv", index=False)
    results.to_csv(root/"predictions.csv", index=False)
    for name in ["adaptive", "simple", "fixed"]:
        print(name, "MAE", (results[name]-results.expected).abs().mean())
    for name in ["simple", "fixed"]:
        delta = (results[name]-results.expected).abs() - (results.adaptive-results.expected).abs()
        blocks = delta.groupby(results.block).mean()
        means = np.random.default_rng(42).choice(blocks, (10000, len(blocks))).mean(axis=1)
        print(name, "minus adaptive, descriptive interval", np.quantile(means, [.025, .975]))
    print("Menu retained", results.predicted_frontier.mean())
    print("Frontier recall", results.loc[results.actual_frontier, "predicted_frontier"].mean())
