"""Cross-fit the six cap response curves on the paired table pilot."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

from adaptive import FEATURES


def evaluate(cells):
    ids = ["seed", "richness", "shape", "input_depth"]
    caps = [20, 50, 100, 200, 300, 500]
    focus = cells.loc[cells.requested.eq(1000000)]
    response = focus.pivot(index=ids, columns="cap", values="l1")[caps]
    rare = focus.pivot(index=ids, columns="cap", values="rare_recall").loc[response.index, caps]
    assert response.shape == (120, 6) and response.notna().all().all()
    assert focus.groupby(ids)[FEATURES].nunique().eq(1).all().all()
    features = focus.groupby(ids)[FEATURES].first().loc[response.index]
    for i, key in enumerate(response.index):
        for split in ["seed", "shape_and_seed"]:
            keep = response.index.get_level_values("seed") != key[0]
            if split != "seed":
                keep &= response.index.get_level_values("shape") != key[2]
            targets = response.to_numpy()[keep]
            y = response.iloc[i].to_numpy()
            choices = {"cap100": caps.index(100), "pooled": targets.mean(axis=0).argmin(), "oracle": y.argmin()}
            for label, cols in [("simple", ["observed", "log_depth"]), ("full", FEATURES)]:
                x = features[cols].to_numpy()
                scale = x[keep].std(axis=0)
                assert (scale > 0).all()
                distances = np.linalg.norm((x[keep] - x[i]) / scale, axis=1)
                neighbors = np.argsort(distances, kind="stable")[:7]
                choices[label] = targets[neighbors].mean(axis=0).argmin()
            for model, j in choices.items():
                yield dict(zip(ids, key), split=split, model=model, cap=caps[j], l1=y[j],
                           excess=y[j]-y.min(), rare=rare.iloc[i, j])


if __name__ == "__main__":
    root = Path(sys.argv[1])
    out = pd.DataFrame(evaluate(pd.read_csv(root / "all.csv")))
    assert len(out) == 1200 and out.excess.ge(0).all()
    assert out.loc[out.model == "cap100", "cap"].eq(100).all()
    print(out.groupby(["split", "model"])[["l1", "excess", "rare", "cap"]].mean())
    out.to_csv(root / "policy.csv", index=False)
