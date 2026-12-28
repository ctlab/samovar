"""Evaluate all fixed caller orders at the frozen historical genus mapping."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import sys

import pandas as pd


def evaluate(root):
    frame = pd.read_csv(root / "four-calls.csv")
    mapping = pd.read_csv(root / "four-map.tsv", sep="|").set_index("taxid").genera_taxid.to_dict()
    mapping[0] = 0
    values = frame.drop(columns=["sample", "rows"]).rename(columns=lambda c: c.removeprefix("taxID_"))
    mapped = values.apply(lambda c: c.map(mapping))
    assert not mapped.isna().any().any() and frame.rows.sum() == 32000
    callers = [c for c in mapped if c not in ("true", "SAMOVAR")]
    assert len(callers) == 4
    weight = frame.rows
    groups = {"all": frame.rows.gt(0), "nonhost": values.true.ne(9606)}
    groups.update({s: frame["sample"].eq(s) for s in frame["sample"].unique()})
    result = []
    for order in permutations(callers):
        hits = [[c for c in row if c] for row in mapped[list(order)].to_numpy()]
        vote = pd.Series([Counter(h).most_common(1)[0][0] if h else 0 for h in hits])
        conflict = pd.Series([len(set(h)) > 1 for h in hits])
        methods = {"vote": vote, "priority": pd.Series([h[0] if h else 0 for h in hits]),
                   "conflict_only": vote.where(~conflict, mapped.SAMOVAR), "full": mapped.SAMOVAR}
        for name, mask in groups.items():
            scores = {m: weight[mask & pred.eq(mapped.true)].sum() for m, pred in methods.items()}
            result.append(dict(group=name, order=">".join(order), n=weight[mask].sum(),
                               contested=weight[mask & conflict].sum(), **scores))
    out = pd.DataFrame(result)
    pooled = out.query("group == 'all'")
    assert len(pooled) == 24 and pooled.iloc[0].vote == 29255
    assert (pooled.full == 29940).all() and (pooled.contested == 2356).all()
    print(pooled.describe())
    out.to_csv(root / "orders.csv", index=False)


if __name__ == "__main__":
    evaluate(Path(sys.argv[1]))
