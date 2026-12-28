"""Evaluate separately regenerated ISS arms on fixed, previously annotated panels."""
import argparse
import json
from pathlib import Path
import time

import pandas as pd
from samovar.annotation_columns import tax_annotator_columns, IDENTITY_COLUMNS
from samovar.reprofiling import train_models
from samovar.reprofilers import profile_tables_with_model
from samovar.scores import majority_vote


def calls(table):
    names = tax_annotator_columns(table.columns)
    assert len(names) == 2, names
    return {next(k for k in ("kaiju", "kraken2") if k in name.lower()): name for name in names}


def evaluate(source, audits, panels, dest):
    cat = pd.read_csv(source, dtype={"sample": str})
    tools = calls(cat)
    assert len(tools) == 2 and not cat.duplicated(["sample", "seq"]).any()
    ref = {}
    for audit in audits:
        for line in audit.read_text().splitlines():
            item = json.loads(line)
            ref[item["run"].replace("-", "")] = item
    ids = cat["sample"].str.split("_").str[0]
    assert set(ids) == set(ref), (ids.unique(), ref.keys())
    tests = []
    for path in panels:
        panel = pd.read_csv(path)
        assert len(panel) == 12000 and not panel.duplicated(["sample", "seq"]).any()
        assert panel.groupby("sample").size().tolist() == [3000]*4
        x = panel.rename(columns={v: tools[k] for k, v in calls(panel).items()})[list(tools.values())]
        tests.append((panel, x.assign(seq=x.index.astype(str))))
    rows = []
    for name, g in cat.groupby(ids):
        cfg = ref[name]
        truth = g.seq.str.extract(r"requested:(\d+)\|taxid:(\d+)_").astype(int)
        assert truth[0].equals(truth[1])
        assert truth[1].value_counts().to_dict() == {int(k): v for k, v in cfg["truth"].items()}
        assert len(g) == cfg["pairs"]
        data = g[list(tools.values())].assign(true=truth[1], sample="community").reset_index(drop=True)
        start = time.monotonic()
        model, _, _, features = train_models(data, methods="rfc2", random_state=42, abstain=True,
                                              n_estimators=80, n_jobs=1, gpu=False)
        assert not set(features).intersection(IDENTITY_COLUMNS | {"true"})
        elapsed = time.monotonic() - start
        for num, (panel, x) in enumerate(tests):
            pred = profile_tables_with_model({"panel": x}, model)["panel_reprofiled"]
            assert pred.seq.equals(x.seq)
            methods = {k: x[v] for k, v in tools.items()}
            methods["vote"] = majority_vote(x[list(tools.values())], list(tools.values()))
            methods["priority"] = x[tools["kraken2"]].where(x[tools["kraken2"]].ne(0), x[tools["kaiju"]])
            methods["rfc2"] = pred.taxid_SAMOVAR
            for method, y in methods.items():
                assert len(y) == len(panel) and y.notna().all()
                y = pd.to_numeric(y, errors="raise")
                assert y.notna().all() and (y % 1 == 0).all()
                z = panel[["sample", "true"]].assign(hit=y.to_numpy() == panel.true, zero=y.to_numpy() == 0)
                for (s, t), h in z.groupby(["sample", "true"]):
                    rows.append(dict(arm=name, cap=cfg["max_genomes"], depth=len(g), mb=cfg["max_genome_mb"],
                                     panel=num, sample=s, truth=t, method=method, n=len(h),
                                     correct=h.hit.sum(), zero=h.zero.sum(), fit_sec=elapsed,
                                     fit_rows=int(model.estimators_[0].tree_.weighted_n_node_samples[0])))
        print(name, len(g), elapsed, flush=True)
    out = pd.DataFrame(rows)
    baseline = out.groupby(["arm", "method"]).correct.sum().unstack()
    assert baseline.priority.eq(24000).all() and baseline.vote.eq(23998).all(), baseline
    print(out.groupby(["arm", "method"])[["n", "correct", "zero"]].sum())
    out.to_csv(dest, index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--audit", nargs="+", required=True, type=Path)
    parser.add_argument("--panel", nargs="+", required=True, type=Path)
    args = parser.parse_args()
    evaluate(args.source, args.audit, args.panel, args.dest)
