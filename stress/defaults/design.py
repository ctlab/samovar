"""Paired development contrasts. No sequence generation or scheduler side effects."""
import csv
from itertools import product
from pathlib import Path
import sys

# Candidate values for experiments, never command-line defaults. Blocks are paired.
AXES = {
    "648": ("mode", ["concat_weighted", "concat", "direct"]),
    "649": ("depth", [10000, 100000, 300000, 1000000, 3000000]),
    "650": ("K", [20, 50, 100, 200, 300, 500, "uncapped"]),
    "650b": ("limit_mb", [50, 100, 200, "uncapped"]),
    "651": ("rescale", ["off", "on"]),
    "651b": ("export", ["identity", "registered_corrector"]),
    "653": ("length", [75, 100, 150, 250]),
    "653b": ("simulator", ["ISS", "ART"]),
    "655": ("panel", ["one", "pair", "four", "duplicate_negative_control"]),
    "655b": ("threads", [1, 2, 4, 8]),
    "656": ("threshold", [0, .5, 2/3, .8, .9]),
    "656b": ("trees", [20, 40, 80, 160, 320]),
    "656c": ("importance", ["off", "on"]),
    "660": ("qc", ["none", "initial", "generated", "both"]),
}
CONTEXT = {"richness":[20, 50, 100, 200, 300], "evenness":["flat","long_tail"],
           "nearest_ani":["near","intermediate","distant","no_match"],
           "tools":[1,2,4], "databases":[1,2,3], "db_overlap":["low","high"],
           "host":["low","high"], "domains":["single","mixed"]}


def screening():
    anchor = {k:v[0] for k,v in CONTEXT.items()}
    anchor.update(richness=100, tools=2, databases=2, evenness="long_tail")
    contexts = [anchor]
    for key, levels in CONTEXT.items():
        contexts.extend(dict(anchor, **{key:value}) for value in levels if value != anchor[key])
    for card, (factor, values) in AXES.items():
        for i, context in enumerate(contexts):
            if factor == "panel" and context["tools"] != anchor["tools"]:
                continue
            for value in values:
                ctx = dict(context)
                if ctx["databases"] == 1:
                    ctx["db_overlap"] = "na"
                if factor == "panel":
                    ctx["tools"] = {"one":1, "pair":2, "four":4, "duplicate_negative_control":2}[value]
                yield dict(card=card.rstrip("bc"), block=f"{factor}-{i}", factor=factor,
                           level=value, **ctx)


def joint():
    # Keep the second-order support experiment independent of the screen.
    for i, (s, skew, depth, a, db, ani) in enumerate(product(
            CONTEXT["richness"], CONTEXT["evenness"], [100000,1000000],
            [1,4], [1,2], ["near","distant"])):
        for k in AXES["650"][1]:
            yield dict(card="1335", block=f"joint-{i}", factor="K", level=k,
                       richness=s, evenness=skew, nearest_ani=ani, tools=a, databases=db,
                       db_overlap="na" if db == 1 else "low", host="low",
                       domains="mixed", depth=depth)


def budgets():
    # Multiple communities require a compatible mode. Use the same allocation
    # process for one and many communities and the same total for a depth block.
    for i, (s, depth, communities) in enumerate(product(
            (20, 100, 300), (10000, 100000, 1000000), (1, 4, 16))):
        for b in (128, 512, 2048, 8192, 32768, 131072, 524288):
            if b <= depth:
                yield dict(card="1336", block=f"budget-{i}", factor="CAT", level=b,
                           richness=s, evenness="long_tail", nearest_ani="near", tools=2,
                           databases=2, db_overlap="low", host="low", domains="mixed",
                           depth=depth, communities=communities)


if __name__ == "__main__":
    with Path(sys.argv[1]).open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["card","block","factor","level",*CONTEXT,"depth","communities"])
        writer.writeheader()
        writer.writerows(screening())
        writer.writerows(joint())
        writer.writerows(budgets())
