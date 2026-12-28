"""Audit one paired ISS smoke run, from CLI and Hydra to individual fragments."""
from collections import Counter
import csv
import json
from pathlib import Path
import re
import sys

import yaml


def pairs(path, mate):
    with path.open() as stream:
        for header in stream:
            seq, plus, quality = (next(stream).rstrip() for _ in range(3))
            assert header.startswith("@") and header.rstrip().endswith(f"/{mate}")
            assert plus.startswith("+") and seq and len(seq) == len(quality)
            yield header.rstrip()[:-2]


def verify(root):
    cfg = yaml.safe_load((root/".log/configs/config_annotation2iss.yaml").read_text())
    hydra = yaml.safe_load((root/".hydra/config.yaml").read_text())
    regen = root/"regenerated"
    plan = json.loads((regen/".regeneration.json").read_text())
    keys = ("N_reads", "max_genomes", "max_genome_mb")
    settings = {k: cfg[k] for k in keys}
    argv = hydra["prepare"]["argv"]
    for field, opt in zip(keys, ("--N_reads", "--max-genomes", "--max-genome-mb")):
        assert float(argv[argv.index(opt)+1]) == cfg[field]
        assert hydra["prepare"]["args"][field] == cfg[field]
        for stage in ("annotation2iss", "abundance2iss"):
            assert hydra["stage_configs"][stage][field] == cfg[field]
    with (regen/".regenerated_abundance/concat_weighted.csv").open() as f:
        allocated = {r["taxid"]: int(r["N_community"]) for r in csv.DictReader(f)}
    expected = ["562", "4932", "2886930"][:int(cfg["max_genomes"])]
    assert set(allocated) == set(expected) == set(plan["references"])
    assert len(plan["communities"]) == 1
    lib, = plan["communities"][0]["libraries"]
    assert cfg["N_reads"] == plan["configuration"]["N_reads"] == lib["requested_fragments"]
    with (regen/"reads_manifest.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert len(rows) == 2
    files = sorted(Path(row["path"]) for row in rows)
    assert all(f.resolve().parent == regen.resolve() for f in files)
    observed = Counter()
    for a, b in zip(pairs(files[0], 1), pairs(files[1], 2), strict=True):
        assert a == b
        match = re.match(r"@requested:(\d+)\|taxid:(\d+)_", a)
        assert match and match[1] == match[2]
        observed[match[2]] += 1
    assert sum(observed.values()) == lib["realized_fragments"] == cfg["N_reads"]
    assert observed == allocated == lib["actual_truth"]
    return dict(settings, pairs=sum(observed.values()), truth=observed, run=root.parent.name)


if __name__ == "__main__":
    for directory in sys.argv[1:]:
        print(json.dumps(verify(Path(directory)), sort_keys=True), flush=True)
