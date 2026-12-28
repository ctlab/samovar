"""Experimental single-context latent taxonomy model for labeled regeneration."""
from collections import Counter, defaultdict
from copy import deepcopy
from dataclasses import dataclass
import json
from pathlib import Path
import re

import pandas as pd

from samovar.reprofiling import annotator_taxid_columns


def _taxon(value):
    if pd.isna(value):
        return None
    token = str(value).strip().removesuffix(".0")
    if not token.isdecimal():
        raise ValueError(f"Expected an NCBI taxid, got {value!r}")
    return int(token)


def _sources(tools):
    # Keep tool order: it defines the database discriminator of repeated outputs.
    return [{k: v for k, v in t.items() if k != "threads"} for t in tools]


def _patterns(table, columns):
    return (tuple(map(_taxon, row)) for row in table.reindex(columns=columns).itertuples(index=False, name=None))


@dataclass
class RegenerationChain:
    schema: int
    columns: tuple
    context: dict
    counts: dict
    totals: dict
    correspondence: dict
    minimum: float
    prior: dict

    @classmethod
    def fit(cls, frame, plan, *, minimum=0.0, prior=None):
        """One channel per source design and library. Missing observations abstain."""
        if plan.get("schema_version") != 1 or not plan.get("source_tools") or not plan.get("mode"):
            raise ValueError("A versioned regeneration plan with source tools is required")
        if not 0 <= minimum <= 1:
            raise ValueError("Minimum posterior must be in [0,1]")
        required = {"true", "sample", "library_id", "read_id"}
        columns = tuple(sorted(c for c in annotator_taxid_columns(frame)
                               if not c.lower().endswith(("_abstain_reason", "_conf"))))
        if not columns or not required <= set(frame) or frame.columns.has_duplicates:
            raise ValueError("Expected distinct annotation outputs and regenerated read lineage")
        if frame.duplicated(["sample", "library_id", "read_id"]).any():
            raise ValueError("Repeated regenerated fragment")
        contexts = {}
        for community in plan["communities"]:
            for lib in community["libraries"]:
                key = (str(community["sample_id"]), str(lib["library_id"]))
                if key in contexts:
                    raise ValueError("Duplicate regeneration library identity")
                contexts[key] = (community["source_tool"], lib["technology"], lib["layout"],
                                 lib.get("model"), lib.get("reads_generator"), lib.get("read_length"),
                                 lib.get("extra_flags", ""))
        counts = defaultdict(Counter)
        totals = Counter()
        events = {}
        designs = set()
        ids = frame[["sample", "library_id", "read_id", "true"]].itertuples(index=False, name=None)
        for (sample, library, read, target), pattern in zip(ids, _patterns(frame, columns)):
            key = (str(sample), str(library))
            match = re.search(r"(?:^|[|_])requested:(\d+)\|", str(read))
            if key not in contexts or not match:
                raise ValueError("Missing source community or requested reference")
            designs.add((key[1], *contexts[key]))
            requested = match[1]
            ref = plan["references"].get(requested)
            z = _taxon(target)
            if not ref or not z or _taxon(ref["actual_taxid"]) != z or not ref.get("fasta_sha256"):
                raise ValueError("Regenerated truth and selected reference disagree")
            events[requested] = z
            if None not in pattern:
                counts[pattern][z] += 1
                totals[z] += 1
        if len(designs) != 1 or not totals:
            raise ValueError("Fit one supported source and library context at a time")
        if prior is None:
            prior = {z: 1 / len(totals) for z in totals}
        if set(prior) != set(totals) or not all(0 < p <= 1 for p in prior.values()) or abs(sum(prior.values()) - 1) > 1e-9:
            raise ValueError("Prior must sum to one over supported actual taxa")
        # A plan selects one genome per request, regardless of simulated depth.
        correspondence = {x: dict(reference=deepcopy(plan["references"][x]), actual_taxid=z, selections=1,
                                   identity_alpha=1 + int(int(x) == z), identity_beta=1 + int(int(x) != z))
                          for x, z in sorted(events.items())}
        context = dict(design=next(iter(designs)), tools=deepcopy(plan["source_tools"]), mode=plan["mode"],
                       taxonomy="NCBI", rank="taxid", configuration=deepcopy(plan["configuration"]))
        return cls(1, columns, context, dict(counts), dict(totals), correspondence, minimum, dict(prior))

    def predict_frame(self, frame):
        if self.schema != 1:
            raise ValueError("Unsupported regeneration chain schema")
        result = frame.copy()
        decisions = []
        library, _, technology, *_ = self.context["design"]
        compatible = _sources(frame.attrs.get("source_tools") or []) == _sources(self.context["tools"])
        libs = frame.get("library_id", [None] * len(frame))
        types = frame.get("read_type", [None] * len(frame))
        for pattern, lib, tech in zip(_patterns(frame, self.columns), libs, types):
            reason = ""
            if not compatible or str(lib) != library or str(tech) != technology:
                reason = "unsupported_context"
            elif None in pattern:
                reason = "missing_output"
            elif not any(pattern):
                reason = "unclassified"
            elif pattern not in self.counts or len(self.totals) < 2:
                reason = "unsupported_pattern"
            if reason:
                decisions.append((0, None, reason, "{}", "{}"))
                continue
            weights, variance = {}, {}
            for z in sorted(self.totals):
                a = self.counts[pattern].get(z, 0) + 1
                n = self.totals[z] + len(self.counts)
                weights[z] = self.prior[z] * a / n
                variance[z] = a * (n - a) / (n * n * (n + 1))
            norm = sum(weights.values())
            post = {z: w / norm for z, w in weights.items()}
            best = max(post.values())
            winners = [z for z, p in post.items() if abs(best - p) < 1e-12]
            if len(winners) != 1:
                reason = "posterior_tie"
            elif best < self.minimum:
                reason = "low_posterior"
            decisions.append((0 if reason else winners[0], best, reason, json.dumps(post), json.dumps(variance)))
        for index, col in enumerate(("taxid_SAMOVAR", "taxid_SAMOVAR_confidence", "taxid_SAMOVAR_abstain_reason",
                                     "SAMOVAR_posterior", "SAMOVAR_emission_variance")):
            result[col] = [row[index] for row in decisions]
        return result


def write_chain_profiles(paths, dest):
    """Sum expected fragment mass, retaining unknown mass and hard-call coverage."""
    mass, hard = defaultdict(Counter), defaultdict(Counter)
    for path in paths:
        for chunk in pd.read_csv(path, chunksize=20000, dtype={"sample": str}):
            for sample, call, raw in chunk[["sample", "taxid_SAMOVAR", "SAMOVAR_posterior"]].itertuples(index=False, name=None):
                mass[sample].update(json.loads(raw) or {"0": 1})
                hard[sample][str(int(call))] += 1
    rows = [(s, k, mass[s][k], hard[s][k]) for s in sorted(mass)
            for k in sorted(mass[s].keys() | hard[s].keys())]
    folder = Path(dest) / "chain"
    folder.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(rows, columns=["sample", "taxid", "expected_fragments", "called_fragments"]).to_csv(
        folder / "profile.tsv", sep="\t", index=False)
