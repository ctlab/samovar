"""Directional alignment evidence for the existing MAG catalog."""
import csv
import math
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from samovar.paths import resolve_executable

VERSION = "skani 0.4.0"


def add_options(parser):
    parser.add_argument("--mag-homology", choices=("tetra", "skani"), default="tetra",
                        help="MAG catalog matching method (default tetra, skani requires both thresholds)")
    parser.add_argument("--mag-min-ani", type=float, help="Minimum skani ANI, percent")
    parser.add_argument("--mag-min-af", type=float, help="Minimum aligned fraction on each side, percent")


def validate_backend(backend, min_ani, min_af, mode="homology"):
    if backend == "tetra" and min_ani is None and min_af is None:
        return
    if (backend != "skani" or mode != "homology" or
            any(x is None or not 0 < float(x) <= 100 for x in (min_ani, min_af))):
        raise ValueError("Use --mag-homology skani with homology and both --mag-min-ani "
                         "and --mag-min-af in (0, 100] percent")


def decide(hits, min_ani, min_af):
    """Hits map catalog IDs to (ANI, query AF, reference AF) percentages."""
    eligible = {key: v for key, v in hits.items() if v[0] >= min_ani and min(v[1:]) >= min_af}
    best = max((eligible or hits).values(), default=None)
    if not eligible:
        return ("insufficient_coverage" if best and best[0] >= min_ani else "novel"), ""
    winners = [k for k, v in eligible.items() if v[0] == best[0]]
    return ("matched", winners[0]) if len(winners) == 1 else ("ambiguous", "")


def _dist(binary, query, references, threads):
    with TemporaryDirectory() as tmp:
        paths = Path(tmp) / "refs"
        paths.write_text("".join(f"{p}\n" for p in dict.fromkeys([query, *references.values()])))
        text = subprocess.check_output([binary, "dist", "-t", str(threads), "--min-af", "0",
                                        "-q", str(query), "--rl", str(paths)], text=True)
    table = csv.DictReader(text.splitlines(), delimiter="\t")
    fields = ("ANI", "Align_fraction_query", "Align_fraction_ref")
    if not {"Query_file", "Ref_file", *fields}.issubset(table.fieldnames or ()):
        raise ValueError("Invalid skani output header")
    scores = {}
    allowed = {query, *references.values()}
    for row in table:
        ref = Path(row["Ref_file"])
        values = tuple(float(row[k]) for k in fields)
        if (Path(row["Query_file"]) != query or ref not in allowed or ref in scores
                or not all(math.isfinite(x) and 0 <= x <= 100 for x in values)):
            raise ValueError("Invalid skani result")
        scores[ref] = values
    return scores.get(query), {k: scores[p] for k, p in references.items() if p in scores}


def assign_ani(records, catalog, references, min_ani, min_af, threads):
    from samovar.MAG.homology import _next_ids

    validate_backend("skani", min_ani, min_af)
    binary = resolve_executable("skani", tool_key="skani")
    if subprocess.check_output([binary, "--version"], text=True).strip() != VERSION:
        raise ValueError(f"MAG matching requires {VERSION}")
    if len(references) != len(catalog) or any(not p.is_file() for p in references.values()):
        raise ValueError("Missing or duplicate MAG catalog representatives")
    fresh = iter(_next_ids(list(references), len(records)))
    rows = []
    for record in records:
        self_hit, hits = _dist(binary, record["path"], references, threads)
        status, ref = decide(hits, min_ani, min_af)
        if not self_hit or self_hit[0] < min_ani or min(self_hit[1:]) < min_af:
            status, ref = "unsupported", ""
        key = ref
        if status == "novel":
            key = next(fresh)
            catalog.append(dict(mag_id=key, n=record["n"], counts=record["counts"], source=record["name"]))
            references[key] = record["path"]
        rows.append(dict(query=record["name"], path=record["path"], mag_id=key, reference=ref,
                         rms_z=None, match=int(bool(ref)), status=status, hits=hits,
                         min_ani=min_ani, min_af=min_af))
    return rows


def write_evidence(rows, dest):
    with Path(dest).open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["query", "mag_id", "decision", "method", "min_ani", "min_af",
                         "candidate", "ani", "af_query", "af_reference"])
        for row in rows:
            for candidate, scores in sorted(row["hits"].items()) or [("", ("", "", ""))]:
                writer.writerow([row["query"], row["mag_id"], row["status"], VERSION,
                                 row["min_ani"], row["min_af"], candidate, *scores])
