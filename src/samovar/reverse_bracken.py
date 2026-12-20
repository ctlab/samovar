"""Experimental plug-in Bayesian species calls from one Kraken 2 / Bracken DB."""
import argparse
import csv
from fractions import Fraction
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from samovar.paths import command_argv, resolve_executable
from samovar.profiles import run_bracken
from samovar.seqio import fastq_record_id, iter_fastq_records


def species_counts(path):
    counts = {}
    with path.open(newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        if not {"taxonomy_id", "taxonomy_lvl", "new_est_reads"} <= set(table.fieldnames or []):
            raise ValueError("Missing Bracken species fields")
        for row in table:
            label = row["taxonomy_id"]
            count = int(row["new_est_reads"])
            if (not label.isdigit() or int(label) <= 0 or label in counts or
                    row["taxonomy_lvl"] != "S" or count < 0):
                raise ValueError(f"Bad Bracken estimate for species {label}")
            counts[label] = count
    return counts


def posterior(weights):
    """Exact MAP comparisons, including ties. No uniform fill for absent evidence."""
    total = sum(weights.values())
    if not total:
        return "0", ""
    peak = max(weights.values())
    winners = [label for label, weight in weights.items() if weight == peak]
    if len(winners) != 1:
        return "0", ""
    return winners[0], float(peak / total)


def reference_species(db):
    """Refuse strain-level indexes. The posterior has one prior per species."""
    with (db / "seqid2taxid.map").open() as stream:
        refs = {line.rstrip().split("\t")[1] for line in stream if line.strip()}
    missing = refs.copy()
    with (db / "taxonomy/nodes.dmp").open() as stream:
        for line in stream:
            label, _, rank, *_ = line.split("|", 3)
            if rank.strip() == "species":
                missing.discard(label.strip())
    if not refs or missing:
        raise ValueError("Requires species-level database references and matching taxonomy")
    return refs


def reverse_table(distribution, active, counts, refs):
    """P(z | y) proportional to estimated abundance times fraction mapped to y."""
    result = {}
    found = set()
    seen = set()
    with distribution.open() as stream:
        if not next(stream, "").startswith("mapped_taxid\t"):
            raise ValueError("Missing Bracken distribution header")
        for line in stream:
            observed, terms = line.rstrip("\n").split("\t")
            if not observed.isdigit() or observed in seen:
                raise ValueError(f"Invalid or repeated Kraken label {observed}")
            seen.add(observed)
            weights = {}
            for entry in terms.split():
                species, hits, windows = entry.split(":")
                hits, windows = int(hits), int(windows)
                if windows <= 0 or not 0 <= hits <= windows or species in weights:
                    raise ValueError("Expected distinct species and valid window counts")
                if species not in refs:
                    raise ValueError(f"Unknown distribution reference {species}")
                if hits and observed != "0":
                    found.add(species)
                weights[species] = counts.get(species, 0) * Fraction(hits, windows)
            if observed in active and observed != "0":
                result[observed] = posterior(weights)
    unsupported = {s for s, n in counts.items() if n and s not in found}
    if unsupported:
        raise ValueError("Requires a distribution indexed at species level for all estimated species")
    return result


def inputs(file):
    seen = set()
    length = None
    for header, sequence, *_ in iter_fastq_records(file):
        name = fastq_record_id(header)
        if not name or name in seen:
            raise ValueError("Missing or duplicate FASTQ fragment")
        seen.add(name)
        if length is None:
            length = len(sequence.strip())
        if not length or len(sequence.strip()) != length:
            raise ValueError("Use a single positive read length per sample")
    if not seen:
        raise ValueError("No reads for Bracken")
    return seen, length


def kraken_rows(path):
    with path.open() as stream:
        for line in stream:
            status, name, label, _, _ = line.rstrip("\n").split("\t", 4)
            if status not in {"C", "U"} or not label.isdigit() or (status == "U") != (label == "0"):
                raise ValueError("Malformed Kraken call")
            yield fastq_record_id(name), label


def classify(reads, db, out, threads, minimum):
    ids, length = inputs(reads)
    refs = reference_species(db)
    distribution = db / f"database{length}mers.kmer_distrib"
    if not distribution.is_file():
        raise FileNotFoundError(distribution)
    with TemporaryDirectory(dir=out.parent) as tmp:
        tmp = Path(tmp)
        raw, report, estimates = tmp / "kraken.tsv", tmp / "kraken.report", tmp / "bracken.tsv"
        command = command_argv(resolve_executable("kraken2", tool_key="kraken2"))
        subprocess.run([*command, "--db", str(db), "--threads", str(threads),
                        "--report", str(report), "--output", str(raw),
                        reads], check=True)
        active = set()
        for name, label in kraken_rows(raw):
            if name not in ids:
                raise ValueError("Unknown or duplicate Kraken fragment")
            ids.remove(name)
            active.add(label)
        if ids:
            raise ValueError("Missing Kraken fragments")
        run_bracken(report, db, estimates, length, minimum)
        mapping = reverse_table(distribution, active, species_counts(estimates), refs)
        audit = tmp / "posterior.tsv"
        with audit.open("w") as stream:
            print("kraken", "species", "posterior_max", sep="\t", file=stream)
            for label in sorted(active):
                print(label, *mapping.get(label, ("0", "")), sep="\t", file=stream)
        table = tmp / "calls"
        with table.open("w") as stream:
            print("seq", "taxID_kraken", "taxID_bracken", sep="\t", file=stream)
            for name, label in kraken_rows(raw):
                print(name, label, mapping.get(label, ("0", ""))[0], sep="\t", file=stream)
        for file in (raw, report, estimates, audit):
            file.replace(out.with_name(out.name + "." + file.name))
        table.replace(out)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i", required=True)
    p.add_argument("-I", default="")
    p.add_argument("-d", type=Path, required=True)
    p.add_argument("-o", type=Path, required=True)
    p.add_argument("-t", type=int, default=1)
    p.add_argument("--minimum", type=int, default=1, help="Positive Bracken species threshold")
    a = p.parse_args(argv)
    if a.minimum < 1 or a.t < 1:
        p.error("Positive thread count and Bracken minimum required")
    if a.I:
        p.error("Single-end only: no paired Kraken likelihood in this distribution")
    classify(a.i, a.d, a.o, a.t, a.minimum)


if __name__ == "__main__":
    main()
