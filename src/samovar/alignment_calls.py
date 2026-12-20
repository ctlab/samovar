"""Per-fragment best reported alignment for the btbin and blastbin adapters."""
import argparse
import csv
import math
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from samovar.paths import command_argv, resolve_executable
from samovar.seqio import fastq_record_id, iter_fastq_records


def read_taxids(path):
    mapping = {}
    with path.open(newline="") as stream:
        for ref, taxid in csv.reader(stream, delimiter="\t"):
            if not ref or ref in mapping or not taxid.isascii() or not taxid.isdigit() or taxid.startswith("0"):
                raise ValueError(f"Invalid or duplicate reference mapping: {ref}")
            mapping[ref] = taxid
    if not mapping:
        raise ValueError("Empty taxids.tsv")
    return mapping


def best_hits(lines, mapping, count, sam):
    """Return one call per input position. None denotes a cross-taxon tie."""
    best = {}
    for line in lines:
        if sam and line.startswith("@"):
            continue
        fields = line.rstrip("\n").split("\t")
        if sam:
            if int(fields[1]) & 4:
                continue
            query, ref = fields[0], fields[2]
            tags = [v[5:] for v in fields[11:] if v.startswith("AS:i:")]
            if len(tags) != 1:
                raise ValueError("Expected one native SAM alignment score")
            score = tags[0]
        else:
            query, ref, score = fields
        if ref not in mapping:
            raise ValueError(f"Unknown reference {ref}")
        i = int(query[1:])
        if query != f"q{i}" or not 0 <= i < count or not math.isfinite(float(score)):
            raise ValueError("Invalid alignment query or score")
        previous = best.get(i)
        if previous is None or float(score) > float(previous[1]):
            best[i] = (mapping[ref], score)
        elif float(score) == float(previous[1]) and previous[0] != mapping[ref]:
            best[i] = (None, score)
    return best


def combine(mates):
    hits = [h for h in mates if h is not None]
    labels = {h[0] for h in hits}
    if len(labels) != 1 or None in labels:
        return "0", ""
    # No native joint confidence is available for two independent alignments.
    return hits[0][0], hits[0][1] if len(hits) == 1 else ""


def align(tool, files, db, output, threads):
    mapping = read_taxids(db / "taxids.tsv")
    sam = tool == "btbin"
    name = "bowtie2" if sam else "blastn"
    command = command_argv(resolve_executable(name, tool_key=name))
    names = []
    calls = []
    with TemporaryDirectory(dir=output.parent) as tmp:
        query, raw = Path(tmp) / "reads.fa", Path(tmp) / "alignments"
        for mate, fq in enumerate(files):
            ids = []
            with query.open("w") as stream:
                for i, (header, seq, _, _) in enumerate(iter_fastq_records(fq)):
                    ids.append(fastq_record_id(header))
                    stream.write(f">q{i}\n{seq.strip()}\n")
            if len(set(ids)) != len(ids) or (mate and names != ids):
                raise ValueError("Duplicate or mismatched fragment IDs")
            names = ids
            if not ids:
                calls.append({})
                continue
            if sam:
                flags = ["-x", str(db / "index"), "-p", str(threads), "-a", "--no-unal",
                         "-f", "-U", str(query), "-S", str(raw)]
            else:
                flags = ["-db", str(db / "index"), "-num_threads", str(threads),
                         "-query", str(query), "-out", str(raw), "-outfmt", "6 qseqid sseqid bitscore",
                         "-max_target_seqs", str(max(500, len(mapping)))]
            raw.unlink(missing_ok=True)
            subprocess.run(command + flags, check=True)
            with raw.open() as stream:
                calls.append(best_hits(stream, mapping, len(ids), sam))
        staged = Path(tmp) / "calls"
        with staged.open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["seq", "taxID", "taxID_confidence"])
            for i, read in enumerate(names):
                writer.writerow([read, *combine([result.get(i) for result in calls])])
        staged.replace(output)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tool", choices=["btbin", "blastbin"])
    p.add_argument("-i", required=True)
    p.add_argument("-I", default="")
    p.add_argument("-d", type=Path, required=True)
    p.add_argument("-o", type=Path, required=True)
    p.add_argument("-t", type=int, required=True)
    args = p.parse_args(argv)
    if args.t < 1:
        p.error("Positive thread count required")
    align(args.tool, [args.i] + ([args.I] if args.I else []), args.d, args.o, args.t)


if __name__ == "__main__":
    main()
