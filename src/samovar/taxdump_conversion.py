"""Explicit NCBI release reconciliation for per-read SAMOVAR tables."""
import csv
import hashlib
import json
import os
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from samovar.annotation_columns import tax_annotator_columns
from samovar.taxdump import find_dmp, taxdump_version_label
from samovar.taxonomy import TAXID_UNCLASSIFIED, classify_taxid_token


def _records(path, digest):
    with path.open("rb") as stream:
        for line in stream:
            digest.update(line)
            yield [v.strip().decode("ascii") for v in line.split(b"|", 3)[:3]]


def _snapshot(directory, wanted, *, target=False):
    """Fingerprint exactly the files read. Keep only the relevant node ranks."""
    nodes = find_dmp("nodes.dmp", directory)
    if nodes is None:
        raise ValueError(f"No nodes.dmp under {directory}")
    digest = hashlib.sha256()
    merged = {}
    deleted = set()
    if target:
        for name in ("merged.dmp", "delnodes.dmp"):
            path = nodes.parent / name
            digest.update(name.encode())
            if not path.is_file():
                raise ValueError(f"Missing target history: {path}")
            for parts in _records(path, digest):
                old = parts[0]
                if not old.isdigit() or int(old) == 0:
                    raise ValueError(f"Invalid taxid in {name}")
                if name == "delnodes.dmp":
                    deleted.add(old)
                elif len(parts) < 2 or not parts[1].isdigit() or old in merged:
                    raise ValueError(f"Invalid merge in {name}: {old}")
                else:
                    merged[old] = parts[1]
    needed = wanted | set(merged.values())
    ranks = {}
    if target:
        digest.update(b"nodes.dmp")
    with nodes.open("rb") as stream:
        for line in stream:
            digest.update(line)
            token, _, rest = line.partition(b"|")
            taxid = token.strip().decode("ascii")
            if taxid in needed or taxid == "1":
                fields = rest.split(b"|", 2)
                if len(fields) < 2 or taxid in ranks or not fields[1].strip():
                    raise ValueError(f"Invalid node {taxid} in {nodes}")
                ranks[taxid] = fields[1].strip().decode("ascii")
    if "1" not in ranks:
        raise ValueError(f"Missing NCBI root in {nodes}")
    return taxdump_version_label(directory), digest.hexdigest(), ranks, merged, deleted


def _resolve(old, source, target):
    _, _, ranks, merged, deleted = target
    if old not in source[2]:
        return "", "unknown_source"
    taxid = old
    seen = set()
    while taxid in merged:
        if taxid in seen or taxid in deleted or taxid in ranks:
            return "", "conflicting_history"
        seen.add(taxid)
        taxid = merged[taxid]
    if taxid in deleted:
        return "", "deleted"
    if taxid not in ranks:
        return "", "unknown_target"
    return taxid, "merged" if seen else "same"


def _token(cell):
    value = cell.strip()
    if classify_taxid_token(value, ncbi_ids=()) == TAXID_UNCLASSIFIED:
        return ""
    if value.endswith(".0"):
        value = value[:-2]
    if not value.isascii() or not value.isdecimal() or value.startswith("0"):
        raise ValueError(f"Expected a positive NCBI taxid or an unclassified call: {cell!r}")
    return value


def _history(path, origins, dst, wanted):
    """The supplied forward crosswalk attests identity, including unchanged IDs."""
    with Path(path).open("rb") as stream:
        raw = stream.read()
    data = json.loads(raw)
    if (not isinstance(data, dict) or data.get("schema") != "ncbi-forward-v1"
            or data.get("target_sha256") != dst[1]
            or not isinstance(data.get("evidence"), str) or not data["evidence"].strip()
            or not isinstance(data.get("sources"), dict)):
        raise ValueError("Invalid history or target fingerprint mismatch")
    for snapshot in origins.values():
        approved = data["sources"].get(snapshot[1])
        if not isinstance(approved, dict):
            raise ValueError("Missing or changed source snapshot")
        for taxid in wanted.intersection(approved):
            if not isinstance(approved[taxid], str):
                raise ValueError("Use string taxids in history")
    return data["sources"], hashlib.sha256(raw).hexdigest(), data["evidence"]


def migrate_annotation(source, dest, bindings, target, history):
    """Resolve each observed column/id once. Reject unresolved calls without writing a CAT."""
    src, out = Path(source), Path(dest)
    audit = out.with_name(out.name + ".taxdump.tsv")
    if not src.is_file() or out.suffix.lower() not in {".csv", ".tsv"}:
        raise ValueError("Provide one input CAT and a new .csv or .tsv output")
    if any(p.exists() or p.is_symlink() for p in (out, audit)):
        raise ValueError("Use a fresh destination for the CAT and its taxdump report")
    sources = {}
    for binding in bindings:
        col, _, root = binding.partition("=")
        if not col or not root or col in sources:
            raise ValueError("Specify --source-taxdump COLUMN=DIR once per taxonomic prediction")
        sources[col] = Path(root).expanduser().resolve()
    counts = {col: Counter() for col in sources}
    with src.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.reader(stream, delimiter="\t" if src.suffix.lower() == ".tsv" else ",", strict=True)
        header = next(reader, [])
        if (len(set(header)) != len(header) or "seq" not in header
                or set(tax_annotator_columns(header)) != set(sources)):
            raise ValueError("A unique seq column and bindings for every taxonomic output are required")
        indices = {col: header.index(col) for col in sources}
        start = os.fstat(stream.fileno())
        for row in reader:
            if len(row) != len(header):
                raise ValueError(f"Invalid CAT row at line {reader.line_num}")
            for col, index in indices.items():
                counts[col][_token(row[index])] += 1
        wanted = set().union(*counts.values()) - {""}
        snapshots = {root: _snapshot(root, wanted) for root in set(sources.values())}
        dst = _snapshot(Path(target).expanduser(), wanted, target=True)
        approved, pin, evidence = _history(history, snapshots, dst, wanted)
        mapping = {}
        rejected = total = 0
        out.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=out.parent) as tmp:
            report = Path(tmp) / "mapping.tsv"
            with report.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(["column", "source_version", "source_sha256", "target_version",
                                 "target_sha256", "old_taxid", "new_taxid", "method",
                                 "old_rank", "new_rank", "calls", "schema", "history_sha256",
                                 "evidence", "scope"])
                for col, root in sources.items():
                    origin = snapshots[root]
                    for old, n in sorted(counts[col].items()) or [("", 0)]:
                        new, method = _resolve(old, origin, dst) if old else ("", "unclassified")
                        if not n:
                            method = "empty"
                        if new and approved[origin[1]].get(old) != new:
                            new, method = "", "unverified_history"
                        if old:
                            total += n
                            if not new:
                                rejected += n
                        writer.writerow([col, *origin[:2], *dst[:2], old, new, method,
                                         origin[2].get(old, ""), dst[2].get(new, ""), n,
                                         "ncbi-forward-v1", pin, evidence, "predictions_only_truth_unverified"])
                        mapping[col, old] = new
            if rejected:
                os.link(report, audit)
                raise ValueError(f"Unresolved classified calls: {rejected}/{total}. See {audit}")
            stream.seek(0)
            next(reader)
            staged = Path(tmp) / "converted"
            with staged.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle, delimiter="\t" if out.suffix.lower() == ".tsv" else ",",
                                    lineterminator="\n")
                writer.writerow(header)
                for row in reader:
                    for col, index in indices.items():
                        token = _token(row[index])
                        if token:
                            row[index] = mapping[col, token]
                    writer.writerow(row)
            end = os.fstat(stream.fileno())
            if (start.st_mtime_ns, start.st_size) != (end.st_mtime_ns, end.st_size):
                raise ValueError("Source CAT changed during migration")
            os.link(report, audit)
            try:
                os.link(staged, out)
            except OSError:
                audit.unlink()
                raise
    return out
