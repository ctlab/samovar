"""Profile boundaries of existing combine, abundance, scoring and export stages.

Stage scheduling/checkpoints remain in PipelineConfig and Snakemake. These
functions only load/materialize the independent sample-level representation.
"""
from __future__ import annotations

import json
from contextlib import closing, contextmanager
from pathlib import Path

import pandas as pd

from samovar.ground_truth import truth_lookup as _truth_lookup

from samovar.abundance import n_sample_columns
from samovar.profiles import (at_rank, change_basis, load_profile, metadata, read_counts,
                              read_profiles, reference_lengths, retain_pinned_genome_rows, write_profiles)


def collect(root, stage, config):
    root = Path(root)
    if stage == "initial":
        from samovar.exec_control import missing_profiler_reports

        missing = missing_profiler_reports(root)
        if missing:
            raise ValueError(
                "Missing profiler output, so the sample would be dropped from "
                "the combined profile: " + ", ".join(missing)
            )
    grouped, metas = {}, {}
    sources = [(p, {}) for p in sorted((root / f"{stage}_reports").glob("*.profile.csv"))]
    if stage == "initial":
        sources += [(Path(info["path"]), {**info, "identity": name})
                    for name, info in (config.get("profile_inputs") or {}).items()]
    for path, options in sources:
        table, meta = load_profile(path, options)
        name = meta.get("identity")
        if not name:
            raise ValueError(f"Profile lacks an explicit identity: {path}")
        if name in grouped:
            previous = metas[name]
            for key in ("unit", "basis", "kind", "taxonomy", "rank", "normalization", "database"):
                if previous.get(key) != meta.get(key):
                    raise ValueError(f"Inconsistent {key} for profile {name}")
            overlap = set(n_sample_columns(table)) & set(n_sample_columns(grouped[name]))
            if overlap:
                raise ValueError(f"Duplicate samples for profile {name}: {overlap}")
            grouped[name] = grouped[name].merge(table, on="taxid", how="outer").fillna(0)
        else:
            grouped[name], metas[name] = table, meta
        metas[name].setdefault("unassigned_by_sample", {}).update(meta.get("unassigned_by_sample", {}))
    if grouped:
        write_profiles(root / f"{stage}_profiles", grouped, metas)
    return grouped, metas


def stage_annotation(root, stage):
    from samovar.parse_annotators import Annotation
    root = Path(root)
    from samovar.abundance_correctors import _load_export_abundance
    source = root / f"{stage}_annotations"
    obj = _load_export_abundance(source)
    return obj if obj is not None else Annotation.from_annotation_dir(source)


def _drop_reprofiled_suffix(table, meta):
    """``A_reprofiled.csv`` is sample A, the same id as the initial reads."""
    rename = {
        col: col[: -len("_reprofiled")]
        for col in n_sample_columns(table)
        if str(col).endswith("_reprofiled")
    }
    if not rename:
        return table, meta
    table = table.rename(columns=rename)
    raw = dict((meta or {}).get("unassigned_by_sample") or {})
    if not raw:
        return table, meta
    meta = dict(meta)
    meta["unassigned_by_sample"] = {
        (key[: -len("_reprofiled")] if str(key).endswith("_reprofiled") else key): value
        for key, value in raw.items()
    }
    return table, meta


def stage_tables(root, stage):
    ann = stage_annotation(root, stage)
    tables = ann.to_abundance()
    meta = dict(ann.profile_metadata)
    for name in tables:
        meta.setdefault(name, metadata({"rank": "taxid", "normalization": "all"}))
        if stage == "reprofiled":
            tables[name], meta[name] = _drop_reprofiled_suffix(tables[name], meta[name])
    return tables, meta


def _counts_table(columns):
    return (
        pd.DataFrame({
            name: pd.Series(dict(counts), dtype=float)
            for name, counts in columns.items()
        })
        .fillna(0)
        .rename_axis("taxid")
        .reset_index()
    )


def _read_folder(root, stage):
    """Reads that were sent to classifiers: trimmed folder when QC wrote one."""
    root = Path(root)
    trimmed = root / ("initial_trimmed" if stage == "initial" else "regenerated_trimmed")
    if trimmed.exists():
        return trimmed
    return root / ("initial" if stage == "initial" else "regenerated")


def empty_read_samples(root, stage):
    """FASTQ samples with no records. A missing per-read column is an empty profile."""
    from samovar.seqio import fastq_has_reads

    present = {}
    for sample, path in _sample_reads(root, stage):
        present[sample] = present.get(sample, False) or (path is not None and fastq_has_reads(path))
    return [sample for sample, has_reads in present.items() if not has_reads]


def _fill_empty_read_samples(table, samples):
    missing = [f"N_{sample}" for sample in samples if f"N_{sample}" not in map(str, table.columns)]
    if not missing:
        return table
    table = table.copy()
    for col in missing:
        table[col] = 0.0
    return table


@contextmanager
def _fragment_check(root, stage, libraries):
    """Match post-QC fragments once, without retaining a large CAT in RAM."""
    import csv
    import re
    import sqlite3
    from samovar.annotation_io import annotation_csv_paths
    from samovar.seqio import fastq_record_id

    paths = (annotation_csv_paths(root / "regenerated_annotations", prefer_combined=True)
             if stage == "regenerated" and libraries else [])
    if not paths:
        yield None
        return

    # A caller may omit the terminal truth tag. A CAT that retained it must
    # match the full token. Never collapse arbitrary prefixes or libraries.
    tag = re.compile(r"\|taxid[:|][0-9]+\|?$", re.IGNORECASE)
    with closing(sqlite3.connect("")) as db:
        db.execute("CREATE TABLE expected(sample, library, token, seen INTEGER DEFAULT 0 CHECK(seen <= 1), "
                   "PRIMARY KEY(sample, library, token)) WITHOUT ROWID")
        for path in paths:
            with path.open(newline="", encoding="utf-8") as handle:
                for row in csv.DictReader(handle):
                    sample = row.get("sample", path.name.split(".")[0])
                    token = fastq_record_id(row.get("read_id") or row.get("seq"))
                    try:
                        db.execute("INSERT INTO expected(sample, library, token) VALUES (?,?,?)",
                                   (sample, row.get("library_id", ""), token))
                    except sqlite3.IntegrityError:
                        raise ValueError(f"Duplicate regenerated CAT fragment in {sample}: {token}") from None

        def consume(sample, library, header):
            token = fastq_record_id(header)
            try:
                matched = db.execute(
                    "UPDATE expected SET seen=seen+1 WHERE sample=? AND library=? AND token IN (?,?)",
                    (sample, library, token, tag.sub("", token)),
                )
            except sqlite3.IntegrityError:
                raise ValueError(f"Duplicate regenerated FASTQ fragment in {sample}: {token}") from None
            if matched.rowcount != 1:
                raise ValueError(f"Unexpected or ambiguous regenerated FASTQ fragment in {sample}: {token}")

        yield consume
        if db.execute("SELECT 1 FROM expected WHERE seen=0 LIMIT 1").fetchone():
            raise ValueError("Regenerated FASTQ is missing CAT fragments")


def truth_from_reads(root, stage):
    """Aggregate actual simulator truth, not the requested pre-simulation mass."""
    from collections import Counter
    from samovar.parse_annotators import extract_true_taxid
    from samovar.seqio import iter_fastq_records

    columns = {}
    libraries = _read_libraries(root, stage)
    with _fragment_check(Path(root), stage, libraries) as check:
        for sample, library, path in libraries:
            counts = columns.setdefault("N_" + sample, Counter())
            for header, *_ in iter_fastq_records(path):
                if check:
                    check(sample, library, header)
                tax = extract_true_taxid(header)
                if not tax or not tax.strip("0"):
                    if stage == "initial":
                        return None  # real reads do not imply an empty gold standard
                    raise ValueError(f"Regenerated read has missing taxid truth: {header.strip()}")
                counts[tax] += 1
    if not columns:
        return None
    table = _counts_table(columns)
    return table, metadata({
        "rank": "taxid",
        "normalization": "all",
        "source": "genome-based read headers",
        "ground_truth": "reads",
    })


def _truth_from_true_column(root, stage):
    from samovar.abundance_correctors import _load_export_abundance

    ann = _load_export_abundance(Path(root) / f"{stage}_annotations", truth=True)
    if ann is None:
        return None
    table = ann.to_abundance().get('truth')
    if table is None:
        return None
    # Zero is missing regenerated truth, not a reference taxon. As with blank
    # labels, try the complete read source instead of combining partial sources.
    if stage == "regenerated" and table["taxid"].astype(str).str.fullmatch("0+").any():
        return None
    return table, metadata({
        "rank": "taxid",
        "normalization": "all",
        "source": "per-read true column",
        "ground_truth": "per-read",
    })


def _read_folder(root, stage):
    root = Path(root)
    folder = root / ("initial_trimmed" if stage == "initial" else "regenerated_trimmed")
    if not folder.is_dir():
        folder = root / ("initial" if stage == "initial" else "regenerated")
    return folder


def _sample_reads(root, stage):
    return [(sample, path) for sample, _, path in _read_libraries(root, stage)]


def _read_libraries(root, stage):
    """Biological samples and their working R1/SE libraries, counted once."""
    from samovar.seqio import annotation_pool_rows, list_fastq_samples, find_fastq_mate

    folder = _read_folder(root, stage)
    config_path = Path(root) / ".log" / "configs" / ("config_init.yaml" if stage == "initial" else "config_reannotate.yaml")
    if config_path.is_file():
        import yaml

        config = yaml.safe_load(config_path.read_text()) or {}
        if config.get("routing") or (config.get('manifest_annotations') and Path(config.get('reads_manifest') or '').is_file()):
            run = next((run for run in config.get("run_config", []) if run.get("output_level", "read") == "read"), None)
            if run is None:
                run = {'run_name': 'read_truth', 'type': 'read_truth'}
            if run:
                groups = annotation_pool_rows(config, run)
                return [(row["sample_id"], row["library_id"], Path(row["path"])) for group in groups for row in group if row["mate"] == "R1"]
    return [(sample, "", find_fastq_mate(folder, sample)) for sample in list_fastq_samples(folder)]


def profile_from_truth_table(root, table_path, stage="initial"):
    """Count a seq→taxid table onto FASTQ samples. None when no FASTQ is present."""
    from collections import Counter

    from samovar.ground_truth import iter_truth_pairs
    from samovar.seqio import fastq_record_id, iter_fastq_records

    path = Path(table_path)
    pairs = [(seq, tax) for seq, tax in iter_truth_pairs(path) if tax and tax != "0"]
    if not pairs:
        raise ValueError(f"{path} is not a seq→taxid ground-truth table")
    lookup = _truth_lookup(pairs)
    folder = _read_folder(root, stage)
    samples = _sample_reads(root, stage)
    if not samples:
        return None
    columns = {}
    matched = 0
    missing = 0
    for sample, reads in samples:
        counts = columns.setdefault("N_" + sample, Counter())
        for header, _seq, _plus, _qual in iter_fastq_records(reads):
            tax = lookup(fastq_record_id(header))
            if not tax:
                missing += 1
                continue
            counts[tax] += 1
            matched += 1
    if matched == 0:
        raise ValueError(f"No read ids under {folder} match the seq→taxid table {path}")
    if missing:
        raise ValueError(f"{missing} reads under {folder} lack truth in {path}; refusing a partial profile gold standard")
    return _counts_table(columns), metadata({
        "rank": "taxid",
        "normalization": "all",
        "source": "per-read seq→taxid table",
        "ground_truth": "per-read-table",
    })


def ground_truths(root, stage, config):
    """Every supplied ground truth, with genome-based reads first."""
    read_stage = "initial" if stage == "reprofiled" else stage
    if stage == "regenerated":
        aggregated = _truth_from_true_column(root, "regenerated")
        if aggregated:
            found = [("per-read", *aggregated)]
        else:
            headers = truth_from_reads(root, "regenerated")
            found = [("reads", *headers)] if headers else []
        if not found:
            raise ValueError("Regenerated samples have no realized read-level ground truth")
        return found
    found = []
    headers = truth_from_reads(root, read_stage)
    if headers:
        table, meta = headers
        found.append(("reads", table, {**meta, "ground_truth": "reads"}))
    table_path = str(
        config.get("initial_ground_truth_table") or config.get("truth_table") or ""
    ).strip()
    if table_path and read_stage == "initial":
        mapped = profile_from_truth_table(root, table_path, "initial")
        if mapped:
            found.append(("per-read-table", *mapped))
    if stage in {"initial", "reprofiled"} and config.get("profile_truth"):
        desc = config["profile_truth"]
        table, meta = load_profile(desc["path"], desc)
        found.append(("profile_truth", table, {
            **meta,
            "ground_truth": "profile_truth",
            "source": meta.get("source") or "profile_truth",
        }))
    if not found:
        aggregated = _truth_from_true_column(root, read_stage)
        if aggregated:
            found.append(("per-read", *aggregated))
    return found


def ground_truth(root, stage, config):
    """Primary ground truth. Genome-based reads come before supplied alternatives."""
    found = ground_truths(root, stage, config)
    if not found:
        return None
    return found[0][1], found[0][2]


def requested_truth(root, sample_columns):
    """Resolve generated FASTQ names to their source abundance table and sample."""
    from samovar.abundance import load_abundance_dir

    tables = load_abundance_dir(Path(root) / "regenerated" / ".regenerated_abundance")
    matches = {}
    for name, table in tables.items():
        for column in n_sample_columns(table):
            generated = f"{column}_{name}"
            if generated not in sample_columns:
                continue
            if generated in matches:
                raise ValueError(f"Ambiguous requested profile for {generated}")
            matches[generated] = table.set_index("taxid")[column]
    if not matches:
        return None
    result = pd.DataFrame(matches).fillna(0).rename_axis("taxid").reset_index()
    return result, metadata({"rank": "taxid", "normalization": "all",
                             "source": "pre-simulation abundance", "ground_truth": "requested"})


def align_truth(pred, pm, truth, tm, root, config):
    if pm["taxonomy"] != tm["taxonomy"]:
        raise ValueError(f"Incompatible profile taxonomy: {pm['taxonomy']} vs {tm['taxonomy']}; supply an explicit taxonomy mapping")
    taxdump = config.get("taxdump") or None
    # Two taxid profiles compare the stored ids, including false taxids.
    # A taxid profile against a named rank still rolls up when a taxdump exists.
    if pm["rank"] == "taxid" and tm["rank"] == "taxid":
        rank = "taxid"
    else:
        rank = pm["rank"] if pm["rank"] != "taxid" else "species"
    pred, pm = at_rank(pred, pm, rank, taxdump)
    truth, tm = at_rank(truth, tm, rank, taxdump)
    if tm["kind"] != "presence" and pm["normalization"] == "classified" and tm["normalization"] == "all":
        from samovar.profiles import fractions
        truth = fractions(truth, tm).query("taxid != '0'").copy()
        cols = n_sample_columns(truth)
        truth[cols] = truth[cols].div(truth[cols].sum().replace(0, float("nan"))).fillna(0)
        tm = {**tm, "unit": "fraction", "normalization": "classified", "normalization_conversion": "all to classified"}
    if tm["kind"] != "presence" and tm["basis"] != pm["basis"]:
        tids = set(truth.loc[truth[n_sample_columns(truth)].sum(axis=1) > 0, "taxid"].astype(str)) - {"0"}
        from samovar.profiles import pinned_reference_taxids

        from samovar.genome_cache import run_genome_view

        view = run_genome_view(root)
        pinned = pinned_reference_taxids(config, view)
        wanted = {tax for tax in tids if str(tax).split(".")[0] in pinned}
        lengths = reference_lengths(wanted, view, config) if wanted else {}
        truth, tm = change_basis(truth[truth.taxid != "0"], tm, pm["basis"], lengths, require_all=False)
    return pred, pm, truth, tm


def score(root, stage, config):
    """Write separate profile metrics and MultiQC, leaving per-read scores alone."""
    root = Path(root)
    config = {**config.get("profile_settings", {}), **config}
    native, native_meta = read_profiles(root / f"{stage}_profiles")
    tables, metas = stage_tables(root, stage)
    read_stage = "initial" if stage == "reprofiled" else stage
    empty = empty_read_samples(root, read_stage)
    for name in tables:
        tables[name] = _fill_empty_read_samples(tables[name], empty)
    for name, table in native.items():
        if name not in tables:
            tables[name] = table
            metas[name] = native_meta[name]
    gts = ground_truths(root, stage, config)
    if not tables or (not gts and not (native or config.get("profile_truth"))):
        from samovar.score_views import invalidate_scores

        invalidate_scores(root / f'{stage}_annotations_plots', config.get('viz', {}).get('style'),
                    'profile_quality_scores')
        return False
    from samovar.scores import profile_scores
    from samovar.stage_report import annotator_display_name, read_annotator_labels, run_config_near

    labels = read_annotator_labels(config.get("run_config") or run_config_near(root))

    def _shown(name: str) -> str:
        return annotator_display_name(name, labels)

    rows = []
    if not gts:
        for name in tables:
            rows.append(pd.DataFrame([dict(
                annotator=_shown(name), reason="no profile gold standard available", scorer="profile_scores",
            )]))
    for gt_name, truth, tm in gts:
        for name, table in tables.items():
            profile_columns = set(n_sample_columns(table))
            truth_columns = set(n_sample_columns(truth))
            if truth_columns - profile_columns:
                raise ValueError("Profile and gold standard sample identities differ: "
                                 f"missing predictions for {sorted(truth_columns - profile_columns)}")
            shared = sorted(profile_columns & truth_columns)
            for col in sorted(profile_columns - truth_columns):
                info = metas[name]
                rows.append(pd.DataFrame([dict(annotator=_shown(name), sample=col[2:],
                    ground_truth=gt_name, truth_source=tm.get("source", gt_name),
                    scorer="profile_scores", schema="profile-v2",
                    **{key: info.get(key, "") for key in
                       ("kind", "taxonomy", "rank", "unit", "basis", "normalization")},
                    reason="no ground truth for this sample")]))
            if not shared:
                continue
            pred, pm, aligned, aligned_meta = align_truth(table[["taxid", *shared]], metas[name],
                                                          truth[["taxid", *shared]], tm, root, config)
            result = profile_scores(pred, aligned, pm, aligned_meta)
            for key in ("kind", "taxonomy", "rank", "unit", "basis", "normalization"):
                result[key] = pm.get(key, "")
            result["truth_source"] = tm.get("source", gt_name)
            result.insert(0, "ground_truth", gt_name)
            result.insert(0, "annotator", _shown(name))
            rows.append(result)
    if stage == "regenerated":
        for name, table in tables.items():
            requested = requested_truth(root, set(n_sample_columns(table)))
            cols = n_sample_columns(requested[0]) if requested else []
            for col in sorted(set(n_sample_columns(table)) - set(cols)):
                rows.append(pd.DataFrame([dict(annotator=_shown(name), sample=col[2:],
                    ground_truth="requested", truth_source="pre-simulation abundance",
                    scorer="profile_scores", schema="profile-v2",
                    **{key: metas[name].get(key, "") for key in
                       ("kind", "taxonomy", "rank", "unit", "basis", "normalization")},
                    reason="requested profile cannot be matched to regenerated sample")]))
            if requested:
                truth, tm = requested
                pred, pm, aligned, aligned_meta = align_truth(table[["taxid", *cols]], metas[name], truth, tm, root, config)
                result = profile_scores(pred, aligned, pm, aligned_meta)
                for key in ("kind", "taxonomy", "rank", "unit", "basis", "normalization"):
                    result[key] = pm.get(key, "")
                result["truth_source"] = tm["source"]
                result.insert(0, "ground_truth", "requested")
                result.insert(0, "annotator", _shown(name))
                rows.append(result)
    dest = root / f"{stage}_annotations_plots"
    dest.mkdir(parents=True, exist_ok=True)
    result = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    from samovar.score_views import publish_view

    result.to_csv(dest / "profile_quality_scores.csv", index=False)
    data = {str(i): {k: (None if pd.isna(v) else v) for k, v in row.items()}
            for i, row in result.iterrows()}
    content = dict(id=f"{stage}_profile_scores", section_name="Taxonomic profiles",
                   description="Sample-level metrics; no per-read assignments inferred.", plot_type="table", data=data)
    (dest / "profile_quality_scores_mqc.json").write_text(json.dumps(content, indent=2, allow_nan=False) + "\n")
    publish_view(dest, config.get('viz', {}).get('style'), 'profile_quality_scores')
    opal_gt = next(((truth, tm) for _name, truth, tm in gts if tm.get("kind") == "abundance"), None)
    if config.get("viz", {}).get("opal") and opal_gt is not None:
        from samovar.cami_profile import write_cami_profile
        from samovar.opal import run_opal
        profile_files = []
        gold_files = []
        for name, table in tables.items():
            pred, pm, truth, tm = align_truth(table, metas[name], *opal_gt, root, config)
            from samovar.profiles import fractions
            pred, truth = fractions(pred, pm), fractions(truth, tm)
            for col in n_sample_columns(pred):
                folder = dest / "profile_opal" / col[2:]
                gold = write_cami_profile(truth.set_index("taxid")[col].to_dict(), folder / "gold.profile", col[2:], rank=pm["rank"], total=1, taxonomy_id=pm["taxonomy"])
                path = write_cami_profile(pred.set_index("taxid")[col].to_dict(), folder / f"{name}.profile", col[2:], rank=pm["rank"], total=1, taxonomy_id=pm["taxonomy"])
                if gold and path:
                    profile_files.append((name, path))
                    gold_files.append(gold)
        # Each sample has an independent gold/profile pair and benchmark directory.
        for (name, path), gold in zip(profile_files, gold_files):
            run_opal(gold, [(name, path)], path.parent / name, rank="species")
    return True


def materialize(root, config):
    """Compile raw typed profiles to read counts before existing table regeneration."""
    from samovar.abundance import collect_observed_abundance, write_abundance_dir
    root = Path(root)
    raw, metas = read_profiles(root / "initial_profiles")
    tables = collect_observed_abundance(root)
    provenance = {}
    for name, table in raw.items():
        info = metas[name]
        if info["kind"] == "presence":
            raise ValueError("Presence input cannot define a quantitative regeneration community")
        if info["taxonomy"] != "ncbi":
            raise ValueError("Profile regeneration needs an explicit mapping to NCBI reference taxids")
        from samovar.genome_cache import run_genome_view

        view = run_genome_view(root)
        table, info = retain_pinned_genome_rows(
            table, info, config.get("taxdump"), config, view
        )
        table = table[table.taxid != "0"].copy()
        tids = set(table.loc[table[n_sample_columns(table)].sum(axis=1) > 0, "taxid"])
        lengths = reference_lengths(tids, view, config) if info["basis"] != "reads" else {}
        if info["unit"] == "counts" and info["basis"] == "reads":
            converted, cm = table, info
        else:
            converted, cm = read_counts(table, info, int(config.get("N_reads", 1000)), lengths)
        tables[name] = converted
        provenance[name] = cm
    write_abundance_dir(root / "initial_abundance", tables)
    if provenance:
        (root / "initial_abundance" / ".profile_conversion.json").write_text(json.dumps(provenance, indent=2) + "\n")
    return tables


def correct(root, config):
    from samovar.abundance_correctors import run_export
    root = Path(root)
    config = {**config.get("profile_settings", {}), **config}
    initial, _ = read_profiles(root / "initial_profiles")
    if not initial:
        from samovar.exec_control import expects_profile_artifacts

        if expects_profile_artifacts(root):
            raise ValueError(
                "Profile correction needs initial_profiles; the directory is missing or empty"
            )
        return
    method = config.get("profile_corrector", "profile_ratio")
    if method == "none":
        tables, metas = read_profiles(root / "initial_profiles")
        return write_profiles(root / "reprofiled_profiles", tables, metas)
    reference = stage_annotation(root, "regenerated")
    reference_truth = ground_truth(root, "regenerated", config)
    if reference_truth is None:
        raise ValueError("Profile correction needs actual regenerated truth")
    model_name = "profile_joint.json" if method == "profile_joint" else "profile_ratio.json"
    cfg = {**config, "reference": reference, "reference_truth": reference_truth,
           "run_root": str(root), "profile_model": str(root / "reprofiled_profiles" / model_name)}
    return run_export(method, stage_annotation(root, "initial"), root / "reprofiled_profiles", cfg)
