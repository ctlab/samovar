"""In→out contracts for ``samovar tools import`` groups.

Each group has a documented input and output. Pytest in
``tests/test_tool_contracts.py`` exercises the built-in baseline (or a
``--tool`` path) against one group.
``samovar tools import --pytest`` runs that check before writing config.
"""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, Mapping, Optional, Sequence, Tuple

from samovar.main_config import normalize_tool_group
from samovar.paths import repo_root

try:
    from samovar.baselines import BASELINE_TOOLS
except Exception:
    BASELINE_TOOLS = {}


def _contract_repo_root() -> Path:
    """Repo that contains tests/test_tool_contracts.py (not the install config root)."""
    here = Path(__file__).resolve()
    candidate = here.parent.parent.parent
    if (candidate / "tests" / "test_tool_contracts.py").is_file():
        return candidate
    return repo_root()

CONTRACTS: Dict[str, Dict[str, str]] = {
    "profiler": {
        "in": "FASTQ -i/-I, database -d, profile CSV -o, threads -t (same launcher as annotators). "
              "External wrappers need no native-tool changes. Python .py wrappers use the configured "
              "SAMOVAR interpreter in both import --pytest and pipeline execution; executable wrappers run directly. "
              "Native profilers use their registered profile adapters.",
        "out": "taxid + N_<sample> CSV and <output>.profile.json metadata: kind, unit, basis, taxonomy, rank, normalization. "
               "kind is abundance or presence; presence values are binary and declare unit=binary, basis=presence. "
               "No seq or fabricated per-read assignments. Empty profiles retain explicit sample columns. "
               "MultiQC consumes report_profiles(Annotation, dest, stage, config): the same versioned "
               ".profiles.json + full taxid/N_sample tables, with stage/identity/source metadata and "
               "per-sample inventory. No GT, taxonomy/basis conversion or pooling is required; "
               "per-read binning enters this boundary as counts, rank=taxid, normalization=all.",
    },
    "annotator": {
        "in": "FASTQ R1/R2 via CLI -i/-I, -d DB, -o out, -t threads "
        "(or Python parse_output(path) on a TSV). Feature extractors use the same CLI.",
        "out": "TSV with seq plus one or more taxID columns and/or feature columns. "
        "Combined tables label tax as taxID_<tool>_<n>[_id] and features as "
        "feat_<tool>_<n>[_id]. A tool may emit only tax, only features, or both. "
        "Optional <output>_confidence columns bind to that exact tax/feature output; "
        "combined names append _confidence to its combined column. Missing values "
        "stay missing (not zero). Supply finite native scores without scaling or "
        "copying between outputs. Confidence is never a taxonomic vote. "
        "taxID cells must be non-negative integers, unclassified, or GTDB tokens. "
        "Other columns are features only when named feat_*, length, GC, MAG_ID, "
        "an ACGT k-mer id, or z<n>; any other column is an error. "
        "--type feature is an alias of annotator (seq2feature).",
    },
    "table_reads_generator": {
        "in": "Abundance or long annotation (Annotation / DataFrame / dir of "
        "taxid+N_* CSVs). Optional metadata DataFrame. config may include "
        "max_genomes (default inf).",
        "out": "dict[str, DataFrame] of taxid + N_<sample> tables from regenerate().",
    },
    "table_scoring": {
        "in": "Observed annotation/abundance plus generated tables "
        "(score_annotator(...) or score_table(observed, generated, config)).",
        "out": "dict with rank_value (and usually ok, pvalue, scorer).",
    },
    "concordance": {
        "in": "Two square distance matrices indexed by sample id "
        "(score(left, right, config)). config carries the scorer name, seed, "
        "permutations, and the profile metric, rank, basis, normalization, stage, and tool identity.",
        "out": "dict with method, version, statistic, pvalue when defined, n_samples, "
        "seed, permutations, and status/reason when the comparison does not apply. "
        "Extra numeric fields are kept.",
    },
    "sample_scoring": {
        "in": "Generated abundance table plus a reference/predicted table "
        "(score_samples(generated, reference, config)). config may carry extra method fields.",
        "out": "DataFrame or dict with one quality score per generated sample "
        "(higher is better).",
    },
    "sample_filtering": {
        "in": "Generated abundance table plus per-sample quality scores "
        "(filter_samples(table, scores, config)). config may include n, frac, sd.",
        "out": "Abundance table with a subset of sample columns kept "
        "(higher quality preferred). At least one sample remains.",
    },
    "scoring": {
        "in": "List of paths under the run dir (glob *annotations by default), "
        "output_dir, config.",
        "out": "Files written under dest from score(inputs, dest, config).",
    },
    "reads_generator": {
        "in": "job spec (abundance_table, genome_dir, output_dir, n_samples, …) "
        "plus optional metadata; generate(spec, metadata, config).",
        "out": "list[str] FASTQ paths (R1/R2).",
    },
    "metagenome_generator": {
        "in": "Same generate(spec, metadata, config) as reads_generator "
        "(community + sequencing in one tool). config may include max_genomes "
        "(default inf) to cap non-host genomes.",
        "out": "list[str] FASTQ paths.",
    },
    "reprofiler": {
        "in": "reprofile(regenerated_df, ground_truth_tables, initial_tables, config).",
        "out": "ReprofileResult or dict with tables keyed by sample.",
    },
    "annotation_converter": {
        "in": "Annotation (or Path when --from is custom) plus dest path and config "
        "(from/to, extra_argv). dump(annotation, dest, config) and/or load(path, config).",
        "out": "Files at dest (dump) or an Annotation (load). convert(src, dest, config) is also accepted.",
    },
    "export": {
        "in": "Annotation (per-read taxID_* / seq and/or independent typed sample profiles) plus dest and config. "
        "config may include reference (Annotation with taxID_true / true), "
        "reference_truth (typed regenerated profile GT) and profile_model for profile_ratio/profile_joint, "
        "to (abundance|kraken2|cami|…), extra_argv. "
        "export(annotation, dest, config).",
        "out": "Abundance-like tables at dest (taxid + N_<sample>, or kraken2/cami reports).",
    },
    "qc": {
        "in": "FASTQ R1 (and optional R2) plus dest paths and config "
        "(min_gc/max_gc, extra_argv). Python trim(r1, r2, dest_r1, dest_r2, config) "
        "or a native binary (fastp -i/-I/-o/-O, cutadapt -o/-p, "
        "trimmomatic PE/SE, chopper/nanofilt stdin→stdout).",
        "out": "Trimmed FASTQ at dest_r1/dest_r2 (same layout as input; empty files allowed).",
    },
    "assembler": {
        "in": "FASTQ R1/R2 via CLI -i/-I, -o contig FASTA, -t threads. "
              "Native hybrid is a role=slot dictionary (short:pe, short:se, long:ont, long:pacbio), not a shell command. "
              "Empty and NA filter rows and are not native hybrid.",
        "out": "Contig FASTA at -o (empty file allowed if assembly produced none).",
    },
    "gene_caller": {
        "in": "Contig or MAG FASTA -c (file or directory), gene directory -o, -t threads.",
        "out": "Directory of amino-acid FASTA (*.faa) and GFF (*.gff); Prodigal default.",
    },
    "binner": {
        "in": "Contigs -c, optional reads -i/-I, MAG directory -o, -t threads.",
        "out": "Directory of MAG FASTA files (*.fa / *.fna).",
    },
    "binner_qc": {
        "in": "MAG directory -c, optional DB -d, QC table -o, -t threads.",
        "out": "TSV mag_id,completeness,contamination,score (plus native report).",
    },
    "binner_combine": {
        "in": "One or more MAG dirs -c dir1,dir2, optional QC table -q, -o MAG dir, -t.",
        "out": "One non-redundant MAG FASTA directory (best bins).",
    },
    "mag_taxonomy": {
        "in": "MAG directory -c, taxonomy DB -d, table -o, -t threads.",
        "out": "TSV mag_id,taxid,lineage.",
    },
    "aligner": {
        "in": "FASTQ -i/-I, MAG FASTA or dir -r, BAM -o, -t threads.",
        "out": "Sorted BAM at -o (index .bai when samtools is available).",
    },
    "mag_quantifier": {
        "in": "BAM -b, MAG dir -r, table -o.",
        "out": "MAG abundance table (mag_id plus count/coverage columns).",
    },
    "taxon_quantifier": {
        "in": "MAG abundance -a, MAG taxonomy -x, table -o.",
        "out": "taxid + N_* abundance table.",
    },
    "read_assigner": {
        "in": "BAM -b, MAG taxonomy -x, TSV -o.",
        "out": "Headered TSV seq, taxID, MAG_ID (Annotation tax + Feature MAG_ID).",
    },
    "mag_homology": {
        "in": "Query MAG directory -c, optional reference catalog or MAG directory -r, "
        "assignment table -o. Optional --fasta-out and --catalog. The built-in skani backend "
        "requires --mag-min-ani and --mag-min-af percentages.",
        "out": "TSV query, mag_id, reference, rms_z, match. mag_id is stable across "
        "assemblies for a catalog hit. skani leaves rms_z blank and writes .ani.tsv "
        "with directional coverage, ANI and decision. Unresolved IDs are blank.",
    },
    "mag_mapping": {
        "in": "FASTQ -i/-I, initial MAG directory -r, frozen MAG taxonomy -x, TSV -o, -t threads. Optional --markers TSV (zero-based half-open GTDB marker coordinates).",
        "out": "Headered TSV seq, taxID, MAG_ID, identical to initial annotation. "
        "Unmapped/conflicting reads have taxID=0 and empty MAG_ID (shared taxon retained for tied MAGs). "
        "Sidecars .candidates.sqlite and .mapping.json retain reported alignments and conflict counts. "
        "Optional --keep-candidate-vector adds MAG_vector, the share of alignment score "
        "across classified MAG candidates (empty when none compete). "
        "No invented mappings or identity fallback.",
    },
    "resampling": {
        "in": "resample(initial, regenerated, groups, config). initial is a CAT "
        "with a sample column. regenerated maps a dataset name to a CAT. "
        "groups name sample ids already present in initial, one dataset, and "
        "an explicit regenerated row size. config contains seed and selected "
        "matching columns. One dataset may feed several groups.",
        "out": "Dict with table (whole-row draws, draw_id, source_row, resampling_group), "
        "groups (residual_mismatch and support_gaps; matching columns exclude "
        "true and taxid_SAMOVAR), schema_version, solver, seed, columns, and "
        "native_profiler_resampled False.",
    },
    "feature_importance": {
        "in": "score_feature_importance(model, annotation, initial_abundance, "
        "regenerated_abundance, config). model is the selected estimator "
        "(default: best reprofiler); annotation is the regenerated table; "
        "abundance args are taxid+N_* tables (or dirs/dicts of them).",
        "out": "MultiQC custom-content JSON (and optional altair/cnsplots) under "
        "feature_importance_plots/. Dict with per-feature scores.",
    },
}

GROUP_TO_TESTNODE = {
    "profiler": "tests/test_tool_contracts.py::test_profiler_contract",
    "annotator": "tests/test_tool_contracts.py::test_annotator_contract",
    "table_reads_generator": "tests/test_tool_contracts.py::test_table_regenerator_contract",
    "table_scoring": "tests/test_tool_contracts.py::test_table_scoring_contract",
    "concordance": "tests/test_tool_contracts.py::test_concordance_contract",
    "sample_scoring": "tests/test_tool_contracts.py::test_sample_scoring_contract",
    "sample_filtering": "tests/test_tool_contracts.py::test_sample_filtering_contract",
    "scoring": "tests/test_tool_contracts.py::test_scoring_contract",
    "reads_generator": "tests/test_tool_contracts.py::test_reads_generator_contract",
    "metagenome_generator": "tests/test_tool_contracts.py::test_metagenome_generator_contract",
    "reprofiler": "tests/test_tool_contracts.py::test_reprofiler_contract",
    "annotation_converter": "tests/test_tool_contracts.py::test_annotation_converter_contract",
    "export": "tests/test_tool_contracts.py::test_export_contract",
    "qc": "tests/test_tool_contracts.py::test_qc_contract",
    "assembler": "tests/test_tool_contracts.py::test_assembler_contract",
    "gene_caller": "tests/test_tool_contracts.py::test_gene_caller_contract",
    "binner": "tests/test_tool_contracts.py::test_binner_contract",
    "binner_qc": "tests/test_tool_contracts.py::test_binner_qc_contract",
    "binner_combine": "tests/test_tool_contracts.py::test_binner_combine_contract",
    "mag_taxonomy": "tests/test_tool_contracts.py::test_mag_taxonomy_contract",
    "aligner": "tests/test_tool_contracts.py::test_aligner_contract",
    "mag_quantifier": "tests/test_tool_contracts.py::test_mag_quantifier_contract",
    "taxon_quantifier": "tests/test_tool_contracts.py::test_taxon_quantifier_contract",
    "read_assigner": "tests/test_tool_contracts.py::test_read_assigner_contract",
    "mag_homology": "tests/test_tool_contracts.py::test_mag_homology_contract",
    "mag_mapping": "tests/test_tool_contracts.py::test_mag_mapping_contract",
    "feature_importance": "tests/test_tool_contracts.py::test_feature_importance_contract",
    "resampling": "tests/test_tool_contracts.py::test_resampling_contract",
}

DEFAULT_TOOLS = {group: str(path) for group, path in BASELINE_TOOLS.items()}
DEFAULT_TOOLS["table_scoring"] = "tests/data/bray_ks_table_scorer.py"
DEFAULT_TOOLS["reprofiler"] = "tests/tools/linear_wrapper.py"


def default_tool_path(group: str) -> Path:
    """Built-in baseline (or bundled example) for a contract group."""
    if group in BASELINE_TOOLS:
        return Path(BASELINE_TOOLS[group])
    rel = DEFAULT_TOOLS.get(group)
    if not rel:
        raise KeyError(group)
    path = Path(rel)
    if path.is_absolute() and path.is_file():
        return path
    return (_contract_repo_root() / rel).resolve()


HYBRID_SLOTS = ("short:pe", "short:se", "long:ont", "long:pacbio")
_HYBRID_LIMITS = ("max_short", "exclusive_long", "require_short")


def builtin_hybrid(name: str) -> Optional[Dict[str, object]]:
    """Flye keeps one long-read type. metaSPAdes keeps one short PE library."""
    key = str(name or "").strip().lower().replace("_", "-")
    if key in {"flye", "metaflye", "meta-flye"}:
        return {
            "roles": {"ont": "long:ont", "pacbio": "long:pacbio", "2": "long:ont", "3": "long:pacbio"},
            "max_short": 0,
            "exclusive_long": True,
            "require_short": False,
        }
    if key in {"spades", "metaspades", "meta-spades"}:
        return {
            "roles": {
                "illumina": "short:pe",
                "bgi": "short:pe",
                "mgi": "short:pe",
                "ont": "long:ont",
                "pacbio": "long:pacbio",
                "1": "short:pe",
                "2": "long:ont",
            },
            "max_short": 1,
            "exclusive_long": False,
            "require_short": True,
        }
    return None


def parse_hybrid_dictionary(items: Sequence[str]) -> Dict[str, object]:
    """Parse ``role=slot`` pairs. Shell text is rejected."""
    roles: Dict[str, str] = {}
    limits = {"max_short": 1, "exclusive_long": False, "require_short": False}
    chunks = []
    for item in items:
        text = str(item or "").strip()
        if any(ch in text for ch in "$`|&;<>\n\\"):
            raise ValueError("hybrid dictionary maps roles to slots, not a shell command")
        chunks.extend(text.replace(",", " ").split())
    if not chunks:
        raise ValueError("hybrid dictionary needs role=slot pairs, for example illumina=short:pe")
    for part in chunks:
        if "=" not in part:
            raise ValueError(f"hybrid entry {part!r} must be role=slot")
        role, value = (piece.strip().lower() for piece in part.split("=", 1))
        if not role or not value:
            raise ValueError(f"hybrid entry {part!r} must be role=slot")
        if role in _HYBRID_LIMITS:
            if role == "max_short":
                limits[role] = int(value)
            else:
                limits[role] = value in {"1", "true", "yes"}
            continue
        roles[role] = value
    if not roles:
        raise ValueError("hybrid dictionary needs at least one role")
    resolved: Dict[str, str] = {}
    for role in roles:
        seen = set()
        current = role
        while current not in HYBRID_SLOTS:
            if current in seen or current not in roles:
                raise ValueError(f"hybrid role {role!r} does not resolve to a slot")
            seen.add(current)
            current = roles[current]
        resolved[role] = current
    return {"roles": resolved, **limits}


def filter_hybrid_rows(rows: Sequence[Mapping[str, str]]) -> list:
    """Drop empty and NA hybrid cells. This is a filter, not native hybrid."""
    kept = []
    for row in rows:
        value = str(row.get("hybrid") or "").strip().lower()
        if value in {"", "na"}:
            continue
        kept.append(row)
    return kept


def validate_native_hybrid(name: str, selected: Sequence[str], record: Optional[Mapping] = None) -> Dict[str, object]:
    """Check a native role combination. An empty selection is not native hybrid."""
    chosen = []
    for role in selected:
        text = str(role or "").strip().lower()
        if text in {"", "na"}:
            continue
        chosen.append(text)
    if not chosen:
        return {"native": False, "slots": {}}
    spec = None
    if isinstance(record, Mapping) and isinstance(record.get("hybrid"), Mapping):
        spec = record.get("hybrid")
    if spec is None:
        spec = builtin_hybrid(name)
    if spec is None:
        raise ValueError(f"{name} has no native hybrid dictionary; empty hybrid only filters rows")
    roles = dict(spec.get("roles") or {})
    slots = []
    for role in chosen:
        if role not in roles:
            raise ValueError(f"unknown hybrid role {role!r} for {name}")
        slots.append(str(roles[role]))
    shorts = [slot for slot in slots if slot.startswith("short:")]
    longs = [slot for slot in slots if slot.startswith("long:")]
    if len(shorts) > int(spec.get("max_short", 1)):
        raise ValueError(f"{name} accepts at most {spec.get('max_short')} short library")
    if spec.get("exclusive_long") and len(set(longs)) > 1:
        raise ValueError(f"{name} accepts one long-read type")
    if int(spec.get("max_short", 1)) == 0 and shorts:
        raise ValueError(f"{name} long-read mode does not mix in short reads")
    if int(spec.get("max_short", 1)) == 0 and len(longs) != 1:
        raise ValueError(f"{name} needs exactly one long-read type")
    if spec.get("require_short") and longs and "short:pe" not in slots:
        raise ValueError(f"{name} hybrid needs one short paired library")
    return {"native": True, "slots": dict(zip(chosen, slots))}


def format_contract(group: str) -> str:
    spec = CONTRACTS.get(group) or {}
    inn = spec.get("in", "(see wiki/pipeline.md)")
    out = spec.get("out", "")
    return f"type {group}\n  in:  {inn}\n  out: {out}"


def load_python_module(path: Path, name: str = "samovar_contract_tool"):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def run_contract_pytest(
    tool_path: str,
    tool_type: str,
    *,
    extra_args: Optional[list] = None,
    annotator_flags: str = "",
    tool_name: str = "",
    db_path: str = "",
    config: Optional[dict] = None,
) -> Tuple[int, str]:
    """Run the matching contract test. Return (returncode, combined output)."""
    group = normalize_tool_group(tool_type)
    if group not in GROUP_TO_TESTNODE:
        known = ", ".join(sorted(GROUP_TO_TESTNODE))
        raise ValueError(
            f"No in→out contract pytest for --type {tool_type} ({group}). "
            f"Known: {known}"
        )
    root = _contract_repo_root()
    node = GROUP_TO_TESTNODE[group]
    rel_file, func_name = node.split("::", 1)
    test_file = root / rel_file
    if not test_file.is_file():
        raise ValueError(
            f"Contract pytest file missing for --type {tool_type} ({group}): {test_file}"
        )
    pytest_node = f"{test_file}::{func_name}"
    env = os.environ.copy()
    src = str(root / "src")
    env["PYTHONPATH"] = src + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["SAMOVAR_CONTRACT_TOOL"] = str(Path(tool_path).resolve())
    env["SAMOVAR_CONTRACT_TYPE"] = group
    if group == "annotator":
        env["SAMOVAR_CONTRACT_FLAGS"] = annotator_flags or ""
    env["SAMOVAR_CONTRACT_NAME"] = str(tool_name or "").strip()
    db = str(db_path or "").strip()
    if db:
        env["SAMOVAR_CONTRACT_DB"] = db
    cmd = [
        __import__("samovar.paths", fromlist=["python_path"]).python_path(),
        "-m",
        "pytest",
        pytest_node,
        "-q",
        "-rs",
        "--tb=short",
        "--tool",
        str(Path(tool_path).resolve()),
        "--tool-type",
        group,
    ]
    if db:
        cmd.extend(["--db-path", db])
    if extra_args:
        cmd.extend(extra_args)
    with tempfile.TemporaryDirectory(prefix="samovar-contract-") as temporary:
        if config is not None:
            from samovar.main_config import disk_payload

            candidate = Path(temporary) / "config.json"
            candidate.write_text(json.dumps(disk_payload(config)), encoding="utf-8")
            env["SAMOVAR_CONFIG"] = str(candidate)
        proc = subprocess.run(
            cmd,
            cwd=str(root),
            capture_output=True,
            text=True,
            env=env,
        )
    text = (proc.stdout or "") + (proc.stderr or "")
    return proc.returncode, text
