"""Merge two or more completed SamovaR runs into a new directory.

Modes:

* ``initial`` — union of initial-stage artifacts (including combined
  annotation tables). Downstream stages are left unmarked so ``samovar exec``
  rebuilds abundance, regeneration, and ML.
* ``regenerated`` — union of initial **and** regenerated artifacts (both
  combined annotation tables). Checkpoints through ``combine_regenerated`` are
  marked so exec continues at visualization and reprofiling.
"""

from __future__ import annotations

import argparse
import json
import os
import tempfile
from contextlib import ExitStack
import shutil
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

import pandas as pd
import yaml

from samovar.abundance import (
    load_abundance_dir,
    n_sample_columns,
    normalize_abundance_table,
    write_abundance_dir,
)
from samovar.add_annotator import existing_run_names, load_prepare_hydra_args, write_active_pipeline
from samovar.exec_control import (
    CHECKPOINT_STEPS,
    as_path,
    clear_checkpoints,
    mark_done,
)
from samovar.paths import absolute_path, add_output_dir_argument
from samovar.seqio import list_fastq_samples

PathLike = str | Path

SAMPLE_NAME_ERROR = (
    "Sample names need to be distinct. Names solutions is not yet implemented"
)
COMBINED_PREFIX = "combined_annotation_table"
SKIP_DIR_NAMES = {
    ".snakemake",
    ".tmp",
    ".cache",
    ".iss_full",
    ".combine_tmp",
    "__pycache__",
}
SKIP_FILE_NAMES = {".process_annotations.done"}
SCAFFOLD_RELS = (".log", ".generate", ".database", ".hydra")
INITIAL_RELS = (
    "initial",
    "initial_trimmed",
    "initial_reports",
    "initial_annotations",
)
REGENERATED_RELS = (
    "regenerated",
    "regenerated_trimmed",
    "regenerated_reports",
    "regenerated_annotations",
    "genomes",
)
ABUNDANCE_RELS = {
    "initial_abundance",
    str(Path("regenerated") / ".regenerated_abundance"),
}
KEEP_EXISTING_TOP = {"genomes", ".database", ".generate", ".hydra"}
REWRITE_SUFFIXES = {
    ".yaml",
    ".yml",
    ".sh",
    ".env",
    ".json",
    ".txt",
    ".csv",
}
MODE_ALIASES = {
    "initial": "initial",
    "init": "initial",
    "regenerated": "regenerated",
    "regen": "regenerated",
    "regenerate": "regenerated",
}


class MergeError(ValueError):
    """Invalid merge inputs or colliding sample names."""


def canonicalize_mode(name: str) -> str:
    key = str(name or "").strip().lower().replace("-", "_")
    mapped = MODE_ALIASES.get(key)
    if mapped is None:
        known = ", ".join(sorted(set(MODE_ALIASES.values())))
        raise MergeError(f"Unknown merge mode {name!r}. Use {known}.")
    return mapped


def _is_combined_table(name: str) -> bool:
    return Path(name).name.startswith(COMBINED_PREFIX)


def _annotation_sample_names(ann_dir: Path) -> List[str]:
    if not ann_dir.is_dir():
        return []
    names: List[str] = []
    for path in sorted(ann_dir.glob("*.csv")):
        if _is_combined_table(path.name):
            continue
        if path.name.endswith(".annotation.csv"):
            names.append(path.name[: -len(".annotation.csv")])
        else:
            names.append(path.stem)
    return names


def _abundance_sample_names(folder: Path) -> List[str]:
    names: List[str] = []
    for table in load_abundance_dir(folder).values():
        for col in n_sample_columns(table):
            names.append(str(col)[2:] if str(col).startswith("N_") else str(col))
    return names


def _combined_sample_names(path: Path) -> List[str]:
    if not path.is_file():
        return []
    try:
        frame = pd.read_csv(path, usecols=lambda c: str(c).lower() == "sample")
    except (ValueError, pd.errors.EmptyDataError, OSError):
        return []
    if frame.empty or "sample" not in {str(c).lower() for c in frame.columns}:
        return []
    col = next(c for c in frame.columns if str(c).lower() == "sample")
    return [str(v) for v in frame[col].dropna().unique() if str(v).strip()]


def sample_names_for_run(output_dir: PathLike, mode: str) -> List[str]:
    root = as_path(output_dir)
    mode_s = canonicalize_mode(mode)
    names: List[str] = []
    manifested = set()
    from samovar.config import load_reads_manifest
    for filename in ('config_init.yaml', 'config_reannotate.yaml') if mode_s == 'regenerated' else ('config_init.yaml',):
        cfgpath = root / '.log' / 'configs' / filename
        cfg = yaml.safe_load(cfgpath.read_text()) or {} if cfgpath.is_file() else {}
        manifest = Path(str(cfg.get('reads_manifest') or ''))
        if manifest.is_file():
            names.extend(row['sample_id'] for row in load_reads_manifest(manifest))
            manifested.add('initial' if filename == 'config_init.yaml' else 'regenerated')
    for stage in ('initial_profiles', 'regenerated_profiles') if mode_s == 'regenerated' else ('initial_profiles',):
        names.extend(_abundance_sample_names(root / stage))
    if 'initial' not in manifested:
        names.extend(list_fastq_samples(root / "initial"))
        names.extend(list_fastq_samples(root / "initial_trimmed"))
    names.extend(_annotation_sample_names(root / "initial_annotations"))
    names.extend(_abundance_sample_names(root / "initial_abundance"))
    names.extend(
        _combined_sample_names(
            root / "initial_annotations" / "combined_annotation_table.csv"
        )
    )
    if mode_s == "regenerated":
        if 'regenerated' not in manifested:
            names.extend(list_fastq_samples(root / "regenerated"))
            names.extend(list_fastq_samples(root / "regenerated_trimmed"))
        names.extend(_annotation_sample_names(root / "regenerated_annotations"))
        names.extend(
            _abundance_sample_names(
                root / "regenerated" / ".regenerated_abundance"
            )
        )
        names.extend(
            _combined_sample_names(
                root / "regenerated_annotations" / "combined_annotation_table.csv"
            )
        )
    seen: Set[str] = set()
    out: List[str] = []
    for name in names:
        token = str(name).strip()
        if not token or token in seen:
            continue
        seen.add(token)
        out.append(token)
    return out


def assert_distinct_sample_names(sources: Sequence[Path], mode: str) -> List[str]:
    owner: Dict[str, Path] = {}
    ordered: List[str] = []
    for src in sources:
        for name in sample_names_for_run(src, mode):
            prev = owner.get(name)
            if prev is not None and prev != src:
                raise MergeError(f"{SAMPLE_NAME_ERROR}: {name!r}")
            if name not in owner:
                owner[name] = src
                ordered.append(name)
    return ordered


def assert_matching_annotators(sources: Sequence[Path]) -> List[str]:
    sets = [tuple(existing_run_names(src)) for src in sources]
    primary = list(sets[0])
    for names in sets[1:]:
        if set(names) != set(primary):
            raise MergeError(
                "cannot merge runs with different annotator sets "
                f"(have {sorted(set(primary))} vs {sorted(set(names))})"
            )
    definitions = []
    for src in sources:
        cfg = yaml.safe_load((src / ".log/configs/config_init.yaml").read_text()) or {}
        definitions.append({str(row.get("run_name")): {
            key: value for key, value in row.items() if key != "threads"
        } for row in cfg.get("run_config", [])})
    if any(value != definitions[0] for value in definitions[1:]):
        raise MergeError("cannot merge runs with different annotator definitions (commands, databases or flags)")
    return primary


def _rels_for_mode(mode: str) -> List[str]:
    rels = list(INITIAL_RELS)
    if mode == "regenerated":
        rels.extend(REGENERATED_RELS)
        rels.append("initial_abundance")
    return rels


def _keep_through(step: str) -> Set[str]:
    idx = CHECKPOINT_STEPS.index(step)
    return set(CHECKPOINT_STEPS[: idx + 1])


def _abundance_root(rel: Path) -> Optional[Path]:
    """Abundance directory containing ``rel``, if any.

    Top-level ``*.csv`` files are the sample tables. Plots, MultiQC JSON, and
    ``.table_candidates`` live in subfolders and use the same names in every
    run (``TableScore_<annotator>.png``), so they must not be copied as samples.
    """
    posix = rel.as_posix()
    for root in ABUNDANCE_RELS:
        if posix == root or posix.startswith(root + "/"):
            return Path(root)
    return None


def _should_skip_dir(name: str) -> bool:
    return name in SKIP_DIR_NAMES or name in SKIP_FILE_NAMES


def _copy_file(src: Path, dest: Path, *, allow_existing: bool) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        if allow_existing:
            return
        raise MergeError(f"{SAMPLE_NAME_ERROR}: file {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    if src.is_symlink():
        shutil.copy2(src, dest, follow_symlinks=False)
        return
    shutil.copy2(src, dest)


def _merge_abundance_frames(frames: Sequence[pd.DataFrame]) -> pd.DataFrame:
    out: Optional[pd.DataFrame] = None
    for raw in frames:
        frame = normalize_abundance_table(raw)
        if frame.empty:
            continue
        if out is None:
            out = frame
            continue
        overlap = set(n_sample_columns(out)) & set(n_sample_columns(frame))
        if overlap:
            raise MergeError(
                f"{SAMPLE_NAME_ERROR}: abundance columns {sorted(overlap)}"
            )
        out = out.merge(frame, on="taxid", how="outer")
    if out is None:
        return pd.DataFrame(columns=["taxid"])
    for col in n_sample_columns(out):
        out[col] = pd.to_numeric(out[col], errors="coerce").fillna(0.0)
    return out.reset_index(drop=True)


def _concat_tables(paths: Sequence[Path]) -> Optional[pd.DataFrame]:
    frames: List[pd.DataFrame] = []
    for path in paths:
        try:
            frame = pd.read_csv(path)
        except (pd.errors.EmptyDataError, OSError):
            continue
        if not frame.empty:
            frames.append(frame)
    if not frames:
        return None
    return pd.concat(frames, ignore_index=True, sort=False)


def _rewrite_paths(root: Path, sources: Sequence[Path], dest: Path) -> None:
    replacements: List[Tuple[str, str]] = []
    dest_s = str(dest.resolve())
    for src in sorted((p.resolve() for p in sources), key=lambda p: len(str(p)), reverse=True):
        text = str(src)
        if text and text != dest_s:
            replacements.append((text, dest_s))
    if not replacements:
        return
    for folder in (root / ".log", root / ".hydra", root / ".generate",
                   root / "MAG", root / "kmer_cluster_models", root / "regenerated",
                   root / "reprofiled_annotations", root / "reprofiled_profiles"):
        if not folder.is_dir():
            continue
        for path in folder.rglob("*"):
            if "merge_sources" in path.relative_to(folder).parts:
                continue
            if not path.is_file():
                continue
            # Only metadata outside config trees: CAT and read membership may
            # contain millions of rows and are not path configuration.
            metadata = path.suffix in {'.json', '.yaml', '.yml'} or path.name in {'catalog.tsv', 'reads_manifest.tsv'}
            if folder.name not in {'.log', '.hydra', '.generate'} and not metadata:
                continue
            if path.suffix.lower() not in REWRITE_SUFFIXES and not path.name.endswith('manifest.tsv') and path.name not in {
                "active_pipeline",
                "window.env",
                "samovar.sh",
                "catalog.tsv",
                "reads_manifest.tsv",
            }:
                if not path.name.endswith(".sh"):
                    continue
            try:
                body = path.read_text(encoding="utf-8")
            except (OSError, UnicodeDecodeError):
                continue
            def relocate(value):
                if isinstance(value, dict):
                    return {relocate(key): relocate(item) for key, item in value.items()}
                if isinstance(value, list):
                    return [relocate(item) for item in value]
                if isinstance(value, str):
                    for old, new in replacements:
                        value = value.replace(old, new)
                return value
            if path.suffix == '.json':
                original = json.loads(body)
                relocated = relocate(original)
                updated = json.dumps(relocated, indent=2) + '\n' if relocated != original else body
            elif path.suffix in {'.yaml', '.yml'}:
                original = yaml.safe_load(body)
                relocated = relocate(original)
                updated = yaml.safe_dump(relocated, sort_keys=False) if relocated != original else body
            else:
                updated = relocate(body)
            if updated != body:
                path.write_text(updated, encoding="utf-8")


def _copy_scaffold(primary: Path, dest: Path) -> None:
    for rel in SCAFFOLD_RELS:
        src = primary / rel
        if src.exists():
            shutil.copytree(src, dest / rel, dirs_exist_ok=True, symlinks=True)
    ckpt = dest / ".log" / "checkpoints"
    if ckpt.is_dir():
        shutil.rmtree(ckpt)


def _iter_files(folder: Path) -> Iterable[Path]:
    for path in folder.rglob("*"):
        if not path.is_file() and not path.is_symlink():
            continue
        rel_parts = path.relative_to(folder).parts
        if any(_should_skip_dir(part) for part in rel_parts):
            continue
        if path.name in SKIP_FILE_NAMES:
            continue
        yield path


def _merge_trees(
    sources: Sequence[Path],
    dest: Path,
    rels: Sequence[str],
) -> Tuple[Dict[Path, List[Path]], Dict[Path, List[pd.DataFrame]]]:
    combined: Dict[Path, List[Path]] = {}
    abundance: Dict[Path, List[pd.DataFrame]] = {}
    for rel in rels:
        for src in sources:
            src_root = src / rel
            if not src_root.exists():
                continue
            if src_root.is_file():
                _copy_file(
                    src_root,
                    dest / rel,
                    allow_existing=rel.split("/")[0] in KEEP_EXISTING_TOP,
                )
                continue
            for path in _iter_files(src_root):
                rel_path = Path(rel) / path.relative_to(src_root)
                if _is_combined_table(path.name):
                    combined.setdefault(dest / rel_path, []).append(path)
                    continue
                abundance_root = _abundance_root(rel_path)
                if abundance_root is not None:
                    if rel_path.parent != abundance_root:
                        continue
                    if path.suffix == ".csv":
                        try:
                            frame = pd.read_csv(path)
                        except (pd.errors.EmptyDataError, OSError):
                            continue
                        abundance.setdefault(dest / rel_path, []).append(frame)
                    else:
                        _copy_file(
                            path, dest / rel_path, allow_existing=True
                        )
                    continue
                allow = rel_path.parts[0] in KEEP_EXISTING_TOP
                _copy_file(path, dest / rel_path, allow_existing=allow)
    return combined, abundance


def _write_combined(groups: Dict[Path, List[Path]]) -> None:
    for dest, paths in groups.items():
        table = _concat_tables(paths)
        if table is None:
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(dest, index=False)


def _write_abundance(groups: Dict[Path, List[pd.DataFrame]]) -> None:
    by_dir: Dict[Path, Dict[str, List[pd.DataFrame]]] = {}
    for dest, frames in groups.items():
        by_dir.setdefault(dest.parent, {}).setdefault(dest.stem, []).extend(frames)
    for folder, tables in by_dir.items():
        merged = {
            stem: _merge_abundance_frames(frames) for stem, frames in tables.items()
        }
        write_abundance_dir(folder, merged)


def _write_checkpoints(dest: Path, mode: str) -> List[str]:
    keep = _keep_through(
        "combine_initial" if mode == "initial" else "combine_regenerated"
    )
    clear_checkpoints(dest)
    marked: List[str] = []
    for name in CHECKPOINT_STEPS:
        if name in keep:
            mark_done(dest, name)
            marked.append(name)
    return marked


def _sample_maps(runs: Sequence[Path], mode: str, prefix_runs: bool) -> List[Dict[str, str]]:
    names = [sample_names_for_run(run, mode) for run in runs]
    for run, group in zip(runs, names):
        if not group:
            raise MergeError(f"no sample artifacts found in {run}; execute the source run first")
    flat = [name for group in names for name in group]
    rename = prefix_runs or len(flat) != len(set(flat))
    # Ordinals are stable for the CLI input order and work even for runs with
    # identical directory names. Reserve unchanged names before choosing targets.
    reserved = set(flat)
    maps = []
    for index, group in enumerate(names, 1):
        mapping = {}
        for name in group:
            target = f"run{index}__{name}" if rename else name
            while rename and target in reserved:
                target = "merged__" + target
            mapping[name] = target
            reserved.add(target)
        maps.append(mapping)
    return maps


def _sample_filename(name: str, mapping: Dict[str, str]) -> Optional[str]:
    from samovar.seqio import _library_scope, is_fastq_name

    if is_fastq_name(name):
        for sample in sorted(mapping, key=len, reverse=True):
            old = _library_scope(sample, '')
            if name.startswith(old):
                return _library_scope(mapping[sample], '') + name[len(old):]
    for sample in sorted(mapping, key=len, reverse=True):
        if name == sample or any(name.startswith(sample + sep) for sep in ("_", ".")):
            return mapping[sample] + name[len(sample):]
    return None


def _merge_profiles(runs, dest, mode, mappings):
    from samovar.profiles import read_profiles, write_profiles

    for stage in ('initial', 'regenerated') if mode == 'regenerated' else ('initial',):
        frames, metadata = {}, {}
        for root, mapping in zip(runs, mappings):
            tables, metas = read_profiles(root / (stage + '_profiles'))
            for name, table in tables.items():
                if name in metadata and metadata[name] != metas[name]:
                    raise MergeError(f'Incompatible typed profile metadata for {stage}/{name}')
                metadata[name] = metas[name]
                frames.setdefault(name, []).append(table.rename(columns={'N_'+s: 'N_'+t for s,t in mapping.items()}))
        if frames:
            write_profiles(dest / (stage + '_profiles'),
                           {name: _merge_abundance_frames(parts) for name, parts in frames.items()}, metadata)
        if stage == 'initial':
            imported = set()
            for root in runs:
                cfg = root / '.log/configs/config_scoring.yaml'
                if cfg.is_file():
                    imported.update((yaml.safe_load(cfg.read_text()) or {}).get('profile_inputs') or {})
            for filename in ('config_init.yaml', 'config_scoring.yaml'):
                cfg = dest / '.log/configs' / filename
                if imported and cfg.is_file():
                    data = yaml.safe_load(cfg.read_text()) or {}
                    data['profile_inputs'] = {name: {**metadata[name], 'path': str(dest / 'initial_profiles' / (name + '.csv'))} for name in imported}
                    cfg.write_text(yaml.safe_dump(data, sort_keys=False))


def _has_regenerated_data(root):
    """Apply may refit on source training tables without producing new reads."""
    return (any((root / 'regenerated_annotations').glob('*.csv'))
            or any((root / 'regenerated_profiles').glob('*.csv'))
            or (root / 'regenerated/.regeneration.json').is_file()
            or (root / 'regenerated/reads_manifest.tsv').is_file()
            or bool(list_fastq_samples(root / 'regenerated')))


def _merge_manifests(runs, dest, mode, mappings):
    from samovar.config import load_reads_manifest, write_reads_manifest, record_reads_manifest
    from samovar.seqio import _library_scope, find_fastq_mate, sample_name_from_r1, _stem_before_r2

    for stage, filename in (('initial', 'config_init.yaml'), ('regenerated', 'config_reannotate.yaml')):
        if stage == 'regenerated' and mode != 'regenerated':
            continue
        rows = []
        for index, (root, mapping) in enumerate(zip(runs, mappings), 1):
            if stage == 'regenerated' and not _has_regenerated_data(root):
                continue
            cfgpath = root / '.log' / 'configs' / filename
            cfg = yaml.safe_load(cfgpath.read_text()) or {} if cfgpath.is_file() else {}
            manifest = Path(str(cfg.get('reads_manifest') or ''))
            if not manifest.is_file():
                if rows:
                    raise MergeError('Cannot mix manifest and legacy inputs in one merge; provide manifests for every source')
                continue
            for raw in load_reads_manifest(manifest):
                row = dict(raw)
                mate = row['mate'] or 'R1'
                found = None
                for folder in (stage, stage + '_trimmed'):
                    found = find_fastq_mate(root / folder, _library_scope(row['sample_id'], row['library_id']), mate)
                    if found is None:
                        stem = _stem_before_r2(Path(row['path']).name) if mate == 'R2' else sample_name_from_r1(row['path'])
                        found = find_fastq_mate(root / folder, stem, mate)
                    if found is not None:
                        break
                if found is None:
                    raise MergeError(f'Missing staged {stage} library: {row["sample_id"]}/{row["library_id"]}/{mate}')
                row['path'] = str(dest / folder / (_sample_filename(found.name, mapping) or found.name))
                row['sample_id'] = mapping[row['sample_id']]
                if row.get('pool'):
                    row['pool'] = _library_scope(f'run{index}', row['pool'])
                rows.append(row)
        if not rows:
            continue
        target = dest / '.log' / 'inputs' / (stage + '_merged_manifest.tsv')
        manifest = write_reads_manifest(str(target), rows)
        cfgpath = dest / '.log' / 'configs' / filename
        cfg = yaml.safe_load(cfgpath.read_text()) or {}
        cfg.update(reads_manifest=manifest, manifest_annotations=True)
        cfgpath.write_text(yaml.safe_dump(cfg, sort_keys=False))
        if stage == 'initial':
            record_reads_manifest(str(dest), manifest, rows)
        else:
            write_reads_manifest(str(dest / 'regenerated' / 'reads_manifest.tsv'), rows)


def _check_artifact_compatibility(runs, mode):
    """Reject incompatible schemas/catalog identities before touching destination."""
    from samovar.profiles import read_profiles
    from samovar.genome_index import _file_sha256
    truth_sources = []
    for root in runs:
        cfg = yaml.safe_load((root / '.log/configs/config_init.yaml').read_text()) or {}
        truth = Path(str(cfg.get('truth_table') or ''))
        truth_sources.append(_file_sha256(truth) if truth.is_file() else None)
        scoring = root / '.log/configs/config_scoring.yaml'
        if scoring.is_file() and (yaml.safe_load(scoring.read_text()) or {}).get('profile_truth'):
            raise MergeError('Merge of external profile truth sources needs an explicit combined truth configuration; keep these benchmarks separate')
    if any(value != truth_sources[0] for value in truth_sources[1:]):
        raise MergeError('Different external read truth sources cannot be inherited from one merge input; keep these benchmarks separate')
    for filename in ('config_init.yaml', 'config_reannotate.yaml') if mode == 'regenerated' else ('config_init.yaml',):
        manifests = []
        for root in runs:
            if filename == 'config_reannotate.yaml' and not _has_regenerated_data(root):
                continue
            path = root / '.log/configs' / filename
            cfg = yaml.safe_load(path.read_text()) or {} if path.is_file() else {}
            manifests.append(Path(str(cfg.get('reads_manifest') or '')).is_file())
        if any(manifests) and not all(manifests):
            raise MergeError('Cannot mix manifest and legacy inputs in one merge; provide manifests for every source')
    for stage in ('initial', 'regenerated') if mode == 'regenerated' else ('initial',):
        metadata = {}
        for root in runs:
            _, metas = read_profiles(root / (stage + '_profiles'))
            for name, info in metas.items():
                if name in metadata and metadata[name] != info:
                    raise MergeError(f'Incompatible typed profile metadata for {stage}/{name}')
                metadata[name] = info
    for folder in ('MAG', 'kmer_cluster_models'):
        import hashlib
        identities = []
        for root in runs:
            files = {}
            if (root / folder).is_dir():
                for path in (root / folder).rglob('*'):
                    if path.is_file() and (path.name in {'catalog.tsv', 'mapping.manifest.json'} or path.suffix == '.joblib'):
                        if path.suffix == '.joblib':
                            files[str(path.relative_to(root / folder))] = _file_sha256(path)
                            continue
                        body = path.read_bytes()
                        body = body.replace(str(root).encode(), b'<run>')
                        files[str(path.relative_to(root / folder))] = hashlib.sha256(body).hexdigest()
            identities.append(files)
        if any(identities) and any(item != identities[0] for item in identities[1:]):
            raise MergeError(f'Incompatible {folder} identities; matching labels do not identify the same fitted model/reference')
    if mode == 'regenerated':
        paths = {root: root / 'regenerated/.regeneration.json' for root in runs}
        plans = [json.loads(path.read_text()) for path in paths.values() if path.is_file()]
        missing = any(not path.is_file() and _has_regenerated_data(root) for root, path in paths.items())
        if plans and (missing or any(p.get('schema_version') != 1 or
                                     p.get('configuration') != plans[0].get('configuration') for p in plans)):
            raise MergeError('Incompatible regeneration provenance; merge initial artifacts and regenerate in a fresh branch')
        for key in ('mapping_sha256', 'truth_basis'):
            if any(plan.get(key) != plans[0].get(key) for plan in plans):
                raise MergeError(f'Incompatible regeneration {key}')


def _merge_regeneration_plans(runs, dest, mappings):
    plans = []
    references = {}
    for index, (root, mapping) in enumerate(zip(runs, mappings), 1):
        path = root / 'regenerated/.regeneration.json'
        if not path.is_file():
            continue
        plan = json.loads(path.read_text())
        for community in plan['communities']:
            community['sample_id'] = mapping[community['sample_id']]
            community['table_sample'] = mapping.get(community['table_sample'], community['table_sample'])
            community['source_run'] = f'run{index}'
            lineage = community.get('lineage') or {}
            lineage['source_samples'] = [mapping.get(name, name) for name in lineage.get('source_samples', [])]
            from samovar.seqio import _library_scope
            for library in community['libraries']:
                if library.get('pool'):
                    library['pool'] = _library_scope(f'run{index}', library['pool'])
        references.update({f'run{index}/{key}': value for key, value in plan.get('references', {}).items()})
        plans.append(plan)
    if plans:
        merged = {'schema_version': 1, 'mode': 'merged', 'configuration': plans[0]['configuration'],
                  'references': references, 'source_plans': plans,
                  'communities': [c for plan in plans for c in plan['communities']]}
        for key in ('mapping_sha256', 'truth_basis'):
            if key in plans[0]:
                merged[key] = plans[0][key]
        (dest / 'regenerated/.regeneration.json').write_text(json.dumps(merged, indent=2) + '\n')


def _stage_run(src: Path, stage: Path, dest: Path, mode: str,
               mapping: Dict[str, str], label: str) -> None:
    """Stage names consistently; never rewrite or relink the source run."""
    archive = dest / ".log" / "merge_sources" / label
    for rel in _rels_for_mode(mode):
        folder = src / rel
        if not folder.is_dir():
            continue
        for path in _iter_files(folder):
            relative = path.relative_to(folder)
            abundance = _abundance_root(Path(rel) / relative)
            combined = _is_combined_table(path.name)
            sample_name = _sample_filename(path.name, mapping)
            if abundance is None and not combined and sample_name is None and rel != "genomes":
                # Run-level logs/reports must not masquerade as sample data.
                target = archive / rel / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(path, target)
                continue
            else:
                target = stage / rel / relative
                if abundance is None and not combined and sample_name is not None:
                    target = target.with_name(sample_name)
            target.parent.mkdir(parents=True, exist_ok=True)
            if path.suffix == ".csv" and (combined or sample_name is not None or abundance is not None):
                try:
                    frame = pd.read_csv(path)
                except pd.errors.EmptyDataError:
                    shutil.copy2(path, target)
                    continue
                if "sample" in frame:
                    original_samples = frame['sample'].astype(str).copy()
                    frame["sample"] = frame["sample"].map(lambda x: mapping.get(str(x), x))
                    if {'seq', 'library_id', 'read_id'} <= set(frame):
                        from samovar.seqio import _library_scope
                        old = [_library_scope(sample, str(lib)) + '__' + str(read)
                               for sample,lib,read in zip(original_samples,frame.library_id,frame.read_id)]
                        new = [_library_scope(str(sample), str(lib)) + '__' + str(read)
                               for sample,lib,read in zip(frame['sample'],frame.library_id,frame.read_id)]
                        scoped = frame['seq'].astype(str).eq(pd.Series(old, index=frame.index))
                        frame.loc[scoped,'seq'] = pd.Series(new,index=frame.index)[scoped]
                frame.rename(columns={"N_" + old: "N_" + new for old, new in mapping.items()}, inplace=True)
                frame.to_csv(target, index=False)
            else:
                # Hard links avoid a second temporary copy of large FASTQ files.
                # Final merge copies bytes, including for symlinked source reads.
                try:
                    os.link(path.resolve(), target)
                except OSError:
                    shutil.copy2(path, target)


def merge_runs(
    sources: Sequence[PathLike],
    output_dir: PathLike,
    mode: str,
    *,
    force: bool = False,
    prefix_runs: bool = False,
) -> Dict[str, Any]:
    mode_s = canonicalize_mode(mode)
    runs = [as_path(s).expanduser().resolve() for s in sources]
    if len(runs) < 2:
        raise MergeError("samovar merge needs two or more run directories")
    dest = as_path(output_dir).expanduser().resolve()
    for src in runs:
        if not src.is_dir():
            raise MergeError(f"run directory not found: {src}")
        cfg = src / ".log" / "configs" / "config_init.yaml"
        if not cfg.is_file():
            raise MergeError(
                f"{src} has no .log/configs/config_init.yaml "
                "(prepare/exec a source run first)"
            )
        if src == dest or src in dest.parents or dest in src.parents:
            raise MergeError("merge output and source directories must not contain one another")
    if len(set(runs)) != len(runs):
        raise MergeError("source runs must be distinct directories")
    sample_maps = _sample_maps(runs, mode_s, prefix_runs)
    samples = [target for mapping in sample_maps for target in mapping.values()]
    annotators = assert_matching_annotators(runs)
    _check_artifact_compatibility(runs, mode_s)
    if dest.exists() and any(dest.iterdir()):
        if not force:
            raise MergeError(
                f"destination {dest} is not empty (pass --force to replace it)"
            )
        shutil.rmtree(dest)
    dest.mkdir(parents=True, exist_ok=True)

    primary = runs[0]
    _copy_scaffold(primary, dest)
    with ExitStack() as stack:
        staged = []
        for index, (src, mapping) in enumerate(zip(runs, sample_maps), 1):
            stage = Path(stack.enter_context(tempfile.TemporaryDirectory(prefix="samovar-merge-", dir=dest.parent)))
            _stage_run(src, stage, dest, mode_s, mapping, f"run{index}")
            staged.append(stage)
        combined, abundance = _merge_trees(staged, dest, _rels_for_mode(mode_s))
        _write_combined(combined)
        _write_abundance(abundance)
    _rewrite_paths(dest, runs, dest)
    _merge_profiles(runs, dest, mode_s, sample_maps)
    _merge_manifests(runs, dest, mode_s, sample_maps)
    if mode_s == 'regenerated':
        _merge_regeneration_plans(runs, dest, sample_maps)
    from samovar.branch import _copy_tree
    for rel in ('MAG', 'kmer_cluster_models'):
        if (primary / rel).exists():
            _copy_tree(primary / rel, dest / rel)
    _rewrite_paths(dest, runs, dest)
    from samovar.branch import localize_inputs
    localize_inputs(dest, dest)
    pipe = dest / ".log" / "samovar.sh"
    if pipe.is_file():
        write_active_pipeline(dest, "samovar.sh")
    marked = _write_checkpoints(dest, mode_s)
    meta = {
        "mode": mode_s,
        "sources": [str(p) for p in runs],
        "output_dir": str(dest),
        "samples": samples,
        "sample_maps": {str(src): mapping for src, mapping in zip(runs, sample_maps)},
        "source_prepare_args": {str(src): load_prepare_hydra_args(src) for src in runs},
        "annotators": annotators,
        "checkpoints": marked,
        "invalidated": ['resampled_training_table', 'trained_models', 'reprofiled_profiles', 'downstream_reports'],
        "next_step": (
            "viz_initial" if mode_s == "initial" else "viz_regenerated"
        ),
    }
    dest_log = dest / ".log"
    dest_log.mkdir(parents=True, exist_ok=True)
    (dest_log / "merge.yaml").write_text(
        yaml.safe_dump(meta, sort_keys=False), encoding="utf-8"
    )
    return meta


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="samovar merge",
        description=(
            "Combine two or more SamovaR run directories. "
            "Colliding sample names are automatically prefixed by source run. "
            "Mode 'initial' unions initial-stage annotations; "
            "mode 'regenerated' also unions regenerated annotations."
        ),
    )
    parser.add_argument(
        "--mode",
        "-m",
        required=True,
        help="initial | regenerated",
    )
    add_output_dir_argument(parser, required=True)
    parser.add_argument("--prefix-runs", action="store_true",
                        help="Prefix all sample names even when they are already distinct")
    parser.add_argument(
        "--force",
        action="store_true",
        help="Replace the destination if it already exists",
    )
    parser.add_argument(
        "runs",
        nargs="+",
        help="Source run directories (at least two)",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    try:
        meta = merge_runs(
            args.runs,
            args.output_dir,
            args.mode,
            force=bool(args.force),
            prefix_runs=bool(args.prefix_runs),
        )
    except MergeError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    print(
        f"merge ({meta['mode']}): {len(meta['sources'])} runs -> "
        f"{absolute_path(args.output_dir)}; "
        f"next {meta['next_step']}; samples {', '.join(meta['samples']) or '(none)'}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
