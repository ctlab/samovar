"""ML reprofilers: builtins (RF / AdaBoost / ensemble) plus imported tools.

Train on regenerated annotation tables (known ``true`` taxid) and optional
community ground-truth abundance tables, then profile the initial annotation
tables. Custom tools: ``samovar tools import --type ml``.
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import pandas as pd
import yaml

from samovar.main_config import (
    flags_target_matches,
    iter_tools,
    merge_flag_strings,
    parse_tool_entry,
    tool_flags,
    tool_path,
)
from samovar.memory import read_csv_memmap
from samovar.paths import load_config
from samovar.reprofiling import (
    GpuNotSupported,
    annotator_taxid_columns,
    fit_logistic,
    load_read_features,
    merge_read_features,
    plot_roc_curves,
    predict_taxid,
    preprocess_data,
    preprocess_for_model,
    save_model,
    gpu_training_support,
    train_models,
    training_n_jobs,
    use_gpu,
    RFC2_N_ESTIMATORS,
)
from samovar.table_regenerators import extra_flags_argv

REPROFILER_GROUP = "reprofiler"
# ``samovar prepare`` with no ``--reprofiler`` trains rfc2.
DEFAULT_REPROFILER = "rfc2"
PathLike = Union[str, Path]

_BUILTIN_ALIASES = {
    "ensemble": "ensemble",
    "samovar": "ensemble",
    "default": "ensemble",
    "both": "ensemble",
    "random_forest": "random_forest",
    "rf": "random_forest",
    "randomforest": "random_forest",
    "rfc2": "rfc2",
    "random_forest_2": "rfc2",
    "randomforest2": "rfc2",
    "adaboost": "adaboost",
    "ada": "adaboost",
    "regeneration_chain": "regeneration_chain",
    "linear": "linear",
    "logistic": "linear",
    "logistic_regression": "linear",
    "logreg": "linear",
}

REPROFILER_FLAG_GROUPS = (
    "reprofiler",
    "reprofiling",
    "reprofile",
    "ml",
)


class MissingReprofilerError(ValueError):
    """``tools.<name>`` is missing or is not a reprofiler."""


class EmptyReprofileError(ValueError):
    """No trained reprofile. The true column is not copied into taxid_SAMOVAR."""


@dataclass
class ReprofileResult:
    """Tables to write plus the trained model (and optional extras)."""

    tables: Dict[str, pd.DataFrame]
    model: Any = None
    models: Optional[Dict[str, Any]] = None
    metrics: Optional[Dict[str, float]] = None
    feature_cols: Optional[List[str]] = None
    extras: Dict[str, Any] = field(default_factory=dict)


def resolve_reprofiler(name: Optional[str]) -> Tuple[str, str]:
    key = str(name or DEFAULT_REPROFILER).strip() or DEFAULT_REPROFILER
    low = key.lower().replace("-", "_")
    if low in _BUILTIN_ALIASES:
        return "builtin", _BUILTIN_ALIASES[low]
    return "custom", key


def require_known_reprofiler(name: Optional[str]) -> str:
    kind, canon = resolve_reprofiler(name)
    if kind == "custom":
        lookup_reprofiler(canon)
        return canon
    return canon


def flags_apply_to_reprofiler(target: str, name: Optional[str] = None) -> bool:
    try:
        kind, canon = resolve_reprofiler(name)
    except MissingReprofilerError:
        kind, canon = "custom", name
    names = [canon, name]
    if kind == "builtin":
        if canon == "random_forest":
            names.extend(["rf", "randomforest"])
        if canon == "rfc2":
            names.extend(["random_forest_2", "randomforest2"])
        if canon == "adaboost":
            names.extend(["ada"])
        if canon == "ensemble":
            names.extend(["samovar", "default", "both"])
        if canon == "linear":
            names.extend(["logistic", "logistic_regression", "logreg"])
    return flags_target_matches(target, *names, groups=REPROFILER_FLAG_GROUPS)


def is_reprofiler_flag_target(target: str) -> bool:
    extra = list(_BUILTIN_ALIASES.keys())
    extra.extend(iter_custom_reprofiler_names())
    return flags_target_matches(target, *extra, groups=REPROFILER_FLAG_GROUPS)


def iter_custom_reprofiler_names(tools: Optional[Dict[str, List[str]]] = None) -> List[str]:
    mapping = tools if tools is not None else iter_tools(load_config())
    names: List[str] = []
    for name, spec in mapping.items():
        parsed = parse_tool_entry(spec, name)
        if str(parsed[3] or "").strip() != REPROFILER_GROUP:
            continue
        if name.lower() in _BUILTIN_ALIASES:
            continue
        if tool_path(parsed, name):
            names.append(name)
    return names


def lookup_reprofiler(name: str) -> list:
    key = str(name or "").strip()
    if not key:
        raise MissingReprofilerError(
            "Empty reprofiler name. Import with "
            "`samovar tools import -n NAME --type ml` or use ensemble|random_forest|rfc2|adaboost|linear|regeneration_chain."
        )
    tools = iter_tools(load_config())
    spec = tools.get(key)
    matched = key
    if spec is None:
        low = key.lower()
        for stored, value in tools.items():
            if stored.lower() == low:
                spec = value
                matched = stored
                break
    if spec is None:
        raise MissingReprofilerError(
            f"reprofiler {key!r} is not in the install config. "
            "Register it with `samovar tools import -n "
            f"{key} --exec-path /path/to/script.py --type ml`."
        )
    parsed = parse_tool_entry(spec, matched)
    group = str(parsed[3] or "").strip()
    if group != REPROFILER_GROUP:
        raise MissingReprofilerError(
            f"tools.{matched} has group {group!r}, expected {REPROFILER_GROUP!r}. "
            "Re-import with --type ml (or --type reprofiler)."
        )
    path = tool_path(parsed, matched)
    if not path:
        raise MissingReprofilerError(
            f"tools.{matched} has an empty path. Re-import with --exec-path."
        )
    return parsed


def attach_reprofiler_flags(name: str, config: Dict[str, Any]) -> Dict[str, Any]:
    cfg = dict(config or {})
    kind, canon = resolve_reprofiler(name)
    imported = ""
    if kind == "custom":
        spec = lookup_reprofiler(canon)
        imported = tool_flags(spec, canon)
    named_map = cfg.get("reprofiler_tool_flags") or {}
    named = named_map.get(canon) or named_map.get(name)
    if named is None:
        low = str(canon).lower()
        for key, value in named_map.items():
            if str(key).lower() == low:
                named = value
                break
    cfg["extra_flags"] = merge_flag_strings(
        imported,
        cfg.get("reprofiler_flags"),
        named,
        cfg.get("extra_flags"),
    )
    cfg["extra_argv"] = extra_flags_argv(cfg["extra_flags"])
    from samovar.tool_spec import seed_from_argv

    seed = seed_from_argv(cfg["extra_argv"], cfg.get("seed"))
    if seed is not None:
        cfg["seed"] = seed

    return cfg


def load_csv_tables(
    directory: Optional[PathLike],
    *,
    skip_prefixes: Sequence[str] = ("combined_annotation_table",),
) -> Dict[str, pd.DataFrame]:
    if not directory:
        return {}
    root = Path(directory)
    if not root.is_dir():
        return {}
    skip = tuple(skip_prefixes)
    tables: Dict[str, pd.DataFrame] = {}
    for path in sorted(root.glob("*.csv")):
        if any(path.name.startswith(prefix) for prefix in skip):
            continue
        tables[path.stem] = read_csv_memmap(path)
    return tables


def load_initial_tables(directory: Optional[PathLike]) -> Dict[str, pd.DataFrame]:
    """Per-sample annotation CSVs, or one combined table split on ``sample``.

    ``combined_annotation_table`` is not a sample. When it is the only CSV,
    each ``sample`` value becomes its own table and that column is dropped,
    matching files laid out as ``S1.csv`` and ``S2.csv``.
    """
    tables = {p.stem: read_csv_memmap(p) for p in iter_annotation_csvs(directory)}
    if tables or not directory:
        return tables
    root = Path(directory)
    if not root.is_dir():
        return {}
    for path in iter_annotation_csvs(root, skip_prefixes=()):
        frame = read_csv_memmap(path)
        if frame is None or frame.empty:
            continue
        if "sample" not in frame.columns:
            tables[path.stem] = frame
            continue
        for sample, group in frame.groupby("sample", sort=False):
            key = str(sample)
            part = group.drop(columns=["sample"]).reset_index(drop=True)
            if key in tables:
                tables[key] = pd.concat([tables[key], part], ignore_index=True)
            else:
                tables[key] = part
    return tables


def iter_annotation_csvs(
    directory: Optional[PathLike],
    *,
    skip_prefixes: Sequence[str] = ("combined_annotation_table",),
):
    """Annotation CSV paths under ``directory``, validated from headers only."""
    if not directory:
        return
    root = Path(directory)
    if not root.is_dir():
        return
    skip = tuple(skip_prefixes)
    from samovar.annotation_io import annotation_csv_paths
    for path in annotation_csv_paths(root):
        if any(path.name.startswith(prefix) for prefix in skip):
            continue
        yield path


def _profile_frame(raw: pd.DataFrame, model, *, features_df, classify_unclassified: bool) -> pd.DataFrame:
    from samovar.regeneration_chain import RegenerationChain
    if isinstance(model, RegenerationChain):
        # The model consumes joint calls and their provenance only.
        return predict_taxid(raw, model_path=model)
    df = merge_read_features(raw, features_df)
    result = predict_taxid(df, model_path=model)
    if not classify_unclassified:
        taxid_cols = annotator_taxid_columns(df)
        if taxid_cols:
            numeric = df[taxid_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
            mask = (numeric == 0).all(axis=1)
            result.loc[mask, "taxid_SAMOVAR"] = 0
            result.loc[mask, "taxid_SAMOVAR_confidence"] = 0
    return result


def stream_profile_csv(
    path: Path,
    model,
    dest: Path,
    *,
    features_df=None,
    classify_unclassified: bool = False,
) -> int:
    """Profile one annotation CSV in row chunks and append the reprofiled rows."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    first = True
    written = 0
    model, chunks = _profile_csv_reader(path, model)
    for chunk in chunks:
        result = _profile_frame(
            chunk,
            model,
            features_df=features_df,
            classify_unclassified=classify_unclassified,
        )
        if 'sample' not in result:
            result['sample'] = path.name.split('.')[0]
        result.to_csv(dest, index=False, mode="w" if first else "a", header=first)
        first = False
        written += len(result)
    if first:
        pd.DataFrame().to_csv(dest, index=False)
    else:
        from samovar.annotation_io import write_annotation_artifact
        write_annotation_artifact(dest, 'prediction', written)
    return written


def _profile_csv_reader(path, model):
    """Keep categorical strings (including leading zeros) across CSV chunks."""
    if isinstance(model, (str, Path)):
        import joblib

        model = joblib.load(model)
    schema = getattr(model, "samovar_preprocessing_", {})
    dtype = {col: str for col, categories in schema.get("features", {}).items()
             if categories is not None}
    dtype.update(sample=str, seq=str)
    from samovar.regeneration_chain import RegenerationChain
    reader = pd.read_csv(path, chunksize=20_000, dtype=dtype)
    if not isinstance(model, RegenerationChain):
        return model, reader

    from samovar.stage_report import run_config_near
    sources = run_config_near(Path(path).parent)

    def with_context():
        for chunk in reader:
            chunk.attrs["source_tools"] = sources
            yield chunk

    return model, with_context()


def stream_profile_dir(
    initial_dir: PathLike,
    model,
    output_dir: PathLike,
    *,
    features_df=None,
    classify_unclassified: bool = False,
    samples=None,
) -> List[Path]:
    """Apply ``model`` to each initial CSV and release it before the next file."""
    dest = Path(output_dir)
    if Path(initial_dir).resolve() == dest.resolve():
        raise ValueError("Initial annotations and prediction outputs need different directories")
    dest.mkdir(parents=True, exist_ok=True)
    written = []
    paths = list(iter_annotation_csvs(initial_dir))
    if paths:
        for path in paths:
            if samples is not None:
                written.extend(_stream_profile_combined(
                    path, model, dest, samples=samples, features_df=features_df,
                    classify_unclassified=classify_unclassified,
                ))
                continue
            stem = _reprofiled_stem(path.stem)
            count = stream_profile_csv(
                path,
                model,
                dest / f"{stem}.csv",
                features_df=features_df,
                classify_unclassified=classify_unclassified,
            )
            if count:
                written.append(dest / f"{stem}.csv")
        return written
    root = Path(initial_dir)
    for path in iter_annotation_csvs(root, skip_prefixes=()):
        written.extend(_stream_profile_combined(
            path,
            model,
            dest,
            samples=samples,
            features_df=features_df,
            classify_unclassified=classify_unclassified,
        ))
    return written


def _stream_profile_combined(
    path: Path,
    model,
    dest: Path,
    *,
    features_df=None,
    classify_unclassified: bool = False,
    samples=None,
) -> List[Path]:
    """Split one combined table by ``sample`` into ``{sample}_reprofiled.csv``."""
    seen = {}
    model, chunks = _profile_csv_reader(path, model)
    for chunk in chunks:
        if "sample" not in chunk.columns:
            sample = path.stem if samples is not None else path.stem.split(".")[0]
            groups = [(sample, chunk)]
        else:
            groups = list(chunk.groupby("sample", sort=False))
        for sample, group in groups:
            if samples is not None and str(sample) not in samples:
                continue
            raw = group
            result = _profile_frame(
                raw,
                model,
                features_df=features_df,
                classify_unclassified=classify_unclassified,
            )
            key = str(sample)
            if 'sample' not in result:
                result['sample'] = key
            out = dest / f"{_reprofiled_stem(key)}.csv"
            first = key not in seen
            result.to_csv(out, index=False, mode="w" if first else "a", header=first)
            seen[key] = seen.get(key, 0) + len(result)
    from samovar.annotation_io import write_annotation_artifact
    for key, rows in seen.items():
        write_annotation_artifact(dest / f"{_reprofiled_stem(key)}.csv", 'prediction', rows)
    return [dest / f"{_reprofiled_stem(key)}.csv" for key in seen]


def load_regenerated_table(path: Optional[PathLike]) -> pd.DataFrame:
    if not path:
        return pd.DataFrame()
    target = Path(path)
    # Batch combine keeps per-sample tables, whereas incremental finalize
    # materializes this aggregate. Both are valid regeneration outputs.
    if not target.exists() and target.name == "combined_annotation_table.csv":
        target = target.parent
    if target.is_file():
        return read_csv_memmap(target)
    if target.is_dir():
        combined = target / "combined_annotation_table.csv"
        if combined.is_file():
            return pd.read_csv(combined)
        parts = sorted(target.glob("*.annotation.csv"))
        frames = []
        for path in parts:
            try:
                frames.append(pd.read_csv(path))
            except Exception:
                continue
        if not frames:
            frames = list(load_csv_tables(target).values())
        if frames:
            return pd.concat(frames, ignore_index=True)
    return pd.DataFrame()


def profile_tables_with_model(
    initial: Dict[str, pd.DataFrame],
    model: Any,
    *,
    features_df=None,
    classify_unclassified: bool = False,
) -> Dict[str, pd.DataFrame]:
    out: Dict[str, pd.DataFrame] = {}
    for stem, raw in initial.items():
        out[_reprofiled_stem(stem)] = _profile_frame(
            raw,
            model,
            features_df=features_df,
            classify_unclassified=classify_unclassified,
        )
        if 'sample' not in out[_reprofiled_stem(stem)]:
            out[_reprofiled_stem(stem)]['sample'] = stem
    return out


def _emit_profiles(initial, model, config: Dict[str, Any]):
    """Profile a provided dict, or one CSV at a time from ``initial_dir``.

    The directory path writes files and returns ``wrote=True`` so the caller
    does not load those tables back.
    """
    features_df = (config or {}).get("features_df")
    classify = bool((config or {}).get("classify_unclassified"))
    if initial is not None:
        return profile_tables_with_model(
            initial, model, features_df=features_df, classify_unclassified=classify
        ), False
    src = (config or {}).get("initial_dir")
    if not src:
        return {}, False
    paths = stream_profile_dir(
        src,
        model,
        (config or {}).get("output_dir") or ".",
        samples=(config or {}).get("initial_samples"),
        features_df=features_df,
        classify_unclassified=classify,
    )
    config.setdefault("prediction_paths", []).extend(paths)
    return {}, bool(paths)


def _reprofiled_stem(stem: str) -> str:
    root = Path(stem).name.split(".")[0]
    if root.endswith("_reprofiled"):
        return root
    return f"{root}_reprofiled"


def write_reprofile_result(result: ReprofileResult, output_dir: PathLike) -> Path:
    dest = Path(output_dir)
    dest.mkdir(parents=True, exist_ok=True)
    if result.model is not None:
        save_model(result.model, str(dest / "trained_model.joblib"))
    for stem, table in (result.tables or {}).items():
        name = f"{_reprofiled_stem(stem)}.csv"
        table.to_csv(dest / name, index=False)
        from samovar.annotation_io import write_annotation_artifact
        write_annotation_artifact(dest / name, 'prediction', len(table))
    if result.tables:
        from samovar.annotation_io import write_prediction_manifest
        write_prediction_manifest(dest, [dest / f"{_reprofiled_stem(stem)}.csv" for stem in result.tables])
    return dest


def apply_saved_reprofiler(
    *,
    model_path: PathLike,
    initial_dir: PathLike,
    output_dir: PathLike,
    config: Optional[Dict[str, Any]] = None,
) -> ReprofileResult:
    """Profile initial tables with a previously trained joblib (no fitting)."""
    cfg = dict(config or {})
    if cfg.get("features") and cfg.get("features_df") is None:
        cfg["features_df"] = load_read_features(cfg.get("features"))
    src_model = Path(model_path)
    if not src_model.is_file():
        raise FileNotFoundError(f"trained reprofiler model not found: {src_model}")
    dest = Path(output_dir)
    dest.mkdir(parents=True, exist_ok=True)
    if not any(iter_annotation_csvs(initial_dir, skip_prefixes=())):
        raise FileNotFoundError(f"no initial annotation CSVs under {initial_dir}")
    cfg["output_dir"] = str(dest)
    cfg["initial_dir"] = str(initial_dir)
    import joblib
    from samovar.regeneration_chain import RegenerationChain, write_chain_profiles
    fitted = joblib.load(src_model)
    _tables, wrote = _emit_profiles(None, fitted, cfg)
    if wrote and isinstance(fitted, RegenerationChain):
        write_chain_profiles(cfg['prediction_paths'], dest)
    if wrote:
        from samovar.annotation_io import write_prediction_manifest
        write_prediction_manifest(dest, cfg['prediction_paths'])
    copied = dest / "trained_model.joblib"
    if src_model.resolve() != copied.resolve():
        shutil.copy2(src_model, copied)
    return ReprofileResult(tables={}, model=str(copied), extras={"wrote_tables": wrote})


def _coerce_result(value: Any, initial: Dict[str, pd.DataFrame]) -> ReprofileResult:
    if isinstance(value, ReprofileResult):
        return value
    if isinstance(value, dict):
        tables = value.get("tables") or value.get("profiles") or {}
        return ReprofileResult(
            tables=tables,
            model=value.get("model"),
            models=value.get("models"),
            metrics=value.get("metrics"),
            feature_cols=value.get("feature_cols"),
            extras={k: v for k, v in value.items() if k not in {
                "tables", "profiles", "model", "models", "metrics", "feature_cols"
            }},
        )
    raise TypeError(
        f"reprofile() must return ReprofileResult or dict, got {type(value).__name__}"
    )


_RFC2_FLAG_MAP = {
    "--n_estimators": ("n_estimators", int),
    "--n-estimators": ("n_estimators", int),
    "--min_confidence": ("min_confidence", float),
    "--min-confidence": ("min_confidence", float),
    "--min_class_count": ("min_class_count", int),
    "--min-class-count": ("min_class_count", int),
}


def _rfc2_flag_values(argv: Sequence[str]) -> Dict[str, Any]:
    """Read RFC2 contract flags from a ``--flags ml "..."`` string.

    Any number of contract flags may appear. Tokens that are not part of this
    contract stay in ``extra_argv`` and do not stop the run.
    """
    extra = list(argv or [])
    out: Dict[str, Any] = {}
    i = 0
    while i < len(extra):
        token = str(extra[i])
        flag, inline = (token.split("=", 1) if token.startswith("--") and "=" in token else (token, None))
        mapped = _RFC2_FLAG_MAP.get(flag)
        if mapped is None:
            i += 1
            continue
        key, caster = mapped
        if inline is None:
            if i + 1 >= len(extra):
                raise ValueError(f"RFC2 flag {flag} needs a value")
            inline = extra[i + 1]
            i += 2
        else:
            i += 1
        try:
            out[key] = caster(inline)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"RFC2 flag {flag} has invalid value {inline!r}") from exc
    return out


def _linear_flag_values(argv: Sequence[str]) -> Dict[str, Any]:
    extra = list(argv or [])
    out: Dict[str, Any] = {"C": 1.0, "max_iter": 500, "use_priors": False}
    i = 0
    while i < len(extra):
        tok = extra[i]
        if tok in {"--C", "-C"} and i + 1 < len(extra):
            out["C"] = float(extra[i + 1])
            i += 2
            continue
        if tok in {"--max-iter", "--max_iter"} and i + 1 < len(extra):
            out["max_iter"] = int(extra[i + 1])
            i += 2
            continue
        if tok in {"--use-priors", "--use_priors"}:
            out["use_priors"] = True
            i += 1
            continue
        i += 1
    return out


def _priors_from_ground_truth(tables: Dict[str, pd.DataFrame]) -> Optional[Dict[int, float]]:
    counts: Dict[int, float] = {}
    total = 0.0
    for table in tables.values():
        if table is None or table.empty or "taxid" not in table.columns:
            continue
        n_cols = [c for c in table.columns if str(c).startswith("N_")]
        if not n_cols:
            continue
        for _, row in table.iterrows():
            try:
                taxid = int(row["taxid"])
            except (TypeError, ValueError):
                continue
            n = float(pd.to_numeric(row[n_cols], errors="coerce").fillna(0).sum())
            counts[taxid] = counts.get(taxid, 0.0) + n
            total += n
    if total <= 0 or len(counts) < 2:
        return None
    return {k: v / total for k, v in counts.items()}


def reprofile_linear(
    regenerated: pd.DataFrame,
    ground_truth: Dict[str, pd.DataFrame],
    initial: Dict[str, pd.DataFrame],
    config: Dict[str, Any],
) -> ReprofileResult:
    """Logistic regression builtin (same contract as imported ML tools)."""
    cfg = dict(config or {})
    flags = _linear_flag_values(cfg.get("extra_argv") or extra_flags_argv(cfg.get("extra_flags")))
    seed = 42 if cfg.get("seed") is None else int(cfg.get("seed"))
    features_df = cfg.get("features_df")
    df = preprocess_data(regenerated)
    if df.empty or "true" not in df.columns:
        raise EmptyReprofileError(
            "Reprofiler 'linear' has no usable training truth. "
            "Refusing to copy the true column into taxid_SAMOVAR."
        )
    output_dir = Path(cfg.get("output_dir") or ".")
    output_dir.mkdir(parents=True, exist_ok=True)
    feature_cols = sorted([c for c in df.columns if c not in {"seq", "true"}])
    kwargs: Dict[str, Any] = {
        "C": flags["C"],
        "max_iter": flags["max_iter"],
        "random_state": seed,
        "solver": "lbfgs",
    }
    if flags["use_priors"] and _priors_from_ground_truth(ground_truth or {}):
        kwargs["class_weight"] = "balanced"
    model = fit_logistic(
        df[feature_cols],
        df["true"],
        n_jobs=training_n_jobs(config=cfg),
        gpu=use_gpu(config=cfg),
        **kwargs,
    )
    model.samovar_preprocessing_ = df.attrs["samovar_preprocessing"]
    tables, wrote = _emit_profiles(initial, model, cfg)
    save_model(model, str(output_dir / "trained_model.joblib"))
    return ReprofileResult(
        tables=tables,
        model=model,
        models={"LogisticRegression": model},
        feature_cols=feature_cols,
        extras={"wrote_tables": wrote},
    )


def run_builtin_reprofiler(
    name: str,
    regenerated: pd.DataFrame,
    ground_truth: Dict[str, pd.DataFrame],
    initial: Dict[str, pd.DataFrame],
    config: Dict[str, Any],
) -> ReprofileResult:
    cfg = dict(config or {})
    if name == "regeneration_chain":
        import json
        from samovar.regeneration_chain import RegenerationChain

        flags = argparse.ArgumentParser(prog="regeneration_chain", allow_abbrev=False)
        flags.add_argument("--min-posterior", type=float, default=0.0)
        options = flags.parse_args(cfg.get("extra_argv", []))
        plan = cfg.get("regeneration_plan")
        if plan is None:
            source = Path(cfg.get("regenerated_path") or "")
            parent = source if source.is_dir() else source.parent
            path = parent.parent / "regenerated/.regeneration.json"
            if not path.is_file():
                raise ValueError("regeneration_chain requires a regenerated library manifest and plan")
            plan = json.loads(path.read_text())
        model = RegenerationChain.fit(regenerated, plan, minimum=options.min_posterior)
        tables, wrote = _emit_profiles(initial, model, cfg)
        return ReprofileResult(tables=tables, model=model, feature_cols=list(model.columns),
                               extras={"wrote_tables": wrote})
    if str(name or "").lower().replace("-", "_") in {
        "linear",
        "logistic",
        "logistic_regression",
        "logreg",
    }:
        return reprofile_linear(regenerated, ground_truth, initial, cfg)
    _ = ground_truth
    validation = merge_read_features(regenerated.copy(), cfg.get("features_df"))
    if cfg.get("samovar_cluster_levels"):
        validation.attrs["samovar_cluster_levels"] = cfg["samovar_cluster_levels"]
    if "seq" in validation.columns:
        validation = validation.drop(columns=["seq"])
    if "true" in validation.columns:
        validation = validation.dropna(subset=["true"])
    canon = str(name or "").lower().replace("-", "_")
    if validation.empty or "true" not in validation.columns:
        raise EmptyReprofileError(
            f"Reprofiler {canon!r} has no usable training truth. "
            "Refusing to copy the true column into taxid_SAMOVAR."
        )
    output_dir = Path(cfg.get("output_dir") or ".")
    output_dir.mkdir(parents=True, exist_ok=True)
    seed = 42 if cfg.get("seed") is None else int(cfg.get("seed"))
    gpu = use_gpu(config=cfg)
    if canon == "rfc2" and not cfg.get("no_gpu"):
        reason = gpu_training_support("RandomForest")
        if reason is None:
            gpu = True
        elif gpu:
            raise GpuNotSupported(reason)
        else:
            print(f"Warning: rfc2 is training on CPU. {reason}", file=sys.stderr)
            gpu = False
    rfc2_flags = _rfc2_flag_values(cfg.get("extra_argv") or []) if canon == "rfc2" else {}
    n_estimators = rfc2_flags.get("n_estimators", cfg.get("n_estimators"))
    if n_estimators is None:
        n_estimators = RFC2_N_ESTIMATORS if canon == "rfc2" else 100
    try:
        best, models, metrics, feature_cols = train_models(
            validation,
            random_state=seed,
            methods=name,
            n_jobs=training_n_jobs(config=cfg),
            gpu=gpu,
            abstain=canon == "rfc2",
            n_estimators=int(n_estimators),
            min_class_count=rfc2_flags.get("min_class_count", cfg.get("min_class_count")),
            min_confidence=rfc2_flags.get("min_confidence", cfg.get("min_confidence")),
        )
    except ValueError as exc:
        raise EmptyReprofileError(
            f"Reprofiler {canon!r} training failed: {exc}. "
            "Refusing to copy the true column into taxid_SAMOVAR."
        ) from exc
    tables, wrote = _emit_profiles(initial, best, cfg)
    processed = preprocess_for_model(validation, best)
    try:
        X = processed.reindex(columns=feature_cols, fill_value=0)
        plot_roc_curves(models, X, processed["true"], output_dir=str(output_dir))
    except Exception:
        pass
    return ReprofileResult(
        tables=tables,
        model=best,
        models=models,
        metrics=metrics,
        feature_cols=feature_cols,
        extras={"wrote_tables": wrote},
    )


def _align_ml_tables(regenerated, initial, initial_dir):
    """Union tax/feature columns before train and apply."""
    import warnings

    from samovar.annotation_io import align_contract_columns, comparable_contract_names

    frames = [regenerated if isinstance(regenerated, pd.DataFrame) else pd.DataFrame()]
    keys = []
    if isinstance(initial, dict):
        for key, table in initial.items():
            if isinstance(table, pd.DataFrame):
                frames.append(table)
                keys.append(key)
    elif initial_dir:
        root = Path(initial_dir)
        if root.is_dir():
            seen = []
            known = set(comparable_contract_names(frames[0].columns))
            paths = list(iter_annotation_csvs(root))
            if not paths:
                paths = list(iter_annotation_csvs(root, skip_prefixes=()))
            for path in paths:
                try:
                    header = pd.read_csv(path, nrows=0)
                except Exception:
                    continue
                for name in comparable_contract_names(header.columns):
                    if name not in known:
                        known.add(name)
                        seen.append(name)
            if seen:
                work = frames[0].copy()
                for name in seen:
                    work[name] = 0 if name.lower().startswith("taxid_") else ""
                warnings.warn(
                    "Initial annotations have columns missing from the regenerated "
                    "table (" + ", ".join(seen) + "). They are filled with 0 so both "
                    "sides share one ML feature set.",
                    UserWarning,
                    stacklevel=2,
                )
                frames[0] = work
    aligned = align_contract_columns(*frames)
    regen = aligned[0]
    if not keys:
        return regen, initial
    return regen, {key: aligned[i + 1] for i, key in enumerate(keys)}


def _group_modes(block: Mapping[str, Any]) -> Dict[str, str]:
    default = str(block.get("mode") or "").strip().lower()
    modes: Dict[str, str] = {}
    for group in block.get("groups") or []:
        name = str(group.get("name") or "")
        mode = str(group.get("mode") or default).strip().lower()
        if mode not in {"separate", "finetune"}:
            raise ValueError(f"group {name or '?'} needs mode separate or finetune")
        modes[name] = mode
    return modes


def _training_rows(frame: pd.DataFrame) -> pd.DataFrame:
    drop = [column for column in ("draw_id", "source_row", "resampling_group") if column in frame.columns]
    return frame.drop(columns=drop)


def _initial_for_group(initial: Mapping[str, pd.DataFrame], samples) -> Dict[str, pd.DataFrame]:
    if not isinstance(initial, Mapping) or not initial:
        raise ValueError("grouped reprofile needs the initial sample tables")
    wanted = {str(sample) for sample in samples}
    chosen: Dict[str, pd.DataFrame] = {}
    for key, table in initial.items():
        if str(key) in wanted:
            chosen[key] = table
            wanted.discard(str(key))
    if wanted:
        raise ValueError("group samples have no initial table: " + ", ".join(sorted(wanted)))
    return chosen


def _fit_finetuned_linear(base_rows: pd.DataFrame, group_rows: pd.DataFrame, seed: int):
    """Continue one linear model on a group's rows. A fresh fit is not a substitute."""
    import copy

    from sklearn.linear_model import SGDClassifier

    base = preprocess_data(base_rows)
    schema = base.attrs.get("samovar_preprocessing")
    part = preprocess_data(group_rows, preprocessing=schema)
    features = sorted(column for column in base.columns if column != "true")
    model = SGDClassifier(loss="log_loss", random_state=int(seed), max_iter=1000, tol=1e-3)
    model.partial_fit(base[features], base["true"], classes=pd.unique(base["true"]))
    continued = copy.deepcopy(model)
    continued.partial_fit(part[features], part["true"])
    continued.samovar_preprocessing_ = schema
    return continued


def _save_group_model(model, output_dir: Path, name: str, report) -> None:
    if model is None:
        return
    if report is not None:
        model.samovar_resampling_ = report
    single = output_dir / "trained_model.joblib"
    save_model(model, str(output_dir / f"trained_model_{name}.joblib"))
    if single.exists():
        single.unlink()


def _run_grouped_reprofiler(
    kind: str,
    canon: str,
    regenerated: pd.DataFrame,
    ground_truth: Dict[str, pd.DataFrame],
    initial: Mapping[str, pd.DataFrame],
    config: Dict[str, Any],
    modes: Dict[str, str],
    report,
) -> ReprofileResult:
    import json

    from samovar.resample import group_distributions, StreamedInitial

    block = config["resampling"]
    output_dir = Path(config.get("output_dir") or ".")
    output_dir.mkdir(parents=True, exist_ok=True)
    streamed = isinstance(initial, StreamedInitial)
    if streamed:
        initial.write_distributions(output_dir / "group_distributions.json")
        distributions = {}
    else:
        distributions = group_distributions(initial, block["groups"], block.get("columns") or [])
        (output_dir / "group_distributions.json").write_text(
            json.dumps(distributions, indent=2, sort_keys=True) + "\n", encoding="utf-8",
        )
    aligned, aligned_initial = _align_ml_tables(regenerated, None if streamed else dict(initial), config.get("initial_dir"))
    if "resampling_group" not in aligned.columns:
        raise ValueError("grouped training needs a resampling_group column")
    base_rows = _training_rows(aligned)
    seed = 42 if config.get("seed") is None else int(config["seed"])
    tables: Dict[str, pd.DataFrame] = {}
    models: Dict[str, Any] = {}
    for group in block["groups"]:
        name = str(group["name"])
        rows = aligned[aligned["resampling_group"].astype(str) == name]
        train_rows = _training_rows(rows)
        subset = None if streamed else _initial_for_group(aligned_initial, group["samples"])
        group_config = dict(config, initial_samples={str(sample) for sample in group["samples"]})
        if modes[name] == "finetune":
            model = _fit_finetuned_linear(base_rows, train_rows, seed)
            predicted, _ = _emit_profiles(subset, model, group_config)
        elif kind == "builtin":
            piece = run_builtin_reprofiler(canon, train_rows, ground_truth, subset, group_config)
            model = piece.model
            predicted = piece.tables
        else:
            piece = _run_custom(canon, train_rows, ground_truth, subset, config)
            model = piece.model
            predicted = piece.tables
        _save_group_model(model, output_dir, name, report)
        models[name] = model
        tables.update(predicted or {})
    return ReprofileResult(
        tables=tables,
        model=None,
        models=models,
        extras={"distributions": distributions, "wrote_tables": streamed},
    )


def run_reprofiler(
    name: Optional[str],
    *,
    regenerated: Optional[pd.DataFrame] = None,
    regenerated_path: Optional[PathLike] = None,
    ground_truth: Optional[Dict[str, pd.DataFrame]] = None,
    ground_truth_dir: Optional[PathLike] = None,
    initial: Optional[Dict[str, pd.DataFrame]] = None,
    initial_dir: Optional[PathLike] = None,
    output_dir: PathLike,
    config: Optional[Dict[str, Any]] = None,
) -> ReprofileResult:
    kind, canon = resolve_reprofiler(name)
    if initial_dir and Path(initial_dir).resolve() == Path(output_dir).resolve():
        raise ValueError("Initial annotations and prediction outputs need different directories")
    cfg = attach_reprofiler_flags(canon if kind == "custom" else canon, dict(config or {}))
    cfg["prediction_paths"] = []
    cfg["output_dir"] = str(output_dir)
    cfg["seed"] = 42 if cfg.get("seed") is None else int(cfg.get("seed"))
    if initial_dir:
        cfg["initial_dir"] = str(initial_dir)
    if regenerated_path:
        cfg["regenerated_path"] = str(regenerated_path)
    if ground_truth_dir:
        cfg["ground_truth_dir"] = str(ground_truth_dir)

    regen = regenerated if regenerated is not None else load_regenerated_table(
        regenerated_path
    )
    truth = ground_truth if ground_truth is not None else load_csv_tables(
        ground_truth_dir, skip_prefixes=()
    )
    if canon == "regeneration_chain" and cfg.get("resampling"):
        raise ValueError("regeneration_chain needs original, unresampled reference events")
    resampling_report = None
    resampling_initial = initial
    block = cfg.get("resampling") if isinstance(cfg.get("resampling"), dict) else None
    group_list = (block or {}).get("groups") or []
    group_modes = _group_modes(block) if group_list else {}
    if group_list and str(cfg.get("mode") or "").strip().lower() == "benchmark":
        raise ValueError("benchmark mode does not train or apply group correction models")
    if group_list and any(mode == "finetune" for mode in group_modes.values()):
        if not (kind == "builtin" and canon == "linear"):
            raise ValueError(f"finetune is not supported for reprofiler {canon}")
    from contextlib import ExitStack

    with ExitStack() as stack:
        if block:
            if resampling_initial is None:
                if kind == "builtin" and str(block.get("tool") or "builtin") in {"builtin", "native", "default"}:
                    from samovar.resample import StreamedInitial
                    resampling_initial = StreamedInitial(initial_dir, group_list, block.get("columns") or [], Path(output_dir) / ".tmp")
                    stack.callback(resampling_initial.close)
                else:
                    resampling_initial = load_initial_tables(initial_dir)
            from samovar.resample import apply_resampling

            regen, resampling_report = apply_resampling(
                regen,
                resampling_initial,
                cfg,
                output_dir,
            )
            cfg["selected_regenerated_path"] = str(
                Path(output_dir) / "resampled_training_table.csv"
            )
        cfg["features_df"] = cfg.get("features_df")
        if cfg.get("features") and cfg["features_df"] is None:
            cfg["features_df"] = load_read_features(cfg.get("features"))
        if group_list:
            init = resampling_initial if resampling_initial is not None else {}
            result = _run_grouped_reprofiler(
                kind, canon, regen, truth, init, cfg, group_modes, resampling_report
            )
        else:
            if kind == "builtin":
                init = initial
            else:
                init = resampling_initial if resampling_initial is not None else load_initial_tables(initial_dir)
            if canon != "regeneration_chain":
                regen, init = _align_ml_tables(regen, init, initial_dir)
            # Use the full fitted vocabulary, including clusters absent from regenerated reads.
            from samovar.kmer_cluster import cluster_levels_for_run
            levels = cluster_levels_for_run(Path(output_dir).parent, regen.columns)
            if levels:
                regen.attrs["samovar_cluster_levels"] = levels
                cfg["samovar_cluster_levels"] = levels

            if kind == "builtin":
                result = run_builtin_reprofiler(canon, regen, truth, init, cfg)
            else:
                result = _run_custom(canon, regen, truth, init, cfg)
        if result.model is not None and resampling_report is not None:
            result.model.samovar_resampling_ = resampling_report
        wrote = bool((result.extras or {}).get("wrote_tables"))
        if not result.tables and not wrote:
            raise EmptyReprofileError(
                f"Reprofiler {canon!r} returned no tables. "
                "Refusing to copy the true column into taxid_SAMOVAR."
            )
        if result.tables:
            write_reprofile_result(result, output_dir)
        elif result.model is not None:
            save_model(result.model, str(Path(output_dir) / "trained_model.joblib"))
        if canon == "regeneration_chain":
            from samovar.regeneration_chain import write_chain_profiles
            paths = cfg['prediction_paths'] or [Path(output_dir) / (_reprofiled_stem(s) + ".csv")
                                               for s in result.tables]
            write_chain_profiles(paths, output_dir)
        if cfg['prediction_paths']:
            from samovar.annotation_io import write_prediction_manifest
            write_prediction_manifest(output_dir, cfg['prediction_paths'])
        try:
            from samovar.feature_importance import maybe_score_reprofiler, resolve_abundance_inputs

            initial_ab, regen_ab = resolve_abundance_inputs(
                cfg, regenerated_tables=truth, output_dir=output_dir
            )
            maybe_score_reprofiler(
                result,
                annotation=regen,
                initial_abundance=initial_ab,
                regenerated_abundance=regen_ab,
                config=cfg,
            )
        except Exception as exc:
            print(f"[feature-importance] skipped: {exc}", file=sys.stderr)
        return result


def _run_custom(
    name: str,
    regenerated: pd.DataFrame,
    ground_truth: Dict[str, pd.DataFrame],
    initial: Dict[str, pd.DataFrame],
    config: Dict[str, Any],
) -> ReprofileResult:
    spec = lookup_reprofiler(name)
    path = Path(tool_path(spec, name)).expanduser()
    py_fn = _try_python_callable(path, name)
    if py_fn is not None:
        raw = py_fn(regenerated, ground_truth, initial, config)
        return _coerce_result(raw, initial)
    return _run_cli_reprofiler(path, regenerated, ground_truth, initial, config)


def _try_python_callable(path: Path, name: str) -> Optional[Callable]:
    if path.suffix.lower() != ".py" or not path.is_file():
        return None
    try:
        spec = importlib.util.spec_from_file_location(
            f"samovar_custom_reprofiler_{name}", path
        )
        if spec is None or spec.loader is None:
            return None
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
    except Exception:
        return None
    fn = getattr(module, "reprofile", None)
    if callable(fn):
        return fn
    cls = getattr(module, "Reprofiler", None) or getattr(module, "ReprofilerModel", None)
    if cls is None:
        return None
    try:
        inst = cls()
    except Exception:
        return None
    run = getattr(inst, "reprofile", None) or getattr(inst, "run", None)
    return run if callable(run) else None


def _run_cli_reprofiler(
    path: Path,
    regenerated: pd.DataFrame,
    ground_truth: Dict[str, pd.DataFrame],
    initial: Dict[str, pd.DataFrame],
    config: Dict[str, Any],
) -> ReprofileResult:
    output_dir = Path(config.get("output_dir") or ".")
    output_dir.mkdir(parents=True, exist_ok=True)
    from tempfile import TemporaryDirectory
    scratch = output_dir / '.tmp'
    scratch.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix='reprofiler_', dir=scratch) as temporary:
        tmp = Path(temporary)
        prediction_dir = tmp / "predictions"
        prediction_dir.mkdir()
        regen_path = tmp / "regenerated.csv"
        gt_dir = tmp / "ground_truth"
        init_dir = tmp / "initial"
        gt_dir.mkdir(exist_ok=True)
        init_dir.mkdir(exist_ok=True)
        regenerated.to_csv(regen_path, index=False)
        for stem, table in ground_truth.items():
            table.to_csv(gt_dir / f"{stem}.csv", index=False)
        for stem, table in initial.items():
            table.to_csv(init_dir / f"{stem}.csv", index=False)
        cmd = [
            str(path),
            "--regenerated",
            str(regen_path),
            "--ground-truth",
            str(gt_dir),
            "--initial",
            str(init_dir),
            "-o",
            str(prediction_dir),
        ]
        extra = list(config.get("extra_argv") or extra_flags_argv(config.get("extra_flags")))
        cmd.extend(extra)
        if path.suffix.lower() == ".py":
            cmd = [sys.executable, *cmd]
        subprocess.run(cmd, check=True)
        from samovar.annotation_io import annotation_csv_paths
        tables = {p.stem: read_csv_memmap(p) for p in annotation_csv_paths(prediction_dir)}
        model_path = prediction_dir / "trained_model.joblib"
        import joblib
        model = joblib.load(model_path) if model_path.is_file() else None
        return ReprofileResult(tables=tables, model=model)


def load_reprofiler_config(path: Optional[PathLike]) -> Dict[str, Any]:
    if not path:
        return {}
    file = Path(path)
    if not file.is_file():
        return {}
    data = yaml.safe_load(file.read_text(encoding="utf-8")) or {}
    return data if isinstance(data, dict) else {}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="SamovaR ML reprofiling")
    parser.add_argument(
        "--reprofiling_dir",
        "-r",
        dest="initial_dir",
        help="Initial annotation tables to profile",
    )
    parser.add_argument(
        "--initial",
        dest="initial_dir_alt",
        default=None,
        help="Alias of --reprofiling_dir",
    )
    parser.add_argument(
        "--validation_file",
        "-v",
        dest="regenerated",
        help="Regenerated annotation table (known true taxid)",
    )
    parser.add_argument(
        "--regenerated",
        dest="regenerated_alt",
        default=None,
        help="Alias of --validation_file",
    )
    parser.add_argument(
        "--ground-truth",
        "--ground_truth",
        dest="ground_truth",
        default=None,
        help="Directory of abundance CSVs used to generate regenerated metagenomes",
    )
    parser.add_argument("--output_dir", "-o", required=True)
    parser.add_argument(
        "--reprofiler",
        "--ml",
        dest="reprofiler",
        default=None,
        help="rfc2 (default)|random_forest|ensemble|adaboost|linear|regeneration_chain or an imported --type ml name",
    )
    parser.add_argument("--config", default="", help="config_reprofiling.yaml from prepare")
    parser.add_argument(
        "--classify-unclassified",
        action="store_true",
        help="Classify reads where every annotator taxid is 0",
    )
    parser.add_argument("--features", "-f", default=None)
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument(
        "--cores",
        "--threads",
        dest="cores",
        type=int,
        default=None,
        help="Training threads (samovar prepare --cores)",
    )
    parser.add_argument(
        "--gpu",
        action="store_true",
        help="Train on GPU (cuML). AdaBoost has no GPU fit. rfc2 uses the GPU unless --no-gpu is set.",
    )
    parser.add_argument(
        "--no-gpu",
        action="store_true",
        help="Train rfc2 on CPU. Other reprofilers already stay on CPU unless --gpu is set.",
    )
    from samovar.memory import add_mem_argument

    add_mem_argument(parser)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    cfg = load_reprofiler_config(args.config)
    initial_dir = args.initial_dir or args.initial_dir_alt or cfg.get("initial_dir")
    regenerated = args.regenerated or args.regenerated_alt or cfg.get("regenerated_path")
    if not initial_dir:
        print("Error: --reprofiling_dir / --initial is required", file=sys.stderr)
        return 1
    if not regenerated:
        print("Error: --validation_file / --regenerated is required", file=sys.stderr)
        return 1
    name = args.reprofiler or cfg.get("reprofiler") or DEFAULT_REPROFILER
    if args.seed is not None:
        cfg["seed"] = args.seed
    if args.classify_unclassified:
        cfg["classify_unclassified"] = True
    if args.features:
        cfg["features"] = args.features
    if args.cores is not None:
        cfg["cores"] = int(args.cores)
    if args.gpu:
        cfg["gpu"] = True
    if getattr(args, "no_gpu", False):
        cfg["no_gpu"] = True
        cfg["gpu"] = False
    from samovar.memory import memory_limit_mb

    limit = memory_limit_mb(args.mem_mb if args.mem_mb is not None else cfg.get("mem_mb"))
    cfg["mem_mb"] = limit
    os.environ["SAMOVAR_MEM_MB"] = str(limit)
    cfg.setdefault("seed", 42)
    try:
        require_known_reprofiler(name)
        run_reprofiler(
            name,
            regenerated_path=regenerated,
            ground_truth_dir=args.ground_truth or cfg.get("ground_truth_dir"),
            initial_dir=initial_dir,
            output_dir=args.output_dir,
            config=cfg,
        )
    except (MissingReprofilerError, EmptyReprofileError, GpuNotSupported, subprocess.CalledProcessError, FileNotFoundError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
