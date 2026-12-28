"""Annotation → abundance-like export, with optional per-taxon correction.

Contract group ``export`` (``samovar tools import --type export``). Built-ins:

* ``logistic`` (default on ``samovar prepare``): on a reference Annotation with
  ``true`` / ``taxID_true``, estimate the per-taxon factor
  ``n_true / n_pred`` (logistic-smoothed precision / recall), then
  **multiply** predicted counts by that factor. Taxa that were never seen as
  predictions, or whose recall is below ``--min-efficiency``, are left unchanged.
  The correction is dropped for an annotator if it would lower abundance R² on
  the same reference.
* ``none`` / ``identity`` / ``raw``: count reads as-is.

Custom tools implement ``export(annotation, dest, config)`` and may read a
second Annotation from ``config["reference"]``.
"""

from __future__ import annotations

import sys

import argparse
import importlib.util
import subprocess
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

from samovar.abundance import (
    annotator_name,
    input_to_abundance_tables,
    load_table_input,
    n_sample_columns,
    normalize_abundance_table,
    taxid_annotation_columns,
    write_abundance_dir,
)
from samovar.annotation_convert import dump_builtin, is_builtin_format, parse_export_formats
from samovar.main_config import (
    flags_target_matches,
    iter_tools,
    merge_flag_strings,
    parse_tool_entry,
    tool_flags,
    tool_path,
)
from samovar.parse_annotators import Annotation
from samovar.paths import load_config
from samovar.table_regenerators import extra_flags_argv

PathLike = Union[str, Path]
EXPORT_GROUP = "export"

_BUILTIN_ALIASES = {
    "profile_joint": "profile_joint",
    "profile_ratio": "profile_ratio",
    "logistic": "logistic",
    "logit": "logistic",
    "logreg": "logistic",
    "default": "logistic",
    "none": "identity",
    "identity": "identity",
    "raw": "identity",
    "off": "off",
    "skip": "off",
    "false": "off",
    "0": "off",
}

EXPORT_FLAG_GROUPS = (
    "export",
    "abundance_corrector",
    "abundance_correction",
    "corrector",
    "correction",
    "annotation_export",
)

TRUE_ALIASES = (
    "true",
    "taxID_true",
    "taxid_true",
    "taxID_TRUE",
    "truth",
)
UNCLASSIFIED = {"0", "", "nan", "none", "null", "<na>"}

DEFAULT_MIN_EFFICIENCY = 0.05
DEFAULT_MAX_FACTOR = 4.0
DEFAULT_C = 1.0
DEFAULT_MAX_ITER = 500


class MissingExportError(ValueError):
    """``tools.<name>`` is missing or is not ``--type export``."""


def is_skipped_export(name: Optional[str]) -> bool:
    key = str(name or "").strip().lower().replace("-", "_")
    return _BUILTIN_ALIASES.get(key, key) == "off"


def is_identity_export(name: Optional[str]) -> bool:
    key = str(name or "").strip().lower().replace("-", "_")
    return _BUILTIN_ALIASES.get(key, key) == "identity"


def resolve_export(name: Optional[str]) -> Tuple[str, str]:
    key = str(name or "logistic").strip() or "logistic"
    low = key.lower().replace("-", "_")
    if low in _BUILTIN_ALIASES:
        return "builtin", _BUILTIN_ALIASES[low]
    return "custom", key


def require_known_export(name: Optional[str]) -> str:
    kind, canon = resolve_export(name)
    if kind == "custom":
        lookup_export(canon)
        return canon
    return canon


def flags_apply_to_export(target: str, name: Optional[str] = None) -> bool:
    try:
        kind, canon = resolve_export(name)
    except MissingExportError:
        kind, canon = "custom", name
    names = [canon, name]
    if kind == "builtin" and canon == "logistic":
        names.extend(["logit", "logreg", "default"])
    if kind == "builtin" and canon == "identity":
        names.extend(["none", "raw"])
    return flags_target_matches(target, *names, groups=EXPORT_FLAG_GROUPS)


def is_export_flag_target(target: str) -> bool:
    extra = list(_BUILTIN_ALIASES.keys())
    extra.extend(iter_custom_export_names())
    return flags_target_matches(target, *extra, groups=EXPORT_FLAG_GROUPS)


def iter_custom_export_names(tools: Optional[Dict[str, Any]] = None) -> List[str]:
    mapping = tools if tools is not None else iter_tools(load_config())
    names: List[str] = []
    for name, spec in mapping.items():
        parsed = parse_tool_entry(spec, name)
        if str(parsed[3] or "").strip() != EXPORT_GROUP:
            continue
        if name.lower().replace("-", "_") in _BUILTIN_ALIASES:
            continue
        if tool_path(parsed, name):
            names.append(name)
    return names


def lookup_export(name: str) -> list:
    key = str(name or "").strip()
    if not key:
        raise MissingExportError(
            "Empty export name. Import with "
            "`samovar tools import -n NAME --type export` or use logistic|none."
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
        raise MissingExportError(
            f"export {key!r} is not in the install config. "
            "Register it with `samovar tools import -n "
            f"{key} --exec-path /path/to/script.py --type export`."
        )
    parsed = parse_tool_entry(spec, matched)
    group = str(parsed[3] or "").strip()
    if group != EXPORT_GROUP:
        raise MissingExportError(
            f"tools.{matched} has group {group!r}, expected {EXPORT_GROUP!r}. "
            "Re-import with --type export."
        )
    path = tool_path(parsed, matched)
    if not path:
        raise MissingExportError(
            f"tools.{matched} has an empty path. Re-import with --exec-path."
        )
    return parsed


def attach_export_flags(name: str, config: Dict[str, Any]) -> Dict[str, Any]:
    cfg = dict(config or {})
    kind, canon = resolve_export(name)
    imported = ""
    if kind == "custom":
        spec = lookup_export(canon)
        imported = tool_flags(spec, canon)
    named_map = cfg.get("export_tool_flags") or {}
    named = named_map.get(canon) or named_map.get(name)
    if named is None:
        low = str(canon).lower()
        for key, value in named_map.items():
            if str(key).lower() == low:
                named = value
                break
    cfg["extra_flags"] = merge_flag_strings(
        imported,
        cfg.get("export_flags"),
        named,
        cfg.get("extra_flags"),
    )
    cfg["extra_argv"] = extra_flags_argv(cfg["extra_flags"])
    _apply_export_flag_tokens(cfg)
    cfg["export"] = canon
    return cfg


def _apply_export_flag_tokens(cfg: Dict[str, Any]) -> None:
    argv = list(cfg.get("extra_argv") or [])
    i = 0
    while i < len(argv):
        tok = str(argv[i])
        if tok in {"--min-efficiency", "--min_efficiency", "--floor"} and i + 1 < len(argv):
            cfg["min_efficiency"] = float(argv[i + 1])
            i += 2
            continue
        if tok in {"--max-factor", "--max_factor"} and i + 1 < len(argv):
            cfg["max_factor"] = float(argv[i + 1])
            i += 2
            continue
        if tok in {"--C", "-C"} and i + 1 < len(argv):
            cfg["C"] = float(argv[i + 1])
            i += 2
            continue
        if tok in {"--max-iter", "--max_iter"} and i + 1 < len(argv):
            cfg["max_iter"] = int(argv[i + 1])
            i += 2
            continue
        if tok in {"--n-reads", "--N_reads", "--n_reads"} and i + 1 < len(argv):
            cfg["n_reads"] = int(argv[i + 1])
            i += 2
            continue
        i += 1


def _taxid_str(value: Any) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return "0"
    text = str(value).strip()
    if text.lower() in UNCLASSIFIED:
        return "0"
    try:
        return str(int(float(text)))
    except (TypeError, ValueError):
        return text or "0"


def true_column(frame: pd.DataFrame) -> Optional[str]:
    if frame is None or frame.empty:
        return None
    cols = list(frame.columns)
    for name in TRUE_ALIASES:
        if name in cols:
            return name
    lower = {str(c).lower(): c for c in cols}
    for alias in ("true", "taxid_true", "truth"):
        if alias in lower:
            return lower[alias]
    return None


def normalize_export_frame(frame: pd.DataFrame) -> pd.DataFrame:
    if frame is None or frame.empty:
        return pd.DataFrame()
    work = frame.copy()
    if "read" in work.columns and "seq" not in work.columns:
        work = work.rename(columns={"read": "seq"})
    col = true_column(work)
    if col and col != "true":
        work = work.rename(columns={col: "true"})
    return work


def annotation_frame(data: Any) -> pd.DataFrame:
    if data is None:
        return pd.DataFrame()
    if isinstance(data, Annotation):
        frame = data.DataFrame
        if frame is None or frame.empty:
            return pd.DataFrame()
        work = normalize_export_frame(frame)
        if "true" not in work.columns and getattr(data, "true_annotation", None):
            n = min(len(data.true_annotation), len(work))
            if n:
                work = work.copy()
                work["true"] = list(data.true_annotation)[:n] + [""] * (len(work) - n)
        return work
    if isinstance(data, pd.DataFrame):
        return normalize_export_frame(data)
    return pd.DataFrame()


def as_annotation(data: Any) -> Annotation:
    if isinstance(data, Annotation):
        frame = annotation_frame(data)
        if not frame.empty:
            obj = Annotation.from_long_table(frame)
            obj.abundance_tables = getattr(data, "abundance_tables", None)
            obj.profile_metadata = dict(getattr(data, "profile_metadata", {}))
            return obj
        return data
    if isinstance(data, pd.DataFrame):
        return Annotation.from_long_table(normalize_export_frame(data))
    if data in (None, "", False):
        return Annotation.from_long_table(pd.DataFrame())
    loaded = load_table_input(data)
    frame = annotation_frame(loaded)
    if not frame.empty:
        obj = Annotation.from_long_table(frame)
        obj.abundance_tables = getattr(loaded, "abundance_tables", None)
        obj.profile_metadata = dict(getattr(loaded, "profile_metadata", {}))
        return obj
    return loaded


def _logistic_efficiency(
    true: pd.Series,
    pred: pd.Series,
    *,
    C: float,
    max_iter: int,
    min_efficiency: float,
    n_jobs: int = 1,
    gpu: bool = False,
) -> Dict[str, float]:
    """P(pred == true | true = taxon) via one-hot logistic, else empirical recall."""
    true_s = true.map(_taxid_str)
    pred_s = pred.map(_taxid_str)
    mask = true_s != "0"
    if int(mask.sum()) < 2:
        return {}
    y = (pred_s[mask] == true_s[mask]).astype(int)
    taxa = true_s[mask]
    empirical = y.groupby(taxa).mean().to_dict()
    counts = taxa.value_counts().to_dict()
    rates: Dict[str, float] = {}
    for taxon, rec in empirical.items():
        if taxon == "0":
            continue
        rates[str(taxon)] = float(np.clip(rec, min_efficiency, 1.0))
    if int(y.nunique()) < 2:
        if rates:
            rates["__default__"] = float(np.clip(float(y.mean()), min_efficiency, 1.0))
        return rates
    # pandas 3 stores strings as ArrowStringArray; its .values has no reshape.
    labels = np.asarray(taxa.to_numpy(dtype=object)).reshape(-1, 1)
    try:
        from sklearn.linear_model import LogisticRegression
        from sklearn.preprocessing import OneHotEncoder

        try:
            enc = OneHotEncoder(handle_unknown="ignore", sparse_output=True)
        except TypeError:
            enc = OneHotEncoder(handle_unknown="ignore", sparse=True)
        X = enc.fit_transform(labels)
        from samovar.reprofiling import blas_threads, fit_logistic, use_gpu

        if use_gpu(gpu):
            dense = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
            model = fit_logistic(
                dense,
                y.to_numpy(),
                n_jobs=n_jobs,
                gpu=True,
                C=float(C),
                max_iter=int(max_iter),
            )
        else:
            model = LogisticRegression(
                C=float(C),
                max_iter=int(max_iter),
                solver="lbfgs",
            )
            with blas_threads(n_jobs):
                model.fit(X, y.to_numpy())
        unique = [t for t in enc.categories_[0] if str(t) != "0"]
        if unique:
            probs = model.predict_proba(enc.transform(np.array(unique, dtype=object).reshape(-1, 1)))
            pos = 1 if model.classes_[0] == 0 and len(model.classes_) > 1 else int(np.where(model.classes_ == 1)[0][0]) if 1 in model.classes_ else 0
            for taxon, row in zip(unique, probs):
                rates[str(taxon)] = float(np.clip(row[pos], min_efficiency, 1.0))
    except Exception:
        pass
    if rates:
        weights = [counts.get(t, 1) for t in rates]
        vals = list(rates.values())
        rates["__default__"] = float(
            np.clip(np.average(vals, weights=weights) if weights else np.mean(vals), min_efficiency, 1.0)
        )
    return rates


def fit_taxon_efficiency(
    reference: Any,
    *,
    C: float = DEFAULT_C,
    max_iter: int = DEFAULT_MAX_ITER,
    min_efficiency: float = DEFAULT_MIN_EFFICIENCY,
    n_jobs: int = 1,
    gpu: bool = False,
) -> Dict[str, Dict[str, float]]:
    """``{annotator: {taxid: recall}}`` from a reference Annotation with ``true``."""
    frame = annotation_frame(reference)
    if frame.empty or "true" not in frame.columns:
        return {}
    true = frame["true"]
    columns = []
    for col in taxid_annotation_columns(frame):
        name = annotator_name(col)
        if name.lower() in {"true", "samovar_confidence"}:
            continue
        columns.append((name, col))
    if not columns:
        return {}
    from samovar.reprofiling import training_n_jobs

    jobs = min(training_n_jobs(n_jobs), len(columns))
    # One logistic per annotator. Share the prepare core budget across those fits.
    blas = max(1, training_n_jobs(n_jobs) // jobs)

    def _one(name: str, col: str):
        return name, _logistic_efficiency(
            true,
            frame[col],
            C=C,
            max_iter=max_iter,
            min_efficiency=min_efficiency,
            n_jobs=blas,
            gpu=gpu,
        )

    if jobs == 1:
        pairs = [_one(name, col) for name, col in columns]
    else:
        from joblib import Parallel, delayed

        pairs = Parallel(n_jobs=jobs, prefer="processes")(
            delayed(_one)(name, col) for name, col in columns
        )
    out: Dict[str, Dict[str, float]] = {}
    for name, rates in pairs:
        if rates:
            out[name] = rates
    return out


def apply_taxon_efficiency(
    tables: Dict[str, pd.DataFrame],
    efficiencies: Dict[str, Dict[str, float]],
    *,
    min_efficiency: float = DEFAULT_MIN_EFFICIENCY,
) -> Dict[str, pd.DataFrame]:
    """Divide predicted counts by per-taxon recall (``count / efficiency``)."""
    if not efficiencies:
        return tables
    corrected: Dict[str, pd.DataFrame] = {}
    for name, table in tables.items():
        work = normalize_abundance_table(table)
        rates = efficiencies.get(name) or efficiencies.get(name.lower()) or {}
        if not rates:
            low = str(name).lower()
            for key, value in efficiencies.items():
                if str(key).lower() == low:
                    rates = value
                    break
        if not rates:
            corrected[name] = work
            continue
        default = float(rates.get("__default__", 1.0))
        scale = []
        for tax in work["taxid"].map(_taxid_str):
            if tax == "0":
                scale.append(1.0)
                continue
            eff = float(rates.get(tax, default))
            scale.append(max(eff, min_efficiency))
        denom = np.array(scale, dtype=float)
        denom[denom <= 0] = min_efficiency
        work = apply_abundance_factors(work, dict(zip(work["taxid"].astype(str), 1 / denom)))
        corrected[name] = work.reset_index(drop=True)
    return corrected


def apply_abundance_factors(table, factors):
    """Shared multiplicative correction; unknown taxa keep their observed mass."""
    work = table.copy()
    scale = work["taxid"].astype(str).map(factors).fillna(1).to_numpy(float)
    if not np.isfinite(scale).all() or (scale < 0).any():
        raise ValueError("Abundance correction factors must be finite and nonnegative")
    for col in n_sample_columns(work):
        work[col] = pd.to_numeric(work[col], errors="raise").to_numpy(float) * scale
    return work


def export_profile_ratio(annotation, dest, config=None):
    """Fit/apply independent abundance ratios through the existing export API."""
    import json
    from samovar.profiles import fractions, metadata, compatible, write_profiles
    from samovar.profile_pipeline import align_truth
    cfg = dict(config or {})
    ann = as_annotation(annotation)
    tables = input_to_abundance_tables(ann)
    metas = {name: metadata(getattr(ann, "profile_metadata", {}).get(name, {"rank": "taxid"})) for name in tables}
    reference = cfg.get("reference")
    model_path = Path(cfg.get("profile_model") or (Path(dest) / "profile_ratio.json"))
    model = dict(version=1, method="profile_ratio", profiles={})
    if reference is not None:
        if cfg.get("reference_truth") is None:
            raise ValueError("Profile ratio requires explicit regenerated reference_truth")
        truth, tm = cfg["reference_truth"]
        ref = as_annotation(reference)
        training = input_to_abundance_tables(ref)
        for name, table in training.items():
            rm = metadata(getattr(ref, "profile_metadata", {}).get(name, {"rank": "taxid"}))
            pred, pm, gold, gm = align_truth(table, rm, truth, tm, cfg.get("run_root", "."), cfg)
            compatible(pm, gm)
            if gm["kind"] != "abundance":
                raise ValueError("Presence truth cannot train quantitative profile correction")
            # Zero-read regenerated communities retain profile columns but have
            # no rows in the actual read-derived truth. They add no training mass.
            extra = set(n_sample_columns(pred)) - set(n_sample_columns(gold))
            pred = pred.drop(columns=[col for col in extra if pred[col].eq(0).all()])
            if set(n_sample_columns(pred)) != set(n_sample_columns(gold)):
                raise ValueError("Correction training profile/truth samples differ")
            x = fractions(pred, pm).query("taxid != '0'").set_index("taxid")[n_sample_columns(pred)].sum(axis=1)
            y = fractions(gold, gm).query("taxid != '0'").set_index("taxid")[n_sample_columns(gold)].sum(axis=1)
            factors = {str(tax): float(y.get(tax, 0) / value) for tax, value in x.items() if value > 0}
            model["profiles"][name] = dict(metadata=pm, factors=factors)
    elif model_path.is_file():
        model = json.loads(model_path.read_text())
        if model.get("version") != 1 or model.get("method") != "profile_ratio":
            raise ValueError("Incompatible profile-ratio model; retrain")
    else:
        raise ValueError("Profile ratio needs a trained model or regenerated reference")
    if not isinstance(model.get("profiles"), dict) or not model["profiles"]:
        raise ValueError("Incompatible profile-ratio model schema; retrain")
    if set(tables) != set(model["profiles"]):
        raise ValueError("Profile identities differ from regenerated training profiles")
    for name, saved in model["profiles"].items():
        if not isinstance(saved, dict) or not isinstance(saved.get("metadata"), dict) or not isinstance(saved.get("factors"), dict):
            raise ValueError(f"Invalid profile-ratio model schema for {name}; retrain")
        for factor in saved["factors"].values():
            try:
                value = float(factor)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"Invalid profile-ratio coefficient for {name}") from exc
            if not np.isfinite(value) or value < 0:
                raise ValueError(f"Invalid profile-ratio coefficient for {name}")
    corrected, output_meta = {}, {}
    from samovar.profiles import at_rank
    for name, table in tables.items():
        saved = model["profiles"].get(name)
        if saved is None:
            raise ValueError(f"No regenerated training profile for {name}")
        pm = metas[name]
        table, pm = at_rank(table, pm, saved["metadata"]["rank"], cfg.get("taxdump"))
        compatible(pm, saved["metadata"])
        if pm.get("database") != saved["metadata"].get("database"):
            raise ValueError(f"Training/prediction database differs for profile {name}")
        table = fractions(table, pm).query("taxid != '0'")
        work = apply_abundance_factors(table, saved["factors"])
        cols = n_sample_columns(work)
        # Preserve the observed classified mass; correction must not reassign
        # unknown/unclassified mass to the surviving taxa.
        mass = table[cols].sum()
        work[cols] = work[cols].div(work[cols].sum().replace(0, np.nan)).mul(mass).fillna(0)
        identity = name + "_profile_ratio"
        corrected[identity] = work
        output_meta[identity] = {**pm, "unit": "fraction", "method": "profile_ratio", "source_identity": name}
    write_profiles(dest, corrected, output_meta)
    if reference is not None:
        model_path.parent.mkdir(parents=True, exist_ok=True)
        model_path.write_text(json.dumps(model, indent=2, allow_nan=False) + "\n")
    return Path(dest)


def maybe_attach_samovar_reference(reference: Annotation, model_path: Optional[PathLike]) -> Annotation:
    """Score regenerated reads with a trained reprofiler so SAMOVAR can be corrected."""
    path = Path(str(model_path or "")).expanduser() if model_path else None
    if path is None or not path.is_file():
        return reference
    frame = annotation_frame(reference)
    if frame.empty or "true" not in frame.columns:
        return reference
    if any(annotator_name(c).lower() == "samovar" for c in taxid_annotation_columns(frame)):
        return reference
    try:
        from samovar.reprofiling import predict_taxid
    except Exception:
        return reference
    try:
        scored = predict_taxid(frame, model_path=str(path))
    except Exception:
        return reference
    if "taxid_SAMOVAR" not in scored.columns:
        return reference
    merged = frame.copy()
    merged["taxid_SAMOVAR"] = scored["taxid_SAMOVAR"].values[: len(merged)]
    obj = Annotation.from_long_table(merged)
    obj.abundance_tables = getattr(reference, "abundance_tables", None)
    return obj


def write_export_formats(
    annotation: Annotation,
    dest: PathLike,
    formats: Sequence[str],
    **kwargs: Any,
) -> Path:
    names = parse_export_formats(*list(formats)) or ["abundance"]
    dest_path = Path(dest)
    if len(names) == 1:
        return dump_builtin(annotation, dest_path, names[0], **kwargs)
    dest_path.mkdir(parents=True, exist_ok=True)
    last = dest_path
    for fmt in names:
        last = dump_builtin(annotation, dest_path / fmt, fmt, **kwargs)
    return last


def export_identity(annotation: Annotation, dest: PathLike, config: Optional[Dict[str, Any]] = None) -> Path:
    cfg = dict(config or {})
    tables = input_to_abundance_tables(annotation)
    tables = {k: normalize_abundance_table(v) for k, v in tables.items()}
    annotation.abundance_tables = tables
    formats = parse_export_formats(cfg.get("to") or cfg.get("formats") or "abundance")
    return write_export_formats(
        annotation,
        dest,
        formats,
        n_reads=cfg.get("n_reads"),
        taxdump=cfg.get("taxdump"),
        taxonomy=cfg.get("taxonomy") or "ncbi",
        extra_flags=cfg.get("extra_flags") or "",
        extra_argv=cfg.get("extra_argv") or [],
    )


def export_logistic(annotation: Annotation, dest: PathLike, config: Optional[Dict[str, Any]] = None) -> Path:
    cfg = attach_export_flags("logistic", dict(config or {}))
    min_eff = float(cfg.get("min_efficiency", DEFAULT_MIN_EFFICIENCY))
    reference = cfg.get("reference")
    model_path = cfg.get("model") or cfg.get("model_path")
    if reference is not None:
        ref = as_annotation(reference)
        ref = maybe_attach_samovar_reference(ref, model_path)
        from samovar.reprofiling import training_n_jobs, use_gpu

        rates = fit_taxon_efficiency(
            ref,
            C=float(cfg.get("C", DEFAULT_C)),
            max_iter=int(cfg.get("max_iter", DEFAULT_MAX_ITER)),
            min_efficiency=min_eff,
            n_jobs=training_n_jobs(config=cfg),
            gpu=use_gpu(config=cfg),
        )
    else:
        rates = {}
    tables = input_to_abundance_tables(annotation)
    tables = apply_taxon_efficiency(tables, rates, min_efficiency=min_eff)
    annotation.abundance_tables = tables
    formats = parse_export_formats(cfg.get("to") or cfg.get("formats") or "abundance")
    dest_path = Path(dest)
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    if rates:
        meta = dest_path / "taxon_efficiency.json" if dest_path.suffix else dest_path / "taxon_efficiency.json"
        if dest_path.suffix.lower() in {".csv", ".tsv", ".txt"}:
            meta = dest_path.with_name("taxon_efficiency.json")
        try:
            import json

            meta.parent.mkdir(parents=True, exist_ok=True)
            meta.write_text(json.dumps(rates, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        except OSError:
            pass
    return write_export_formats(
        annotation,
        dest,
        formats,
        n_reads=cfg.get("n_reads"),
        taxdump=cfg.get("taxdump"),
        taxonomy=cfg.get("taxonomy") or "ncbi",
        extra_flags=cfg.get("extra_flags") or "",
        extra_argv=cfg.get("extra_argv") or [],
    )


def _load_python_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(f"samovar_export_{name}", path)
    if spec is None or spec.loader is None:
        return None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _custom_export(annotation: Annotation, dest: Path, config: Dict[str, Any], spec: list, name: str) -> Path:
    path = Path(tool_path(spec, name))
    if path.suffix.lower() == ".py" and path.is_file():
        module = _load_python_module(path, name)
        fn = getattr(module, "export", None) if module is not None else None
        cls = getattr(module, "Exporter", None) or getattr(module, "AbundanceCorrector", None) if module is not None else None
        if not callable(fn) and cls is not None:
            try:
                inst = cls()
            except Exception:
                inst = None
            if inst is not None:
                fn = getattr(inst, "export", None) or getattr(inst, "run", None)
        if callable(fn):
            written = fn(annotation, dest, config)
            if isinstance(written, dict) and written:
                first = next(iter(written.values()))
                if isinstance(first, pd.DataFrame):
                    annotation.abundance_tables = {
                        str(k): normalize_abundance_table(v) for k, v in written.items()
                    }
                    return write_export_formats(
                        annotation,
                        dest,
                        parse_export_formats(config.get("to") or "abundance"),
                        n_reads=config.get("n_reads"),
                        taxdump=config.get("taxdump"),
                        taxonomy=config.get("taxonomy") or "ncbi",
                    )
            return Path(written) if written else dest
    dest.mkdir(parents=True, exist_ok=True)
    tmp_in = dest / ".annotation.csv"
    frame = annotation_frame(annotation)
    if not frame.empty:
        frame.to_csv(tmp_in, index=False)
    typed_input = dest / ".input_profiles"
    if getattr(annotation, "profile_metadata", None):
        dump_builtin(annotation, typed_input, "abundance")
    cmd = [str(path), "-i", str(typed_input if typed_input.is_dir() else tmp_in if tmp_in.is_file() else dest), "-o", str(dest)]
    reference = config.get("reference")
    if reference is not None:
        ref_path = Path(str(getattr(reference, "path", "") or ""))
        if not ref_path.is_file() and not ref_path.is_dir():
            ref_dir = dest / ".reference"
            ref_ann = as_annotation(reference)
            dump_builtin(ref_ann, ref_dir, "abundance")
            frame = annotation_frame(ref_ann)
            if not frame.empty:
                csv = ref_dir / "combined_annotation_table.csv"
                csv.parent.mkdir(parents=True, exist_ok=True)
                frame.to_csv(csv, index=False)
                cmd.extend(["-r", str(csv)])
            else:
                cmd.extend(["-r", str(ref_dir)])
        else:
            cmd.extend(["-r", str(ref_path)])
    extra = list(config.get("extra_argv") or extra_flags_argv(config.get("extra_flags")))
    cmd.extend(extra)
    subprocess.check_call(cmd)
    return dest


def _load_export_abundance(source: Any, *, truth=False) -> Optional[Annotation]:
    """Count disk annotations in bounded chunks without retaining read-level data."""
    from samovar.annotation_io import annotation_csv_paths, iter_annotation_chunks
    from samovar.annotation_columns import is_tax_column

    if not isinstance(source, (str, Path)):
        return None
    path = Path(source)
    if path.is_dir():
        if not annotation_csv_paths(path):
            return None
        keep = lambda c: c in {'sample', 'true'} if truth else c == 'sample' or is_tax_column(c)
        # A partial cleanup can leave an arbitrary subset of sample files.
        chunks = iter_annotation_chunks(path, usecols=keep, prefer_combined=path.name == "regenerated_annotations")
    elif path.is_file():
        header = pd.read_csv(path, nrows=0)
        columns = ['true'] if truth and 'true' in header else taxid_annotation_columns(header)
        if 'seq' not in header or not columns:
            return None
        if 'sample' in header:
            columns.append('sample')
        chunks = pd.read_csv(path, usecols=columns, chunksize=20_000, dtype={'sample': str})
    else:
        return None
    tables: Dict[str, pd.DataFrame] = {}
    usable_truth = False
    for chunk in chunks:
        if truth:
            if 'true' not in chunk or not chunk['true'].notna().all():
                return None
            labels = chunk['true'].astype(str)
            if not labels.str.fullmatch(r'[0-9]+').all():
                return None
            usable_truth |= labels.ne('0').any()
            chunk = chunk.rename(columns={'true': 'taxID_truth'})
        for name, table in input_to_abundance_tables(as_annotation(chunk)).items():
            if name in tables:
                table = pd.concat([tables[name], table], ignore_index=True)
                table = table.groupby('taxid', as_index=False, sort=True).sum()
            tables[name] = table
    if truth and not usable_truth:
        return None
    ann = Annotation.from_abundance_tables(tables)
    if path.is_dir() and not truth:
        from samovar.profiles import read_profiles
        profiles, meta = read_profiles(path)
        if not profiles and path.name.endswith('_annotations'):
            profiles, meta = read_profiles(path.with_name(path.name.replace('_annotations', '_profiles')))
        if profiles:
            ann.add_profiles(profiles, meta)
    return ann


def run_export(
    name: Optional[str],
    annotation: Any,
    dest: PathLike,
    config: Optional[Dict[str, Any]] = None,
) -> Optional[Path]:
    kind, canon = resolve_export(name)
    if canon == "off":
        return None
    cfg = attach_export_flags(canon if kind == "custom" else name or canon, dict(config or {}))
    formats = parse_export_formats(cfg.get("to") or cfg.get("formats") or "abundance")
    ann = None
    if kind == "builtin" and canon in {"identity", "logistic"} and all(
        is_builtin_format(fmt) and fmt != "annotation" for fmt in formats
    ):
        ann = _load_export_abundance(annotation)
    if ann is None:
        ann = as_annotation(annotation)
    dest_path = Path(dest)
    if kind == "builtin" and canon == "identity":
        return export_identity(ann, dest_path, cfg)
    if kind == "builtin" and canon == "logistic":
        return export_logistic(ann, dest_path, cfg)
    if kind == "builtin" and canon == "profile_ratio":
        return export_profile_ratio(ann, dest_path, cfg)
    if kind == "builtin" and canon == "profile_joint":
        from samovar.profile_joint import export
        return export(ann, dest_path, cfg)
    spec = lookup_export(canon)
    return _custom_export(ann, dest_path, cfg, spec, canon)


def export_run_dir(
    output_dir: PathLike,
    *,
    stage: str,
    source: PathLike,
    dest: Optional[PathLike] = None,
    config: Optional[Dict[str, Any]] = None,
) -> Optional[Path]:
    """Export one annotation directory from a SAMOVAR run."""
    cfg = dict(config or {})
    root = Path(output_dir)
    src = Path(source)
    if not src.is_absolute():
        src = root / src
    out = Path(dest) if dest else root / "exports" / stage
    name = cfg.get("export") or cfg.get("corrector") or "logistic"
    reference = cfg.get("reference")
    if reference in (None, "", False):
        regen = root / "regenerated_annotations"
        if regen.is_dir():
            reference = regen
    model = cfg.get("model") or cfg.get("model_path")
    if model in (None, "", False):
        joblib = root / "reprofiled_annotations" / "trained_model.joblib"
        if joblib.is_file():
            model = joblib
    cfg["reference"] = reference
    cfg["model"] = model
    cfg["stage"] = stage
    return run_export(name, src, out, cfg)


def _correction_metrics(a: pd.DataFrame, b: pd.DataFrame) -> dict:
    """Mean canonical profile metrics over shared samples."""
    from samovar.profiles import metadata
    from samovar.scores import profile_scores

    pred = normalize_abundance_table(a)
    truth = normalize_abundance_table(b)
    cols = [col for col in n_sample_columns(pred) if col in n_sample_columns(truth)]
    if not cols:
        return {"l1_norm": float("nan"), "r2": float("nan")}
    scores = profile_scores(
        pred[["taxid", *cols]],
        truth[["taxid", *cols]],
        metadata(),
        metadata(),
    )
    return {name: float(scores[name].mean()) for name in ("l1_norm", "r2")}


def _correction_row(name, table, corrected, truth):
    work = normalize_abundance_table(table)
    cols = n_sample_columns(work)
    row = {"annotator": name, "raw_reads": float(work[cols].sum().sum()) if cols else 0.0}
    if truth is not None:
        raw = _correction_metrics(table, truth)
        row["L1_raw"] = raw["l1_norm"]
        row["R2_raw"] = raw["r2"]
        if name in corrected:
            logistic = _correction_metrics(corrected[name], truth)
            row["L1_logistic"] = logistic["l1_norm"]
            row["R2_logistic"] = logistic["r2"]
            row["delta_L1"] = row["L1_raw"] - row["L1_logistic"]
            row["delta_R2"] = row["R2_logistic"] - row["R2_raw"]
    return row


def compare_correction(run_dir: Path, dest: Path) -> pd.DataFrame:
    initial = as_annotation(run_dir / "initial_annotations")
    regenerated = as_annotation(run_dir / "regenerated_annotations")
    if regenerated.DataFrame.empty or "true" not in regenerated.DataFrame:
        raise ValueError("Correction comparison requires regenerated per-read annotations with truth")
    from samovar.profile_pipeline import _truth_from_true_column
    truth_info = _truth_from_true_column(run_dir, "initial")
    if truth_info is None:
        raise ValueError("Correction comparison requires initial per-read truth; regenerated truth is training data")
    truth = truth_info[0]
    model = run_dir / "reprofiled_annotations" / "trained_model.joblib"
    ref = maybe_attach_samovar_reference(regenerated, model if model.is_file() else None)
    rates = fit_taxon_efficiency(ref, C=DEFAULT_C, min_efficiency=DEFAULT_MIN_EFFICIENCY, n_jobs=1)
    # Recall correction is read-level; independent organism profiles have
    # different units and are handled by the profile correction contract.
    raw = input_to_abundance_tables(Annotation.from_long_table(initial.DataFrame))
    corrected = apply_taxon_efficiency(raw, rates, min_efficiency=0.05)
    rows = [_correction_row(name, table, corrected, truth) for name, table in raw.items()]
    repro = run_dir / "reprofiled_annotations"
    if repro.is_dir():
        ensemble = as_annotation(repro)
        frame = ensemble.DataFrame
        if frame is not None and not frame.empty and "sample" in frame.columns:
            frame = frame.copy()
            frame["sample"] = (
                frame["sample"].astype(str).str.replace(r"_reprofiled$", "", regex=True)
            )
            ensemble = Annotation.from_long_table(frame)
        ens_tables = input_to_abundance_tables(ensemble)
        ens_corr = apply_taxon_efficiency(ens_tables, rates, min_efficiency=0.05)
        for name, table in ens_tables.items():
            if str(name).lower() == "samovar":
                rows.append(_correction_row(name, table, ens_corr, truth))
                raw[name] = table
                if name in ens_corr:
                    corrected[name] = ens_corr[name]
    summary = pd.DataFrame(rows)
    dest.mkdir(parents=True, exist_ok=True)
    summary.to_csv(dest / "comparison.csv", index=False)
    _plot_correction(
        summary,
        dest / "comparison_L1.png",
        "L1_raw",
        "L1_logistic",
        "L1 (relative abundance vs true)",
        "Abundance L1 vs true (classified taxids)",
    )
    _plot_correction(
        summary,
        dest / "comparison_R2.png",
        "R2_raw",
        "R2_logistic",
        "R² (relative abundance vs true)",
        "Abundance R² vs true (classified taxids)",
    )
    return summary


def _plot_correction(
    summary: pd.DataFrame,
    dest: Path,
    raw_col: str,
    logi_col: str,
    ylabel: str,
    title: str,
) -> None:
    if summary.empty or raw_col not in summary.columns:
        return
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = summary["annotator"].astype(str).tolist()
    raw = summary[raw_col].tolist()
    logi = summary[logi_col].tolist() if logi_col in summary.columns else [0] * len(raw)
    x = range(len(names))
    width = 0.35
    fig, ax = plt.subplots(figsize=(max(6, 1.4 * len(names)), 4.2))
    ax.bar([i - width / 2 for i in x], raw, width, label="raw counts", color="#fdae6b")
    ax.bar([i + width / 2 for i in x], logi, width, label="logistic correction", color="#3182bd")
    ax.set_xticks(list(x))
    ax.set_xticklabels(names, rotation=30, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend()
    fig.tight_layout()
    dest.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(dest, dpi=150)
    plt.close(fig)


def score_correction_main(argv=None) -> int:
    """Public scoring entry point for raw vs logistic-corrected profiles."""
    parser = argparse.ArgumentParser(prog="samovar score correction")
    parser.add_argument("--output-dir", "--output_dir", dest="run", required=True)
    parser.add_argument("--dest", required=True, help="Comparison CSV and figures directory")
    args = parser.parse_args(argv)
    try:
        result = compare_correction(Path(args.run), Path(args.dest))
    except ValueError as exc:
        parser.error(str(exc))
    print(result.to_string(index=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="samovar export-abundance",
        description=(
            "Annotation → abundance-like tables (abundance, kraken2, cami). "
            "Default method: logistic per-taxon recall correction. "
            "Custom tools: samovar tools import --type export."
        ),
    )
    parser.add_argument("-i", "--input", dest="source", required=True, help="Annotation dir or table")
    parser.add_argument("-o", "--output", dest="dest", required=True, help="Destination dir")
    parser.add_argument(
        "-r",
        "--reference",
        default="",
        help="Reference Annotation with taxID_true / true (usually regenerated_annotations)",
    )
    parser.add_argument(
        "--export",
        "--corrector",
        dest="export",
        default="logistic",
        help="logistic (default), none/identity, or an imported --type export name",
    )
    parser.add_argument(
        "--to",
        dest="formats",
        action="append",
        default=None,
        help="Output format (repeatable): abundance, kraken2, cami, …",
    )
    parser.add_argument("--model", dest="model", default="", help="trained_model.joblib for SAMOVAR correction")
    parser.add_argument("--taxdump", default="", help="Taxdump for kraken2 / cami")
    parser.add_argument("--taxonomy", default="ncbi", help="ncbi or gtdb")
    parser.add_argument("--config", dest="config_yaml", default="", help="YAML from prepare (export flags)")
    parser.add_argument("--output_dir", dest="output_dir", default="", help="Run directory (fills reference/model)")
    parser.add_argument("--stage", default="", help="Export stage label (initial/regenerated/reprofiled)")
    parser.add_argument("--n-reads", dest="n_reads", type=int, default=None)
    parser.add_argument(
        "--flags",
        default="",
        help='Extra flags, e.g. "--min-efficiency 0.05 --C 1"',
    )
    return parser


def _load_yaml(path: str) -> Dict[str, Any]:
    if not path:
        return {}
    target = Path(path)
    if not target.is_file():
        return {}
    import yaml

    data = yaml.safe_load(target.read_text(encoding="utf-8")) or {}
    return data if isinstance(data, dict) else {}


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(None if argv is None else list(argv))
    yaml_cfg = _load_yaml(str(args.config_yaml or ""))
    name = args.export or yaml_cfg.get("export") or yaml_cfg.get("corrector") or "logistic"
    formats = parse_export_formats(args.formats, yaml_cfg.get("export_formats"), yaml_cfg.get("to"))
    cfg: Dict[str, Any] = dict(yaml_cfg)
    cfg["export"] = name
    cfg["to"] = formats or ["abundance"]
    cfg["export_flags"] = merge_flag_strings(cfg.get("export_flags"), args.flags)
    cfg["export_tool_flags"] = cfg.get("export_tool_flags") or {}
    if args.n_reads is not None:
        cfg["n_reads"] = args.n_reads
    if args.taxdump:
        cfg["taxdump"] = args.taxdump
    elif yaml_cfg.get("export_taxdump"):
        cfg["taxdump"] = yaml_cfg.get("export_taxdump")
    if args.taxonomy:
        cfg["taxonomy"] = args.taxonomy
    elif yaml_cfg.get("export_taxonomy"):
        cfg["taxonomy"] = yaml_cfg.get("export_taxonomy")
    if args.reference:
        cfg["reference"] = args.reference
    if args.model:
        cfg["model"] = args.model
    root = args.output_dir or yaml_cfg.get("output_dir") or ""
    if root:
        written = export_run_dir(
            root,
            stage=args.stage or "export",
            source=args.source,
            dest=args.dest,
            config=cfg,
        )
    else:
        written = run_export(name, args.source, args.dest, cfg)
    if written is None:
        return 0
    print(written)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
