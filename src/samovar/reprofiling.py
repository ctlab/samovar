import pandas as pd
import numpy as np
import importlib
import inspect
from contextlib import contextmanager
from joblib import Parallel, delayed
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.ensemble import RandomForestClassifier, AdaBoostClassifier
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import LabelEncoder
from sklearn.metrics import roc_curve, auc
from sklearn.multiclass import OneVsRestClassifier
from sklearn.tree import DecisionTreeClassifier
import matplotlib.pyplot as plt
import joblib
import os
import re
import sys
from typing import Any, Optional
from collections import Counter

from samovar.memory import parallel_jobs, predict_threads, proba_chunk_rows, read_csv_memmap
from samovar.annotation_columns import IDENTITY_COLUMNS, is_tax_column

def _tool_name_from_column(col: str) -> Optional[str]:
    """Extract annotator name from taxid/taxID column labels, never from feat_."""
    parts = _tax_column_parts(col)
    return parts[0] if parts else None


_MANGLED_COLUMN_SUFFIX = re.compile(r"(?:\.{2,}|\.)\d+$")


def _tax_column_parts(col: str) -> Optional[tuple]:
    """``(tool, discriminator)`` for a tax column.

    ``feat_`` stays untouched, so assembly MAG columns are not merged.
    A pandas duplicate tail (``taxID_kaiju...2``) is not a second database.
    ``taxID_kraken2_0`` and ``taxID_kraken2_1`` stay different discriminators.
    """
    name = str(col)
    low = name.lower()
    if low.startswith("feat_") or "confidence" in low:
        return None
    match = re.match(r"taxid[_./]*(.+)$", low)
    if not match:
        return None
    rest = _MANGLED_COLUMN_SUFFIX.sub("", match.group(1))
    rest = re.sub(r"[^a-z0-9_]+", "_", rest).strip("_")
    tool_match = re.match(r"([a-z][a-z0-9]*)(?:_(.+))?$", rest)
    if not tool_match:
        return None
    tool = tool_match.group(1)
    if tool in {"samovar", "true", "length", "sample", "read", "feat"}:
        return None
    return tool, tool_match.group(2) or ""


def merge_read_features(df: pd.DataFrame, features_df: pd.DataFrame) -> pd.DataFrame:
    """Join per-read features (fastq_annotator) onto an annotation table."""
    if features_df is None or features_df.empty:
        return df
    feats = features_df.copy()
    if "read_id" in feats.columns and "seq" not in feats.columns:
        feats = feats.rename(columns={"read_id": "seq"})
    if "seq" not in df.columns or "seq" not in feats.columns:
        return df
    return pd.merge(df, feats, on="seq", how="left")


def load_read_features(path: Optional[str]) -> Optional[pd.DataFrame]:
    """Load a TSV/CSV of per-read features, or None if missing."""
    if not path or not os.path.exists(path):
        return None
    sep = "\t" if str(path).endswith((".tsv", ".txt")) else ","
    if sep != ",":
        return pd.read_csv(path, sep=sep)
    from samovar.memory import memmap_min_bytes, read_csv_memmap

    if os.path.getsize(path) < memmap_min_bytes():
        return pd.read_csv(path, sep=sep)
    return read_csv_memmap(path)


def annotator_taxid_columns(df: pd.DataFrame) -> list:
    """Return annotator taxid columns, ignoring SAMOVAR outputs and confidence."""
    return [col for col in df.columns if _tool_name_from_column(col) is not None]


def _legacy_short_tax_name(tool: str, discs, legacy_names) -> bool:
    """Old models stored one ``taxid_<tool>`` column for every database of that tool."""
    if not legacy_names:
        return False
    short = f"taxid_{tool}"
    if short not in legacy_names:
        return False
    return not any(disc and f"taxid_{tool}_{disc}" in legacy_names for disc in discs)


def _tax_output_groups(tool: str, items, legacy_names) -> dict:
    discs = {disc for _, disc in items}
    if _legacy_short_tax_name(tool, discs, legacy_names):
        return {f"taxid_{tool}": [col for col, _ in items]}
    if len(discs) == 1:
        disc = next(iter(discs))
        if disc == "" or disc.isdigit():
            return {f"taxid_{tool}": [col for col, _ in items]}
        return {f"taxid_{tool}_{disc}": [col for col, _ in items]}
    groups = {}
    for col, disc in items:
        name = f"taxid_{tool}" if not disc else f"taxid_{tool}_{disc}"
        groups.setdefault(name, []).append(col)
    return groups


def standardize_taxid_columns(df, legacy_names=None):
    """Standardize tax columns without merging different databases.

    One Kraken2 run (``taxID_kraken2_0``) stays ``taxid_kraken2``.
    Two runs (``taxID_kraken2_0`` and ``taxID_kraken2_1``) stay two features.
    Pandas duplicate tails (``taxID_kaiju...2``) still coalesce.
    A model trained on the old short name still receives that one column.
    ``feat_`` columns, including assembly MAG ids, are left as they are.
    """
    df = df.copy()
    grouped = {}
    for col in list(df.columns):
        parts = _tax_column_parts(col)
        if parts is None:
            continue
        grouped.setdefault(parts[0], []).append((col, parts[1]))

    for tool, items in grouped.items():
        for new_name, cols in _tax_output_groups(tool, items, legacy_names).items():
            numeric = df[cols].apply(pd.to_numeric, errors="coerce")
            coalesced = numeric.bfill(axis=1).iloc[:, 0]
            confidence_cols = [col + '_confidence' for col in cols]
            if any(col in df for col in confidence_cols):
                confidence = df.reindex(columns=confidence_cols).copy()
                confidence.columns = cols
                # Keep the confidence of the same output used for the vote;
                # a missing confidence must not be borrowed from another output.
                selected = numeric.notna() & numeric.notna().cumsum(axis=1).eq(1)
                values = confidence.where(selected).sum(axis=1, min_count=1)
                df.drop(columns=confidence_cols, errors='ignore', inplace=True)
                df[new_name + '_confidence'] = values
            drop_cols = [c for c in cols if c != new_name]
            if drop_cols:
                df = df.drop(columns=drop_cols)
            df[new_name] = coalesced
    return df

class IncompatiblePreprocessingError(ValueError):
    """A saved model cannot safely encode the supplied features."""


def _category_values(values, column):
    values = values.astype("string").fillna("").astype(str)
    if column == "MAG_ID" or column.endswith("_MAG_ID"):
        # Contract alignment can fill an absent MAG feature with numeric zero.
        values = values.replace({"0": "", "0.0": ""})
    return values


def preprocess_data(df, drop_missing_true: bool = True, *, preprocessing=None):
    """
    Preprocess the input dataframe for ML training.

    Args:
        df (pd.DataFrame): Input dataframe with columns seq, taxID_*, length, true
        drop_missing_true: Drop rows with NaN in ``true`` (training only; inference
            on initial annotations keeps rows when ``true`` is unknown).
        preprocessing: Fitted schema from ``model.samovar_preprocessing_``.
            Without it, fit dictionaries and retain them in dataframe attrs for
            ``train_models(preprocess_data(raw))`` callers. Missing and unseen
            categories use -1; dictionaries are never extended during prediction.

    Returns:
        pd.DataFrame: Preprocessed dataframe ready for ML
    """
    # Create a copy to avoid modifying the original
    df = df.copy()
    encoded = df.attrs.get("samovar_preprocessing")
    if encoded is not None and preprocessing is not None and encoded != preprocessing:
        raise IncompatiblePreprocessingError("Features were encoded with a different model's dictionaries")
    schema = preprocessing if preprocessing is not None else encoded
    legacy = set(schema["features"]) if isinstance(schema, dict) and schema.get("features") else None

    # Standardize taxID column names. Distinct database runs stay distinct
    # unless this model was trained on the old single ``taxid_<tool>`` column.
    df = standardize_taxid_columns(df, legacy_names=legacy)
    
    if schema is not None and IDENTITY_COLUMNS.intersection(schema.get('features', {})):
        raise IncompatiblePreprocessingError(
            "Saved model was trained on read/library identity columns; "
            "retrain the reprofiler from regenerated annotations."
        )
    df.drop(columns=list(IDENTITY_COLUMNS), errors='ignore', inplace=True)
    
    # Convert taxID columns to categorical and handle NA values
    taxid_cols = [col for col in df.columns if is_tax_column(col)]
    for col in taxid_cols:
        digits = df[col].astype("string").str.extract(r"(\d+)", expand=False)
        df[col] = pd.to_numeric(digits, errors="coerce").fillna(0).astype(int)
    
    # Convert length to int if present; dummy/custom tables often omit it
    if 'length' not in df.columns:
        df['length'] = 0
    df['length'] = pd.to_numeric(df['length'], errors='coerce').fillna(0).astype(int)

    encoded = df.attrs.get("samovar_preprocessing")
    if encoded is not None and preprocessing is not None and encoded != preprocessing:
        raise IncompatiblePreprocessingError("Features were encoded with a different model's dictionaries")
    schema = preprocessing if preprocessing is not None else encoded
    if schema is None:
        features = {}
        for col in df.columns:
            if col == "true":
                continue
            if col.lower().endswith('_confidence'):
                features[col] = None
                continue
            numeric = pd.to_numeric(df[col], errors="coerce")
            categorical = col == "read_type" or col == "MAG_ID" or col.endswith("_MAG_ID")
            if col.startswith("feat_") and col.endswith("_kmer_cluster"):
                values = set(pd.to_numeric(df[col], errors="coerce").dropna().astype(int))
                levels = df.attrs.get("samovar_cluster_levels", {}).get(col, [])
                values.update(int(value) for value in levels)
                features[col] = {"__kmer_cluster__": sorted(v for v in values if v >= 0)}
                continue
            if not categorical and (
                numeric.notna().all()
                or numeric.notna().sum() >= max(1, int(0.9 * len(df)))
            ):
                features[col] = None
            else:
                values = _category_values(df[col], col)
                features[col] = {value: i for i, value in enumerate(sorted(set(values) - {""}))}
        schema = {"version": 1, "features": features}
    if schema.get("version") != 1:
        raise IncompatiblePreprocessingError("Unsupported model preprocessing version; retrain the reprofiler")
    output_features = []
    for col, categories in schema["features"].items():
        if isinstance(categories, dict) and "__kmer_cluster__" in categories:
            expanded = [f"{col}__cluster_{v}" for v in categories["__kmer_cluster__"]]
            if encoded is None:
                values = pd.to_numeric(df[col], errors="coerce") if col in df else pd.Series(float("nan"), index=df.index)
                for value, name in zip(categories["__kmer_cluster__"], expanded):
                    df[name] = values.eq(value).astype(int)
            else:
                for name in expanded:
                    if name not in df:
                        df[name] = 0
            output_features.extend(expanded)
            continue
        output_features.append(col)
        if col not in df.columns:
            df[col] = 0 if categories is None and not col.lower().endswith('_confidence') else -1
        elif encoded is None:
            if categories is None:
                numeric = pd.to_numeric(df[col], errors="coerce")
                if col.lower().endswith('_confidence'):
                    numeric = numeric.replace([np.inf, -np.inf], np.nan)
                    df[col] = numeric.fillna(-1)
                else:
                    df[col] = numeric.fillna(0)
            else:
                df[col] = _category_values(df[col], col).map(categories).fillna(-1).astype(int)
    df = df[[*output_features, *(["true"] if "true" in df.columns else [])]]
    df.attrs["samovar_preprocessing"] = schema
    
    # Convert true to numeric and handle NaN values
    if 'true' in df.columns:
        df['true'] = pd.to_numeric(df['true'], errors='coerce')
        if drop_missing_true:
            df = df.dropna(subset=['true'])
            df['true'] = df['true'].astype(int)
    
    return df


def preprocess_for_model(df, model, *, drop_missing_true=True):
    """Transform with saved dictionaries; legacy taxid/length models remain usable."""
    schema = getattr(model, "samovar_preprocessing_", None)
    names = getattr(model, "feature_names_in_", None)
    if schema is not None:
        import re
        expected = [name for name in schema.get("features", {})
                    if re.match(r"^feat_(?:kmer2|kmer_encoder)_.*_[ACGT]{1,8}$", name)]
        present = set(df.columns)
        if any(name not in present for name in expected):
            raise IncompatiblePreprocessingError(
                "The k-mer feature columns differ from the saved model; use the strand mode "
                "and k-mer settings used during training, or retrain the reprofiler."
            )
    if schema is None:
        df = standardize_taxid_columns(df.copy())
        if names is not None:
            df = df.reindex(columns=[*names, *(["true"] if "true" in df.columns else [])])
    processed = preprocess_data(df, drop_missing_true, preprocessing=schema)
    if schema is None and any(
        col != "length" and not col.startswith("taxid_")
        for col in processed.attrs["samovar_preprocessing"]["features"]
    ):
        # A numeric-only CSV chunk cannot prove a legacy feat_* was numeric at
        # training time: it might be a subset of string categories like "001".
        raise IncompatiblePreprocessingError(
            "Legacy model has no preprocessing schema for auxiliary features. "
            "Retrain the reprofiler from regenerated annotations before prediction."
        )
    if names is not None:
        processed = processed.reindex(columns=[*names, *(["true"] if "true" in processed.columns else [])])
    return processed


def training_n_jobs(n_jobs=None, config=None) -> int:
    """Thread count from ``samovar prepare --cores`` (never ``-1`` / all CPUs)."""
    raw = n_jobs
    if raw is None and isinstance(config, dict):
        raw = config.get("cores", config.get("threads", config.get("n_jobs", 1)))
    try:
        jobs = int(raw if raw is not None else 1)
    except (TypeError, ValueError):
        jobs = 1
    return max(1, jobs)


class GpuNotSupported(RuntimeError):
    """GPU mode was requested, but this model's ``fit`` cannot run on CUDA."""


# cuML estimators train on the GPU. sklearn's fit for these models does not.
_GPU_CLASSES = {
    "RandomForest": ("cuml.ensemble", "RandomForestClassifier"),
    "LogisticRegression": ("cuml.linear_model", "LogisticRegression"),
}


def use_gpu(gpu=None, config=None) -> bool:
    if gpu is not None:
        return bool(gpu)
    if isinstance(config, dict):
        return bool(config.get("gpu") or config.get("device") == "cuda")
    return False


def cuda_device_available() -> bool:
    ensure_cuda_toolkit_path()
    try:
        cupy = importlib.import_module("cupy")
        return int(cupy.cuda.runtime.getDeviceCount()) > 0
    except Exception:
        pass
    try:
        torch = importlib.import_module("torch")
        return bool(torch.cuda.is_available())
    except Exception:
        return False


def trains_on_gpu(model) -> bool:
    """True only when this estimator's implementation runs ``fit`` on CUDA.

    A ``device`` attribute or a ``cuml`` class counts. sklearn ensembles and
    logistic regression stay on CPU even if a GPU is present.
    """
    module = str(getattr(type(model), "__module__", "") or "")
    if module.startswith("cuml"):
        return True
    device = getattr(model, "device", None)
    return device is not None and "cuda" in str(device).lower()


def gpu_training_support(kind: str) -> Optional[str]:
    """``None`` when ``kind`` can train on a GPU, otherwise the reason it cannot."""
    if kind == "AdaBoost":
        return (
            "AdaBoostClassifier.fit is a CPU loop: each round refits a sklearn "
            "decision stump on reweighted rows, and there is no CUDA implementation."
        )
    spec = _GPU_CLASSES.get(kind)
    if spec is None:
        return f"{kind} has no GPU training backend"
    module, _cls_name = spec
    try:
        importlib.import_module(module)
    except ImportError:
        return (
            f"{kind} GPU training needs {module} (cuML). "
            "The sklearn estimator's fit does not use the GPU."
        )
    if not cuda_device_available():
        return "CUDA device is not available"
    return None


def _load_gpu_class(module: str, name: str):
    return getattr(importlib.import_module(module), name)


def _supported_kwargs(cls, kwargs: dict) -> dict:
    params = inspect.signature(cls.__init__).parameters
    if any(param.kind == inspect.Parameter.VAR_KEYWORD for param in params.values()):
        return dict(kwargs)
    allowed = {key for key in params if key != "self"}
    picked = {key: value for key, value in kwargs.items() if key in allowed}
    if "output_type" in allowed and "output_type" not in picked:
        picked["output_type"] = "numpy"
    return picked


def ensure_cuda_toolkit_path() -> None:
    """Point CuPy at the conda CUDA toolkit before it is imported.

    CuPy's conda lookup uses ``CONDA_PREFIX/targets/<arch>``, and it caches
    that path on first import. ``samovar exec`` often runs the env interpreter
    without ``conda activate``, so ``CONDA_PREFIX`` is empty and NVRTC cannot
    find ``cuda.h``.
    """
    prefix = getattr(sys, "prefix", "") or ""
    if prefix and not os.environ.get("CONDA_PREFIX"):
        os.environ["CONDA_PREFIX"] = prefix
    current = os.environ.get("CUDA_PATH") or ""
    if current and os.path.isfile(os.path.join(current, "include", "cuda.h")):
        return
    roots = [
        os.path.join(prefix, "targets", "x86_64-linux"),
        os.path.join(prefix, "targets", "x86_64-linux-gnu"),
        prefix,
    ]
    for root in roots:
        if os.path.isfile(os.path.join(root, "include", "cuda.h")):
            os.environ["CUDA_PATH"] = root
            return


def build_gpu_estimator(kind: str, **kwargs):
    """Construct a CUDA estimator and reject anything that would still fit on CPU."""
    ensure_cuda_toolkit_path()
    reason = gpu_training_support(kind)
    if reason:
        raise GpuNotSupported(reason)
    module, cls_name = _GPU_CLASSES[kind]
    cls = _load_gpu_class(module, cls_name)
    model = cls(**_supported_kwargs(cls, kwargs))
    if not trains_on_gpu(model):
        raise GpuNotSupported(
            f"{kind} was built as {type(model).__module__}.{type(model).__name__}, "
            "which does not train on GPU."
        )
    return model


@contextmanager
def blas_threads(n_jobs: int):
    """Cap BLAS/OpenMP threads for solvers that do not take ``n_jobs`` (lbfgs)."""
    limit = training_n_jobs(n_jobs)
    try:
        from threadpoolctl import threadpool_limits
    except ImportError:
        yield
        return
    with threadpool_limits(limits=limit):
        yield


class _ParallelDepth1Tree(BaseEstimator, ClassifierMixin):
    """Depth-1 tree whose split search runs in ``n_jobs`` threads.

    A depth-1 tree uses one feature. Searching each feature independently and
    keeping the lowest weighted impurity matches ``DecisionTreeClassifier(max_depth=1)``,
    which is the AdaBoost base learner. Boosting rounds stay sequential; this
    parallelizes the work inside each round. sklearn 1.7 AdaBoost no longer
    accepts ``n_jobs`` because that parameter did not affect ``fit``.
    """

    def __init__(self, n_jobs: int = 1, random_state=None):
        self.n_jobs = n_jobs
        self.random_state = random_state

    def fit(self, X, y, sample_weight=None):
        matrix = np.asarray(X)
        n_features = int(matrix.shape[1]) if matrix.ndim == 2 else 0
        if n_features < 1:
            raise ValueError("AdaBoost stump needs at least one feature")
        jobs = training_n_jobs(self.n_jobs)
        random_state = self.random_state

        def _one(index: int):
            tree = DecisionTreeClassifier(max_depth=1, random_state=random_state)
            column = matrix[:, [index]]
            tree.fit(column, y, sample_weight=sample_weight)
            layout = tree.tree_
            left = int(layout.children_left[0])
            right = int(layout.children_right[0])
            if left < 0:
                score = float(layout.impurity[0])
            else:
                weights = layout.weighted_n_node_samples
                score = float(
                    (weights[left] * layout.impurity[left] + weights[right] * layout.impurity[right])
                    / max(float(weights[0]), 1e-12)
                )
            return score, index, tree

        # Cython split search releases the GIL, so threads overlap the training work.
        found = Parallel(n_jobs=jobs, prefer="threads")(
            delayed(_one)(index) for index in range(n_features)
        )
        _score, index, tree = min(found, key=lambda row: (row[0], row[1]))
        importances = np.zeros(n_features, dtype=float)
        if int(tree.tree_.feature[0]) >= 0:
            importances[index] = 1.0
        self.tree_ = tree
        self.feature_index_ = int(index)
        self.feature_importances_ = importances
        self.classes_ = tree.classes_
        self.n_features_in_ = n_features
        return self

    def predict(self, X):
        column = np.asarray(X)[:, [self.feature_index_]]
        return self.tree_.predict(column)

    def predict_proba(self, X):
        column = np.asarray(X)[:, [self.feature_index_]]
        return self.tree_.predict_proba(column)


# Chosen on the realistic annotation sweep: 80 trees, confidence 2/3.
# Below that, F1 barely moves; above it, R² collapses.
RFC2_N_ESTIMATORS = 80
RFC2_MIN_CLASS_COUNT = 1
RFC2_MIN_CONFIDENCE = 2 / 3


def build_random_forest(n_jobs=1, random_state=42, n_estimators=100, gpu=False):
    """Forest whose ``fit`` builds trees via ``Parallel(n_jobs=...)`` or cuML on GPU."""
    jobs = training_n_jobs(n_jobs)
    if use_gpu(gpu):
        return build_gpu_estimator(
            "RandomForest",
            n_estimators=n_estimators,
            random_state=random_state,
            n_streams=jobs,
            n_jobs=jobs,
        )
    return RandomForestClassifier(
        random_state=random_state,
        n_estimators=n_estimators,
        n_jobs=jobs,
    )


def build_adaboost(n_jobs=1, random_state=42, n_estimators=100, gpu=False) -> AdaBoostClassifier:
    """AdaBoost. ``n_jobs>1`` parallelizes each round's stump search. No GPU fit."""
    if use_gpu(gpu):
        raise GpuNotSupported(gpu_training_support("AdaBoost"))
    jobs = training_n_jobs(n_jobs)
    if jobs <= 1:
        return AdaBoostClassifier(random_state=random_state, n_estimators=n_estimators)
    return AdaBoostClassifier(
        estimator=_ParallelDepth1Tree(n_jobs=jobs, random_state=random_state),
        random_state=random_state,
        n_estimators=n_estimators,
    )


def fit_logistic(X, y, *, n_jobs=1, gpu=False, **kwargs) -> Any:
    """Fit logistic regression using ``n_jobs`` on the training itself.

    Multiclass with more than one thread uses one-vs-rest so each class is a
    separate ``fit`` (sklearn's multinomial lbfgs ignores ``n_jobs``). Binary
    lbfgs is one problem; BLAS/OpenMP threads are capped at ``n_jobs``.
    ``gpu=True`` fits a cuML model on CUDA instead of sklearn.
    """
    from sklearn.linear_model import LogisticRegression

    if use_gpu(gpu):
        model = build_gpu_estimator("LogisticRegression", **kwargs)
        model.fit(X, y)
        return model
    nbytes = int(getattr(X, "shape", (0, 0))[0] or 0) * int(getattr(X, "shape", (0, 1))[1] or 0) * 8
    jobs = parallel_jobs(training_n_jobs(n_jobs), nbytes=nbytes)
    labels = pd.Series(np.asarray(y)).dropna()
    n_classes = int(labels.nunique())
    if jobs > 1 and n_classes > 2:
        model = OneVsRestClassifier(LogisticRegression(**kwargs), n_jobs=jobs)
        model.fit(X, y)
        return model
    model = LogisticRegression(**kwargs)
    with blas_threads(jobs):
        model.fit(X, y)
    return model


def _choose_abstention(model, y_train, *, min_class_count=None, min_confidence=None):
    """Save the rfc2 refusal rule and the training class counts."""
    counts = {int(label): int(n) for label, n in y_train.value_counts().items()}
    model.samovar_abstain_ = True
    model.samovar_class_counts_ = counts
    model.samovar_n_estimators_ = int(getattr(model, "n_estimators", 0) or 0)
    model.samovar_min_class_count_ = (
        RFC2_MIN_CLASS_COUNT if min_class_count is None else int(min_class_count)
    )
    model.samovar_min_confidence_ = (
        RFC2_MIN_CONFIDENCE if min_confidence is None else float(min_confidence)
    )


def _apply_abstention(model, label, confidence):
    """Return taxid 0 when the saved support rule rejects this row. Confidence stays put."""
    if not getattr(model, "samovar_abstain_", False):
        try:
            return int(label), ""
        except (TypeError, ValueError):
            return label, ""
    counts = getattr(model, "samovar_class_counts_", {}) or {}
    try:
        key = int(label)
    except (TypeError, ValueError):
        return 0, "unknown_class"
    support = int(counts.get(key, 0))
    if support < int(getattr(model, "samovar_min_class_count_", 1) or 1):
        return 0, "rare_class"
    if float(confidence) < float(getattr(model, "samovar_min_confidence_", 0) or 0):
        return 0, "low_confidence"
    return key, ""


def train_models(
    df,
    test_size=0.2,
    random_state=42,
    methods=None,
    n_jobs=1,
    gpu=False,
    abstain=False,
    n_estimators=None,
    min_class_count=None,
    min_confidence=None,
):
    """
    Train RandomForest and/or AdaBoost models for taxID prediction.

    Args:
        df (pd.DataFrame): Input dataframe
        test_size (float): Proportion of data to use for testing
        random_state (int): Random seed for reproducibility
        methods: ``random_forest`` (default), ``adaboost``, ``ensemble`` (both, pick best),
            or an iterable of those names.
        n_jobs: Threads for training. ``samovar prepare --cores`` supplies this.
        gpu: Train on CUDA. Each model is checked; sklearn estimators are rejected.
        abstain: rfc2 only. Choose a refusal rule on a held-out sample and save it.
        n_estimators: Trees. rfc2 uses 80 when this is omitted; other forests use 100.

    Returns:
        tuple: (best_model, models_dict, metrics_dict, feature_cols)
    """
    # Preprocess the data first
    if n_estimators is None:
        n_estimators = RFC2_N_ESTIMATORS if abstain else 100
    samples = df["sample"].astype(str) if "sample" in df.columns else None
    df_processed = preprocess_data(df)
    if df_processed.empty:
        raise ValueError("No training rows available after preprocessing")
    if samples is not None:
        samples = samples.reindex(df_processed.index)

    # Select features for training (exclude seq and true)
    feature_cols = sorted([col for col in df_processed.columns 
                         if col not in ['seq', 'true']])

    if 'length' not in feature_cols:
        df_processed['length'] = 0
        feature_cols.append('length')
        feature_cols = sorted(feature_cols)
    
    # Ensure all required features are present
    required_features = ['length'] + [col for col in feature_cols if col.startswith('taxid_')]
    missing_features = [f for f in required_features if f not in feature_cols]
    if missing_features:
        raise ValueError(f"Missing required features: {missing_features}")
    
    # Prepare features and target
    X = df_processed[feature_cols]
    y = df_processed['true']
    grouped = (
        abstain
        and samples is not None
        and int(samples.nunique(dropna=True)) >= 2
    )
    if grouped:
        hold = sorted(samples.dropna().unique())[-1]
        val_mask = samples == hold
        if int((~val_mask).sum()) == 0 or int(val_mask.sum()) == 0:
            grouped = False
    if grouped:
        X_train, X_test = X.loc[~val_mask], X.loc[val_mask]
        y_train, y_test = y.loc[~val_mask], y.loc[val_mask]
    else:
        min_class = int(os.environ.get("SAMOVAR_MIN_CLASS_COUNT", "0") or 0)
        if min_class > 1:
            counts = y.value_counts()
            keep_labels = counts[counts >= min_class].index
            if len(keep_labels) >= 2:
                mask = y.isin(keep_labels)
                dropped = int((~mask).sum())
                print(
                    f"[rfc] skip rare profiles: drop {dropped} rows in classes with n<{min_class}; "
                    f"keep {len(keep_labels)} classes",
                    flush=True,
                )
                X = X.loc[mask]
                y = y.loc[mask]
            else:
                print(
                    f"[rfc] skip rare profiles: not applied, fewer than 2 classes have n>={min_class}",
                    flush=True,
                )
        split_kwargs = {"test_size": test_size, "random_state": random_state}
        class_counts = y.value_counts()
        if len(class_counts) > 1 and int(class_counts.min()) >= 2:
            split_kwargs["stratify"] = y
        X_train, X_test, y_train, y_test = train_test_split(
            X, y, **split_kwargs
        )

    wanted = _normalize_sklearn_methods(methods)
    if use_gpu(gpu):
        ensure_cuda_toolkit_path()
    matrix_bytes = int(getattr(X_train, "shape", (0, 0))[0] or 0) * int(
        getattr(X_train, "shape", (0, 1))[1] or 0
    ) * 8
    jobs = parallel_jobs(training_n_jobs(n_jobs), nbytes=matrix_bytes)
    on_gpu = use_gpu(gpu)
    if on_gpu:
        for name in wanted:
            reason = gpu_training_support(name)
            if reason:
                raise GpuNotSupported(reason)
    builders = {
        "RandomForest": lambda: build_random_forest(
            n_jobs=jobs, random_state=random_state, n_estimators=n_estimators, gpu=on_gpu
        ),
        "AdaBoost": lambda: build_adaboost(
            n_jobs=jobs, random_state=random_state, n_estimators=n_estimators, gpu=on_gpu
        ),
    }
    # Build only the requested estimators. AdaBoost has no CUDA fit, so
    # constructing it whenever gpu=True rejects a RandomForest-only run.
    models = {name: builders[name]() for name in wanted}
    
    # Train and evaluate models
    metrics = {}
    best_score = -np.inf
    best_model = None
    
    for name, model in models.items():
        model.fit(X_train, y_train)
        model.samovar_preprocessing_ = df_processed.attrs["samovar_preprocessing"]
        if abstain and name == "RandomForest":
            _choose_abstention(
                model,
                y_train,
                min_class_count=min_class_count,
                min_confidence=min_confidence,
            )
        score = model.score(X_test, y_test)
        metrics[name] = score
        
        if score > best_score:
            best_score = score
            best_model = model
    
    return best_model, models, metrics, feature_cols


def _normalize_sklearn_methods(methods) -> list:
    alias = {
        "ensemble": ("RandomForest", "AdaBoost"),
        "samovar": ("RandomForest", "AdaBoost"),
        "default": ("RandomForest", "AdaBoost"),
        "both": ("RandomForest", "AdaBoost"),
        "random_forest": ("RandomForest",),
        "rf": ("RandomForest",),
        "randomforest": ("RandomForest",),
        "rfc2": ("RandomForest",),
        "random_forest_2": ("RandomForest",),
        "randomforest2": ("RandomForest",),
        "adaboost": ("AdaBoost",),
        "ada": ("AdaBoost",),
        "randomforestclassifier": ("RandomForest",),
        "adaboostclassifier": ("AdaBoost",),
    }
    if methods is None or methods is False:
        names = ["random_forest"]
    elif isinstance(methods, str):
        names = [methods]
    else:
        names = list(methods)
    out = []
    seen = set()
    for raw in names:
        key = str(raw or "ensemble").strip().lower().replace("-", "_")
        mapped = alias.get(key)
        if mapped is None:
            raise ValueError(
                f"Unknown built-in reprofiler {raw!r}. Use ensemble, random_forest, rfc2, or adaboost."
            )
        for name in mapped:
            if name not in seen:
                seen.add(name)
                out.append(name)
    return out or ["RandomForest", "AdaBoost"]


def plot_roc_curves(models, X_test, y_test, output_dir='tests_outs'):
    """
    Plot ROC curves for all models using micro-averaging.
    
    Args:
        models (dict): Dictionary of trained models
        X_test (pd.DataFrame): Test features
        y_test (np.array): Test target
        output_dir (str): Directory to save the plot
    """
    plt.figure(figsize=(10, 6))
    
    for name, model in models.items():
        # Get prediction probabilities
        y_score = model.predict_proba(X_test)
        
        # Convert to binary classification using micro-averaging
        y_binary = pd.get_dummies(y_test).values
        fpr, tpr, _ = roc_curve(y_binary.ravel(), y_score.ravel())
        roc_auc = auc(fpr, tpr)
        
        # Plot ROC curve for this model
        plt.plot(fpr, tpr, 
                label=f'{name} (AUC = {roc_auc:.2f})')
    
    plt.plot([0, 1], [0, 1], 'k--')
    plt.xlim([0.0, 1.0])
    plt.ylim([0.0, 1.05])
    plt.xlabel('False Positive Rate')
    plt.ylabel('True Positive Rate')
    plt.title('ROC Curves for Different Models')
    plt.legend(loc="lower right")
    
    # Save plot
    os.makedirs(output_dir, exist_ok=True)
    plt.savefig(os.path.join(output_dir, 'roc_comparison.png'))
    plt.close()

def _predict_in_chunks(model, X: pd.DataFrame):
    """Predict one block at a time so the reads × classes matrix is not retained."""
    n = len(X)
    predictions = np.empty(n, dtype=object)
    confidences = np.zeros(n, dtype=float)
    reasons = np.empty(n, dtype=object)
    reasons[:] = ""
    if n == 0:
        return predictions, confidences, reasons
    classes = getattr(model, "classes_", None)
    n_classes = len(classes) if classes is not None else 2
    chunk = proba_chunk_rows(n_classes, int(X.shape[1]))
    annotator_cols = annotator_taxid_columns(X)
    requested = getattr(model, "n_jobs", 1) or 1
    abstain = bool(getattr(model, "samovar_abstain_", False))
    with predict_threads(model, requested):
        for start in range(0, n, chunk):
            stop = min(n, start + chunk)
            block = X.iloc[start:stop]
            pred = np.asarray(model.predict(block))
            proba = np.asarray(model.predict_proba(block))
            conf = proba.max(axis=1) if proba.size else np.zeros(stop - start)
            del proba
            values = block[annotator_cols] if annotator_cols else None
            for i, label in enumerate(pred):
                confidence = float(conf[i])
                if abstain:
                    kept, reason = _apply_abstention(model, label, confidence)
                    predictions[start + i] = kept
                    confidences[start + i] = confidence
                    reasons[start + i] = reason
                    continue
                votes = []
                if values is not None:
                    for col in annotator_cols:
                        try:
                            value = int(values.iloc[i][col])
                        except (TypeError, ValueError):
                            continue
                        if value > 0:
                            votes.append(value)
                if os.environ.get("SAMOVAR_RFC_CORRECTION") == "1":
                    min_conf = float(os.environ.get("SAMOVAR_MIN_CONFIDENCE", "0.5"))
                    if not votes or confidence < min_conf:
                        predictions[start + i] = 0
                        confidences[start + i] = confidence
                    else:
                        predictions[start + i] = int(label)
                        confidences[start + i] = confidence
                    continue
                if votes:
                    top_value, top_count = Counter(votes).most_common(1)[0]
                    if top_count == len(votes):
                        predictions[start + i] = top_value
                        confidences[start + i] = 1.0 if len(votes) > 1 else confidence
                        continue
                predictions[start + i] = int(label)
                confidences[start + i] = confidence
    return predictions, confidences, reasons


def predict_taxid(df, model_path=None, feature_cols=None):
    """
    Predict taxID and confidence for input dataframe.
    
    Args:
        df (pd.DataFrame): Input dataframe
        model_path (str or model): Path to saved model or model object
        feature_cols (list): List of feature columns in the correct order
        
    Returns:
        pd.DataFrame: Input dataframe with added prediction columns
    """
    # Create a copy to avoid modifying the original
    df = df.copy()
    
    # Load or use provided model
    if isinstance(model_path, (str, os.PathLike)) and os.path.exists(model_path):
        model = joblib.load(model_path)
    elif model_path is not None:
        model = model_path
    else:
        model, _, _, feature_cols = train_models(df)

    from samovar.regeneration_chain import RegenerationChain
    if isinstance(model, RegenerationChain):
        return model.predict_frame(df)

    df_processed = preprocess_for_model(df, model, drop_missing_true=False)
    if feature_cols is None:
        feature_cols = sorted(col for col in df_processed.columns if col != 'true')

    if hasattr(model, "feature_names_in_"):
        feature_cols = list(model.feature_names_in_)
    if "length" not in df_processed.columns:
        df_processed["length"] = 0
    X = df_processed.reindex(columns=feature_cols, fill_value=0)
    final_predictions, final_confidences, final_reasons = _predict_in_chunks(model, X)
    
    # Chunked read_csv keeps the file index (20000, 20001, ...), so labels are
    # not positions in this dataframe.
    processed_to_original = dict(zip(range(len(df_processed)), df_processed.index))
    label_to_pos = {label: pos for pos, label in enumerate(df.index)}

    full_predictions = np.zeros(len(df), dtype=object)
    full_confidences = np.zeros(len(df))
    full_reasons = np.empty(len(df), dtype=object)
    full_reasons[:] = ""

    for i, (pred, conf, reason) in enumerate(zip(final_predictions, final_confidences, final_reasons)):
        pos = label_to_pos[processed_to_original[i]]
        full_predictions[pos] = pred
        full_confidences[pos] = conf
        full_reasons[pos] = reason
    
    # Add predictions to dataframe
    df['taxid_SAMOVAR'] = full_predictions
    df['taxid_SAMOVAR_confidence'] = full_confidences
    if getattr(model, "samovar_abstain_", False):
        df["taxid_SAMOVAR_abstain_reason"] = full_reasons
    
    return df

def save_model(model, path):
    """
    Save trained model to disk.
    
    Args:
        model: Trained model object
        path (str): Path to save model
    """
    os.makedirs(os.path.dirname(path), exist_ok=True)
    joblib.dump(model, path)
