from pathlib import Path

import pandas as pd
import pytest

from samovar.config import PipelineConfig
from samovar.paths import write_config
from samovar.reprofilers import (
    EmptyReprofileError,
    apply_saved_reprofiler,
    load_initial_tables,
    main,
    require_known_reprofiler,
    resolve_reprofiler,
    run_reprofiler,
)
from samovar.reprofiling import (
    IncompatiblePreprocessingError,
    predict_taxid,
    preprocess_data,
    preprocess_for_model,
    train_models,
)
from samovar.tools_import import import_tool

TOOLS = Path(__file__).resolve().parent / "tools"
LINEAR_WRAPPER = TOOLS / "linear_wrapper.py"


def _tiny_tables():
    regenerated = pd.DataFrame({
        "seq": [f"r{i}" for i in range(12)],
        "taxid_dummy": [9606, 9606, 562, 562, 9606, 562, 9606, 562, 9606, 562, 9606, 562],
        "length": [50] * 12,
        "true": [9606, 9606, 562, 562, 9606, 562, 9606, 562, 9606, 562, 9606, 562],
    })
    initial = {
        "sample.annotation": pd.DataFrame({
            "seq": ["a", "b", "c"],
            "taxid_dummy": [9606, 562, 0],
            "length": [50, 50, 50],
        })
    }
    ground = {
        "dummy": pd.DataFrame({"taxid": [9606, 562], "N_1": [10, 8]})
    }
    return regenerated, ground, initial


def test_resolve_builtin_reprofilers():
    assert resolve_reprofiler("ensemble") == ("builtin", "ensemble")
    assert resolve_reprofiler(None) == ("builtin", "rfc2")
    assert resolve_reprofiler("rf") == ("builtin", "random_forest")
    assert resolve_reprofiler("AdaBoost") == ("builtin", "adaboost")
    assert resolve_reprofiler("linear") == ("builtin", "linear")
    assert require_known_reprofiler("random_forest") == "random_forest"


def test_prepare_cores_are_training_threads(tmp_path):
    import yaml

    config = PipelineConfig(input_dir="in", output_dir=str(tmp_path), cores=6)
    paths = config.generate_configs(str(tmp_path))
    repro = yaml.safe_load(Path(paths["reprofiling"]).read_text())
    export = yaml.safe_load(Path(paths["export"]).read_text())
    assert repro["cores"] == 6
    iss = yaml.safe_load(Path(paths["annotation2iss"]).read_text())
    assert iss["cores"] == 6
    from samovar.reprofiling import gpu_training_support

    assert repro["reprofiler"] == "rfc2"
    assert repro["gpu"] is (gpu_training_support("RandomForest") is None)
    assert export["cores"] == 6
    script = Path(config.generate_pipeline(str(tmp_path))).read_text()
    if gpu_training_support("RandomForest") is None:
        assert "--gpu" in script
    else:
        assert "--gpu" not in script
    assert 'export SAMOVAR_CORES="6"' in script
    assert '--cores "$SAMOVAR_CORES"' in script
    regenerated, ground, initial = _tiny_tables()
    result = run_reprofiler(
        "rf",
        regenerated=regenerated,
        ground_truth=ground,
        initial=initial,
        output_dir=tmp_path / "out",
        config={"seed": 0, "cores": repro["cores"]},
    )
    assert result.model.n_jobs == 6
    cpu = run_reprofiler(
        "rfc2",
        regenerated=regenerated,
        ground_truth=ground,
        initial=initial,
        output_dir=tmp_path / "rfc2",
        config={"seed": 0, "cores": 1, "n_estimators": 2},
    )
    assert cpu.model is None or "cuml" not in type(cpu.model).__module__


@pytest.mark.parametrize("combined_only", [False, True, "per-sample"])
def test_resampled_cat_is_the_saved_tbml_training_artifact(tmp_path, monkeypatch, combined_only):
    import joblib
    import json

    regenerated, ground, _ = _tiny_tables()
    regenerated["sample"] = "synthetic"
    initial = {
        "s1": pd.DataFrame(
            {
                "seq": [f"a{i}" for i in range(4)],
                "taxid_dummy": [9606] * 4,
                "length": [50] * 4,
            }
        ),
        "s2": pd.DataFrame(
            {
                "seq": [f"b{i}" for i in range(4)],
                "taxid_dummy": [562] * 4,
                "length": [50] * 4,
            }
        ),
    }
    initial_dir = None
    if combined_only:
        initial_dir = tmp_path / "initial"
        initial_dir.mkdir()
        if combined_only == "per-sample":
            for sample, frame in initial.items():
                frame.assign(sample=sample).to_csv(initial_dir / f"{sample}.annotation.csv", index=False)
        else:
            pd.concat([frame.assign(sample=sample) for sample, frame in initial.items()]).to_csv(
                initial_dir / "combined_annotation_table.csv", index=False,
            )
        input_files = sorted(p.name for p in initial_dir.iterdir())
        initial = None

        def refuse_materialization(*args, **kwargs):
            pytest.fail("grouped reprofile materialized the initial CAT")

        monkeypatch.setattr("samovar.reprofilers.load_initial_tables", refuse_materialization)
        read_csv = pd.read_csv

        def bounded_read(path, *args, **kwargs):
            if Path(path).parent == initial_dir:
                assert kwargs.get("nrows") == 0 or kwargs.get("chunksize")
            return read_csv(path, *args, **kwargs)

        monkeypatch.setattr(pd, "read_csv", bounded_read)
    output = tmp_path / "resampled"
    output.mkdir()
    stale = output / 'combined_annotation_table.csv'
    pd.DataFrame({'seq': ['old'], 'sample': ['stale'], 'taxid_SAMOVAR': [999]}).to_csv(stale, index=False)
    original_stale = stale.read_bytes()
    result = run_reprofiler(
        "rf",
        regenerated=regenerated,
        ground_truth=ground,
        initial=initial,
        initial_dir=initial_dir,
        output_dir=output,
        config={
            "seed": 3,
            "feature_importance": "none",
            "n_estimators": 4,
            "resampling": {
                "tool": "builtin",
                "mode": "separate",
                "columns": ["taxid_dummy", "length"],
                "groups": [
                    {
                        "name": "case",
                        "samples": ["s1"],
                        "dataset": "regenerated",
                        "size": 8,
                    },
                    {
                        "name": "control",
                        "samples": ["s2"],
                        "dataset": "regenerated",
                        "size": 8,
                    },
                ],
            },
        },
    )
    from samovar.annotation_io import read_annotation_dir
    current = read_annotation_dir(output)
    assert len(current) == 8 and set(current['sample']) == {'s1', 's2'}
    assert stale.read_bytes() == original_stale
    table = pd.read_csv(output / "resampled_training_table.csv")
    assert len(table) == 16
    assert table["draw_id"].is_unique
    report = json.loads((output / "resampling.json").read_text())
    assert report["seed"] == 3 and len(report["groups"]) == 2
    model = joblib.load(output / "trained_model_case.joblib")
    assert model.samovar_resampling_ == result.models["case"].samovar_resampling_
    assert model.samovar_resampling_["solver"] == "raking-v1"
    distributions = json.loads((output / "group_distributions.json").read_text())
    assert set(distributions) == {"case", "control"}
    assert distributions["case"]["taxid_dummy"] != distributions["control"]["taxid_dummy"]
    assert "true" not in distributions["case"] and "taxid_SAMOVAR" not in distributions["case"]
    assert (output / "trained_model_control.joblib").is_file()
    assert not (output / "trained_model.joblib").exists()
    if combined_only:
        assert sorted(p.name for p in initial_dir.iterdir()) == input_files
        assert not list((output / ".tmp").iterdir())
        for sample in ("s1", "s2"):
            predicted = pd.read_csv(output / f"{sample}_reprofiled.csv")
            assert len(predicted) == 4 and set(predicted["sample"]) == {sample}
            assert "taxid_SAMOVAR" in predicted
    zero = tmp_path / "seed-zero"
    run_reprofiler(
        "linear",
        regenerated=regenerated,
        ground_truth=ground,
        initial=initial,
        initial_dir=initial_dir,
        output_dir=zero,
        config={
            "seed": 0,
            "feature_importance": "none",
            "resampling": {
                "mode": "separate",
                "columns": ["taxid_dummy"],
                "groups": [
                    {
                        "name": "both",
                        "samples": ["s1", "s2"],
                        "dataset": "regenerated",
                        "size": 8,
                    }
                ],
            },
        },
    )
    assert json.loads((zero / "resampling.json").read_text())["seed"] == 0


def test_grouped_run_without_a_mode_fails(tmp_path):
    regenerated, ground, initial = _tiny_tables()
    with pytest.raises(ValueError, match="needs mode separate or finetune"):
        run_reprofiler(
            "linear",
            regenerated=regenerated,
            ground_truth=ground,
            initial={"s1": initial["sample.annotation"]},
            output_dir=tmp_path,
            config={
                "feature_importance": "none",
                "resampling": {
                    "columns": ["taxid_dummy"],
                    "groups": [
                        {"name": "A", "samples": ["s1"], "dataset": "regenerated", "size": 2}
                    ],
                },
            },
        )


def test_finetune_linear_keeps_a_base_class_and_trees_refuse(tmp_path):
    regenerated = pd.DataFrame(
        {
            "taxid_dummy": [1, 1, 1, 2],
            "length": [10, 10, 10, 10],
            "true": [1, 1, 1, 2],
        }
    )
    initial = {
        "wide": pd.DataFrame({"taxid_dummy": [1, 2], "length": [10, 10]}),
        "narrow": pd.DataFrame({"taxid_dummy": [1, 1], "length": [10, 10]}),
    }
    groups = [
        {"name": "wide", "samples": ["wide"], "dataset": "regenerated", "size": 2},
        {"name": "narrow", "samples": ["narrow"], "dataset": "regenerated", "size": 2, "mode": "finetune"},
    ]
    output = tmp_path / "linear"
    result = run_reprofiler(
        "linear",
        regenerated=regenerated,
        ground_truth={},
        initial=initial,
        output_dir=output,
        config={
            "seed": 0,
            "feature_importance": "none",
            "resampling": {"mode": "separate", "columns": ["taxid_dummy"], "groups": groups},
        },
    )
    assert set(result.models) == {"wide", "narrow"}
    narrow_rows = pd.read_csv(output / "resampled_training_table.csv")
    narrow_rows = narrow_rows[narrow_rows["resampling_group"] == "narrow"]
    assert set(narrow_rows["true"].astype(int)) == {1}
    assert 2 in set(int(label) for label in result.models["narrow"].classes_)
    with pytest.raises(ValueError, match="finetune is not supported"):
        run_reprofiler(
            "rfc2",
            regenerated=regenerated,
            ground_truth={},
            initial=initial,
            output_dir=tmp_path / "forest",
            config={
                "seed": 0,
                "feature_importance": "none",
                "n_estimators": 2,
                "resampling": {"mode": "finetune", "columns": ["taxid_dummy"], "groups": groups},
            },
        )


def test_benchmark_refuses_grouped_correction(tmp_path):
    regenerated, ground, _ = _tiny_tables()
    with pytest.raises(ValueError, match="benchmark mode does not train"):
        run_reprofiler(
            "linear",
            regenerated=regenerated,
            ground_truth=ground,
            initial={"s1": pd.DataFrame({"taxid_dummy": [1], "length": [10]})},
            output_dir=tmp_path,
            config={
                "mode": "benchmark",
                "feature_importance": "none",
                "resampling": {
                    "mode": "separate",
                    "columns": ["taxid_dummy"],
                    "groups": [
                        {"name": "A", "samples": ["s1"], "dataset": "regenerated", "size": 2}
                    ],
                },
            },
        )


def test_prepare_writes_resampling_config(tmp_path):
    import yaml

    block = {
        "tool": "builtin",
        "columns": ["taxid_dummy"],
        "groups": [
            {
                "name": "all",
                "samples": ["s1"],
                "dataset": "regenerated",
                "size": 4,
            }
        ],
    }
    config = PipelineConfig(
        input_dir="in",
        output_dir=str(tmp_path),
        resampling=block,
    )
    paths = config.generate_configs(str(tmp_path))
    repro = yaml.safe_load(Path(paths["reprofiling"]).read_text())
    assert repro["resampling"] == block
    script = Path(config.generate_pipeline(str(tmp_path))).read_text()
    assert f"--config {paths['reprofiling']}" in script


@pytest.mark.optional
def test_prepare_gpu_flag_reaches_ml(tmp_path):
    import yaml

    config = PipelineConfig(input_dir="in", output_dir=str(tmp_path), cores=2, gpu=True)
    paths = config.generate_configs(str(tmp_path))
    repro = yaml.safe_load(Path(paths["reprofiling"]).read_text())
    assert repro["gpu"] is True
    script = Path(config.generate_pipeline(str(tmp_path))).read_text()
    assert "--gpu" in script
    assert 'export SAMOVAR_CORES="2"' in script
    assert '--cores "$SAMOVAR_CORES"' in script


def test_rfc2_contract_flags_survive_training_and_reload(tmp_path):
    import joblib

    regenerated, ground, initial = _tiny_tables()
    result = run_reprofiler(
        "rfc2",
        regenerated=regenerated,
        ground_truth=ground,
        initial=initial,
        output_dir=tmp_path / "rfc2",
        config={
            "seed": 0,
            "cores": 1,
            "no_gpu": True,
            "feature_importance": "none",
            "reprofiler_flags": (
                "--n_estimators 4 --min-confidence=0.99 "
                "--min-class-count 100 --custom-flag 1"
            ),
        },
    )
    model = result.model
    assert model.n_estimators == 4
    assert model.samovar_min_confidence_ == 0.99
    assert model.samovar_min_class_count_ == 100
    loaded = joblib.load(tmp_path / "rfc2" / "trained_model.joblib")
    predicted = predict_taxid(initial["sample.annotation"], loaded)
    assert set(predicted["taxid_SAMOVAR"]) == {0}
    assert set(predicted["taxid_SAMOVAR_abstain_reason"]) == {"rare_class"}
    with pytest.raises(ValueError, match="invalid value"):
        run_reprofiler(
            "rfc2",
            regenerated=regenerated,
            ground_truth=ground,
            initial=initial,
            output_dir=tmp_path / "bad",
            config={
                "no_gpu": True,
                "feature_importance": "none",
                "reprofiler_flags": "--n_estimators lots --another 2",
            },
        )


def test_train_models_single_method():
    regenerated, _, _ = _tiny_tables()
    processed = preprocess_data(regenerated)
    best, models, metrics, cols = train_models(
        processed, test_size=0.25, methods="random_forest"
    )
    assert list(models) == ["RandomForest"]
    assert "RandomForest" in metrics
    assert best is not None
    assert "length" in cols


@pytest.mark.parametrize("method", ["rf", "ensemble", "linear"])
def test_saved_categorical_dictionaries(method, tmp_path):
    import joblib

    regenerated = pd.DataFrame({
        "seq": [f"r{i}" for i in range(90)],
        "read_id": [f"source{i}" for i in range(90)],
        "library_id": ["lib1", "lib2", "lib3"] * 30,
        "feat_assembly_0_MAG_ID": ["M0001", "M0002", "M0003"] * 30,
        "feat_label": ["a", "b", "c"] * 30,
        "feat_numeric": [1, 2, 3] * 30,
        "read_type": ["illumina", "hybrid", "ont"] * 30,
        "true": [562, 543, 9606] * 30,
    })
    subset = regenerated.iloc[[2, 0, 5]].drop(columns="true")
    result = run_reprofiler(
        method, regenerated=regenerated, initial={"sample": subset},
        output_dir=tmp_path / method,
        config={"feature_importance": "none", "cores": 2 if method == "linear" else 1},
    )
    model = joblib.load(tmp_path / method / "trained_model.joblib")
    assert not {"seq", "sample", "read_id", "library_id"}.intersection(model.feature_names_in_)
    assert model.samovar_preprocessing_ == result.model.samovar_preprocessing_
    assert model.samovar_preprocessing_["version"] == 1
    processed = preprocess_for_model(subset, model)
    assert processed["feat_assembly_0_MAG_ID"].tolist() == [2, 0, 2]
    assert processed["read_type"].tolist() == [2, 1, 2]
    assert processed["feat_label"].tolist() == [2, 0, 2]
    assert processed["feat_numeric"].tolist() == [3, 1, 3]
    # Numeric-looking values and missing entries never change a fitted feature's type.
    unknown = subset.copy()
    unknown["feat_assembly_0_MAG_ID"] = ["new", None, 0]
    unknown["feat_label"] = [1, 2, 3]
    unknown["read_type"] = ["new", None, ""]
    before = joblib.hash(model.samovar_preprocessing_)
    unknown = preprocess_for_model(unknown, model)
    for column in ("feat_assembly_0_MAG_ID", "feat_label", "read_type"):
        assert unknown[column].tolist() == [-1, -1, -1]
        assert preprocess_for_model(subset.drop(columns=column), model)[column].tolist() == [-1] * 3
    assert joblib.hash(model.samovar_preprocessing_) == before
    assert predict_taxid(subset, model)["taxid_SAMOVAR"].tolist() == [9606, 562, 9606]
    for other in result.models.values():
        assert other.samovar_preprocessing_ == model.samovar_preprocessing_


def test_categorical_streaming_matches_full_frame(tmp_path, monkeypatch):
    import joblib
    import samovar.reprofilers as module
    from samovar.reprofilers import stream_profile_csv

    train = pd.DataFrame({
        "feat_assembly_0_MAG_ID": ["M0001", "M0002", "M0003"] * 30,
        "read_type": ["illumina", "hybrid", "ont"] * 30,
        "feat_label": ["001", "10", "other"] * 30,
        "true": [562, 543, 9606] * 30,
    })
    # Also preserve dictionaries when the public preprocessing helper is called first.
    model, _, _, _ = train_models(preprocess_data(train))
    path = tmp_path / "model.joblib"
    joblib.dump(model, path)
    model = joblib.load(path)
    raw = pd.DataFrame({
        "seq": [f"r{i}" for i in range(20_003)],
        "feat_assembly_0_MAG_ID": ["M0001"] * 20_000 + ["M0003"] * 3,
        "read_type": ["illumina"] * 20_000 + ["ont"] * 3,
        "feat_label": ["001"] * 20_000 + ["10", "001", None],
    })
    seen = []

    def record(frame, model_path):
        seen.extend(preprocess_for_model(frame, model_path)["feat_label"].tolist())
        return predict_taxid(frame, model_path)

    monkeypatch.setattr(module, "predict_taxid", record)
    raw.to_csv(tmp_path / "sample.csv", index=False)
    stream_profile_csv(tmp_path / "sample.csv", model, tmp_path / "result.csv")
    streamed = pd.read_csv(tmp_path / "result.csv")
    full = predict_taxid(raw, str(path))
    assert streamed["taxid_SAMOVAR"].tolist() == full["taxid_SAMOVAR"].tolist()
    assert streamed["taxid_SAMOVAR"].iloc[-3:].tolist() == [9606] * 3
    assert seen == [0] * 20_000 + [1, 0, -1]


def test_legacy_and_unsupported_preprocessing(tmp_path):
    regenerated, _, initial = _tiny_tables()
    model, _, _, _ = train_models(regenerated)
    del model.samovar_preprocessing_
    assert len(predict_taxid(initial["sample.annotation"], model)) == 3
    regenerated["feat_assembly_0_MAG_ID"] = ["M0001", "M0002"] * 6
    model, _, _, _ = train_models(regenerated)
    del model.samovar_preprocessing_
    with pytest.raises(IncompatiblePreprocessingError, match="Legacy model.*Retrain"):
        predict_taxid(regenerated, model)
    # An all-numeric chunk could still come from a categorical auxiliary feature.
    regenerated = regenerated.rename(columns={"feat_assembly_0_MAG_ID": "feat_label"})
    model, _, _, _ = train_models(regenerated)
    del model.samovar_preprocessing_
    regenerated["feat_label"] = 1
    with pytest.raises(IncompatiblePreprocessingError, match="Legacy model.*Retrain"):
        predict_taxid(regenerated, model)
    model.samovar_preprocessing_ = {"version": 999, "features": {}}
    with pytest.raises(IncompatiblePreprocessingError, match="Unsupported.*version"):
        predict_taxid(regenerated, model)


def test_run_builtin_random_forest(tmp_path):
    regenerated, ground, initial = _tiny_tables()
    dest = tmp_path / "out"
    result = run_reprofiler(
        "rf",
        regenerated=regenerated,
        ground_truth=ground,
        initial=initial,
        output_dir=dest,
        config={"seed": 0},
    )
    assert (dest / "trained_model.joblib").is_file()
    assert any(dest.glob("*_reprofiled.csv"))
    table = next(iter(result.tables.values()))
    assert "taxid_SAMOVAR" in table.columns


def test_run_builtin_linear(tmp_path):
    regenerated, ground, initial = _tiny_tables()
    dest = tmp_path / "out"
    result = run_reprofiler(
        "linear",
        regenerated=regenerated,
        ground_truth=ground,
        initial=initial,
        output_dir=dest,
        config={"seed": 0, "reprofiler_flags": "--C 1 --max-iter 200"},
    )
    assert result.model is not None
    assert (dest / "trained_model.joblib").is_file()
    csvs = list(dest.glob("*_reprofiled.csv"))
    assert csvs
    assert "taxid_SAMOVAR" in pd.read_csv(csvs[0]).columns


def test_apply_saved_reprofiler_does_not_refit(tmp_path):
    regenerated, ground, initial = _tiny_tables()
    trained = tmp_path / "trained"
    run_reprofiler(
        "linear",
        regenerated=regenerated,
        ground_truth=ground,
        initial=initial,
        output_dir=trained,
        config={"seed": 0},
    )
    model = trained / "trained_model.joblib"
    mtime = model.stat().st_mtime
    initial_dir = tmp_path / "initial"
    initial_dir.mkdir()
    next(iter(initial.values())).to_csv(initial_dir / "sample.annotation.csv", index=False)
    dest = tmp_path / "applied"
    apply_saved_reprofiler(
        model_path=model,
        initial_dir=initial_dir,
        output_dir=dest,
    )
    assert (dest / "trained_model.joblib").is_file()
    assert model.stat().st_mtime == mtime
    assert any(dest.glob("*_reprofiled.csv"))
    assert "taxid_SAMOVAR" in pd.read_csv(next(dest.glob("*_reprofiled.csv"))).columns


def test_custom_linear_reprofiler(tmp_path, monkeypatch):
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    spec = import_tool(
        name="linwrap",
        tool_type="ml",
        exec_path=str(LINEAR_WRAPPER),
        flags="--max-iter 200",
        also_repo_build=False,
    )
    assert spec[3] == "reprofiler"
    assert spec[4] == "--max-iter 200"
    regenerated, ground, initial = _tiny_tables()
    dest = tmp_path / "profiled"
    result = run_reprofiler(
        "linwrap",
        regenerated=regenerated,
        ground_truth=ground,
        initial=initial,
        output_dir=dest,
        config={"seed": 1, "reprofiler_flags": "--C 1"},
    )
    assert result.model is not None
    assert (dest / "trained_model.joblib").is_file()
    csvs = list(dest.glob("*_reprofiled.csv"))
    assert csvs
    assert "taxid_SAMOVAR" in pd.read_csv(csvs[0]).columns


def test_prepare_reprofiler_flags(tmp_path, monkeypatch):
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    import_tool(
        name="linwrap",
        tool_type="reprofiler",
        exec_path=str(LINEAR_WRAPPER),
        flags="--max-iter 300",
        also_repo_build=False,
    )
    (tmp_path / "reads").mkdir()
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "reprofiler": "linwrap",
            "tool_flags": [
                ["ml", "--C 0.5"],
                ["linwrap", "--use-priors"],
            ],
        },
    )()
    config = PipelineConfig.from_args(args)
    assert config.reprofiler == "linwrap"
    assert "--C 0.5" in (config.reprofiler_flags or "")
    assert "--use-priors" in (config.reprofiler_tool_flags or {}).get("linwrap", "")
    paths = config.generate_configs(str(tmp_path / "out"))
    text = Path(paths["reprofiling"]).read_text()
    assert "linwrap" in text
    script_text = Path(config.generate_pipeline(str(tmp_path / "out"))).read_text()
    assert "--reprofiler linwrap" in script_text
    assert "--ground-truth" in script_text


def test_reprofile_ignores_tax_column_suffix(tmp_path):
    import warnings

    from samovar.annotation_io import align_contract_columns
    from samovar.reprofilers import _align_ml_tables

    regen = pd.DataFrame({"seq": ["r"], "taxid_kaiju": [9606], "true": [9606]})
    initial = tmp_path / "initial"
    initial.mkdir()
    table = initial / "combined_annotation_table.csv"
    pd.DataFrame({"seq": ["a"], "taxID_kaiju_0": [9606], "true": [9606]}).to_csv(table, index=False)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out, _ = _align_ml_tables(regen, None, initial)
    assert not any("missing from the regenerated" in str(item.message) for item in caught)
    assert list(out.columns) == ["seq", "taxid_kaiju", "true"]

    left = pd.DataFrame({"taxID_kaiju_0": [1]})
    right = pd.DataFrame({"taxid_kaiju": [2]})
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        aligned = align_contract_columns(left, right)
    assert not caught
    assert list(aligned[0].columns) == ["taxID_kaiju_0"]
    assert list(aligned[1].columns) == ["taxid_kaiju"]

    feat_a = pd.DataFrame({"feat_kaiju_0_AA": ["x"]})
    feat_b = pd.DataFrame({"feat_kaiju_1_AA": ["y"]})
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        aligned = align_contract_columns(feat_a, feat_b)
    assert not caught
    assert list(aligned[0].columns) == ["feat_kaiju_0_AA"]

    pd.DataFrame({"seq": ["a"], "taxID_kraken2_0": [562], "true": [562]}).to_csv(table, index=False)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out, _ = _align_ml_tables(regen, None, initial)
    assert any("taxid_kraken2" in str(item.message) for item in caught)
    assert "taxid_kraken2" in out.columns


def _sentinel_frames():
    regenerated = pd.DataFrame({
        "seq": ["g0", "g1", "g2", "g3"],
        "taxid_A": [562, 562, 1280, 1280],
        "true": [562, 562, 1280, 1280],
    })
    frames = {
        name: pd.DataFrame({
            "seq": [f"{name}0", f"{name}1"],
            "taxid_A": [562, 1280],
            "true": [777, 777],
        })
        for name in ("S1", "S2")
    }
    return regenerated, frames


def _write_initial(root, frames, combined):
    root.mkdir()
    if not combined:
        for name, frame in frames.items():
            frame.to_csv(root / f"{name}.csv", index=False)
        return
    pd.concat(
        [frame.assign(sample=name) for name, frame in frames.items()],
        ignore_index=True,
    ).to_csv(root / "combined_annotation_table.csv", index=False)


def test_combined_only_initial_reaches_adapter_without_copying_true(tmp_path, monkeypatch):
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    adapter = tmp_path / "adapter.py"
    adapter.write_text(
        "def reprofile(regenerated, ground_truth, initial, config):\n"
        "    tables = {}\n"
        "    for stem, df in (initial or {}).items():\n"
        "        out = df.copy()\n"
        "        out['taxid_SAMOVAR'] = 562\n"
        "        tables[stem] = out\n"
        "    return {'tables': tables, 'seen': sorted((initial or {}).keys())}\n"
    )
    import_tool(name="sentinel_lr", tool_type="ml", exec_path=str(adapter), also_repo_build=False)
    regenerated, frames = _sentinel_frames()
    regen_path = tmp_path / "regenerated.csv"
    regenerated.to_csv(regen_path, index=False)
    for combined in (False, True):
        label = "combined" if combined else "files"
        initial = tmp_path / label
        _write_initial(initial, frames, combined)
        loaded = load_initial_tables(initial)
        assert set(loaded) == {"S1", "S2"}
        assert "sample" not in loaded["S1"].columns
        dest = tmp_path / f"out_{label}"
        result = run_reprofiler(
            "sentinel_lr",
            regenerated_path=regen_path,
            initial_dir=initial,
            output_dir=dest,
        )
        assert result.extras["seen"] == ["S1", "S2"]
        written = list(dest.glob("*_reprofiled.csv"))
        assert {path.stem.split("_reprofiled")[0] for path in written} == {"S1", "S2"}
        for path in written:
            table = pd.read_csv(path)
            assert set(table["true"]) == {777}
            assert (table["taxid_SAMOVAR"] == 777).sum() == 0

    empty = tmp_path / "empty.py"
    empty.write_text(
        "def reprofile(regenerated, ground_truth, initial, config):\n"
        "    return {'tables': {}}\n"
    )
    import_tool(name="empty_lr", tool_type="ml", exec_path=str(empty), also_repo_build=False)
    dest = tmp_path / "out_empty"
    with pytest.raises(EmptyReprofileError, match="returned no tables"):
        run_reprofiler(
            "empty_lr",
            regenerated_path=regen_path,
            initial_dir=tmp_path / "combined",
            output_dir=dest,
        )
    assert list(dest.glob("*_reprofiled.csv")) == []

    cli = tmp_path / "cli"
    rc = main([
        "--reprofiler", "sentinel_lr",
        "--initial", str(tmp_path / "combined"),
        "--regenerated", str(regen_path),
        "--output_dir", str(cli),
    ])
    assert rc == 0
    rows = pd.concat(pd.read_csv(path) for path in cli.glob("*_reprofiled.csv"))
    assert len(rows) == 4
    assert (rows["taxid_SAMOVAR"] == 777).sum() == 0
    failed = tmp_path / "cli_empty"
    rc = main([
        "--reprofiler", "empty_lr",
        "--initial", str(tmp_path / "combined"),
        "--regenerated", str(regen_path),
        "--output_dir", str(failed),
    ])
    assert rc == 1
    assert list(failed.glob("*_reprofiled.csv")) == []


def _rfc2_frames():
    rows = []
    for sample, n in (("A", 30), ("B", 12)):
        for i in range(n):
            tax = 562 if i % 2 == 0 else 9606
            rows.append({
                "seq": f"{sample}{i}",
                "sample": sample,
                "taxid_dummy": tax,
                "length": 100,
                "true": tax,
            })
    rows.append({
        "seq": "rare",
        "sample": "A",
        "taxid_dummy": 111,
        "length": 100,
        "true": 111,
    })
    regenerated = pd.DataFrame(rows)
    initial = pd.DataFrame({
        "seq": ["known", "other", "blank"],
        "taxid_dummy": [562, 9606, 111],
        "length": [100, 100, 100],
        "true": [562, 9606, 111],
    })
    return regenerated, initial


def test_rfc2_name_and_baseline_forest_do_not_abstain():
    assert resolve_reprofiler("random_forest_2") == ("builtin", "rfc2")
    regenerated, initial = _rfc2_frames()
    baseline, _, _, _ = train_models(
        regenerated.drop(columns=["sample"]),
        methods="random_forest",
        n_jobs=1,
        gpu=False,
        n_estimators=8,
        random_state=1,
    )
    assert not getattr(baseline, "samovar_abstain_", False)
    scored = predict_taxid(initial, model_path=baseline)
    assert "taxid_SAMOVAR_abstain_reason" not in scored.columns
    assert set(scored["taxid_SAMOVAR"].astype(int)) <= {562, 9606, 111}


def test_rfc2_abstains_saves_the_rule_and_is_stable_across_chunks(tmp_path):
    import joblib

    regenerated, initial = _rfc2_frames()
    model, _, _, _ = train_models(
        regenerated,
        methods="rfc2",
        n_jobs=1,
        gpu=False,
        abstain=True,
        n_estimators=8,
        random_state=1,
    )
    assert model.samovar_abstain_ is True
    assert model.samovar_min_class_count_ == 1
    assert model.samovar_min_confidence_ == 2 / 3
    assert model.n_estimators == 8
    assert 562 in model.samovar_class_counts_

    model.samovar_min_class_count_ = max(model.samovar_class_counts_.values()) + 1
    model.samovar_min_confidence_ = 0.0
    one = predict_taxid(initial.iloc[[0]], model_path=model)
    many = predict_taxid(initial, model_path=model)
    assert int(one["taxid_SAMOVAR"].iloc[0]) == int(many["taxid_SAMOVAR"].iloc[0]) == 0
    assert many["taxid_SAMOVAR_abstain_reason"].iloc[0] == "rare_class"
    assert float(many["taxid_SAMOVAR_confidence"].iloc[0]) > 0

    model.samovar_min_class_count_ = 1
    model.samovar_min_confidence_ = 1.1
    refused = predict_taxid(initial.iloc[[0]], model_path=model)
    assert int(refused["taxid_SAMOVAR"].iloc[0]) == 0
    assert refused["taxid_SAMOVAR_abstain_reason"].iloc[0] == "low_confidence"
    assert float(refused["taxid_SAMOVAR_confidence"].iloc[0]) > 0
    from samovar.abundance import annotation_to_abundance_tables, taxid_annotation_columns
    from samovar.annotation_columns import select_scoring_annotators

    assert "taxid_SAMOVAR_abstain_reason" not in taxid_annotation_columns(refused)
    assert "SAMOVAR_abstain_reason" not in annotation_to_abundance_tables(refused)
    assert "taxid_SAMOVAR_abstain_reason" not in select_scoring_annotators(refused)

    path = tmp_path / "trained_model.joblib"
    joblib.dump(model, path)
    loaded = joblib.load(path)
    again = predict_taxid(initial.iloc[[0]], model_path=loaded)
    assert int(again["taxid_SAMOVAR"].iloc[0]) == 0
    assert loaded.samovar_min_confidence_ == 1.1
    assert loaded.samovar_class_counts_[562] == model.samovar_class_counts_[562]


def test_failed_reprofile_does_not_copy_initial_truth(tmp_path, monkeypatch):
    from samovar.reprofilers import ReprofileResult, run_builtin_reprofiler

    per_sample = tmp_path / "per_sample"
    per_sample.mkdir()
    original = pd.DataFrame({"seq": ["r1", "r2"], "taxID_tool_0": [0, 0], "true": [562, 9606]})
    original.to_csv(per_sample / "A.annotation.csv", index=False)
    combined = tmp_path / "combined"
    combined.mkdir()
    original.assign(sample="A").to_csv(combined / "combined_annotation_table.csv", index=False)
    empty = tmp_path / "empty.csv"
    pd.DataFrame({"seq": [], "taxID_tool_0": [], "true": []}).to_csv(empty, index=False)

    def assert_refused(name, regenerated, initial_dir, dest):
        with pytest.raises(EmptyReprofileError, match="taxid_SAMOVAR"):
            run_builtin_reprofiler(
                name,
                regenerated,
                {},
                None,
                {"initial_dir": str(initial_dir), "output_dir": str(dest)},
            )
        assert not dest.exists() or list(dest.rglob("trained_model.joblib")) == []
        assert list(dest.glob("*reprofiled*")) == []
        assert not list(initial_dir.glob("*SAMOVAR*"))

    assert_refused("random_forest", pd.DataFrame(), per_sample, tmp_path / "missing")
    assert_refused("random_forest", pd.DataFrame({"taxID_tool_0": [1, 2]}), per_sample, tmp_path / "no_true")
    assert_refused("linear", pd.DataFrame({"taxID_tool_0": [1], "true": [None]}), combined, tmp_path / "linear")
    assert_refused(
        "random_forest",
        pd.DataFrame({"taxID_tool_0": [1, 2], "true": ["nope", "also"]}),
        combined,
        tmp_path / "invalid",
    )
    assert pd.read_csv(per_sample / "A.annotation.csv").to_dict("list") == original.to_dict("list")

    cli = tmp_path / "cli"
    assert main([
        "--reprofiler", "random_forest",
        "--initial", str(per_sample),
        "--regenerated", str(empty),
        "--output_dir", str(cli),
    ]) == 1
    assert list(cli.glob("*reprofiled*")) == []
    assert list(cli.glob("trained_model.joblib")) == []

    def fail_training(*args, **kwargs):
        raise ValueError("fit failed")

    monkeypatch.setattr("samovar.reprofilers.train_models", fail_training)
    trained = tmp_path / "trained"
    with pytest.raises(EmptyReprofileError, match="fit failed"):
        run_builtin_reprofiler(
            "random_forest",
            pd.DataFrame({"taxID_tool_0": [1, 2], "true": [562, 9606]}),
            {},
            None,
            {"output_dir": str(trained)},
        )
    assert list(trained.glob("trained_model.joblib")) == []

    monkeypatch.setattr(
        "samovar.reprofilers.run_builtin_reprofiler",
        lambda *args, **kwargs: ReprofileResult(tables={}),
    )
    with pytest.raises(EmptyReprofileError, match="returned no tables"):
        run_reprofiler(
            "random_forest",
            regenerated_path=empty,
            initial_dir=per_sample,
            output_dir=tmp_path / "empty_builtin",
        )
    assert list((tmp_path / "empty_builtin").glob("*")) == []
