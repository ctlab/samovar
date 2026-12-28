"""CLI and integration tests for ``samovar apply``.

Fixtures are built from production APIs and ``tests/tools`` only — not from
``samovar/samovar_apply`` examples.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

from samovar.apply import (
    ApplyError,
    IncompatibleInputError,
    MissingModelError,
    MissingPipelineError,
    apply_pipeline,
    configured_steps,
    load_pipeline_state,
    main as apply_main,
)
from samovar.paths import python_path, write_config
from samovar.reprofilers import run_reprofiler
from samovar.tools_import import import_tool

REPO = Path(__file__).resolve().parents[1]
TOOLS = Path(__file__).resolve().parent / "tools"
ADAPTING = TOOLS / "adapting_reprofiler.py"
COUNT = TOOLS / "count_annotations.py"


def _fastq_pair(dest: Path, n: int = 8) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    r1 = []
    r2 = []
    for i in range(n):
        taxid = 562 if i % 2 == 0 else 9606
        rid = f"r{i}|taxid:{taxid}"
        rec = f"@{rid}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n"
        r1.append(rec)
        r2.append(rec)
    (dest / "sample_R1.fastq").write_text("".join(r1), encoding="utf-8")
    (dest / "sample_R2.fastq").write_text("".join(r2), encoding="utf-8")


def _fastq_named(dest: Path, sample: str, n: int = 8) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    r1 = []
    r2 = []
    for i in range(n):
        taxid = 562 if i % 2 == 0 else 9606
        rec = f"@{sample}{i}|taxid:{taxid}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n"
        r1.append(rec)
        r2.append(rec)
    (dest / f"{sample}_R1.fastq").write_text("".join(r1), encoding="utf-8")
    (dest / f"{sample}_R2.fastq").write_text("".join(r2), encoding="utf-8")


def _training_tables():
    n = 16
    tax = [9606, 9606, 562, 562] * (n // 4)
    regenerated = pd.DataFrame(
        {
            "seq": [f"t{i}" for i in range(n)],
            "taxid_dummy": tax,
            "length": [12] * n,
            "true": tax,
        }
    )
    initial = {
        "sample.annotation": pd.DataFrame(
            {
                "seq": ["a", "b", "c", "d"],
                "taxid_dummy": [9606, 562, 9606, 562],
                "length": [12, 12, 12, 12],
            }
        )
    }
    ground = {"dummy": pd.DataFrame({"taxid": [9606, 562], "N_1": [8, 8]})}
    return regenerated, ground, initial


def _dump(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")


def _source_pipeline(tmp_path: Path, monkeypatch, *, with_model: bool = True) -> Path:
    cfg = tmp_path / "install.json"
    # Capture the install interpreter before this fixture replaces SAMOVAR_CONFIG.
    interpreter = python_path()
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config(
        {"root": str(REPO), "python_path": interpreter, "tools": {}},
        also_repo_build=False,
    )
    import_tool(
        name="adaptwrap",
        tool_type="ml",
        exec_path=str(ADAPTING),
        also_repo_build=False,
    )
    import_tool(
        name="apply_counts",
        tool_type="scoring",
        exec_path=str(COUNT),
        inputs="*annotations",
        also_repo_build=False,
    )
    source = tmp_path / "source_run"
    configs = source / ".log" / "configs"
    configs.mkdir(parents=True)
    _dump(
        configs / "config_init.yaml",
        {
            "r1_dir": str(source / "initial_trimmed"),
            "r2_dir": str(source / "initial_trimmed"),
            "output_dir": str(source / "initial_reports"),
            "annotation_dir": str(source / "initial_annotations"),
            "incremental_annotations": True,
            "run_config": [
                {
                    "run_name": "dummy",
                    "type": "dummy",
                    "cmd": "dummy",
                    "db_path": ".",
                    "threads": 1,
                }
            ],
        },
    )
    _dump(configs / "config_qc.yaml", {"output_dir": str(source), "qc": ""})
    _dump(
        configs / "config_scoring.yaml",
        {
            "output_dir": str(source),
            "scoring_tools": ["apply_counts"],
        },
    )
    _dump(
        configs / "config_export.yaml",
        {
            "output_dir": str(source),
            "export": "identity",
            "export_formats": ["abundance"],
        },
    )
    _dump(
        configs / "config_reprofiling.yaml",
        {
            "output_dir": str(source / "reprofiled_annotations"),
            "initial_dir": str(source / "initial_annotations"),
            "regenerated_path": str(
                source / "regenerated_annotations" / "combined_annotation_table.csv"
            ),
            "ground_truth_dir": str(source / "regenerated" / ".regenerated_abundance"),
            "reprofiler": "adaptwrap",
            "seed": 0,
        },
    )
    _dump(
        configs / "config_annotation2iss.yaml",
        {
            "annotation_dir": str(source / "initial_annotations"),
            "observed_abundance_dir": str(source / "initial_abundance"),
            "abundance_dir": str(source / "regenerated" / ".regenerated_abundance"),
            "output_dir": str(source / "regenerated"),
            "regeneration_mode": "direct",
            "table_reads_generator": "direct",
            "seed": 0,
            "cores": 1,
        },
    )
    (source / ".log" / "window.env").write_text(
        "export SAMOVAR_START=setup_reads\nexport SAMOVAR_END=viz_reprofiled\n",
        encoding="utf-8",
    )
    regenerated, ground, initial = _training_tables()
    regen_dir = source / "regenerated_annotations"
    regen_dir.mkdir(parents=True)
    regenerated.to_csv(regen_dir / "combined_annotation_table.csv", index=False)
    gt = source / "regenerated" / ".regenerated_abundance"
    gt.mkdir(parents=True)
    ground["dummy"].to_csv(gt / "dummy.csv", index=False)
    if with_model:
        run_reprofiler(
            "linear",
            regenerated=regenerated,
            ground_truth=ground,
            initial=initial,
            output_dir=source / "reprofiled_annotations",
            config={"seed": 0},
        )
    return source


def test_cli_help_lists_apply():
    result = subprocess.run(
        ["bash", str(REPO / "bin" / "samovar"), "help"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "apply" in result.stdout
    assert "--full" in result.stdout


def test_apply_module_help():
    env = os.environ.copy()
    env["PYTHONPATH"] = str(REPO / "src") + os.pathsep + env.get("PYTHONPATH", "")
    proc = subprocess.run(
        [sys.executable, "-m", "samovar.apply", "--help"],
        cwd=REPO,
        capture_output=True,
        text=True,
        env=env,
    )
    assert proc.returncode == 0
    assert "--full" in proc.stdout
    assert "--pipeline" in proc.stdout


def test_apply_missing_pipeline(tmp_path):
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    with pytest.raises(MissingPipelineError):
        apply_pipeline(reads, tmp_path / "missing", tmp_path / "out")
    rc = apply_main(
        [
            "--input_dir",
            str(reads),
            "--pipeline",
            str(tmp_path / "missing"),
            "--output_dir",
            str(tmp_path / "out"),
        ]
    )
    assert rc == 1


@pytest.mark.optional
def test_apply_refuses_inplace_overwrite(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch)
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    with pytest.raises(ApplyError, match="must not be the source"):
        apply_pipeline(reads, source, source, full=False)


@pytest.mark.optional
def test_apply_incompatible_input(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch)
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(IncompatibleInputError):
        apply_pipeline(empty, source, tmp_path / "out")


def test_apply_missing_model(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch, with_model=False)
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    with pytest.raises(MissingModelError):
        apply_pipeline(reads, source, tmp_path / "out", full=False)


def test_apply_rejects_group_models_without_new_sample_assignment(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch, with_model=False)
    models = source / "reprofiled_annotations"
    models.mkdir(parents=True)
    (models / "trained_model_gut.joblib").write_bytes(b"group-model")
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    monkeypatch.setattr(
        "samovar.apply.configured_steps",
        lambda state, *, full: ["reprofile"],
    )
    with pytest.raises(MissingModelError, match='new-sample group assignment'):
        apply_pipeline(reads, source, tmp_path / "out", full=False)
    assert not (tmp_path / 'out').exists()


@pytest.mark.optional
def test_apply_full_missing_regenerated(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch)
    import shutil

    shutil.rmtree(source / "regenerated_annotations")
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    with pytest.raises(ApplyError):
        apply_pipeline(reads, source, tmp_path / "out", full=True)


@pytest.mark.optional
def test_configured_steps_normal_skips_table_regen(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch)
    state = load_pipeline_state(source)
    normal = configured_steps(state, full=False)
    full = configured_steps(state, full=True)
    assert "annotate_initial" in normal
    assert "reprofile" in normal
    assert "viz_reprofiled" in normal
    assert "regenerate_tables" not in normal
    assert "regenerate_tables" in full
    assert "regenerate_reads" not in full
    assert "regenerate_reads" not in normal


@pytest.mark.optional
def test_normal_apply_integration_and_contracts(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch)
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    out = tmp_path / "apply_out"
    prov = apply_pipeline(reads, source, out, full=False, cores=1)
    assert not (source / "initial_annotations").exists()
    assert prov["retrained"] is False
    assert prov["mode"] == "normal"
    profiles = list((out / "reprofiled_annotations").glob("*_reprofiled.csv"))
    assert profiles
    table = pd.read_csv(profiles[0])
    assert "taxid_SAMOVAR" in table.columns
    assert (out / "initial_annotations").is_dir()
    assert any((out / "initial_annotations").glob("*.csv"))
    assert (out / "reprofiled_annotations" / "trained_model.joblib").is_file()
    assert not (out / "reprofiled_annotations" / "adapted.txt").exists()
    counts = out / "apply_counts_scores" / "stage.txt"
    assert counts.is_file()
    stages = (out / "apply_counts_scores" / "stage.txt").read_text(encoding="utf-8")
    assert "viz_reprofiled" in stages or "viz_initial" in stages
    exports = out / "exports"
    assert exports.is_dir()
    apply_yaml = yaml.safe_load((out / ".log" / "apply.yaml").read_text())
    assert apply_yaml["pipeline"] == str(source.resolve())
    assert apply_yaml["retrained"] is False


@pytest.mark.optional
def test_apply_repeatability(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch)
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    a = tmp_path / "apply_a"
    b = tmp_path / "apply_b"
    apply_pipeline(reads, source, a, full=False, cores=1)
    apply_pipeline(reads, source, b, full=False, cores=1)
    pa = sorted((a / "reprofiled_annotations").glob("*_reprofiled.csv"))
    pb = sorted((b / "reprofiled_annotations").glob("*_reprofiled.csv"))
    assert pa and pb
    da = pd.read_csv(pa[0])
    db = pd.read_csv(pb[0])
    assert list(da["taxid_SAMOVAR"]) == list(db["taxid_SAMOVAR"])


@pytest.mark.optional
def test_full_apply_retrains_and_regenerates(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch)
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    out = tmp_path / "apply_full"
    prov = apply_pipeline(reads, source, out, full=True, cores=1)
    assert prov["retrained"] is True
    assert prov["mode"] == "full"
    assert (out / "reprofiled_annotations" / "adapted.txt").read_text().strip() == "retrained"
    assert (out / "regenerated" / ".regenerated_abundance").is_dir()
    assert any((out / "regenerated" / ".regenerated_abundance").glob("*.csv"))
    assert (out / "initial_abundance").is_dir()
    profiles = list((out / "reprofiled_annotations").glob("*_reprofiled.csv"))
    assert profiles
    assert "taxid_SAMOVAR" in pd.read_csv(profiles[0]).columns
    counts = out / "apply_counts_scores"
    assert counts.is_dir()


@pytest.mark.optional
def test_normal_vs_full_semantics(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch)
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    normal = tmp_path / "normal"
    full = tmp_path / "full"
    apply_pipeline(reads, source, normal, full=False, cores=1)
    apply_pipeline(reads, source, full, full=True, cores=1)
    assert not (normal / "reprofiled_annotations" / "adapted.txt").exists()
    assert (full / "reprofiled_annotations" / "adapted.txt").is_file()
    assert not (normal / "regenerated" / ".regenerated_abundance").exists() or not any(
        (normal / "regenerated" / ".regenerated_abundance").glob("*.csv")
    )
    assert any((full / "regenerated" / ".regenerated_abundance").glob("*.csv"))
    for dest in (normal, full):
        table = pd.read_csv(
            next((dest / "reprofiled_annotations").glob("*_reprofiled.csv"))
        )
        assert "taxid_SAMOVAR" in table.columns
        assert (dest / "apply_counts_scores").is_dir()


@pytest.mark.optional
def test_cli_apply_success(tmp_path, monkeypatch):
    source = _source_pipeline(tmp_path, monkeypatch)
    reads = tmp_path / "reads"
    _fastq_pair(reads)
    out = tmp_path / "cli_out"
    env = os.environ.copy()
    env["PYTHONPATH"] = str(REPO / "src") + os.pathsep + env.get("PYTHONPATH", "")
    env["PATH"] = str(REPO / "bin") + os.pathsep + env.get("PATH", "")
    env["SAMOVAR_CONFIG"] = os.environ["SAMOVAR_CONFIG"]
    proc = subprocess.run(
        [
            "bash",
            str(REPO / "bin" / "samovar"),
            "apply",
            "--input_dir",
            str(reads),
            "--pipeline",
            str(source),
            "--output_dir",
            str(out),
            "--cores",
            "1",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        env=env,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert list((out / "reprofiled_annotations").glob("*_reprofiled.csv"))


@pytest.mark.optional
def test_apply_full_then_merge_initial_and_regenerated(tmp_path, monkeypatch):
    from samovar.merge import merge_runs

    source = _source_pipeline(tmp_path, monkeypatch)
    _fastq_named(source / "initial", "train")
    held = tmp_path / "held"
    _fastq_named(held, "held")
    applied = tmp_path / "applied"
    prov = apply_pipeline(held, source, applied, full=True, cores=1)
    assert prov["retrained"] is True
    assert not (applied / "regenerated_annotations").exists()
    initial = merge_runs([source, applied], tmp_path / "merged_initial", "initial")
    regenerated = merge_runs(
        [source, applied], tmp_path / "merged_regenerated", "regenerated"
    )
    assert initial["mode"] == "initial"
    assert regenerated["mode"] == "regenerated"
    assert "held" in initial["samples"]
    assert "train" in initial["samples"]
    assert (tmp_path / "merged_initial" / "initial" / "held_R1.fastq").is_file()
    assert (tmp_path / "merged_initial" / "initial" / "train_R1.fastq").is_file()
    assert not (tmp_path / "merged_initial" / "regenerated_annotations").exists()
    assert (tmp_path / "merged_regenerated" / "regenerated_annotations").is_dir()
    assert initial["next_step"] == "viz_initial"
    assert regenerated["next_step"] == "viz_regenerated"


def test_apply_inherits_viz_settings(tmp_path, monkeypatch):
    import samovar.apply as apply_module
    calls = []
    monkeypatch.setattr(apply_module, "compare_annotations", lambda **kwargs: calls.append(kwargs))
    monkeypatch.setattr(apply_module, "run_custom_scorers", lambda *args, **kwargs: None)
    config = {"viz": {"full": True, "opal": True, "metrics_sample": 50000, "metrics": ["accuracy"]},
              "cores": 3, "seed": 17}
    apply_module._viz_and_score(tmp_path, tmp_path / "annotations", tmp_path / "plots", config, "viz_initial")
    assert calls[0]["opal"] and "f1" in calls[0]["types"]
    assert calls[0]["metrics_sample"] == 50000 and calls[0]["metrics"] == ["accuracy"]
    assert calls[0]["threads"] == 3 and calls[0]["seed"] == 17


def test_profile_only_apply_uses_saved_model_without_initial_truth(tmp_path, monkeypatch):
    import json
    from samovar.abundance_correctors import run_export
    from samovar.parse_annotators import Annotation
    from samovar.profiles import metadata, read_profiles
    import samovar.apply as apply_module

    source = _source_pipeline(tmp_path, monkeypatch, with_model=False)
    configs = source / '.log' / 'configs'
    init = yaml.safe_load((configs / 'config_init.yaml').read_text())
    init['run_config'] = [dict(run_name='prof', type='custom', cmd='unused', db_path='db', output_level='profile')]
    init['truth_table'] = '/obsolete/source/truth.csv'
    _dump(configs / 'config_init.yaml', init)
    _dump(configs / 'config_scoring.yaml', dict(profile_corrector='profile_ratio', profile_rank='taxid', profile_truth={'path': '/obsolete/truth'}))
    _dump(configs / 'config_export.yaml', {'export': 'identity', 'export_formats': ['abundance']})
    meta = metadata(dict(rank='taxid', database='db', identity='prof'))
    train = pd.DataFrame({'taxid': ['562', '4932'], 'N_train': [80, 20]})
    truth = pd.DataFrame({'taxid': ['562', '4932'], 'N_train': [40, 60]})
    ann = Annotation.from_abundance_tables({'prof': train}, {'prof': meta})
    model = source / 'reprofiled_profiles' / 'profile_ratio.json'
    run_export('profile_ratio', ann, source / 'fitted', dict(reference=ann, reference_truth=(truth, meta), profile_rank='taxid', profile_model=str(model)))
    original = model.read_bytes()

    def reports(config, dest, *args):
        assert not config['truth_table']
        report = dest / 'initial_reports' / 'sample_prof.profile.csv'
        report.parent.mkdir(parents=True, exist_ok=True)
        train.rename(columns={'N_train': 'N_sample'}).to_csv(report, index=False)
        Path(str(report) + '.profile.json').write_text(json.dumps(meta))

    monkeypatch.setattr(apply_module, '_run_annotators', reports)
    monkeypatch.setattr(apply_module, '_viz_and_score', lambda *args, **kwargs: None)
    reads = tmp_path / 'reads'
    _fastq_pair(reads)
    out = tmp_path / 'out'
    apply_pipeline(reads, source, out, cores=1)
    profiles, _ = read_profiles(out / 'reprofiled_profiles')
    result = profiles['prof_profile_ratio'].set_index('taxid')['N_sample']
    assert result['562'] == pytest.approx(.4)
    assert result['4932'] == pytest.approx(.6)
    assert not (out / 'initial_annotations' / 'combined_annotation_table.csv').exists()
    assert model.read_bytes() == original == (out / 'reprofiled_profiles' / model.name).read_bytes()
    assert yaml.safe_load((out / '.log/configs/config_scoring.yaml').read_text())['profile_truth'] is None


@pytest.mark.parametrize('deny', [None, 'F1_old_mqc.json', 'quality_scores.csv'])
def test_apply_empty_scores_do_not_restore_previous_report(tmp_path, monkeypatch, deny):
    from samovar.apply import _viz_and_score
    from samovar.repeats import _score_rows
    from samovar.score_views import render_scores
    from samovar.stage_report import bundle_multiqc

    inputs = tmp_path / 'initial_annotations'
    inputs.mkdir()
    plots = tmp_path / 'initial_annotations_plots'
    plots.mkdir()
    csv = plots / 'quality_scores.csv'
    csv.write_text('annotator,schema,accuracy\nold,read-quality-v2,0\n')
    marker = csv.with_suffix('.csv.stale')
    f1 = plots / 'F1_old_mqc.json'
    f1.write_text('{"plot_type":"heatmap","section_name":"F1 heatmap","data":[[1]],'
                  '"xcats":["562"],"ycats":["562"]}')

    def score():
        _viz_and_score(tmp_path, inputs, plots, {}, 'viz_initial')

    def visible():
        rows = []
        _score_rows(rows, tmp_path, 'initial', '0001', 42)
        staged = bundle_multiqc(tmp_path)
        return (bool(render_scores(plots, 'altair')), bool(rows),
                any(staged.glob('*quality_scores_mqc.json')), any(staged.glob('*F1_old_mqc.json')))

    assert visible() == (True, True, True, True)
    score()
    assert marker.is_file() and csv.is_file()
    assert visible() == (False, False, False, False)
    marker.unlink()
    marker.mkdir()
    with pytest.raises(IsADirectoryError):
        score()
    assert visible() == (False, False, False, False)
    (inputs / 'combined_annotation_table.csv').write_text('seq,true,taxID_dummy_0,sample\nx,9606,9606,1\n')
    score()
    assert visible() == (True, True, True, False)
    assert not marker.exists() and 'old' not in csv.read_text()

    csv.unlink()
    (inputs / 'combined_annotation_table.csv').unlink()
    f1.write_text('{"plot_type":"heatmap","section_name":"F1 heatmap","data":[[1]],'
                  '"xcats":["562"],"ycats":["562"]}')
    assert visible() == (False, False, False, True)
    score()
    assert visible() == (False, False, False, False)
    marker.unlink()
    csv.write_text('annotator,schema,accuracy\nold,read-quality-v2,0\n')
    assert visible() == (True, True, True, True)
    write = Path.write_text

    def fail_marker(path, *args, **kwargs):
        if path == marker:
            raise PermissionError('marker denied')
        return write(path, *args, **kwargs)

    rename = Path.rename

    def selective_rename(path, *args, **kwargs):
        if path.name == deny:
            raise PermissionError('archive denied')
        return rename(path, *args, **kwargs)

    monkeypatch.setattr(Path, 'rename', selective_rename)
    monkeypatch.setattr(Path, 'write_text', fail_marker)
    with pytest.raises(PermissionError, match='marker denied'):
        score()
    assert visible() == (False, False, False, False)
    for asset in (f1, csv):
        assert asset.exists() == (asset.name == deny)
        assert bool(list(plots.glob('.stale-*/' + asset.name))) == (asset.name != deny)
    (inputs / 'combined_annotation_table.csv').write_text('seq,true,taxID_dummy_0,sample\nx,9606,9606,1\n')
    score()
    assert visible() == (True, True, True, False)


def test_unwritable_read_markers_do_not_block_binning_invalidation(tmp_path, monkeypatch):
    from samovar.score_views import invalidate_scores
    from samovar.stage_report import current_score_table

    f1 = tmp_path / 'F1_old_mqc.json'
    reads = tmp_path / 'quality_scores.csv'
    bins = tmp_path / 'binning_scores.csv'
    for asset in (f1, reads, bins):
        asset.write_text('old')

    def deny(path_method, blocked):
        original = getattr(Path, path_method)

        def restricted(path, *args, **kwargs):
            if path == blocked:
                raise PermissionError(str(path))
            return original(path, *args, **kwargs)

        monkeypatch.setattr(Path, path_method, restricted)

    deny('write_text', reads.with_suffix('.csv.stale'))
    deny('touch', reads.with_suffix('.csv.failed'))
    deny('rename', f1)
    with pytest.raises(OSError, match='Could not isolate stale score files: .*F1_old_mqc.json'):
        invalidate_scores(tmp_path, 'altair', 'quality_scores', 'binning_scores')
    assert f1.read_text() == 'old'
    assert not reads.exists() and list(tmp_path.glob('.stale-*/quality_scores.csv'))
    assert bins.is_file() and not current_score_table(bins)
