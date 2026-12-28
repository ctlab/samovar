"""Tests for Python visualization and annotation I/O."""

import json
from pathlib import Path

import pandas as pd
import pytest

from samovar.annotation_io import annotation_to_abundance, read_annotation_dir
from samovar.viz_annotation import (
    _clip_taxon_label,
    compare_annotations,
    fpc_taxon_order,
    viz_annotation,
)


def test_read_annotation_dir_skips_combined(tmp_path):
    pd.DataFrame({"seq": ["r1"], "taxID_kaiju_0": [562], "true": [562]}).to_csv(
        tmp_path / "1.annotation.csv", index=False
    )
    pd.DataFrame({"seq": ["r1"], "taxID_kaiju_0": [1]}).to_csv(
        tmp_path / "combined_annotation_table.csv", index=False
    )
    df = read_annotation_dir(tmp_path)
    assert len(df) == 1
    assert df["sample"].iloc[0] == "1"
    assert "taxID_kaiju" in df.columns


def test_reporting_csv_preserves_unchanged_inputs_and_never_publishes_partial_data(tmp_path, monkeypatch):
    from samovar.annotation_io import write_annotation_csv
    target = tmp_path / 'annotations/combined_annotation_table.csv'
    frame = pd.DataFrame({'seq': ['a'], 'taxID_a': [562]})
    write_annotation_csv(frame, target)
    target.chmod(0o640)
    stamp = target.stat().st_mtime_ns
    write_annotation_csv(frame, target)
    assert target.stat().st_mtime_ns == stamp
    frame['taxID_a'] = 9606
    write_annotation_csv(frame, target)
    assert pd.read_csv(target).taxID_a.tolist() == [9606]
    assert target.stat().st_mode & 0o777 == 0o640
    original = target.read_bytes()

    def fail(_frame, path, **kwargs):
        Path(path).write_text('unfinished')
        raise OSError('serialization failed')

    monkeypatch.setattr(pd.DataFrame, 'to_csv', fail)
    with pytest.raises(OSError, match='serialization failed'):
        write_annotation_csv(frame, target)
    assert target.read_bytes() == original
    assert not list((target.parent / '.tmp').iterdir())


def test_read_annotation_dir_skips_empty_and_unreadable(tmp_path):
    pd.DataFrame({"seq": ["r1"], "taxID_kaiju_0": [562]}).to_csv(
        tmp_path / "ok.annotation.csv", index=False
    )
    (tmp_path / "empty.annotation.csv").write_text("seq,taxID_dummy_0\n")
    (tmp_path / "blank.annotation.csv").write_text("")
    df = read_annotation_dir(tmp_path)
    assert len(df) == 1
    assert df["seq"].iloc[0] == "r1"


def test_compare_annotations_skips_header_only_csv(tmp_path):
    (tmp_path / "1_full.annotation.csv").write_text(
        "seq,taxID_constant9606_0,length,true,read_type\n"
    )
    data = compare_annotations(annotation_dir=str(tmp_path))
    assert data.empty


def test_annotation_to_abundance_counts(tmp_path):
    df = pd.DataFrame(
        {
            "taxID_kaiju": [562, 562, 9606],
            "sample": ["1", "1", "1"],
        }
    )
    tables = annotation_to_abundance(df, n_reads=100)
    assert "taxID_kaiju" in tables
    out = tables["taxID_kaiju"]
    assert set(out["taxid"].astype(str)) == {"562", "9606"}
    assert int(out["N_1"].sum()) == 100


@pytest.mark.optional
def test_clip_taxon_label():
    assert _clip_taxon_label("Escherichia") == "Escherichia"
    long = "Candidatus Blochmanniella extra"
    clipped = _clip_taxon_label(long, 25)
    assert len(clipped) == 25
    assert clipped.endswith("…")


@pytest.mark.optional
def test_fpc_taxon_order_stable():
    freq = pd.DataFrame(
        {"x": ["1", "2", "1"], "y": ["1", "2", "2"], "Freq": [10, 5, 1]}
    )
    order = fpc_taxon_order(freq, "x", "y")
    assert set(order) == {"1", "2"}
    assert "0" not in order


@pytest.mark.optional
def test_viz_annotation_writes_png(tmp_path):
    df = pd.DataFrame(
        {
            "seq": [f"r{i}" for i in range(20)],
            "taxID_kaiju_0": [562] * 10 + [9606] * 8 + [0, 0],
            "taxID_kraken2_1": [562] * 8 + [9606] * 10 + [0, 0],
            "true": [562] * 10 + [9606] * 10,
        }
    )
    out = tmp_path / "plots"
    results = viz_annotation(
        df,
        type=("f1", "cv", "scores"),
        style="cnsplots",
        show_top=0,
        output_dir=str(out),
        plot=False,
        rank="none",
        use_names=False,
    )
    assert "F1" in results
    assert "R2" not in results
    assert "correlation" in results
    assert "scores" in results
    pngs = list(out.glob("*.png"))
    assert pngs, "expected publication PNGs from cnsplots/matplotlib"
    assert any(p.name.startswith("F1_") for p in pngs)
    assert not any(p.name.startswith("R2_") for p in pngs)
    assert any("spearman" in p.name for p in pngs)
    assert (out / "views/cnsplots/quality_scores-1.png").is_file()
    assert (out / "quality_scores.csv").is_file()
    assert list(out.glob("F1_*_mqc.json"))
    assert not list(out.glob("R2_*_mqc.json"))
    assert list(out.glob("spearman_correlation_mqc.json"))
    assert not list(out.glob("CV_*_mqc.json"))
    assert not list(out.rglob('*.html'))

    import matplotlib.image as mpimg

    f1_png = next(p for p in pngs if p.name.startswith("F1_"))
    img = mpimg.imread(f1_png)
    assert img.shape[0] > 50 and img.shape[1] > 50


@pytest.mark.optional
def test_viz_annotation_handles_unclassified_assembly(tmp_path):
    df = pd.DataFrame(
        {
            "seq": [f"r{i}" for i in range(20)],
            "taxID_assembly_0": [0] * 20,
            "taxID_kraken2_1": [562] * 10 + [9606] * 10,
            "true": [562] * 10 + [9606] * 10,
        }
    )
    out = tmp_path / "plots"
    results = viz_annotation(
        df,
        type=("f1", "cv", "scores"),
        style="cnsplots",
        show_top=0,
        output_dir=str(out),
        plot=False,
        rank="none",
        use_names=False,
    )
    assert "assembly" in results.get("F1", {})
    assert "R2" not in results
    assert (out / "F1_assembly.png").is_file()
    assert not (out / "R2_assembly.png").exists()
    assert any("spearman" in p.name and "assembly" in p.name for p in out.glob("spearman*")) or (
        out / "spearman_correlation.png"
    ).is_file()


def test_viz_annotation_without_true_keeps_cv(tmp_path):
    df = pd.DataFrame(
        {
            "seq": [f"r{i}" for i in range(12)],
            "taxID_kaiju_0": [562] * 6 + [9606] * 6,
            "taxID_kraken2_1": [562] * 4 + [9606] * 8,
        }
    )
    out = tmp_path / "plots"
    results = viz_annotation(
        df,
        type=("f1", "cv", "scores"),
        style="cnsplots",
        show_top=0,
        output_dir=str(out),
        plot=False,
        rank="none",
        use_names=False,
    )
    assert "F1" not in results
    assert "R2" not in results
    assert "correlation" in results
    assert "scores" in results
    assert results["scores"]["legacy_closed_set_f1_accuracy"].isna().all()
    assert list(out.glob("spearman_correlation_mqc.json"))
    assert not list(out.glob("CV_*_mqc.json"))
    assert not list(out.glob("F1_*_mqc.json"))


@pytest.mark.optional
def test_compare_annotations_skips_correlation_on_raw(tmp_path):
    ann = tmp_path / "initial_annotations"
    ann.mkdir()
    pd.DataFrame(
        {
            "seq": [f"r{i}" for i in range(8)],
            "taxID_kaiju_0": [562] * 4 + [9606] * 4,
            "taxID_kraken2_1": [562] * 3 + [9606] * 5,
            "true": [562] * 4 + [9606] * 4,
        }
    ).to_csv(ann / "1.annotation.csv", index=False)
    out = tmp_path / "initial_annotations_plots"
    compare_annotations(
        annotation_dir=str(ann),
        output_dir=str(out),
        types=("f1", "cv", "scores"),
        style="cnsplots",
        rank="none",
    )
    assert not list(out.glob("spearman_correlation_mqc.json"))
    assert not list(out.glob("CV_*_mqc.json"))


@pytest.mark.optional
def test_compare_annotations_writes_correlation_on_regenerated(tmp_path):
    ann = tmp_path / "regenerated_annotations"
    ann.mkdir()
    pd.DataFrame(
        {
            "seq": [f"r{i}" for i in range(8)],
            "taxID_kaiju_0": [562] * 4 + [9606] * 4,
            "taxID_kraken2_1": [562] * 3 + [9606] * 5,
            "feat_gc_0": list(range(8)),
            "true": [562] * 4 + [9606] * 4,
        }
    ).to_csv(ann / "1.annotation.csv", index=False)
    out = tmp_path / "regenerated_annotations_plots"
    compare_annotations(
        annotation_dir=str(ann),
        output_dir=str(out),
        types=("f1", "cv", "scores"),
        style="cnsplots",
        rank="none",
    )
    payload = json.loads((out / "spearman_correlation_mqc.json").read_text())
    assert payload["plot_type"] == "heatmap"
    cats = payload["xcats"]
    assert any("kaiju" in str(c) for c in cats)
    assert any("feat" in str(c) for c in cats)
    assert "true" in cats

    from samovar.viz_annotation import require_viz_backend

    backend = require_viz_backend()
    assert backend in {"cnsplots", "altair"}


def test_compare_annotations_cli_fails_on_missing_dir(tmp_path):
    import os
    import subprocess
    import sys

    from samovar.paths import repo_root

    script = repo_root() / "workflow" / "compare_annotations.py"
    env = os.environ.copy()
    src = str(repo_root() / "src")
    env["PYTHONPATH"] = src + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    proc = subprocess.run(
        [sys.executable, str(script), "--annotation_dir", str(tmp_path / "missing")],
        capture_output=True,
        text=True,
        env=env,
    )
    assert proc.returncode != 0


def test_compare_annotations_skips_empty_dir(tmp_path):
    data = compare_annotations(annotation_dir=str(tmp_path))
    assert data.empty


def test_compare_annotations_reads_combined_when_parts_are_gone(tmp_path):
    pd.DataFrame(
        {"seq": ["r1"], "taxID_kaiju_0": [562], "true": [562], "sample": ["s1"]}
    ).to_csv(tmp_path / "combined_annotation_table.csv", index=False)
    data = compare_annotations(annotation_dir=str(tmp_path), types=())
    assert list(data["sample"].astype(str)) == ["s1"]
    tax = [c for c in data.columns if str(c).lower().startswith("taxid")]
    assert int(data.loc[0, tax[0]]) == 562


def test_compare_annotations_prefers_per_sample_csv(tmp_path):
    pd.DataFrame(
        {"seq": ["r1"], "taxID_kaiju_0": [1], "sample": ["combined"]}
    ).to_csv(tmp_path / "combined_annotation_table.csv", index=False)
    pd.DataFrame({"seq": ["r1"], "taxID_kaiju_0": [562]}).to_csv(
        tmp_path / "s1.annotation.csv", index=False
    )
    data = compare_annotations(annotation_dir=str(tmp_path), types=())
    assert set(data["sample"].astype(str)) == {"s1"}
    tax = [c for c in data.columns if str(c).lower().startswith("taxid")]
    assert int(data.loc[0, tax[0]]) == 562


def test_compare_annotations_cli_skips_empty_dir(tmp_path):
    import os
    import subprocess
    import sys

    from samovar.paths import repo_root

    script = repo_root() / "workflow" / "compare_annotations.py"
    env = os.environ.copy()
    src = str(repo_root() / "src")
    env["PYTHONPATH"] = src + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    proc = subprocess.run(
        [sys.executable, str(script), "--annotation_dir", str(tmp_path)],
        capture_output=True,
        text=True,
        env=env,
    )
    assert proc.returncode == 0
    assert "skipping visualization" in (proc.stderr + proc.stdout)


@pytest.mark.optional
def test_compare_annotations_cli_integrity(tmp_path):
    src = Path("data/test_annotations")
    out = tmp_path / "plots"
    csv = tmp_path / "combined.csv"
    data = compare_annotations(
        annotation_dir=str(src),
        output_dir=str(out),
        csv_file=str(csv),
        show_top=0,
        types=("f1", "cv", "scores"),
        style="cnsplots",
        rank="none",
    )
    assert not data.empty
    assert csv.exists()
    assert list(out.glob("F1_*.png"))
    # Combined table on disk is not rewritten by viz
    orig = pd.read_csv(src / "1.annotation.csv")
    assert "taxID_kraken2_0" in orig.columns or "taxID_kraken2" in list(map(str, orig.columns))


def test_compare_cli_viz_config_and_overrides(tmp_path, monkeypatch):
    import importlib.util
    import yaml
    from samovar.paths import repo_root
    script = repo_root() / "workflow" / "compare_annotations.py"
    spec = importlib.util.spec_from_file_location("compare_cli", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    calls = []
    monkeypatch.setattr(
        "samovar.viz_annotation.compare_annotations",
        lambda **kwargs: calls.append(kwargs) or __import__("pandas").DataFrame(),
    )
    cfg = tmp_path / "viz.yaml"
    cfg.write_text(yaml.safe_dump({"viz": {"full": True, "opal": True, "metrics_sample": 50000},
                                   "cores": 3, "seed": 17}))
    module.main(["--annotation_dir", str(tmp_path), "--config", str(cfg)])
    assert calls[-1]["opal"] and "f1" in calls[-1]["types"]
    assert calls[-1]["metrics_sample"] == 50000
    assert calls[-1]["threads"] == 3 and calls[-1]["seed"] == 17
    module.main(["--annotation_dir", str(tmp_path), "--config", str(cfg), "--no-full", "--no-opal",
                 "--viz-metrics-sample", "0", "--viz-metrics", "accuracy,tnr", "--threads", "2", "--seed", "9"])
    assert calls[-1]["types"] == ("scores",) and not calls[-1]["opal"]
    assert calls[-1]["metrics"] == ["accuracy", "tnr"] and calls[-1]["metrics_sample"] == 0
    assert calls[-1]["threads"] == 2 and calls[-1]["seed"] == 9


def test_read_quality_metrics_reject_profile_r2():
    from samovar.viz_annotation import normalize_viz_config

    with pytest.raises(ValueError, match="Unknown viz metrics: r2"):
        normalize_viz_config({"metrics": ["r2"]})


def test_consensus_is_selected_once_before_rank_mapping_and_sampling(tmp_path, monkeypatch):
    import samovar.scores as scores
    import samovar.viz_annotation as viz
    calls = []
    original = scores.resolve_consensus

    def resolve(*args, **kwargs):
        calls.append(len(args[0]))
        return original(*args, **kwargs)

    monkeypatch.setattr(scores, 'resolve_consensus', resolve)
    monkeypatch.setattr(scores, 'save_scores_barplot', lambda *a, **k: None)
    monkeypatch.setattr(scores, 'save_scores_altair', lambda *a, **k: None)
    monkeypatch.setattr(viz, 'remap_taxid_dataframe',
                        lambda frame, **kwargs: frame.replace({'562': '2', '9606': '2'}))
    frame = pd.DataFrame({'seq': ['a', 'b'], 'sample': ['s', 's'],
                          'taxID_one': ['562', '9606'], 'taxID_two': ['9606', '562'],
                          'true': ['562', '562']})
    result = viz.viz_annotation(frame, type=['scores'], output_dir=str(tmp_path),
                                use_names=False, rank='genus', metrics_sample=1,
                                metrics=['accuracy', 'accuracy_purity', 'f1_purity'])
    assert calls == [2]
    assert result['consensus'].taxID_consensus.tolist() == ['0', '0']
    exported = pd.read_csv(tmp_path / 'consensus_assignments.csv', dtype=str)
    assert exported.taxID_consensus.tolist() == ['0', '0']
    ensemble = result['scores'].set_index('annotator').loc['SAMOVAR']
    assert ensemble['accuracy'] == 0
    purity = pd.read_csv(tmp_path / 'purity_by_taxon.csv')
    ensemble_purity = purity.loc[purity.annotator == 'SAMOVAR']
    assert not ensemble_purity.empty
    assert ensemble_purity.majority_pred.eq(0).all()
    assert ensemble_purity.n_majority.eq(0).all()
    summary = pd.read_csv(tmp_path / 'consensus_summary.csv')
    assert summary.n_reads.sum() == 2
    assert summary.n_abstained.sum() == 2


def test_fitted_predictions_remove_stale_consensus_reports(tmp_path, monkeypatch):
    import samovar.scores as scores
    monkeypatch.setattr(scores, 'save_scores_barplot', lambda *a, **k: None)
    monkeypatch.setattr(scores, 'save_scores_altair', lambda *a, **k: None)
    names = ['consensus_assignments.csv', 'consensus_confidence.csv', 'consensus_summary.csv']
    for name in names:
        (tmp_path / name).write_text('obsolete report')
    frame = pd.DataFrame({'taxID_a': [562], 'taxID_b': [9606],
                          'taxID_SAMOVAR': [562], 'true': [562]})
    result = viz_annotation(frame, type=['scores'], rank='none', use_names=False,
                             output_dir=str(tmp_path), metrics=['accuracy'])
    assert result['scores'].set_index('annotator').loc['SAMOVAR', 'accuracy'] == 1
    assert all(not (tmp_path / name).exists() for name in names)


def test_score_views_keep_identities_and_missing_values(tmp_path):
    from samovar.score_views import _matrix
    from samovar.viz_annotation import normalize_viz_config

    from samovar.score_views import selected_styles
    assert selected_styles(normalize_viz_config()['style']) == ['altair']
    assert not normalize_viz_config({'style': 'opal'})['opal']
    path = tmp_path / 'profile_quality_scores.csv'
    path.write_text('annotator,sample,ground_truth,truth_source,schema,f1,r2,reason\n'
                    'A,01,requested,model,profile-v2,0,-3,\n'
                    'A,1,observed,reads,profile-v2,,,no truth\n'
                    'B,NA,observed,reads,profile-v2,1,1,\n')
    matrix = _matrix(path, 'profile_quality_scores')
    assert list(matrix.columns) == ['f1', 'r2']
    assert matrix.iloc[0].tolist() == [0, -3] and matrix.iloc[1].isna().all()
    assert 'sample=01' in matrix.index[0] and 'ground_truth=requested' in matrix.index[0]
    assert 'sample=1' in matrix.index[1] and 'reason=no truth' in matrix.index[1]
    assert 'annotator=B' in matrix.index[2] and 'sample=NA' in matrix.index[2]
    path.write_text('annotator,f1\nlegacy,0.75\n')
    legacy = _matrix(path, 'quality_scores')
    assert list(legacy.columns) == ['legacy_closed_set_f1_accuracy']
    assert 'legacy-read-quality' in legacy.index[0]


@pytest.mark.parametrize('style', ['altair', 'opal', 'cnsplots'])
def test_render_saved_scores_does_not_rescore(tmp_path, style, monkeypatch):
    from samovar.viz_annotation import score_main

    def forbidden(*args, **kwargs):
        pytest.fail('Rendering must not call a scorer')

    monkeypatch.setattr('samovar.opal.run_opal', forbidden)
    monkeypatch.setattr('samovar.profile_pipeline.score', forbidden)
    monkeypatch.setattr('samovar.viz_annotation.compare_annotations', forbidden)
    plots = tmp_path / 'regenerated_annotations_plots'
    plots.mkdir()
    config = tmp_path / '.log/configs/config_scoring.yaml'
    config.parent.mkdir(parents=True)
    config.write_text(f'viz: {{style: {style}, opal: true}}\n')
    tables = {
        'quality_scores': 'annotator,schema,accuracy\nA</script>,read-quality-v2,0.2\n',
        'profile_quality_scores': 'annotator,schema,sample,f1,reason\nA,profile-v2,01,,no truth\n',
        'binning_scores': 'tool,schema,truth_source,sample,ppv\nB,kraken2-rank-v1,reads,01,1\n',
    }
    for family, text in tables.items():
        (plots / f'{family}.csv').write_text(text)
    assert score_main(['render', '--output-dir', str(tmp_path), '--stage', 'regenerated']) == 0
    for family, text in tables.items():
        assert (plots / f'{family}.csv').read_text() == text
        path, = (plots / 'views' / style).glob(f'{family}-1.*')
        if style == 'cnsplots':
            assert path.read_bytes().startswith(b'\x89PNG')
        else:
            html = path.read_text()
            assert 'regenerated' in html and family in html
            assert ('"rect"' if style == 'opal' else '"circle"') in html
            if family == 'quality_scores':
                assert 'A</script>' not in html and r'A\u003c/script>' in html
            if family == 'profile_quality_scores':
                assert 'no truth' in html and 'sample=01' in html


def test_empty_scores_remove_only_stale_pages_and_preserve_methods(tmp_path):
    from samovar.score_views import _matrix, render_scores

    profile = tmp_path / 'profile_quality_scores.csv'
    profile.write_text('stage,annotator,sample,method,ground_truth,schema,f1\n'
                       'initial,A,01,TBML,reads,profile-v2,0.4\n'
                       'initial,A,01,TPML,reads,profile-v2,0.6\n')
    values = _matrix(profile, 'profile_quality_scores')
    for i, method in enumerate(['TBML', 'TPML']):
        assert f'method={method}' in values.index[i] and 'stage=initial' in values.index[i]
    assert values.f1.tolist() == [0.4, 0.6]
    page, = render_scores(tmp_path, 'altair')
    profile.write_text('\n')
    (tmp_path / 'binning_scores.csv').write_text('tool,schema,ppv\nB,kraken2-rank-v1,1\n')
    other, = render_scores(tmp_path, 'altair')
    assert not page.exists() and other.name == 'binning_scores-1.html'
    assert other.is_file()


def test_repeated_render_invalidates_stale_pages_only(tmp_path, monkeypatch):
    from samovar.score_views import publish_view, render_scores
    from samovar.viz_annotation import score_main

    (tmp_path / 'quality_scores.csv').write_text('annotator,schema,accuracy\nA,read-quality-v2,1\n')
    (tmp_path / 'binning_scores.csv').write_text('tool,schema,ppv\nB,kraken2-rank-v1,1\n')
    quality, binning = render_scores(tmp_path, 'altair')
    other = render_scores(tmp_path, 'opal')

    def fail(*args):
        raise RuntimeError('unavailable')

    monkeypatch.setattr('samovar.score_views._interactive', fail)
    publish_view(tmp_path, 'altair', 'quality_scores')
    assert not quality.exists() and binning.is_file()
    assert score_main(['annotators', '--annotation-dir', str(tmp_path / 'empty'),
                       '--output-dir', str(tmp_path)]) == 0
    assert not binning.exists() and not any(path.exists() for path in other)
    assert render_scores(tmp_path, 'altair') == []
    assert (tmp_path / 'quality_scores.csv').is_file()
    assert (tmp_path / 'binning_scores.csv').is_file()


def test_empty_profile_run_keeps_history_without_rendering_it(tmp_path):
    from samovar.profile_pipeline import score
    from samovar.score_views import publish_view, render_scores

    plots = tmp_path / 'initial_annotations_plots'
    plots.mkdir()
    source = plots / 'profile_quality_scores.csv'
    source.write_text('annotator,sample,schema,f1\nA,01,profile-v2,1\n')
    assert not score(tmp_path, 'initial', {})
    assert source.is_file() and render_scores(plots, 'opal') == []
    source.write_text('annotator,sample,schema,f1\nB,02,profile-v2,0.5\n')
    publish_view(plots, 'opal', 'profile_quality_scores')
    assert 'sample=02' in (plots / 'views/opal/profile_quality_scores-1.html').read_text()


def test_view_cleanup_error_does_not_block_new_scores(tmp_path, caplog):
    from samovar.viz_annotation import score_main

    inputs = tmp_path / 'initial_annotations'
    inputs.mkdir()
    (inputs / 'combined_annotation_table.csv').write_text('seq,true,taxID_dummy_0,sample\nx,9606,9606,1\n')
    plots = tmp_path / 'initial_annotations_plots'
    (plots / 'views/altair/quality_scores-1.html').mkdir(parents=True)  # unlink will fail
    assert score_main(['annotators', '--annotation-dir', str(inputs), '--output-dir', str(plots),
                       '--rank', 'none', '--threads', '1']) == 0
    assert 'Could not render quality_scores' in caplog.text
    assert (plots / 'quality_scores.csv').is_file()


def test_failed_stale_marker_is_not_a_successful_skip(tmp_path):
    from samovar.score_views import render_scores
    from samovar.viz_annotation import score_main

    (tmp_path / 'quality_scores.csv').write_text('annotator,schema,accuracy\nA,read-quality-v2,1\n')
    (tmp_path / 'binning_scores.csv').write_text('tool,schema,ppv\nB,kraken2-rank-v1,1\n')
    pages = render_scores(tmp_path, 'altair')
    (tmp_path / 'quality_scores.csv.stale').mkdir()
    with pytest.raises(IsADirectoryError, match='quality_scores.csv.stale'):
        score_main(['annotators', '--annotation-dir', str(tmp_path / 'missing'),
                    '--output-dir', str(tmp_path)])
    assert len(pages) == 2 and not any(page.exists() for page in pages)
    assert (tmp_path / 'binning_scores.csv.stale').is_file()
    assert render_scores(tmp_path, 'altair') == []


def test_fresh_scores_do_not_require_writable_stale_marker(tmp_path):
    from samovar.viz_annotation import score_main

    inputs = tmp_path / 'initial_annotations'
    inputs.mkdir()
    (inputs / 'combined_annotation_table.csv').write_text('seq,true,taxID_dummy_0,sample\nx,9606,9606,1\n')
    plots = tmp_path / 'initial_annotations_plots'
    plots.mkdir()
    source = plots / 'quality_scores.csv'
    source.write_text('annotator,schema,accuracy\nold,read-quality-v2,0\n')
    (plots / 'quality_scores.csv.stale').mkdir()
    assert score_main(['annotators', '--annotation-dir', str(inputs), '--output-dir', str(plots),
                       '--rank', 'none', '--threads', '1']) == 0
    scores = pd.read_csv(source).set_index('annotator')
    assert 'old' not in scores.index and scores.loc['dummy', 'accuracy'] == 1
    assert (plots / 'views/altair/quality_scores-1.html').is_file()


def test_legacy_profiles_only_invalidates_old_read_scores(tmp_path, monkeypatch):
    from samovar.viz_annotation import legacy_compare_main
    from samovar.score_views import render_scores

    inputs = tmp_path / 'initial_annotations'
    inputs.mkdir()
    plots = tmp_path / 'initial_annotations_plots'
    plots.mkdir()
    (plots / 'quality_scores.csv').write_text('annotator,schema,accuracy\nA,read-quality-v2,1\n')
    (plots / 'binning_scores.csv').write_text('tool,schema,ppv\nB,kraken2-rank-v1,1\n')
    (plots / 'profile_quality_scores.csv').write_text('annotator,sample,schema,f1\nA,01,profile-v2,1\n')
    from samovar.repeats import _score_rows
    from samovar.stage_report import bundle_multiqc

    def groups():
        rows = []
        _score_rows(rows, tmp_path, 'initial', '0001', 42)
        return {row['_group'] for row in rows}

    f1 = plots / 'F1_old.illumina_mqc.json'
    f1.write_text(json.dumps({'plot_type': 'heatmap', 'section_name': 'F1 heatmap — old',
                              'data': [[1]], 'xcats': ['562'], 'ycats': ['562']}))
    assert list(bundle_multiqc(tmp_path).glob('*F1_old.illumina_mqc.json'))
    assert groups() == {'read', 'profile', 'binning'}
    assert list(bundle_multiqc(tmp_path).glob('*binning_scores_mqc.json'))
    assert len(render_scores(plots, 'altair')) == 3
    monkeypatch.setattr('samovar.profile_pipeline.score', lambda *args: True)
    assert legacy_compare_main(['--annotation-dir', str(inputs), '--output-dir', str(plots)]) == 0
    # Changing timestamps is not a publication, even on a coarse filesystem.
    import os
    for source in plots.glob('*.csv'):
        os.utime(source, (1, 1))
    assert [p.name for p in render_scores(plots, 'altair')] == ['profile_quality_scores-1.html']
    assert len(list(plots.glob('*.csv'))) == 3
    assert groups() == {'profile'}
    staged = bundle_multiqc(tmp_path)
    assert list(staged.glob('*profile_quality_scores_mqc.json'))
    assert not list(staged.glob('*binning_scores_mqc.json'))
    assert all('profile_quality_scores' in p.name for p in staged.glob('*quality_scores_mqc.json'))
    assert not list(staged.glob('*F1_old.illumina_mqc.json'))
    (inputs / 'combined_annotation_table.csv').write_text('seq,true,taxID_dummy_0,sample\nx,9606,9606,1\n')
    assert legacy_compare_main(['--annotation-dir', str(inputs), '--output-dir', str(plots),
                                '--rank', 'none', '--threads', '1']) == 0
    assert 'read' in groups() and not f1.exists()
    assert not list(bundle_multiqc(tmp_path).glob('*F1_old.illumina_mqc.json'))


def test_viz_style_fallback_and_reproduce(monkeypatch):
    from samovar.score_views import selected_styles
    from samovar.repro import _argv_from_args

    assert selected_styles() == ['altair']
    monkeypatch.setattr('importlib.util.find_spec', lambda key: object() if key == 'cnsplots' else None)
    assert selected_styles() == ['cnsplots']
    assert _argv_from_args('prepare', {'viz_style': ['opal', 'cnsplots']}) == [
        '--viz-style', 'opal', '--viz-style', 'cnsplots']


def test_multi_style_consumes_each_score_table_once(tmp_path, monkeypatch):
    from samovar import score_views
    from samovar.viz_annotation import score_main

    plots = tmp_path / 'initial_annotations_plots'
    plots.mkdir()
    source = plots / 'quality_scores.csv'
    source.write_text('annotator,schema,accuracy\nA,read-quality-v2,1\n')
    reads, pages = [], []
    original = score_views._matrix
    interactive = score_views._interactive

    def load(path, family):
        reads.append(path)
        return original(path, family)

    def draw(matrix, title, path, opal):
        pages.append(path.parent.name)
        return interactive(matrix, title, path, opal)

    monkeypatch.setattr(score_views, '_matrix', load)
    monkeypatch.setattr(score_views, '_interactive', draw)
    assert score_main(['render', '--output-dir', str(tmp_path), '--stage', 'initial',
                       '--style', 'altair', 'opal', 'altair', 'cnsplots']) == 0
    assert reads == [source] and pages == ['altair', 'opal']
    assert {str(p.relative_to(plots)) for p in plots.rglob('*') if p.is_file()} == {
        'quality_scores.csv', 'views/altair/quality_scores-1.html',
        'views/opal/quality_scores-1.html', 'views/cnsplots/quality_scores-1.png'}


def test_default_and_multi_style_full_score_once(tmp_path, monkeypatch):
    from samovar import scores
    from samovar.viz_annotation import score_main

    folder = tmp_path / 'regenerated_annotations'
    folder.mkdir()
    (folder / 'combined_annotation_table.csv').write_text(
        'seq,true,taxID_a_0,taxID_b_1,sample\nx,9606,9606,9606,1\ny,562,562,9606,1\n')
    calls = []
    original = scores.score_annotators

    def once(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(scores, 'score_annotators', once)
    for name, extra in [('single', []), ('double', ['--viz-style', 'altair', 'opal'])]:
        out = tmp_path / name
        assert score_main(['annotators', '--annotation-dir', str(folder), '--output-dir', str(out),
                           '--rank', 'none', '--threads', '1', '--full', *extra]) == 0
        assert not list(out.rglob('*.png')) and not (out / 'scores.html').exists()
        assert {p.name for p in (out / 'views').iterdir()} == ({'altair', 'opal'} if extra else {'altair'})
        assert (out / 'spearman_correlation.html').is_file() and list(out.glob('F1_*.html'))
    assert len(calls) == 2
    for filename in ('quality_scores.csv', 'binning_scores.csv', 'spearman_correlation.tsv'):
        assert (tmp_path / 'single' / filename).read_bytes() == (tmp_path / 'double' / filename).read_bytes()


def test_renderer_failure_falls_back_only_when_automatic(tmp_path, monkeypatch):
    from samovar import score_views
    from samovar.viz_annotation import score_main

    folder = tmp_path / 'initial_annotations'
    folder.mkdir()
    (folder / 'combined_annotation_table.csv').write_text('seq,true,taxID_a_0,sample\nx,9606,9606,1\n')
    out = tmp_path / 'initial_annotations_plots'
    out.mkdir()
    (out / 'scores.png').touch()
    (out / 'F1_old.png').touch()
    (out / 'spearman_correlation.html').touch()
    (out / 'notes.html').touch()
    interactive = score_views._interactive

    def draw(matrix, title, path, opal):
        if not opal:
            raise ImportError('broken installation')
        interactive(matrix, title, path, opal)

    monkeypatch.setattr(score_views, '_interactive', draw)
    args = ['annotators', '--annotation-dir', str(folder), '--output-dir', str(out),
            '--rank', 'none', '--threads', '1']
    assert score_main(args) == 0
    assert (out / 'views/opal/quality_scores-1.html').is_file()
    assert not list(out.glob('*.png')) and list(out.glob('*.html')) == [out / 'notes.html']
    assert score_main(args + ['--viz-style', 'altair', 'cnsplots']) == 1
    assert (out / 'views/cnsplots/quality_scores-1.png').is_file()
    assert not list(out.rglob('quality_scores-*.html'))
    assert (out / 'quality_scores.csv').is_file() and (out / 'binning_scores_mqc.json').is_file()


def test_fallback_replaces_whole_stage_and_discards_partial_exports(tmp_path, monkeypatch):
    from samovar import score_views as views
    from samovar.viz_annotation import score_main

    folder = tmp_path / 'initial_annotations'
    folder.mkdir()
    (folder / 'combined_annotation_table.csv').write_text('seq,true,taxID_a_0,sample\nx,9606,9606,1\n')
    out = tmp_path / 'initial_annotations_plots'
    original = views._interactive

    def broken(matrix, title, path, opal):
        original(matrix, title, path, opal)
        if not opal and 'binning' in title:
            raise RuntimeError('partial page')

    monkeypatch.setattr(views, '_interactive', broken)
    args = ['annotators', '--annotation-dir', str(folder), '--output-dir', str(out), '--rank', 'none']
    assert score_main(args) == 0
    assert not list((out / 'views/altair').glob('*.html'))
    assert len(list((out / 'views/opal').glob('*.html'))) == 2
    before = {p: p.read_bytes() for p in out.rglob('*.html')}
    with pytest.raises(RuntimeError, match='partial page'):
        views.redraw_stage(out, 'altair')
    assert before == {p: p.read_bytes() for p in out.rglob('*.html')}
    monkeypatch.setattr(views, '_draw_pages', lambda *args: 1 / 0)
    previous = (out / 'quality_scores.csv').read_bytes()
    (folder / 'combined_annotation_table.csv').write_text('seq,true,taxID_a_0,sample\nx,9606,562,1\n')
    assert score_main(args) == 1
    assert (out / 'quality_scores.csv').read_bytes() != previous
    assert not list(out.rglob('*.html')) and not list(out.rglob('*.png'))
    assert (out / 'binning_scores_mqc.json').is_file()


def test_redraw_full_from_saved_matrices(tmp_path, monkeypatch):
    from samovar.score_views import redraw_stage
    from samovar.viz_annotation import score_main
    from samovar.table_scorers import write_table_score_plots

    src = tmp_path / 'regenerated_annotations'
    src.mkdir()
    (src / 'combined_annotation_table.csv').write_text(
        'seq,true,taxID_a_0,taxID_b_1,sample\nx,9606,9606,9606,1\ny,562,562,9606,1\n')
    out = tmp_path / 'regenerated_annotations_plots'
    assert score_main(['annotators', '--annotation-dir', str(src), '--output-dir', str(out),
                       '--full', '--rank', 'none', '--threads', '1']) == 0
    payload = {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                      'candidates': [{'mode': 'direct', 'ks_statistic': 0.5}]}}}
    (tmp_path / 'regenerated').mkdir()
    (tmp_path / 'regenerated/table_selection.json').write_text(json.dumps(payload))
    write_table_score_plots(payload, out)
    before = {p: p.read_bytes() for p in out.glob('*') if p.suffix in {'.csv', '.tsv', '.json'}}
    for panel in [*out.glob('F1_*.html'), out / 'spearman_correlation.html']:
        panel.unlink()
    for style, ext, other in [('cnsplots', 'png', 'html'), ('opal', 'html', 'png')]:
        redraw_stage(out, style)
        assert not list(out.rglob('*.' + other))
        for pattern in ('F1_*', 'spearman_correlation', 'TableScore_toy_bars'):
            assert list(out.glob(pattern + '.' + ext))
        assert {p: p.read_bytes() for p in before} == before

    before = {p: p.read_bytes() for p in out.rglob('*.html')}
    monkeypatch.setattr('samovar.scores.save_scores_barplot', lambda *a, **kw: None)
    with pytest.raises(RuntimeError, match='TableScore_toy_bars.png'):
        redraw_stage(out, 'cnsplots')
    assert before == {p: p.read_bytes() for p in out.rglob('*.html')}
    assert not list(out.rglob('*.png'))


@pytest.mark.parametrize('failed', ['viz_annotation._save_altair', 'annotation_correlation._save_altair_heatmap'])
def test_partial_full_export_preserves_numbers(tmp_path, monkeypatch, failed):
    from samovar.viz_annotation import score_main

    folder = tmp_path / 'regenerated_annotations'
    folder.mkdir()
    (folder / 'combined_annotation_table.csv').write_text(
        'seq,true,taxID_a_0,taxID_b_1,sample\nx,9606,9606,9606,1\ny,562,562,9606,1\n')
    out = tmp_path / 'regenerated_annotations_plots'
    monkeypatch.setattr('samovar.' + failed, lambda *a, **kw: None)
    assert score_main(['annotators', '--annotation-dir', str(folder), '--output-dir', str(out),
                       '--rank', 'none', '--full', '--threads', '1', '--viz-style', 'altair']) == 1
    for name in ('quality_scores.csv', 'binning_scores.csv', 'spearman_correlation.tsv', 'spearman_correlation_mqc.json'):
        assert (out / name).stat().st_size > 0
    assert list(out.glob('F1_*_mqc.json'))


def test_automatic_full_retry_and_rollback(tmp_path, monkeypatch):
    from samovar import score_views as views
    from samovar.viz_annotation import score_main

    folder = tmp_path / 'regenerated_annotations'
    folder.mkdir()
    (folder / 'combined_annotation_table.csv').write_text(
        'seq,true,taxID_a_0,taxID_b_1,sample\nx,9606,9606,9606,1\ny,562,562,9606,1\n')
    out = tmp_path / 'regenerated_annotations_plots'
    monkeypatch.setattr('samovar.annotation_correlation._save_altair_heatmap', lambda *a, **k: None)
    assert score_main(['annotators', '--annotation-dir', str(folder), '--output-dir', str(out),
                       '--rank', 'none', '--full', '--threads', '1']) == 0
    assert (out / 'spearman_correlation.png').is_file() and list(out.glob('F1_*.png'))
    assert not list(out.rglob('*.html'))
    original = views._publish
    calls = []

    def fail_second(page, staging, plots):
        calls.append(page)
        if len(calls) == 2:
            raise OSError('replace interrupted')
        return original(page, staging, plots)

    monkeypatch.setattr(views, '_publish', fail_second)
    pages = views.render_scores(out, None)
    assert len(pages) == 2 and all(page.parent.name == 'opal' for page in pages)
    assert not list((out / 'views/altair').glob('*.html'))
    before = {p: p.read_bytes() for p in pages}
    calls.clear()
    with pytest.raises(RuntimeError, match='replace interrupted'):
        views.render_scores(out, 'opal')
    assert before == {p: p.read_bytes() for p in pages}


def test_regenerated_stage_negotiates_one_format_and_retires_old_panels(tmp_path, monkeypatch):
    from samovar.score_views import redraw_stage
    from samovar.viz_annotation import score_main
    from samovar.table_scorers import write_table_score_plots

    src = tmp_path / 'regenerated_annotations'
    src.mkdir()
    (src / 'combined_annotation_table.csv').write_text(
        'seq,true,taxID_a_0,taxID_b_1,sample\nx,9606,9606,9606,1\ny,562,562,9606,1\n')
    out = tmp_path / 'regenerated_annotations_plots'
    selected = tmp_path / 'regenerated/.regenerated_abundance/table_selection.json'
    selected.parent.mkdir(parents=True)
    payload = {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                      'candidates': [{'mode': 'direct', 'ks_statistic': 0.5}]}}}
    selected.write_text(json.dumps(payload))
    other = selected.parent / 'table_score_plots'
    args = ['annotators', '--annotation-dir', str(src), '--output-dir', str(out),
            '--rank', 'none', '--threads', '1']
    with monkeypatch.context() as m:
        m.setattr('samovar.scores.save_scores_altair', lambda *a, **kw: None)
        write_table_score_plots(payload, other)
        write_table_score_plots(payload, out)
        assert score_main(args + ['--full']) == 0
        assert not list(out.rglob('*.html'))
        assert (out / 'spearman_correlation.png').is_file()
        assert (out / 'views/cnsplots/quality_scores-1.png').is_file()
        assert (out / 'TableScore_toy_bars.png').is_file()
    assert score_main(args + ['--no-full']) == 0
    redraw_stage(out, 'opal')
    assert not list(out.glob('spearman_correlation.html'))
    assert not list(out.glob('F1_*.html'))
    for folder in (other, out):
        assert (folder / 'TableScore_toy_bars.html').is_file()
        assert not list(folder.glob('TableScore_*.png'))


def test_apply_full_fallback_without_cli_context(tmp_path, monkeypatch):
    from samovar.apply import _viz_and_score

    src = tmp_path / 'regenerated_annotations'
    src.mkdir()
    (src / 'combined_annotation_table.csv').write_text(
        'seq,true,taxID_a_0,taxID_b_1,sample\nx,9606,9606,9606,1\ny,562,562,9606,1\n')
    out = tmp_path / 'regenerated_annotations_plots'
    monkeypatch.setattr('samovar.annotation_correlation._save_altair_heatmap', lambda *a, **k: None)
    _viz_and_score(tmp_path, src, out, {'viz': {'full': True}}, 'regenerated')
    assert (out / 'spearman_correlation.png').is_file()
    assert (out / 'quality_scores.csv').is_file()
    assert list(out.glob('F1_*.png')) and not list(out.rglob('*.html'))


def test_empty_repeat_excludes_saved_correlation_from_views_and_multiqc(tmp_path):
    from samovar.score_views import redraw_stage
    from samovar.stage_report import bundle_multiqc
    from samovar.viz_annotation import score_main

    inputs = tmp_path / 'regenerated_annotations'
    inputs.mkdir()
    table = inputs / 'combined_annotation_table.csv'
    table.write_text('seq,true,taxID_a_0,taxID_b_1,sample\nx,9606,9606,9606,1\ny,562,562,9606,1\n')
    out = tmp_path / 'regenerated_annotations_plots'
    args = ['annotators', '--annotation-dir', str(inputs), '--output-dir', str(out),
            '--rank', 'none', '--threads', '1', '--full']
    assert score_main(args) == 0
    assert (out / 'spearman_correlation.html').is_file()
    table.unlink()
    assert score_main(args) == 0
    redraw_stage(out, 'altair')
    assert not list(out.glob('spearman_correlation*.html'))
    assert not list(bundle_multiqc(tmp_path).glob('*spearman_correlation*_mqc.json'))


def test_default_annotator_render_only_after_binning(tmp_path, monkeypatch):
    from samovar import score_views
    from samovar.viz_annotation import score_main

    folder = tmp_path / 'initial_annotations'
    folder.mkdir()
    (folder / 'combined_annotation_table.csv').write_text('seq,true,taxID_a_0,sample\nx,9606,9606,1\n')
    out = tmp_path / 'initial_annotations_plots'
    calls = []
    original = score_views.redraw_stage

    def record(plots, style):
        calls.append(sorted(p.name for p in plots.glob('*scores.csv')))
        return original(plots, style)

    monkeypatch.setattr(score_views, 'redraw_stage', record)
    assert score_main(['annotators', '--annotation-dir', str(folder), '--output-dir', str(out),
                       '--rank', 'none', '--threads', '1']) == 0
    assert calls == [['binning_scores.csv', 'quality_scores.csv']]


@pytest.mark.parametrize('has_profiles', [True, False])
def test_pipeline_finalizes_default_once_and_keeps_export_errors_optional(tmp_path, monkeypatch, capsys, has_profiles):
    from samovar import profile_pipeline, score_views
    from samovar.viz_annotation import score_main

    folder = tmp_path / 'initial_annotations'
    folder.mkdir()
    (folder / 'combined_annotation_table.csv').write_text('seq,true,taxID_a_0,sample\nx,9606,9606,1\n')
    out = tmp_path / 'initial_annotations_plots'
    calls = []

    def broken(plots, style):
        calls.append(sorted(p.name for p in plots.glob('*scores.csv')))
        raise RuntimeError('optional figure failed')

    monkeypatch.setattr(score_views, 'redraw_stage', broken)
    assert score_main(['annotators', '--pipeline-stage', '--annotation-dir', str(folder),
                       '--output-dir', str(out), '--rank', 'none', '--threads', '1']) == 0
    assert not calls
    # Exercise the real profile writer, including its no-data invalidation path.
    monkeypatch.setattr(profile_pipeline, 'stage_tables', lambda *a: ({}, {}))
    monkeypatch.setattr(profile_pipeline, 'ground_truths', lambda *a: [])
    native = {'one': pd.DataFrame()} if has_profiles else {}
    monkeypatch.setattr(profile_pipeline, 'read_profiles', lambda *a: (native, {name: {} for name in native}))
    profiles = ['profiles', '--pipeline-stage', '--output-dir', str(tmp_path), '--stage', 'initial']
    assert score_main(profiles) == 0
    assert 'optional figure failed' in capsys.readouterr().err
    expected = ['binning_scores.csv', 'quality_scores.csv']
    if has_profiles:
        expected.insert(1, 'profile_quality_scores.csv')
    assert calls == [expected]
    monkeypatch.setattr(profile_pipeline, 'score', lambda *a: 1 / 0)
    with pytest.raises(ZeroDivisionError):
        score_main(profiles)


@pytest.mark.parametrize('styles', [['altair', 'cnsplots'], ['cnsplots', 'altair']])
def test_prepare_redraw_keeps_successful_styles_on_failure(tmp_path, monkeypatch, styles):
    from samovar import score_views

    plots = tmp_path / 'initial_annotations_plots'
    plots.mkdir()
    (plots / 'binning_scores.csv').write_text('annotator,ppv\ntoy,0.5\n')
    score_views.redraw_stage(plots, 'altair')
    previous = next(plots.rglob('*.html'))
    before = previous.read_bytes()
    monkeypatch.setattr(score_views, '_interactive', lambda *args: 1 / 0)
    with pytest.raises(RuntimeError, match='altair'):
        score_views.redraw_stage(plots, styles)
    assert previous.read_bytes() == before
    assert (plots / 'views/cnsplots/binning_scores-1.png').stat().st_size > 0


@pytest.mark.parametrize('failure', [None, 'render', 'memory'])
def test_prediction_cat_and_checkpoint_survive_training_csv_and_scoring(tmp_path, monkeypatch, failure):
    from samovar.annotation_io import write_annotation_artifact
    from samovar.exec_control import mark_done, should_skip
    from samovar.profile_pipeline import stage_tables

    ann = tmp_path / 'reprofiled_annotations'
    ann.mkdir()
    count = 20_003
    source = ann / 'combined_annotation_table.csv'
    pd.DataFrame({'seq': [f'r{i}' for i in range(count)], 'sample': ['01'] * count,
                  'taxID_raw': [562] * count, 'taxid_SAMOVAR': [562] * count,
                  'true': [562] * count}).to_csv(source, index=False)
    training = ann / 'resampled_training_table.csv'
    pd.DataFrame({'seq': ['training'], 'sample': ['synthetic'], 'taxID_raw': [9606],
                  'draw_id': ['g:0'], 'source_row': ['regen:0'], 'resampling_group': ['g'],
                  'true': [9606]}).to_csv(training, index=False)
    write_annotation_artifact(source, 'prediction', count)
    write_annotation_artifact(training, 'training', 1)
    checkpoint = mark_done(tmp_path, 'reprofile')
    original, stamp, done = source.read_bytes(), source.stat().st_mtime_ns, checkpoint.read_bytes()
    read_csv = pd.read_csv

    def bounded_read(path, *args, **kwargs):
        if Path(path) == source:
            assert kwargs.get('nrows') == 0 or kwargs.get('chunksize')
        return read_csv(path, *args, **kwargs)

    monkeypatch.setattr(pd, 'read_csv', bounded_read)
    if failure == 'render':
        def fail(*args, **kwargs):
            raise RuntimeError('render failure')
        monkeypatch.setattr('samovar.viz_annotation.viz_annotation', fail)
    kwargs = dict(annotation_dir=str(ann), output_dir=str(tmp_path / 'plots'),
                  csv_file=str(source), metrics_sample=0 if failure == 'memory' else 37,
                  mem_mb=1 if failure == 'memory' else 1024, rank='taxid',
                  style='altair', published=set())
    if failure:
        with pytest.raises((RuntimeError, ValueError), match='render failure|memory budget'):
            compare_annotations(**kwargs)
    else:
        sampled = compare_annotations(**kwargs)
        assert len(sampled) == 37 and set(sampled['sample']) == {'01'}
        assert 'draw_id' not in sampled and set(sampled['taxID_SAMOVAR']) == {562}
        repeat = read_annotation_dir(ann, max_rows=37, seed=42)
        assert sampled['seq'].tolist() == repeat['seq'].tolist()
        scores = read_csv(tmp_path / 'plots/quality_scores.csv')
        assert set(scores['n_input_rows']) == {count}
        tables, _ = stage_tables(tmp_path, 'reprofiled')
        assert tables['SAMOVAR']['N_01'].sum() == count
        assert tables['raw']['N_01'].sum() == count
    assert source.read_bytes() == original and source.stat().st_mtime_ns == stamp
    assert checkpoint.read_bytes() == done and should_skip(tmp_path, 'reprofile')
    source.write_bytes(original[:original.index(b'\n', original.index(b'\n') + 1) + 1])
    with pytest.raises(ValueError, match='integrity changed'):
        compare_annotations(str(ann), types=(), rank='taxid')
    from samovar.exec_control import check_startpoint
    assert 'valid reprofile outputs (rerun reprofile)' in check_startpoint(
        tmp_path, start='viz_reprofiled', end='viz_reprofiled')
    assert not should_skip(tmp_path, 'reprofile')
    assert not checkpoint.exists()


def test_scoring_subset_keeps_distant_paired_mates_together(tmp_path):
    count = 20_003
    ids = [f'p{i}/1' for i in range(count)] + [f'p{i}/2' for i in range(count)]
    pd.DataFrame({'seq': ids, 'sample': ['s'] * len(ids), 'taxID_a': [562] * len(ids)}).to_csv(
        tmp_path / 'combined_annotation_table.csv', index=False)
    subset = read_annotation_dir(tmp_path, max_rows=31, seed=7)
    assert 31 <= len(subset) <= 32
    fragments = subset['seq'].str.replace(r'/[12]$', '', regex=True).value_counts()
    assert (fragments == 2).all()


def test_scoring_preserves_a_borrowed_prediction_symlink(tmp_path):
    ann = tmp_path / 'reprofiled_annotations'
    ann.mkdir()
    saved = tmp_path / 'preserved.csv'
    saved.write_text('seq,sample,taxid_SAMOVAR\na,s,562\nb,s,4932\n')
    source = ann / 'combined_annotation_table.csv'
    source.symlink_to(saved)
    original = saved.read_bytes()
    data = compare_annotations(str(ann), csv_file=str(source), metrics_sample=1,
                               types=(), rank='taxid')
    assert len(data) == 1 and source.is_symlink() and saved.read_bytes() == original


def test_streamed_sampling_keeps_full_sample_consensus_confidence(tmp_path, monkeypatch):
    ann = tmp_path / 'annotations'
    ann.mkdir()
    source = ann / 'combined_annotation_table.csv'
    frame = pd.DataFrame({'seq': ['a', 'b', 'c', 'd', 'e'], 'sample': ['s'] * 5,
                          'taxID_one': [562] * 5, 'taxID_two': [4932] * 5,
                          'true': [562, None, 562, 562, 562]})
    frame.to_csv(source, index=False)
    selected = read_annotation_dir(ann, max_rows=1, seed=7)['seq'].iloc[0]
    frame['taxID_one_confidence'] = frame['seq'].map(lambda x: .1 if x == selected else .9)
    frame['taxID_two_confidence'] = 1 - frame['taxID_one_confidence']
    frame.to_csv(source, index=False)
    read_csv = pd.read_csv

    def one_row_chunks(path, *args, **kwargs):
        if Path(path) == source and kwargs.get('chunksize'):
            kwargs['chunksize'] = 1
        return read_csv(path, *args, **kwargs)

    monkeypatch.setattr(pd, 'read_csv', one_row_chunks)
    policy = dict(strategy='mean', confidence={
        col: dict(scale='probability', calibration='same') for col in ('taxID_one', 'taxID_two')})
    plots = tmp_path / 'plots'
    compare_annotations(str(ann), output_dir=str(plots), metrics_sample=1, seed=7,
                        rank='taxid', consensus=policy, style='altair', published=set())
    decisions = pd.read_csv(plots / 'consensus_assignments.csv')
    assert decisions['seq'].tolist() == [selected]
    assert decisions['taxID_consensus'].tolist() == [562]
    context = pd.read_csv(plots / 'consensus_confidence.csv').set_index('output')
    assert set(context['n_context']) == {5} and set(context['n_observed']) == {5}
    assert context.loc['taxID_one', 'mean_confidence'] == pytest.approx(.74)


@pytest.mark.parametrize('strategy, expected', [
    ('abstain', [562, 0, 0, 0, 0, 0, 0]),
    ('mean', [562, 562, 562, 0, 562, 562, 562]),
    ('local', [562, 562, 9606, 0, 0, 562, 562]),
])
def test_consensus_scoring_and_reports_agree(tmp_path, strategy, expected):
    from samovar.scores import resolve_consensus, score_annotators

    # Majority, 2:2:1, disagreement, no votes, equal maxima across/within
    # taxa, then missing local evidence. The minority has the highest score.
    calls = [
        [562, 562, 562, 0, 562], [562, 562, 9606, 0, 562],
        [9606, 9606, 4932, 0, 9606], [0, 9606, 0, 0, 9606], [0, 4932, 0, 0, 0],
    ]
    outputs = ['taxID_a_0', 'taxID_a_1', 'taxID_b', 'taxID_c', 'taxID_d']
    frame = pd.DataFrame({'seq': list('abcdefg'), 'sample': 's',
                          'true': [562, 562, 9606, 562, 9606, 562, 562]})
    policy = {'strategy': strategy, 'confidence': {}}
    for i, (name, values) in enumerate(zip(outputs, calls)):
        frame[name] = values + [values[1], values[1]]
        frame[name + '_confidence'] = [
            [.9, .9, .1, None, .5, .9, float('inf')],
            [30, 30, 80, None, 50, 90, 30],
            [.2, .2, .2, None, .5, .1, .2],
            [.1] * 7, [1.] * 7,
        ][i]
        policy['confidence'][name] = dict(scale='percent' if i == 1 else 'probability',
                                          calibration='fixture')
    # Evaluate labels only after determining the expected decisions.
    accuracy = sum(a == b for a, b in zip(expected, frame.true)) / len(frame)
    reverse = frame.assign(true=4932).iloc[:, ::-1]
    assert resolve_consensus(reverse, outputs[::-1], policy).taxID_consensus.astype(int).tolist() == expected
    scores = score_annotators(frame, outputs, consensus=policy)
    report = viz_annotation(frame, type=['scores'], output_dir=str(tmp_path), use_names=False,
                            rank='taxid', metrics=['accuracy'], consensus=policy)
    for result in (scores, report['scores']):
        assert result.set_index('annotator').loc['SAMOVAR', 'accuracy'] == pytest.approx(accuracy)
    decisions = pd.read_csv(tmp_path / 'consensus_assignments.csv')
    assert decisions.taxID_consensus.tolist() == expected
    assert decisions.strategy.eq(strategy).all()
    assert decisions.reason.iloc[3] == 'no_votes'
    if strategy == 'local':
        assert decisions.fallback.iloc[-1] == 'missing_local_confidence'
    summary = pd.read_csv(tmp_path / 'consensus_summary.csv')
    assert summary.n_abstained.sum() == expected.count(0)
    assert summary.n_reads.sum() == len(expected)
