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
        styles=["altair", "opal", "cnsplots"],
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
    assert (out / "scores.png").is_file()
    assert (out / "quality_scores.csv").is_file()
    assert list(out.glob("F1_*_mqc.json"))
    assert not list(out.glob("R2_*_mqc.json"))
    assert list(out.glob("spearman_correlation_mqc.json"))
    assert not list(out.glob("CV_*_mqc.json"))
    htmls = list(out.glob("F1_*.html"))
    assert htmls and "vega" in htmls[0].read_text().lower()
    stems = {p.stem for p in out.glob("*.html")}
    assert {p.stem for p in pngs} == stems | {f"{stem}.opal" for stem in stems}
    for stem in stems:
        opal = (out / f"{stem}.opal.png").read_bytes()
        assert opal.startswith(b"\x89PNG")
        assert opal != (out / f"{stem}.png").read_bytes()
    assert not list(out.glob("*.svg"))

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
        show_top=0,
        output_dir=str(out),
        plot=False,
        rank="none",
        use_names=False,
        styles="cnsplots",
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
    assert backend == "altair"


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
        rank="none",
    )
    assert not data.empty
    assert csv.exists()
    assert list(out.glob("F1_*.html"))
    assert not list(out.glob("*.png"))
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


def test_viz_style_fallback_only_when_automatic(monkeypatch):
    from samovar import viz_style

    tried = []

    def without_altair(name):
        tried.append(name)
        if name == "altair":
            raise ImportError(name)

    monkeypatch.setattr(viz_style, "import_module", without_altair)
    assert viz_style.resolve_styles() == ["opal"]
    assert tried == ["altair", "matplotlib"]
    with pytest.raises(RuntimeError, match="requires altair"):
        viz_style.resolve_styles(["opal", "altair"])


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
