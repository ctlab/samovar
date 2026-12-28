"""Shannon KS scoring for table_reads_generator selection."""

import numpy as np
import pandas as pd
import pytest

from pathlib import Path

from samovar.annotation_io import read_annotation_dir
from samovar.table_scorers import (
    canonicalize_table_scorer,
    ks_bray,
    ks_shannon,
    pick_best_table_method,
    rank_methods_per_annotator,
    score_annotation_distributions,
    score_generated_tables,
    shannon_entropy,
    shannon_vector_from_annotation,
)

GLOBALPATTERNS = Path("tests/data/globalpatterns_abundance.csv")
BRAY_PLUGIN = Path("tests/data/bray_ks_table_scorer.py")


@pytest.fixture
def toy_annotation_dir(tmp_path):
    ann = tmp_path / "annotations"
    ann.mkdir()
    pd.DataFrame(
        {
            "seq": ["a", "b", "c"],
            "taxID_kaiju_0": [562, 562, 9606],
            "taxID_kraken2_0": [562, 9606, 9606],
            "true": [562, 562, 9606],
        }
    ).to_csv(ann / "1.annotation.csv", index=False)
    pd.DataFrame(
        {
            "seq": ["a", "b"],
            "taxID_kaiju_0": [562, 9606],
            "taxID_kraken2_0": [9606, 9606],
            "true": [562, 9606],
        }
    ).to_csv(ann / "2.annotation.csv", index=False)
    return ann


def test_shannon_entropy_uniform_two_taxa():
    value = shannon_entropy([1.0, 1.0])
    assert abs(value - np.log(2)) < 1e-9


def test_ks_identical_vectors_is_zero():
    vec = np.array([0.1, 0.4, 0.7])
    row = ks_shannon(vec, vec)
    assert row["ks_statistic"] == 0.0
    assert row["pvalue"] == 1.0
    assert row["rank_value"] == 0.0
    assert row["metric"] == 0.0
    assert row["metric_name"] == "ks_statistic"
    assert "n_observed" in row and "n_generated" in row


def test_pick_best_prefers_lower_ks():
    winner = pick_best_table_method(
        [
            {"mode": "bootstrap", "rank_value": 0.4, "pvalue": 0.9, "ok": True},
            {"mode": "direct", "rank_value": 0.0, "pvalue": 1.0, "ok": True},
            {"mode": "glm", "rank_value": 1.0, "pvalue": 0.0, "ok": False},
        ]
    )
    assert winner == "direct"


def test_score_generated_tables_on_toy(toy_annotation_dir):
    from samovar.regenerate import regenerate_annotation_tables

    data = read_annotation_dir(toy_annotation_dir)
    obs = shannon_vector_from_annotation(data)
    assert obs.size >= 2
    tables = regenerate_annotation_tables(
        toy_annotation_dir, toy_annotation_dir.parent / "direct", {"regeneration_mode": "direct"}
    )
    score = score_generated_tables(data, tables, "shannon_ks")
    assert score["ks_statistic"] == 0.0
    assert score["metric_name"] == "ks_statistic"
    assert canonicalize_table_scorer("alpha-ks") == "shannon_ks"


def test_rank_methods_shannon_has_score_matrix(toy_annotation_dir, tmp_path):
    from samovar.regenerate import regenerate_annotation_tables
    from samovar.table_scorers import CANDIDATE_KEYS, rank_methods_per_annotator

    data = read_annotation_dir(toy_annotation_dir)
    direct = regenerate_annotation_tables(
        toy_annotation_dir, tmp_path / "direct", {"regeneration_mode": "direct", "N": 2, "seed": 1}
    )
    bootstrap = regenerate_annotation_tables(
        toy_annotation_dir,
        tmp_path / "boot",
        {"regeneration_mode": "bootstrap", "N": 2, "seed": 1},
    )
    ranked = rank_methods_per_annotator(
        data,
        {"direct": direct, "bootstrap": bootstrap},
        "shannon_ks",
        modes=["direct", "bootstrap"],
    )
    assert ranked["metric_name"] == "ks_statistic"
    block = ranked["by_annotator"]["kaiju"]
    assert "score_matrix" in block
    assert "direct" in block["score_matrix"]["direct"]
    row = next(r for r in ranked["candidates"] if r["mode"] == "direct" and r["annotator"] == "kaiju")
    for key in CANDIDATE_KEYS:
        assert key in row
    assert row["ks_statistic"] == 0.0
    assert row["ok"] is False
    assert ranked["winner"] != "direct"


def test_ks_bray_identical_tables_is_zero():
    table = pd.DataFrame(
        {
            "taxid": [562, 9606],
            "N_a": [10, 2],
            "N_b": [8, 4],
            "N_c": [1, 9],
        }
    )
    row = ks_bray(table, table.copy())
    assert row["scorer"] == "bray_ks"
    assert row["ks_statistic"] == 0.0
    assert row["rank_value"] == 0.0
    assert canonicalize_table_scorer("bray") == "bray_ks"


def test_annotation_scoring_is_not_table_scoring(tmp_path, monkeypatch):
    from samovar.paths import write_config
    from samovar.tools_import import import_tool

    script = tmp_path / "viz_score.py"
    script.write_text("def score(inputs, output_dir, config):\n    return None\n")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    import_tool(
        name="viz_score",
        tool_type="scoring",
        exec_path=str(script),
        also_repo_build=False,
    )
    with pytest.raises(ValueError, match="table-scoring"):
        canonicalize_table_scorer("viz_score")


@pytest.mark.optional
def test_globalpatterns_three_generators_three_scorers(tmp_path, monkeypatch):
    from samovar.abundance import n_sample_columns
    from samovar.paths import write_config
    from samovar.regenerate import regenerate_annotation_tables
    from samovar.table_scorers import CANDIDATE_KEYS
    from samovar.tools_import import import_tool

    if not GLOBALPATTERNS.is_file():
        pytest.skip("tests/data/globalpatterns_abundance.csv missing")
    gp = pd.read_csv(GLOBALPATTERNS)
    sample_cols = [c for c in gp.columns if c != "taxid"][:6]
    gp = gp[["taxid", *sample_cols]].head(12)
    src = tmp_path / "gp.csv"
    gp.to_csv(src, index=False)
    tables_by_mode = {}
    for mode in ("direct", "bootstrap", "glm"):
        tables_by_mode[mode] = regenerate_annotation_tables(
            src,
            tmp_path / mode,
            {"regeneration_mode": mode, "N": 6, "seed": 1, "rescale_abundance": True},
        )
        assert n_sample_columns(next(iter(tables_by_mode[mode].values())))
    annotator = next(iter(tables_by_mode["direct"]))

    tables_by_mode = {}
    for mode in ("direct", "bootstrap", "glm"):
        tables_by_mode[mode] = regenerate_annotation_tables(
            src,
            tmp_path / mode,
            {"regeneration_mode": mode, "N": 6, "seed": 1, "rescale_abundance": True},
        )
        assert n_sample_columns(next(iter(tables_by_mode[mode].values())))

    shannon = rank_methods_per_annotator(
        gp, tables_by_mode, "shannon_ks", modes=["direct", "bootstrap", "glm"]
    )
    direct_sh = next(
        r
        for r in shannon["candidates"]
        if r["mode"] == "direct" and r["annotator"] == annotator
    )
    for key in CANDIDATE_KEYS:
        assert key in direct_sh
    assert direct_sh["ks_statistic"] == 0.0
    assert direct_sh["ok"] is False
    assert shannon["winner_by_annotator"][annotator] != "direct"

    bray = rank_methods_per_annotator(
        gp, tables_by_mode, "bray_ks", modes=["direct", "bootstrap", "glm"]
    )
    direct_br = next(
        r for r in bray["candidates"] if r["mode"] == "direct" and r["annotator"] == annotator
    )
    assert direct_br["ks_statistic"] == 0.0
    assert bray["scorer"] == "bray_ks"

    def fake_jobs(items, *, config=None):
        out = {}
        for key, matrix in items:
            out[str(key)] = {"cv_goodness_of_fit": float(matrix.to_numpy().sum())}
        return out

    monkeypatch.setattr("samovar.sparsedossa2.fitcv_score_jobs", fake_jobs)
    sd2 = rank_methods_per_annotator(
        gp, tables_by_mode, "sparsedossa2_cv", modes=["direct", "bootstrap", "glm"]
    )
    assert sd2["scorer"] == "sparsedossa2_cv"
    assert sd2["by_annotator"][annotator]["candidates"]
    assert sd2["winner_by_annotator"][annotator] in {"direct", "bootstrap", "glm"}

    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    if not BRAY_PLUGIN.is_file():
        pytest.skip("tests/data/bray_ks_table_scorer.py missing")
    import_tool(
        name="bray_ks_plugin",
        tool_type="table-scoring",
        exec_path=str(BRAY_PLUGIN.resolve()),
        also_repo_build=False,
    )
    assert canonicalize_table_scorer("bray_ks_plugin") == "bray_ks_plugin"
    custom = rank_methods_per_annotator(
        gp, tables_by_mode, "bray_ks_plugin", modes=["direct", "bootstrap", "glm"]
    )
    assert custom["scorer"] == "bray_ks_plugin"
    custom_direct = next(
        r
        for r in custom["candidates"]
        if r["mode"] == "direct" and r["annotator"] == annotator
    )
    assert custom_direct["ks_statistic"] == 0.0
    assert custom["winner_by_annotator"][annotator] == bray["winner_by_annotator"][annotator]


@pytest.mark.optional
def test_table_score_heatmap_png_keeps_grid_and_opaque_background(tmp_path):
    import matplotlib.pyplot as plt

    from samovar.table_scorers import _save_table_score_heatmap_png

    matrix = pd.DataFrame(
        [[-1.0, np.nan, -3.0], [np.nan, -2.0, np.nan], [-4.0, np.nan, np.nan]],
        index=["bootstrap", "direct", "glm"],
        columns=["bootstrap", "direct", "glm"],
    )
    path = tmp_path / "TableScore_kaiju.png"
    _save_table_score_heatmap_png(matrix, path, "Table score — kaiju", "Method", "Method")
    assert path.is_file()
    img = plt.imread(path)
    assert img.ndim == 3 and img.shape[0] > 50 and img.shape[1] > 50
    if img.shape[-1] == 4:
        assert float(img[:, :, 3].min()) == 1.0
    # Failed cells stay in the grid: more than one color, not a flat square.
    flat = img.reshape(-1, img.shape[-1])
    assert len(np.unique(np.round(flat, 2), axis=0)) > 8


def test_unsupported_generator_does_not_reuse_stale_candidate(tmp_path):
    import json
    from samovar.table_scorers import load_tables_by_mode_from_run

    dest = tmp_path / "regenerated" / ".regenerated_abundance"
    candidates = dest / ".table_candidates"
    for mode in ("direct", "sparsedossa2-fit"):
        folder = candidates / mode
        folder.mkdir(parents=True)
        (folder / "toy.csv").write_text("taxid,N_1\n562,10\n")
    (candidates / "table_selection.json").write_text(json.dumps({
        "unsupported": {"sparsedossa2-fit": "too few supported taxa"},
        "generate_errors": {},
    }))
    assert set(load_tables_by_mode_from_run(tmp_path)) == {"direct"}


def test_distribution_score_ignores_unselected_columns():
    left = pd.DataFrame({
        "taxid_kraken2": [562, 562, 9606],
        "feat_gc": [0.4, 0.4, 0.6],
        "ignored": [1, 2, 3],
    })
    right = left.copy()
    right["ignored"] = [9, 9, 9]
    assert score_annotation_distributions(left, right, ["taxid_kraken2", "feat_gc"]) == 0.0


def test_distribution_score_rises_when_taxid_frequencies_shift():
    left = pd.DataFrame({"taxid_kraken2": [562, 562, 9606]})
    right = pd.DataFrame({"taxid_kraken2": [562, 9606, 9606]})
    assert score_annotation_distributions(left, right, ["taxid_kraken2"]) > 0


def test_distribution_score_accepts_annotation_frames():
    from samovar.parse_annotators import Annotation

    frame = pd.DataFrame({"taxid_kraken2": [562, 562, 9606], "feat_len": [100, 100, 150]})
    left = Annotation.from_long_table(frame)
    right = Annotation.from_long_table(frame.copy())
    assert score_annotation_distributions(left, right, ["taxid_kraken2"]) == 0.0


def test_distribution_score_rejects_targets_and_empty_input():
    frame = pd.DataFrame({
        "true": [562, 562],
        "taxid_SAMOVAR": [562, 9606],
        "taxid_kraken2": [562, 562],
    })
    with pytest.raises(ValueError, match="cannot be a distribution column"):
        score_annotation_distributions(frame, frame, ["true"])
    with pytest.raises(ValueError, match="cannot be a distribution column"):
        score_annotation_distributions(frame, frame, ["taxid_SAMOVAR"])
    with pytest.raises(ValueError, match="at least one column"):
        score_annotation_distributions(frame, frame, [])
    with pytest.raises(ValueError, match="missing"):
        score_annotation_distributions(frame, frame, ["feat_gc"])
    empty = frame.iloc[0:0]
    with pytest.raises(ValueError, match="needs rows"):
        score_annotation_distributions(empty, frame, ["taxid_kraken2"])


@pytest.mark.parametrize('config, formats', [
    ({}, {'html'}),
    ({'viz': {'style': ['opal', 'cnsplots']}}, {'html', 'png'}),
    ({'scoring_tools': ['matplotlib']}, {'png'}),
    ({'scoring_tools': ['matplotlib'], 'viz': {'style': ['altair', 'opal']}}, {'html'}),
])
def test_table_score_plots_select_formats(tmp_path, config, formats):
    from samovar.table_scorers import write_table_score_plots

    payload = {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                      'candidates': [{'mode': 'direct', 'ks_statistic': 0.5}]}}}
    candidates = payload['by_annotator']['toy']['candidates']
    candidates[0]['annotator'] = 'toy'
    candidates.append({'mode': 'bootstrap', 'annotator': 'toy', 'ks_statistic': 0.0})
    write_table_score_plots(payload, tmp_path, config)
    assert (tmp_path / 'TableScore_toy_bars_mqc.json').is_file()
    assert [row['annotator'] for row in candidates] == ['toy', 'toy']
    assert {p.suffix[1:] for p in tmp_path.glob('TableScore_toy_bars.*')} == formats


def test_table_score_fallback_and_unavailable_export(tmp_path, monkeypatch):
    from samovar.table_scorers import write_table_score_plots

    payload = {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                      'candidates': [{'mode': 'direct', 'ks_statistic': 0.5}]}}}
    monkeypatch.setattr('samovar.scores.save_scores_altair', lambda *a, **k: None)
    write_table_score_plots(payload, tmp_path)
    assert (tmp_path / 'TableScore_toy_bars.png').is_file()
    assert not list(tmp_path.glob('*.html'))
    monkeypatch.setattr('samovar.scores.save_scores_barplot', lambda *a, **k: None)
    with pytest.raises(RuntimeError, match='Incomplete TableScore'):
        write_table_score_plots(payload, tmp_path / 'broken')
    assert (tmp_path / 'broken/TableScore_toy_bars_mqc.json').is_file()


def test_table_score_partial_format_keeps_png_and_report(tmp_path, monkeypatch):
    from samovar.table_scorers import write_table_score_plots

    payload = {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                      'candidates': [{'mode': 'direct', 'ks_statistic': 0.5}]}}}
    monkeypatch.setattr('samovar.scores.save_scores_altair', lambda *a, **kw: None)
    with pytest.raises(RuntimeError, match='Incomplete TableScore'):
        write_table_score_plots(payload, tmp_path, {'viz': {'style': ['altair', 'cnsplots']}})
    assert (tmp_path / 'TableScore_toy_bars.png').is_file()
    assert (tmp_path / 'TableScore_quality_scores_mqc.json').is_file()
    assert not list(tmp_path.glob('*.html'))


def test_table_score_second_copy_failure_keeps_reports_and_rolls_back(tmp_path, monkeypatch, caplog):
    from samovar import score_views
    from samovar.table_scorers import publish_table_scores, table_score_plot_dirs

    dest = tmp_path / 'regenerated/.regenerated_abundance'
    folders = table_score_plot_dirs(dest)
    payload = {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                      'candidates': [{'mode': 'direct', 'ks_statistic': 0.5}]}}}
    publish_table_scores(payload, dest, {'viz': {'style': 'altair'}})
    for folder in folders:
        (folder / 'TableScore_toy_bars.html').write_text('previous')
    publish = score_views._publish
    attempts = []

    def fail_second(page, staging, root):
        if page.suffix == '.json':
            return publish(page, staging, root)
        attempts.append(page.name)
        if len(attempts) == 2:
            raise OSError('second copy unavailable')
        return publish(page, staging, root)

    monkeypatch.setattr(score_views, '_publish', fail_second)
    publish_table_scores(payload, dest, {'viz': {'style': 'altair'}})
    assert 'second copy unavailable' in caplog.text
    assert len(attempts) == 2
    for folder in folders:
        assert (folder / 'TableScore_toy_bars.html').read_text() == 'previous'
        assert (folder / 'TableScore_quality_scores_mqc.json').stat().st_size > 0
    monkeypatch.setattr(score_views, '_publish', publish)
    monkeypatch.setattr('samovar.scores.save_scores_altair', lambda *a, **k: None)
    publish_table_scores(payload, dest, {'viz': {'style': ['altair', 'cnsplots']}})
    png = [folder / 'TableScore_toy_bars.png' for folder in folders]
    assert png[0].read_bytes() == png[1].read_bytes() != b''


def test_table_score_json_mirror_failure_rolls_back_both_sets(tmp_path, monkeypatch):
    from samovar import score_views
    from samovar.table_scorers import publish_table_scores, table_score_plot_dirs

    dest = tmp_path / 'regenerated/.regenerated_abundance'
    folders = table_score_plot_dirs(dest)
    payload = {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                      'candidates': [{'mode': 'direct', 'ks_statistic': 0.5}]}}}
    for folder in folders:
        folder.mkdir(parents=True)
        (folder / 'TableScore_quality_scores_mqc.json').write_text('previous')
        (folder / 'TableScore_old_mqc.json').write_text('retained')
    before = {p: p.read_bytes() for folder in folders for p in folder.glob('*.json')}
    publish = score_views._publish

    def fail_mirror(page, staging, root):
        if page.suffix == '.json' and (root / page.relative_to(staging)).parent == folders[1]:
            raise PermissionError('mirror unavailable')
        return publish(page, staging, root)

    monkeypatch.setattr(score_views, '_publish', fail_mirror)
    with pytest.raises(PermissionError, match='mirror unavailable'):
        publish_table_scores(payload, dest, {})
    assert before == {p: p.read_bytes() for folder in folders for p in folder.glob('*.json')}


def test_reuse_matching_table_figures_and_repair_changed_mirror(tmp_path, monkeypatch):
    from samovar import table_scorers as tables
    from samovar.score_views import redraw_stage

    dest = tmp_path / 'regenerated/.regenerated_abundance'
    primary, mirror = tables.table_score_plot_dirs(dest)
    payload = {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                      'candidates': [{'mode': 'direct', 'ks_statistic': 0.5}]}}}
    selection = dest / 'table_selection.json'
    tables.write_table_selection(selection, payload)
    tables.publish_table_scores(payload, dest, {})
    filename = 'TableScore_toy_bars.html'
    original = tables.write_table_score_plots
    calls = []

    def observe(*args, **kwargs):
        calls.append(args[0])
        return original(*args, **kwargs)

    monkeypatch.setattr(tables, 'write_table_score_plots', observe)
    redraw_stage(mirror, None)
    assert not calls
    (mirror / filename).write_text('incomplete')
    redraw_stage(mirror, None)
    assert len(calls) == 1
    assert (mirror / filename).read_bytes() == (primary / filename).read_bytes() != b'incomplete'
    payload['by_annotator']['toy']['candidates'][0]['ks_statistic'] = 0.9
    tables.write_table_selection(selection, payload)
    redraw_stage(mirror, None)
    assert calls[-1] == payload and len(calls) == 2
    monkeypatch.setattr('samovar.scores.save_scores_altair', lambda *a, **kw: None)
    monkeypatch.setattr('samovar.scores.save_scores_barplot', lambda *a, **kw: None)
    tables.publish_table_scores(payload, dest, {})
    for folder in (primary, mirror):
        assert not (folder / filename).exists()
        assert (folder / 'TableScore_toy_bars_mqc.json').is_file()
