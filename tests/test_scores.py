"""Accuracy purity, F1 purity, and annotator quality barplots."""

import pandas as pd
import numpy as np
import pytest

from samovar.kreport import KReportTaxonomy
from samovar.scores import (
    accuracy_purity,
    annotation_scores,
    classify_call,
    f1_purity,
    majority_vote,
    purity_by_taxon,
    score_annotators,
    score_rank_fragments,
)
from samovar.viz_annotation import viz_annotation


def test_accuracy_purity_majority_within_true_taxid():
    true = ["A", "A", "A", "B", "B", "B"]
    pred = ["A", "A", "A", "A", "B", "B"]
    assert accuracy_purity(true, pred) == pytest.approx(5 / 6)
    table = purity_by_taxon(true, pred)
    by = table.set_index("true")
    assert by.loc["A", "majority_pred"] == "A"
    assert by.loc["A", "recall"] == pytest.approx(1.0)
    assert by.loc["A", "precision"] == pytest.approx(0.75)
    assert by.loc["B", "recall"] == pytest.approx(2 / 3)
    assert by.loc["B", "precision"] == pytest.approx(1.0)


def test_current_f1_equals_accuracy_and_macro_is_standard():
    from samovar.scores import format_f1_caption, standard_classification_metrics

    true = ["A", "A", "A", "B", "B", "B"]
    pred = ["A", "A", "A", "A", "B", "B"]
    stats = annotation_scores(true, pred)
    assert stats["legacy_closed_set_f1_accuracy"] == pytest.approx(5 / 6)
    assert stats["accuracy"] == pytest.approx(5 / 6)
    assert stats["f1_micro"] == pytest.approx(5 / 6)
    f1_a = 2 * 0.75 * 1.0 / 1.75
    f1_b = 2 * 1.0 * (2 / 3) / (1.0 + 2 / 3)
    assert stats["f1_macro"] == pytest.approx(0.5 * f1_a + 0.5 * f1_b)
    std = standard_classification_metrics(true, pred)
    caption = format_f1_caption(stats["legacy_closed_set_f1_accuracy"], std)
    assert "TP/N" in caption
    assert "F1-macro" in caption


def test_saved_score_adapters_preserve_legacy_meaning_without_recalculation():
    from samovar.scores import (
        adapt_binning_scores,
        adapt_profile_scores,
        adapt_quality_scores,
    )

    read = adapt_quality_scores(pd.DataFrame([{"annotator": "old", "f1": 0.4, "r2": 0.3}]))
    assert read.loc[0, "legacy_closed_set_f1_accuracy"] == 0.4
    assert read.loc[0, "legacy_read_count_r2"] == 0.3
    assert "r2" not in read
    assert "not recalculated" in read.loc[0, "warning"]
    assert adapt_profile_scores(pd.DataFrame([{"f1": 0.5}])).loc[0, "schema"] == "legacy-profile"
    assert adapt_binning_scores(pd.DataFrame([{"f1": 0.5}])).loc[0, "schema"] == "legacy-binning"


def test_f1_purity_penalises_external_calls_into_majority():
    true = ["A", "A", "A", "B", "B", "B"]
    pred = ["A", "A", "A", "A", "B", "B"]
    f1_a = 2 * 1.0 * 0.75 / (1.0 + 0.75)
    f1_b = 2 * (2 / 3) * 1.0 / ((2 / 3) + 1.0)
    assert f1_purity(true, pred) == pytest.approx(0.5 * f1_a + 0.5 * f1_b)
    assert f1_purity(true, pred) <= accuracy_purity(true, pred) + 1e-12


def test_consistent_wrong_label_is_pure_but_not_accurate():
    true = ["A", "A", "B", "B"]
    pred = ["X", "X", "Y", "Y"]
    assert accuracy_purity(true, pred) == pytest.approx(1.0)
    assert f1_purity(true, pred) == pytest.approx(1.0)
    assert annotation_scores(true, pred)["legacy_closed_set_f1_accuracy"] == pytest.approx(0.0)


def test_shared_majority_label_lowers_f1_purity():
    true = ["A", "A", "B", "B"]
    pred = ["X", "X", "X", "X"]
    assert accuracy_purity(true, pred) == pytest.approx(1.0)
    assert f1_purity(true, pred) == pytest.approx(2 / 3)


def test_unclassified_majority_is_zero_purity():
    true = ["A", "A", "A"]
    pred = ["0", "0", "0"]
    assert accuracy_purity(true, pred) == pytest.approx(0.0)
    assert f1_purity(true, pred) == pytest.approx(0.0)


def test_majority_vote_prefers_classified():
    df = pd.DataFrame(
        {
            "kaiju": ["562", "562", "0"],
            "kraken2": ["562", "9606", "9606"],
        }
    )
    votes = majority_vote(df, ["kaiju", "kraken2"])
    assert list(votes) == ["562", "0", "9606"]


def test_majority_vote_tie_abstains_independently_of_column_order():
    df = pd.DataFrame({"a": ["562", "0"], "b": ["9606", "9606"], "c": ["562", "0"]})
    assert list(majority_vote(df, ["a", "b", "c"])) == ["562", "9606"]
    tied = pd.DataFrame({"a": ["111"], "b": ["222"]})
    assert list(majority_vote(tied, ["a", "b"])) == ["0"]
    assert list(majority_vote(tied, ["b", "a"])) == ["0"]


def test_consensus_diagnostics_excludes_truth_features_and_confidence():
    from samovar.scores import resolve_consensus
    frame = pd.DataFrame({
        'seq': ['a', 'b', 'c'], 'taxID_one': [562, 562, 0],
        'taxID_two': [9606, 562, 0], 'true': [562, 9606, 562],
        'feat_gc': [562, 562, 562], 'taxID_two_confidence': [.9, .9, .9],
        'taxID_SAMOVAR': [562, 562, 562],
    })
    result = resolve_consensus(frame, list(frame))
    assert result.taxID_consensus.tolist() == ['0', '562', '0']
    assert result.reason.tolist() == ['unresolved_tie', 'unique_majority', 'no_votes']
    changed = frame.assign(true=9606)
    pd.testing.assert_frame_equal(result, resolve_consensus(changed, list(reversed(frame.columns))))
    assert resolve_consensus(frame, []).taxID_consensus.tolist() == ['0'] * 3
    assert resolve_consensus(frame.iloc[:0], list(frame)).empty


def _mean_policy(columns):
    return {'strategy': 'mean', 'confidence': {
        col: {'scale': 'probability', 'calibration': 'contract-probability-v1'} for col in columns}}


def test_mean_confidence_uses_full_sample_valid_mask_and_explicit_units():
    from samovar.scores import resolve_consensus
    cols = ['taxID_a', 'taxID_b']
    frame = pd.DataFrame({'seq': list('abcdef'), 'sample': ['s1'] * 3 + ['s2'] * 3,
                          'taxID_a': [562] * 6, 'taxID_b': [9606] * 6,
                          'taxID_a_confidence': [.9, np.nan, .3, 0, .1, np.inf],
                          'taxID_b_confidence': [55] * 3 + [20] * 3, 'true': [562] * 6})
    policy = _mean_policy(cols)
    policy['confidence']['taxID_b']['scale'] = 'percent'
    result = resolve_consensus(frame, cols, policy)
    assert result.taxID_consensus.tolist() == ['562'] * 3 + ['9606'] * 3
    context = pd.DataFrame(result.attrs['confidence_context']).set_index(['sample', 'output'])
    assert context.loc[('s1', 'taxID_a'), 'mean_confidence'] == pytest.approx(.6)
    assert context.loc[('s2', 'taxID_a'), 'mean_confidence'] == pytest.approx(.05)
    assert context.loc[('s2', 'taxID_a'), 'n_observed'] == 2
    assert context.loc[('s2', 'taxID_a'), 'coverage'] == pytest.approx(2 / 3)
    changed = resolve_consensus(frame.assign(true=0), list(reversed(cols)), policy)
    assert changed.taxID_consensus.tolist() == result.taxID_consensus.tolist()
    assert changed.selected_output.tolist() == result.selected_output.tolist()
    # Sampling would select the .3 row, where a local/subset mean would lose.
    sampled = score_annotators(frame.iloc[:3], cols, metrics_sample=1, seed=0, consensus=policy)
    assert sampled.set_index('annotator').loc['SAMOVAR', 'accuracy'] == 1


@pytest.mark.parametrize('strategy', ['mean', 'local'])
def test_confidence_ranks_outputs_not_taxon_weight_sums_or_less_popular_candidates(strategy):
    from samovar.scores import resolve_consensus
    cols = ['taxID_a1', 'taxID_a2', 'taxID_b1', 'taxID_b2', 'taxID_c']
    frame = pd.DataFrame(dict(zip(cols, [[562], [562], [9606], [9606], [4932]])))
    for col, value in zip(cols, [.6, .6, .9, .1, 1]):
        frame[col + '_confidence'] = value
    policy = _mean_policy(cols)
    policy['strategy'] = strategy
    result = resolve_consensus(frame, cols, policy)
    assert result.taxID_consensus.tolist() == ['9606']
    assert result.selected_output.tolist() == ['taxID_b1']
    frame['taxID_a1_confidence'], frame['taxID_a2_confidence'] = .95, .95
    shared = resolve_consensus(frame, list(reversed(cols)), policy)
    assert shared.taxID_consensus.tolist() == ['562']
    assert shared.selected_output.tolist() == ['taxID_a1']
    # A unique vote-count winner ignores the higher-confidence minority.
    frame['taxID_c'] = 562
    assert resolve_consensus(frame, cols, policy).taxID_consensus.tolist() == ['562']


def test_mean_equal_missing_and_incompatible_confidence():
    from samovar.scores import resolve_consensus
    cols = ['taxID_a', 'taxID_b']
    frame = pd.DataFrame({'taxID_a': [562], 'taxID_b': [9606],
                          'taxID_a_confidence': [.9], 'taxID_b_confidence': [.9]})
    policy = _mean_policy(cols)
    result = resolve_consensus(frame, cols, policy)
    assert result.taxID_consensus.tolist() == ['0']
    assert result.confidence.isna().all()
    frame['taxID_a_confidence'], frame['taxID_b_confidence'] = 0, np.nan
    result = resolve_consensus(frame, cols, policy)
    assert result.taxID_consensus.tolist() == ['562']
    assert result.confidence.tolist() == [0]
    frame['taxID_a_confidence'] = np.inf
    assert resolve_consensus(frame, cols, policy).reason.tolist() == ['missing_confidence']
    frame['taxID_a_confidence'], frame['taxID_b_confidence'] = .9, .8
    policy['confidence']['taxID_b']['calibration'] = 'incompatible-reference'
    result = resolve_consensus(frame, cols, policy)
    assert result.taxID_consensus.tolist() == ['0']
    assert result.reason.tolist() == ['incompatible_calibration']
    assert resolve_consensus(frame, cols, {'strategy': 'mean'}).reason.tolist() == ['missing_confidence']


@pytest.mark.parametrize('declaration', [
    {'scale': 'raw', 'calibration': 'unknown'},
    {'scale': 'probability'},
    {'scale': 'probability', 'calibration': ''},
])
def test_mean_requires_an_explicit_comparable_confidence_contract(declaration):
    from samovar.scores import normalize_consensus_config
    with pytest.raises(ValueError, match='scale probability/percent'):
        normalize_consensus_config({'strategy': 'mean', 'confidence': {'taxID_a': declaration}})


@pytest.mark.parametrize('unusable', [np.nan, np.inf, -1, 2, 'invalid'])
def test_local_confidence_overrides_mean_and_partial_values_use_mean_fallback(unusable):
    from samovar.scores import resolve_consensus
    cols = ['taxID_a', 'taxID_b']
    frame = pd.DataFrame({'taxID_a': [562] * 5, 'taxID_b': [9606] * 5,
                          'taxID_a_confidence': [.1, 1, 1, unusable, .5],
                          'taxID_b_confidence': [.8, .1, .1, .1, .5], 'true': [562] * 5})
    policy = {**_mean_policy(cols), 'strategy': 'local', 'fallback': 'mean'}
    result = resolve_consensus(frame, cols, policy)
    assert result.taxID_consensus.tolist() == ['9606', '562', '562', '562', '0']
    assert result.source.tolist() == ['local_confidence'] * 3 + ['mean_confidence', 'local_confidence']
    assert result.fallback.tolist() == ['', '', '', 'missing_local_confidence', '']
    assert result.loc[3, 'confidence'] == pytest.approx(.65)
    assert result.loc[4, 'reason'] == 'unresolved_tie'
    assert pd.isna(result.loc[4, 'confidence'])
    other = resolve_consensus(frame.assign(true=9606), list(reversed(cols)), policy)
    assert other.taxID_consensus.tolist() == result.taxID_consensus.tolist()


def test_local_incompatible_calibration_is_explicit_fallback_not_raw_comparison():
    from samovar.scores import resolve_consensus, normalize_consensus_config
    cols = ['taxID_a', 'taxID_b']
    policy = {**_mean_policy(cols), 'strategy': 'local'}
    policy['confidence']['taxID_b']['calibration'] = 'another-context'
    frame = pd.DataFrame({'taxID_a': [562], 'taxID_b': [9606],
                          'taxID_a_confidence': [.9], 'taxID_b_confidence': [.1]})
    result = resolve_consensus(frame, cols, policy)
    assert result.taxID_consensus.tolist() == ['0']
    assert result.fallback.tolist() == ['incompatible_local_calibration']
    assert result.reason.tolist() == ['incompatible_calibration']
    with pytest.raises(ValueError, match='consensus.fallback'):
        normalize_consensus_config({**policy, 'fallback': 'unavailable-quality-provider'})


@pytest.mark.parametrize('strategy', ['mean', 'local'])
def test_consensus_threshold_is_explicit_and_preserves_unique_majorities(strategy):
    from samovar.scores import resolve_consensus
    cols = ['taxID_a', 'taxID_b', 'taxID_c']
    samples = ['below', 'boundary', 'majority', 'equal', 'missing', 'no_votes']
    frame = pd.DataFrame({'sample': samples, 'taxID_a': [562] * 5 + [0],
                          'taxID_b': [9606] * 5 + [0], 'taxID_c': [0, 0, 562, 0, 0, 0],
                          'taxID_a_confidence': [.1, .5, 0, .7, np.nan, .9],
                          'taxID_b_confidence': [.2, .3, .99, .7, np.inf, .9],
                          'taxID_c_confidence': [1, 1, 0, 1, np.nan, .9]})
    policy = {**_mean_policy(cols), 'strategy': strategy, 'min_confidence': .5}
    result = resolve_consensus(frame, cols, policy)
    assert result.taxID_consensus.tolist() == ['0', '562', '562', '0', '0', '0']
    assert result.reason.tolist() == ['low_confidence', strategy + '_confidence',
                                     'unique_majority', 'unresolved_tie', 'missing_confidence', 'no_votes']
    assert result.confidence.dropna().tolist() == [.5]
    assert result.abstained.tolist() == [True, False, False, True, True, True]
    context = pd.DataFrame(result.attrs['consensus_summary']).set_index('sample')
    assert context.n_reads.sum() == 6 and context.n_classified.sum() == 2
    assert context.n_abstained.sum() == 4
    assert context.loc['below', 'n_low_confidence'] == 1
    assert context.loc['majority', 'coverage'] == 1
    assert context.loc['missing', 'n_missing_confidence'] == 1
    unfiltered = resolve_consensus(frame, cols, {**policy, 'min_confidence': None})
    assert unfiltered.loc[0, 'taxID_consensus'] == '9606'
    other = resolve_consensus(frame.assign(true=0), list(reversed(cols)), policy)
    assert other.taxID_consensus.tolist() == result.taxID_consensus.tolist()


@pytest.mark.parametrize('value', [True, -.1, 1.1, np.inf, np.nan, '0.5'])
def test_consensus_threshold_requires_a_normalized_finite_value(value):
    from samovar.scores import normalize_consensus_config
    with pytest.raises(ValueError, match='consensus.min_confidence'):
        normalize_consensus_config({'strategy': 'mean', 'min_confidence': value})


def test_default_scores_skip_opal_and_split_read_types_once():
    df = pd.DataFrame(
        {
            "kaiju": ["562", "562", "9606", "9606"],
            "kraken2": ["562", "9606", "9606", "9606"],
            "true": ["562", "562", "9606", "9606"],
            "read_type": ["illumina", "illumina", "ont", "ont"],
        }
    )
    full = score_annotators(df.drop(columns=["read_type"]), ["kaiju", "kraken2"], opal=True)
    plain = score_annotators(df, ["kaiju", "kraken2"])
    overall = plain[plain["read_type"] == "all"]
    assert "completeness" not in plain.columns
    assert "completeness" not in full.columns
    assert overall["schema"].eq("read-quality-v2").all()
    assert overall["accuracy"].tolist() == full["accuracy"].tolist()
    assert set(plain["read_type"]) == {"all", "illumina", "ont"}
    sampled = score_annotators(df.drop(columns=["read_type"]), ["kaiju"], metrics_sample=2, seed=1)
    assert int(sampled["n_sampled"].iloc[0]) == 2


def test_score_annotators_adds_consensus_and_keeps_samovar():
    df = pd.DataFrame(
        {
            "kaiju": ["562", "562", "9606", "9606"],
            "kraken2": ["562", "9606", "9606", "9606"],
            "SAMOVAR": ["562", "562", "9606", "9606"],
            "true": ["562", "562", "9606", "9606"],
        }
    )
    table = score_annotators(df, ["kaiju", "kraken2", "SAMOVAR"])
    names = list(table["annotator"].astype(str))
    assert names[-1] == "SAMOVAR"
    assert names.count("SAMOVAR") == 1
    assert "consensus" not in names
    assert "kaiju" in names and "kraken2" in names
    assert "accuracy_purity" not in table.columns
    diagnosed = score_annotators(
        df, ["kaiju", "kraken2", "SAMOVAR"], metrics=["accuracy_purity", "f1_purity"],
    )
    assert (diagnosed["accuracy_purity"] >= 0).all()
    assert (diagnosed["f1_purity"] >= 0).all()


def test_score_annotators_names_majority_vote_samovar():
    df = pd.DataFrame(
        {
            "kaiju": ["562", "562", "9606", "9606"],
            "kraken2": ["562", "9606", "9606", "9606"],
            "true": ["562", "562", "9606", "9606"],
        }
    )
    table = score_annotators(df, ["kaiju", "kraken2"])
    names = list(table["annotator"].astype(str))
    assert names[-1] == "SAMOVAR"
    assert "consensus" not in names


def test_false_taxids_stay_in_the_profile_counts():
    """Two distinct false taxids are two false positives; 0 and other are not."""
    y = ["562", "562", "9606", "9606"]
    p = ["562", "111", "222", "0"]
    gold = {t for t in y if t != "0"}
    called = {t for t in p if t not in {"0", "other"}}
    assert len(gold & called) == 1
    assert len(called - gold) == 2
    assert len(gold - called) == 1
    from samovar.profiles import metadata
    from samovar.scores import profile_scores

    meta = metadata({"rank": "taxid", "normalization": "all"})
    native = profile_scores(
        pd.DataFrame({"taxid": ["562", "111", "222", "0"], "N_s": [1, 1, 1, 1]}),
        pd.DataFrame({"taxid": ["562", "9606"], "N_s": [2, 2]}),
        meta,
        meta,
    ).iloc[0]
    assert (native["tp"], native["fp"], native["fn"]) == (1, 2, 1)
    assert native["precision"] == pytest.approx(1 / 3)
    assert native["recall"] == pytest.approx(1 / 2)
    assert native["f1"] == pytest.approx(0.4)
    assert native["l1_norm"] == pytest.approx(1.5)
    frame = pd.DataFrame({"true": y, "taxID_test_0": p, "sample": ["A", "A", "B", "B"]})
    table = score_annotators(frame, ["taxID_test_0"], include_consensus=False, opal=True)
    assert "opal_tp" not in table.columns and "l1_norm" not in table.columns
    assert list(frame["taxID_test_0"]) == p
    repeated = profile_scores(
        pd.DataFrame({"taxid": ["111"], "N_s": [2]}),
        pd.DataFrame({"taxid": ["562"], "N_s": [2]}),
        meta, meta,
    ).iloc[0]
    assert repeated["fp"] == 1
    blank = profile_scores(
        pd.DataFrame({"taxid": ["0"], "N_s": [4]}),
        pd.DataFrame({"taxid": ["562", "9606"], "N_s": [2, 2]}),
        meta, meta,
    ).iloc[0]
    assert blank["fp"] == 0 and blank["fn"] == 2
    assert blank["precision"] != blank["precision"]
    assert blank["f1"] != blank["f1"]


@pytest.mark.parametrize('fail_view', [False, True])
def test_binning_report_preserves_rank_scorer_and_summary(tmp_path, monkeypatch, caplog, fail_view):
    import json
    from samovar.scores import report_rank_fragments
    from samovar.repeats import _score_rows
    import samovar.kreport
    import samovar.taxdump

    nodes = tmp_path / "nodes.dmp"
    nodes.write_text("pinned taxonomy")
    monkeypatch.setattr(samovar.taxdump, "nodes_dmp", lambda: nodes)
    monkeypatch.setattr(samovar.kreport.KReportTaxonomy, "from_taxdump", lambda path: _RANK_TREE)
    frame = pd.DataFrame({"sample": ["A"] * 5, "seq": ["a", "b", "c", "d", "e"],
                          "true": [562, 562, 562, 562, 562],
                          "taxID_k2_0": [562, 562, 4932, 0, 2]})
    plots = tmp_path / "initial_annotations_plots"
    plots.mkdir()
    if fail_view:
        def unavailable(*args):
            raise RuntimeError('unavailable backend')

        monkeypatch.setattr('samovar.score_views.render_scores', unavailable)
    report_rank_fragments(frame, plots, rank="genus")
    if fail_view:
        assert 'unavailable backend' in caplog.text
    else:
        assert (plots / 'views/altair/binning_scores-1.html').is_file()
    row = pd.read_csv(plots / "binning_scores.csv").iloc[0]
    assert row["schema"] == "kraken2-rank-v1"
    assert (row.tp, row.fp, row.fn, row.vp) == (2, 1, 1, 1)
    assert row.f1 == pytest.approx(0.5)
    payload = json.loads((plots / "binning_scores_mqc.json").read_text())
    assert payload["data"]["0"]["truth_source"] == "annotation:true"
    summary = []
    _score_rows(summary, tmp_path, "initial", "0001", 42)
    assert any(item["metric"] == "f1" and item["value"] == 0.5 for item in summary)
    report_rank_fragments(frame, plots, rank="genus", paired_samples={"A"})
    pair = pd.read_csv(plots / "binning_scores.csv").iloc[0]
    assert pair.unit == "fragment"
    assert (pair.tp, pair.fp, pair.fn, pair.vp, pair.total) == (2, 1, 1, 1, 5)
    assert pair.f1 == pytest.approx(0.5)
    assert "mate predictions unavailable" not in str(pair.reason)


def test_same_short_name_keeps_both_profile_identities():
    from samovar.abundance import annotation_to_abundance_tables

    tables = annotation_to_abundance_tables(pd.DataFrame({
        "taxID_k2_0": ["562", "9606"],
        "taxID_k2_1": ["111", "222"],
    }))
    assert set(tables) == {"taxID_k2_0", "taxID_k2_1"}
    assert set(tables["taxID_k2_1"]["taxid"]) == {"111", "222"}


def test_score_annotators_without_ground_truth():
    df = pd.DataFrame(
        {
            "kaiju": ["562", "562", "9606", "0"],
            "kraken2": ["562", "9606", "9606", "9606"],
        }
    )
    table = score_annotators(df, ["kaiju", "kraken2"])
    names = list(table["annotator"].astype(str))
    assert "kaiju" in names and "kraken2" in names
    assert names[-1] == "SAMOVAR"
    assert table["legacy_closed_set_f1_accuracy"].isna().all()
    assert "r2" not in table.columns
    assert (table["n_reads"] == 4).all()


@pytest.mark.parametrize("opal", [False, True])
def test_viz_annotation_writes_static_scores(tmp_path, monkeypatch, opal):
    calls = []
    monkeypatch.setattr("samovar.opal.maybe_run_opal", lambda *args, **kwargs: calls.append(kwargs))
    df = pd.DataFrame(
        {
            "seq": [f"r{i}" for i in range(20)],
            "taxID_kaiju_0": [562] * 10 + [9606] * 8 + [0, 0],
            "taxID_kraken2_1": [562] * 8 + [9606] * 10 + [0, 0],
            "taxid_SAMOVAR": [562] * 10 + [9606] * 10,
            "true": [562] * 10 + [9606] * 10,
        }
    )
    out = tmp_path / "plots"
    results = viz_annotation(
        df,
        type=("scores",),
        show_top=0,
        output_dir=str(out),
        plot=False,
        rank="none",
        use_names=False,
        opal=opal,
        style="cnsplots",
    )
    assert "scores" in results
    assert not results["scores"].empty
    assert (out / "views/cnsplots/quality_scores-1.png").is_file()
    assert (out / "quality_scores.csv").is_file()
    assert not (out / "purity_by_taxon.csv").exists()
    csv = pd.read_csv(out / "quality_scores.csv")
    assert "accuracy_purity" not in csv.columns
    assert "completeness" not in csv.columns
    assert "accuracy" in csv.columns
    assert "f1_macro" in csv.columns
    assert csv["schema"].eq("read-quality-v2").all()
    assert "legacy_closed_set_f1_accuracy" in csv.columns
    assert not (out / "opal_scores.png").exists()
    assert not (out / "opal_scores.html").exists()
    assert bool(calls) == opal
    import matplotlib.image as mpimg

    for name in ("views/cnsplots/quality_scores-1.png",):
        arr = mpimg.imread(out / name)
        assert arr.shape[1] >= 1400, f"{name} width {arr.shape[1]} is too low-res"
        assert arr.shape[0] >= 700, f"{name} height {arr.shape[0]} is too low-res"
    assert "legacy_closed_set_f1_accuracy" in csv.columns
    assert "r2" not in csv.columns
    assert "SAMOVAR" in set(csv["annotator"].astype(str))
    assert "consensus" not in set(csv["annotator"].astype(str))


def test_classification_marginals_match_sklearn_and_opal_reference():
    import numpy as np
    from sklearn.metrics import precision_recall_fscore_support, multilabel_confusion_matrix
    from samovar.scores import standard_classification_metrics
    from samovar.opal import confusion_rates

    rng = np.random.default_rng(42)
    y = rng.choice(["A", "B", "C", "0"], 1003)
    p = rng.choice(["A", "B", "D", "0"], 1003)
    result = standard_classification_metrics(y, p)
    for average, keys in [("macro", ("precision_macro", "recall_macro", "f1_macro")),
                          ("micro", (None, None, "f1_micro")),
                          ("weighted", (None, None, "f1_weighted"))]:
        values = precision_recall_fscore_support(y, p, average=average, zero_division=0)
        for key, value in zip(keys, values):
            if key:
                assert result[key] == pytest.approx(value, abs=1e-12)
    assert result["accuracy"] == pytest.approx(float((y == p).mean()), abs=1e-12)
    categories = ["A", "B", "C", "D", "0", "unused"]
    categorical = standard_classification_metrics(
        pd.Series(pd.Categorical(y, categories=categories)),
        pd.Series(pd.Categorical(p, categories=categories)),
    )
    assert categorical == pytest.approx(result, abs=1e-12)
    matrices = multilabel_confusion_matrix(y, p, labels=["A", "B", "C"])
    tn, fp, fn, tp = (matrices[:, i, j] for i, j in [(0, 0), (0, 1), (1, 0), (1, 1)])
    rates = confusion_rates(y, p)
    for key, a, b in [("tnr", tn, tn + fp), ("tpr", tp, tp + fn),
                       ("fpr", fp, fp + tn), ("fnr", fn, fn + tp)]:
        expected = np.divide(a, b, out=np.zeros_like(a, dtype=float), where=b > 0).mean()
        assert rates[key] == pytest.approx(expected, abs=1e-12)


def test_selected_metrics_skip_unused_computations(monkeypatch):
    import samovar.scores as scores
    def forbidden(*args, **kwargs):
        raise AssertionError("disabled metric was computed")
    monkeypatch.setattr(scores, "annotation_scores", forbidden)
    frame = pd.DataFrame({"kaiju": ["562", "0"], "true": ["562", "562"]})
    result = scores.score_annotators(frame, ["kaiju"], metrics=["accuracy"])
    assert result.loc[0, "accuracy"] == 0.5
    assert "r2" not in result.columns
    assert "f1_purity" not in result.columns
    assert result.loc[0, "n_reads"] == 2


_RANK_TREE = KReportTaxonomy({
    1: (1, "no rank"),
    2: (1, "superkingdom"),
    1236: (2, "family"),
    561: (1236, "genus"),
    562: (561, "species"),
    5621: (562, "no rank"),
    4930: (2, "genus"),
    4932: (4930, "species"),
})


def test_genus_calls_match_the_hand_table():
    assert classify_call(_RANK_TREE, 562, 561, "genus")[0] == "tp"
    assert classify_call(_RANK_TREE, 562, 5621, "genus")[0] == "tp"
    assert classify_call(_RANK_TREE, 562, 1236, "genus")[0] == "vp"
    assert classify_call(_RANK_TREE, 562, 4930, "genus")[0] == "fp"
    assert classify_call(_RANK_TREE, 562, 0, "genus")[0] == "fn"
    assert classify_call(_RANK_TREE, 9999, 562, "genus") == ("unscorable", "unknown true lineage")
    assert classify_call(_RANK_TREE, 562, "missing-node", "genus") == ("unscorable", "unresolved prediction")
    assert classify_call(_RANK_TREE, 562, 5621, "species")[0] == "tp"
    assert classify_call(_RANK_TREE, 562, 561, "species")[0] == "vp"
    assert classify_call(_RANK_TREE, 562, 4932, "species")[0] == "fp"


def test_manual_rank_counts_and_undefined_ratios():
    frame = pd.DataFrame({
        "true": [562, 562, 562, 562, 562],
        "taxID_k2_0": [561, 5621, 4930, 0, 1236],
        "sample": ["A"] * 5,
    })
    row = score_rank_fragments(frame, _RANK_TREE, rank="genus", pred_col="taxID_k2_0", tool="k2")[0]
    assert (row["tp"], row["fp"], row["fn"], row["vp"], row["total"]) == (2, 1, 1, 1, 5)
    assert row["ppv"] == pytest.approx(2 / 3)
    assert row["sensitivity"] == pytest.approx(2 / 5)
    assert row["f1"] == pytest.approx(1 / 2)
    assert row["coverage"] == pytest.approx(4 / 5)
    assert row["classified_at_rank"] == pytest.approx(3 / 5)
    assert row["schema"] == "kraken2-rank-v1"

    only_fn = score_rank_fragments(
        pd.DataFrame({"true": [562], "taxID_k2_0": [0]}),
        _RANK_TREE, rank="genus", pred_col="taxID_k2_0", tool="k2",
    )[0]
    assert only_fn["ppv"] == "" and only_fn["f1"] == ""
    assert "undefined PPV" in only_fn["reason"]
    assert only_fn["sensitivity"] == 0

    missing = score_rank_fragments(
        pd.DataFrame({"true": ["", "9999"], "taxID_k2_0": [562, 562]}),
        _RANK_TREE, rank="genus", pred_col="taxID_k2_0", tool="k2",
    )[0]
    assert missing["total"] == 0 and missing["unscorable"] == 2
    assert missing["sensitivity"] == "" and "no evaluated fragments" in missing["reason"]


def test_pairs_count_once_and_sources_stay_separate():
    paired = pd.DataFrame({
        "seq": ["r/1", "r/2", "s/1", "s/2", "ont1"],
        "true": [562, 562, 562, 4932, 562],
        "taxID_k2_0": [561, 561, 561, 561, 0],
    })
    row = score_rank_fragments(paired, _RANK_TREE, rank="genus", pred_col="taxID_k2_0", tool="k2")[0]
    assert row["unit"] == "mixed"
    assert row["tp"] == 1 and row["unscorable"] == 1 and row["fn"] == 1
    assert row["total"] == 2
    with pytest.raises(ValueError, match="read-level"):
        score_rank_fragments(
            pd.DataFrame({"taxid": [562], "N_A": [1]}),
            _RANK_TREE, rank="genus", pred_col="taxID_k2_0", tool="k2",
        )
    frame = pd.DataFrame({"true": [562], "table_true": [4932], "taxID_k2_0": [562]})
    reads = score_rank_fragments(
        frame, _RANK_TREE, rank="species", pred_col="taxID_k2_0", tool="k2", truth_source="reads",
    )[0]
    table = score_rank_fragments(
        frame, _RANK_TREE, rank="species", pred_col="taxID_k2_0", tool="k2",
        truth_col="table_true", truth_source="per-read-table",
    )[0]
    assert reads["tp"] == 1 and table["fp"] == 1
    assert reads["truth_source"] != table["truth_source"]


def test_quality_scores_use_run_names_not_tool_index(tmp_path):
    import yaml

    from samovar.profiles import write_profiles
    from samovar.repeats import publish_package, set_repeat_state, write_long_tables
    from samovar.stage_report import read_annotator_labels

    labels = read_annotator_labels([
        {"run_name": "k2b", "type": "kraken2"},
        {"run_name": "sylphpart", "type": "sylph", "output_level": "profile"},
        {"run_name": "k2a", "type": "kraken2"},
    ])
    assert labels["kraken2_0"] == "k2a"
    assert labels["taxID_kraken2_1"] == "k2b"
    assert "sylph_0" not in labels

    run = tmp_path / "run"
    plots = run / "initial_annotations_plots"
    cfg = run / ".log" / "configs"
    cfg.mkdir(parents=True)
    (cfg / "config_init.yaml").write_text(yaml.safe_dump({"run_config": [
        {"run_name": "k2b", "type": "kraken2"},
        {"run_name": "k2a", "type": "kraken2"},
    ]}), encoding="utf-8")
    frame = pd.DataFrame({
        "seq": ["r1", "r2"],
        "true": ["562", "562"],
        "sample": ["A", "A"],
        "taxID_kraken2_0": ["562", "562"],
        "taxID_kraken2_1": ["9606", "9606"],
    })
    viz_annotation(
        frame, type=("scores",), output_dir=str(plots), rank="none", use_names=False, plot=False,
    )
    scores = pd.read_csv(plots / "quality_scores.csv")
    assert set(scores["annotator"]) >= {"k2a", "k2b"}
    assert not scores["annotator"].astype(str).str.startswith("kraken2_").any()

    mixed = tmp_path / "mixed"
    mixed_plots = mixed / "initial_annotations_plots"
    mixed_cfg = mixed / ".log" / "configs"
    mixed_cfg.mkdir(parents=True)
    (mixed_cfg / "config_init.yaml").write_text(yaml.safe_dump({"run_config": [
        {"run_name": "kraken2", "type": "kraken2"},
        {"run_name": "k2b", "type": "kraken2"},
    ]}), encoding="utf-8")
    viz_annotation(
        frame, type=("scores",), output_dir=str(mixed_plots), rank="none", use_names=False, plot=False,
    )
    mixed_scores = pd.read_csv(mixed_plots / "quality_scores.csv")
    assert set(mixed_scores["annotator"]) >= {"kraken2", "k2b", "SAMOVAR"}

    root = tmp_path / "pkg"
    publish_package(root, count=1, base_seed=1, kind="generated", identity="generated:names")
    set_repeat_state(root, "0001", "succeeded", stage="pipeline")
    child = root / "out_0001" / "initial_profiles"
    table = pd.DataFrame({"taxid": ["562"], "N_A": [3]})
    write_profiles(child, {"taxID_kraken2_0": table}, {
        "taxID_kraken2_0": dict(kind="abundance", unit="counts", basis="reads", taxonomy="ncbi",
                                rank="species", normalization="all", run_name="k2a"),
    })
    written = write_long_tables(root)
    text = written["profiles"].read_text(encoding="utf-8")
    assert "k2a" in text
    assert "taxID_kraken2_0" not in text


def test_streamed_rank_scores_preserve_fragment_scoring_across_chunks(tmp_path, monkeypatch):
    from pathlib import Path
    from samovar.scores import report_rank_fragments
    source = tmp_path / 'annotations'
    source.mkdir()
    frame = pd.DataFrame({
        'seq': ['a/1', 'b/1', 'a/2', 'b/2', 'single', 'single', 'missing/1', 'different/1', 'different/2', 'se'],
        'sample': ['s'] * 10, 'true': [562] * 10,
        'taxID_a': [562, 0, 562, 0, 562, 562, 562, 562, 4932, 9606],
    })
    csv = source / 'combined_annotation_table.csv'
    frame.to_csv(csv, index=False)
    expected, actual = tmp_path / 'memory', tmp_path / 'streamed'
    assert report_rank_fragments(frame, expected, rank='species', defer=True)
    read_csv = pd.read_csv

    def bounded_read(path, *args, **kwargs):
        if Path(path) == csv and kwargs.get('nrows') != 0:
            assert kwargs.get('chunksize')
            kwargs['chunksize'] = 1
        return read_csv(path, *args, **kwargs)

    monkeypatch.setattr(pd, 'read_csv', bounded_read)
    assert report_rank_fragments(frame, actual, rank='species', annotation_dir=source, defer=True)
    left = pd.read_csv(expected / 'binning_scores.csv')
    right = pd.read_csv(actual / 'binning_scores.csv')
    for table in (left, right):
        table['reason'] = table['reason'].map(lambda text: '; '.join(sorted(text.split('; '))))
    pd.testing.assert_frame_equal(left, right)
    assert not list((actual / '.tmp').iterdir())
