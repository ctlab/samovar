"""Stage JSON summaries and MultiQC custom-content staging."""

import json
from pathlib import Path

import pytest

from samovar.exec_control import mark_done
from samovar.stage_report import bundle_multiqc, write_stage_report


def test_mark_done_writes_samovar_json(tmp_path):
    (tmp_path / "initial").mkdir()
    (tmp_path / "initial" / "1_full_R1.fastq").write_text("@r\nA\n+\nI\n")
    mark_done(tmp_path, "setup_reads")
    report = tmp_path / ".log" / "multiqc" / "setup_reads.samovar.json"
    assert report.is_file()
    text = report.read_text()
    assert '"stage": "setup_reads"' in text
    assert "Read setup" in text
    assert "samovar_version" in text


def test_bundle_multiqc_includes_plots_and_scores(tmp_path):
    plots = tmp_path / "initial_annotations_plots"
    plots.mkdir()
    (plots / "scores.png").write_bytes(b"\x89PNG\r\n\x1a\n" + b"\x00" * 16)
    (plots / "F1_kaiju.html").write_text(
        '<html><body><div id="vis"></div>'
        "<script>var spec = {\"mark\": \"bar\"}; var embedOpt = {};</script>"
        "</body></html>"
    )
    (plots / "F1_kaiju_mqc.json").write_text(
        json.dumps(
            {
                "plot_type": "heatmap",
                "section_name": "F1 heatmap — kaiju",
                "data": [[1, 0], [0, 1]],
                "xcats": ["562", "9606"],
                "ycats": ["562", "9606"],
            }
        )
    )
    (plots / "quality_scores.csv").write_text(
        "annotator,accuracy,f1,completeness\nkaiju,0.5,0.4,0.3\nkraken2,0.6,0.5,0.2\nconsensus,0.55,0.45,0.4\n"
    )
    write_stage_report(tmp_path, "viz_initial")
    staged = bundle_multiqc(tmp_path)
    assert (staged / "00_run_options_mqc.html").is_file()
    html = (staged / "00_run_options_mqc.html").read_text()
    assert "SAMOVAR" in html or "Options used" in html
    assert not (staged / "00_SamovaR_pipeline_mqc.html").exists()
    assert not list(staged.glob("*altair*"))
    jsons = list(staged.glob("*_mqc.json"))
    assert jsons
    scores = json.loads(next(p for p in jsons if "quality_scores" in p.name).read_text())
    assert "not recalculated" in scores["description"]
    assert "kaiju" in scores["data"] and "kraken2" in scores["data"]
    assert "SAMOVAR" in scores["data"]
    assert "consensus" not in scores["data"]
    bars = json.loads(next(p for p in jsons if "score_bars" in p.name).read_text())
    assert bars["pconfig"]["stacking"] == "group"
    assert bars["pconfig"]["cpswitch"] is False
    assert bars["pconfig"]["sort_samples"] is False
    assert "Accuracy" in bars["data"]
    assert "kaiju" in bars["data"]["Accuracy"]
    cfg = (staged / "multiqc_config.yaml").read_text()
    assert "intro_text: SAMOVAR report" in cfg
    assert (staged / "99_conclusion_mqc.html").is_file()
    assert "Raw" in next(p for p in jsons if "F1_kaiju" in p.name).read_text()


def test_rebuild_reads_versioned_profile_and_binning_scores_without_rescoring(tmp_path, monkeypatch):
    plots = tmp_path / "initial_annotations_plots"
    plots.mkdir()
    (plots / "profile_quality_scores.csv").write_text(
        "annotator,ground_truth,truth_source,sample,f1,r2,reason,schema\n"
        "kraken,reads,realized reads,A,0.8,0.7,,profile-v2\n",
        encoding="utf-8",
    )
    (plots / "binning_scores.csv").write_text(
        "tool,truth_source,sample,rank,tp,fp,f1,reason,schema\n"
        "taxID_kraken,annotation:true,A,species,8,2,0.8,,kraken2-rank-v1\n",
        encoding="utf-8",
    )

    def forbidden(*args, **kwargs):
        raise AssertionError("saved score rebuild called a numerical scorer")

    monkeypatch.setattr("samovar.scores.profile_scores", forbidden)
    monkeypatch.setattr("samovar.scores.report_rank_fragments", forbidden)
    report = json.loads(write_stage_report(tmp_path, "viz_initial").read_text())
    assert report["schema_version"] == 2
    assert report["summary"]["profile_quality_scores"][0]["truth_source"] == "realized reads"
    assert report["summary"]["binning_scores"][0]["rank"] == "species"

    staged = bundle_multiqc(tmp_path)
    profile = json.loads(next(staged.glob("*profile_quality_scores_mqc.json")).read_text())
    binning = json.loads(next(staged.glob("*binning_scores_mqc.json")).read_text())
    assert profile["data"]["0"]["schema"] == "profile-v2"
    assert profile["data"]["0"]["ground_truth"] == "reads"
    assert binning["data"]["0"]["schema"] == "kraken2-rank-v1"
    assert binning["data"]["0"]["truth_source"] == "annotation:true"

    from samovar.multiqc_report import effective_settings

    profiles_only = bundle_multiqc(tmp_path, effective_settings([{"sections": ["profiles"]}]))
    assert list(profiles_only.glob("*profile_quality_scores_mqc.json"))
    assert not list(profiles_only.glob("*binning_scores_mqc.json"))
    binning_only = bundle_multiqc(tmp_path, effective_settings([{"sections": ["benchmark"]}]))
    assert list(binning_only.glob("*binning_scores_mqc.json"))
    assert not list(binning_only.glob("*profile_quality_scores_mqc.json"))


def test_bundle_profiles_without_ground_truth(tmp_path):
    import pandas as pd
    from samovar.profiles import write_profiles, read_profiles

    table = pd.DataFrame({"taxid": ["562", "0"], "N_patient_A": [8, 2]})
    for phase in ("initial", "reprofiled"):
        write_profiles(tmp_path / f"{phase}_profiles", {"baseline": table},
                       {"baseline": {"normalization": "all", "database": "fixture"}})
    staged = bundle_multiqc(tmp_path)
    for phase, title in (("initial", "Raw"), ("reprofiled", "Reprofiled")):
        tables, metas = read_profiles(staged / "profiles" / phase)
        pd.testing.assert_frame_equal(tables["baseline"], table, check_dtype=False)
        assert metas["baseline"]["stage"] == phase
        payload = json.loads(next(staged.glob(f"*_{phase}_profile_inventory_mqc.json")).read_text())
        assert payload["section_name"] == f"{title} — Profile inventory"
        assert payload["data"]["0"]["unassigned_fraction"] == 0.2
        assert payload["data"]["0"]["sample"] == "patient_A"
    (staged / "profiles" / "initial" / "stale.csv").write_text("obsolete")
    bundle_multiqc(tmp_path)
    assert not (staged / "profiles" / "initial" / "stale.csv").exists()


def test_write_heatmap_mqc_is_native_multiqc(tmp_path):
    import pandas as pd

    from samovar.stage_report import write_heatmap_mqc

    mat = pd.DataFrame([[1, 2], [3, 4]], index=["a", "b"], columns=["x", "y"])
    path = tmp_path / "initial_annotations_plots" / "F1_kaiju_mqc.json"
    write_heatmap_mqc(
        mat,
        path,
        section_name="F1 heatmap — kaiju",
        description="exportable",
        xlab="pred",
        ylab="true",
    )
    payload = json.loads(path.read_text())
    assert payload["plot_type"] == "heatmap"
    assert payload["data"] == [[1, 2], [3, 4]]
    assert payload["xcats"] == ["x", "y"]
    assert payload["id"].startswith("samovar_raw_")
    assert payload["section_id"] == payload["id"]
    assert payload["pconfig"]["cluster_rows"] is False
    assert payload["pconfig"]["xcats_samples"] is False


def test_run_multiqc_invokes_real_cli(tmp_path, monkeypatch):
    import subprocess

    from samovar.stage_report import run_multiqc

    recorded = []

    def fake_call(cmd, *args, **kwargs):
        recorded.append(cmd)
        return 0

    monkeypatch.setattr("samovar.paths.discover_multiqc", lambda: "/usr/bin/multiqc")
    monkeypatch.setattr(subprocess, "call", fake_call)
    write_stage_report(tmp_path, "setup_reads")
    assert run_multiqc(tmp_path) == 0
    assert recorded
    cmd = recorded[0]
    assert cmd[0] == "/usr/bin/multiqc"
    assert "--interactive" in cmd
    assert "--export" not in cmd
    assert run_multiqc(tmp_path, extra_args=["--", "--export"]) == 0
    assert "--export" in recorded[-1]


def test_bundle_keeps_stage_plot_ids_unique(tmp_path):
    import pandas as pd

    from samovar.stage_report import write_heatmap_mqc

    mat = pd.DataFrame([[1.0, 0.0], [0.0, 2.0]], index=["562", "9606"], columns=["562", "9606"])
    for folder in ("initial_annotations_plots", "regenerated_annotations_plots"):
        path = tmp_path / folder / "F1_kaiju_mqc.json"
        write_heatmap_mqc(mat, path, section_name="F1 heatmap — kaiju", description="d", xlab="pred", ylab="true")
    write_stage_report(tmp_path, "viz_initial")
    write_stage_report(tmp_path, "viz_regenerated")
    staged = bundle_multiqc(tmp_path)
    payloads = [json.loads(p.read_text()) for p in staged.glob("*F1_kaiju_mqc.json")]
    ids = [p["id"] for p in payloads]
    assert len(ids) == 2
    assert len(set(ids)) == 2
    assert any(i.startswith("samovar_raw_") for i in ids)
    assert any(i.startswith("samovar_regenerated_") for i in ids)


@pytest.mark.optional
def test_multiqc_render_is_adequate(tmp_path):
    import os
    import subprocess

    import pandas as pd
    import pytest

    from samovar.paths import discover_multiqc
    from samovar.stage_report import bundle_multiqc
    from samovar.viz_annotation import viz_annotation

    exe = discover_multiqc()
    if not exe:
        pytest.skip("MultiQC CLI is not installed")

    df = pd.DataFrame(
        {
            "seq": [f"r{i}" for i in range(20)],
            "taxID_kaiju_0": [562] * 10 + [9606] * 8 + [0, 0],
            "taxID_kraken2_1": [562] * 8 + [9606] * 10 + [0, 0],
            "true": [562] * 10 + [9606] * 10,
        }
    )
    for folder in ("initial_annotations_plots", "regenerated_annotations_plots"):
        viz_annotation(
            df,
            type=("f1", "cv", "scores"),
            show_top=0,
            output_dir=str(tmp_path / folder),
            plot=False,
            rank="none",
            use_names=False,
        )
    write_stage_report(tmp_path, "viz_initial")
    write_stage_report(tmp_path, "viz_regenerated")
    from samovar.profiles import write_profiles
    profile = pd.DataFrame({"taxid": ["1", "2", "3"], "N_a": [1, 0, 0], "N_b": [0, 1, 0],
                            "N_c": [0, 0, 1], "N_d": [.5, .5, 0]})
    write_profiles(tmp_path / "initial_profiles", {"first": profile, "second": profile},
                   {name: {"unit": "fraction", "normalization": "all"} for name in ("first", "second")})
    staged = bundle_multiqc(tmp_path)
    out = tmp_path / "multiqc"
    proc = subprocess.run(
        [exe, str(staged), "-o", str(out), "-f", "-c", str(staged / "multiqc_config.yaml"), "--interactive"],
        capture_output=True,
        text=True,
        env={**os.environ, "MPLBACKEND": "Agg"},
        timeout=120,
    )
    log = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, log
    for needle in ("Error parsing", "Error creating", "not recognised"):
        assert needle not in log, log
    htmls = list(out.glob("*multiqc_report.html"))
    assert htmls, f"no report in {list(out.iterdir())}\n{log}"
    html_path = htmls[0]
    html = html_path.read_text(encoding="utf-8", errors="replace")
    assert "SamovaR" in html or "SAMOVAR" in html
    assert "Raw" in html
    assert "Regenerated" in html
    assert "vegaEmbed" not in html
    data_dirs = list(out.glob("*multiqc_report_data"))
    assert data_dirs
    plot_data = json.loads((data_dirs[0] / "multiqc_data.json").read_text())["report_plot_data"]
    keys = " ".join(plot_data)
    assert "samovar_raw_F1_" in keys
    assert "samovar_regenerated_F1_" in keys
    assert "samovar_raw_score_bars" in keys
    grouped = next(v for k, v in plot_data.items() if "initial_beta_grouped_pcoa" in k)
    assert len(grouped["datasets"]) == 1
    assert len(grouped["datasets"][0]["points"]) == 8
    assert {point["group"] for point in grouped["datasets"][0]["points"]} == {"first", "second"}
    assert html_path.stat().st_size > 50_000


@pytest.mark.optional
def test_bundle_hides_hybrid_platform_sections(tmp_path):
    plots = tmp_path / "initial_annotations_plots"
    plots.mkdir()
    (plots / "F1_kaiju_mqc.json").write_text(
        json.dumps({"plot_type": "heatmap", "section_name": "F1 heatmap — kaiju", "data": [[1]], "xcats": ["a"], "ycats": ["a"]})
    )
    (plots / "F1_kaiju.illumina_mqc.json").write_text(
        json.dumps({"plot_type": "heatmap", "section_name": "F1 heatmap — kaiju", "data": [[1]], "xcats": ["a"], "ycats": ["a"]})
    )
    (plots / "quality_scores.csv").write_text(
        "annotator,accuracy,f1,read_type\n"
        "kaiju,0.5,0.4,all\nkraken2,0.6,0.5,all\n"
        "kaiju,0.2,0.1,illumina\nkraken2,0.3,0.2,illumina\n"
        "kaiju,0.9,0.8,ont\nkraken2,0.1,0.1,ont\n"
    )
    staged = bundle_multiqc(tmp_path)
    payloads = [json.loads(p.read_text()) for p in staged.glob("*_mqc.json")]
    parents = {p.get("parent_id") for p in payloads}
    assert "samovar_raw" in parents
    assert "samovar_raw_illumina" in parents
    assert "samovar_raw_ont" in parents
    css = (staged / "samovar_multiqc.css").read_text()
    assert "samovar_raw_illumina" in css
    assert "samovar-show-platforms" in css
    html = (staged / "00_run_options_mqc.html").read_text()
    assert "samovar-toggle-platforms" in html


def test_bundle_unknown_truth_omits_nan_metrics(tmp_path):
    plots = tmp_path / "initial_annotations_plots"
    plots.mkdir()
    (plots / "quality_scores.csv").write_text(
        "annotator,n_reads,n_taxa,accuracy,f1,r2\nkaiju,10,2,,,\nkraken2,10,3,,,\nSAMOVAR,10,2,,,\n"
    )
    (plots / "spearman_correlation_mqc.json").write_text(
        json.dumps({"plot_type": "heatmap", "section_name": "Spearman correlation", "data": [[1]], "xcats": ["a"], "ycats": ["a"]})
    )
    staged = bundle_multiqc(tmp_path)
    tables = [json.loads(p.read_text()) for p in staged.glob("*quality_scores_mqc.json")]
    assert tables
    data = tables[0]["data"]
    assert "kaiju" in data
    assert "f1" not in data["kaiju"]
    assert "n_reads" in data["kaiju"]
    conclusion = (staged / "99_conclusion_mqc.html").read_text()
    assert "SAMOVAR" in conclusion
    bars = list(staged.glob("*score_bars_mqc.json"))
    if bars:
        payload = json.loads(bars[0].read_text())
        assert "F1 (current)" not in payload.get("data", {})


def test_bundle_multiqc_includes_table_score(tmp_path):
    selection = {
        "scorer": "shannon_ks",
        "winner": "direct",
        "winner_by_annotator": {"kaiju": "direct"},
        "metric_name": "ks_statistic",
        "by_annotator": {
            "kaiju": {
                "scorer": "shannon_ks",
                "winner": "direct",
                "metric_name": "ks_statistic",
                "score_matrix": {
                    "direct": {"direct": 0.0, "bootstrap": 0.2},
                    "bootstrap": {"direct": 0.2, "bootstrap": 0.4},
                },
                "candidates": [
                    {
                        "mode": "direct",
                        "annotator": "kaiju",
                        "scorer": "shannon_ks",
                        "ok": True,
                        "rank_value": 0.0,
                        "metric": 0.0,
                        "metric_name": "ks_statistic",
                        "pvalue": 1.0,
                        "n_observed": 2,
                        "n_generated": 2,
                        "ks_statistic": 0.0,
                    },
                    {
                        "mode": "bootstrap",
                        "annotator": "kaiju",
                        "scorer": "shannon_ks",
                        "ok": True,
                        "rank_value": 0.4,
                        "metric": 0.4,
                        "metric_name": "ks_statistic",
                        "pvalue": 0.1,
                        "n_observed": 2,
                        "n_generated": 2,
                        "ks_statistic": 0.4,
                    },
                ],
            }
        },
        "candidates": [],
    }
    dest = tmp_path / "regenerated" / ".regenerated_abundance"
    dest.mkdir(parents=True)
    (dest / "table_selection.json").write_text(json.dumps(selection), encoding="utf-8")
    staged = bundle_multiqc(tmp_path)
    names = [p.name for p in staged.glob("*TableScore*_mqc.json")]
    plots = tmp_path / "regenerated_annotations_plots"
    assert (plots / "TableScore_kaiju.html").is_file()
    assert (plots / "TableScore_kaiju_bars.html").is_file()
    assert not list(plots.glob("TableScore_*.png"))
    assert any("TableScore_kaiju_mqc.json" in n for n in names)
    assert any("quality_scores" in n for n in names)
    heat = json.loads(next(p for p in staged.glob("*TableScore_kaiju_mqc.json")).read_text())
    assert heat["plot_type"] == "heatmap"
    assert heat["parent_id"] == "samovar_regenerated"
    table = json.loads(next(p for p in staged.glob("*TableScore_quality_scores_mqc.json")).read_text())
    assert table["plot_type"] == "table"
    assert "kaiju / direct" in table["data"]


def test_package_summary_multiqc_keeps_repeats_distinct(tmp_path):
    import pandas as pd
    import pytest

    pytest.importorskip("multiqc", reason="MultiQC is not installed")

    from samovar.multiqc_report import effective_settings
    from samovar.profiles import write_profiles
    from samovar.repeats import publish_package, set_repeat_state, write_long_tables
    from samovar.stage_report import bundle_package_report, run_multiqc

    meta = dict(
        kind="abundance", unit="counts", basis="reads", taxonomy="ncbi",
        rank="species", normalization="all",
    )

    def build(root, series, failed=()):
        publish_package(root, count=len(series) + len(failed), base_seed=42, kind="generated", identity="pkg")
        index = 1
        for values in series:
            repeat = f"{index:04d}"
            frame = pd.DataFrame({
                "taxid": ["562", "4932"],
                "N_A": values[0],
                "N_B": values[1],
            })
            write_profiles(
                root / f"out_{repeat}" / "initial_profiles",
                {"kraken": frame},
                {"kraken": meta},
            )
            set_repeat_state(root, repeat, "succeeded", stage="pipeline")
            plots = root / f"out_{repeat}" / "initial_annotations_plots"
            plots.mkdir(parents=True, exist_ok=True)
            (plots / "quality_scores.csv").write_text(
                "sample,annotator,accuracy\nA,kraken,0.{0}\nB,kraken,0.{0}\n".format(index),
                encoding="utf-8",
            )
            runtime = root / f"out_{repeat}" / "initial_reports" / "runtime" / "samples" / "kraken" / "classify"
            runtime.mkdir(parents=True)
            (runtime / "A.tsv").write_text(f"s\tmax_rss\n{index}.0\t{index}0\n", encoding="utf-8")
            index += 1
        for _ in failed:
            repeat = f"{index:04d}"
            set_repeat_state(root, repeat, "failed", "exec failed", "pipeline")
            index += 1
        write_long_tables(root)

    root = tmp_path / "three"
    build(root, [([10, 1], [4, 8]), ([20, 2], [4, 8]), ([30, 3], [4, 8])])
    marker = root / "out_0001" / ".log" / "checkpoints" / "keep"
    marker.parent.mkdir(parents=True)
    marker.write_text("stay", encoding="utf-8")
    stats_path = root / "summary" / "statistics.csv"
    before = marker.read_bytes()
    stamp = stats_path.stat().st_mtime_ns
    assert run_multiqc(root) == 0
    assert marker.read_bytes() == before
    assert stats_path.stat().st_mtime_ns == stamp
    html_path = next((root / "summary" / "multiqc").glob("*multiqc_report.html"))
    html_report = html_path.read_text(encoding="utf-8")
    assert "Repeat status" in html_report
    assert "samovar_repeat_composition" in html_report
    assert "samovar_plots_scores_benchmark_unit" in html_report
    assert "Read-level scores: scores from 0 to 1" in html_report
    assert "samovar_plots_scores_runtime_seconds" in html_report
    assert "samovar_plots_scores_beta_unit" in html_report
    assert "benchmark accuracy" not in html_report
    assert "benchmark f1_macro" not in html_report
    assert "individual report" in html_report
    assert "statistics.csv" in html_report
    staged = root / "summary" / "multiqc_samovar"
    comparisons = json.loads((staged / "status_comparisons_mqc.json").read_text())
    mean = next(
        row["mean"] for name, row in comparisons["data"].items()
        if name.startswith("A |") and "| 562 |" in f" {name} "
    )
    assert mean == 20
    alpha_charts = "\n".join(path.read_text(encoding="utf-8") for path in staged.glob("scores_alpha_*_mqc.html"))
    assert "Shannon diversity" in alpha_charts
    assert "A" in alpha_charts and "B" in alpha_charts

    run_multiqc(root, extra_args=["--exclude", "composition"])
    assert marker.read_bytes() == before
    assert stats_path.stat().st_mtime_ns == stamp
    assert not list((root / "summary" / "multiqc_samovar").glob("composition_*"))
    assert (root / "summary" / "multiqc_samovar" / "status_repeats_mqc.html").is_file()

    partial = tmp_path / "partial"
    build(partial, [([10, 1], [1, 1]), ([20, 2], [1, 1])], failed=["x"])
    text = (bundle_package_report(partial, effective_settings([])) / "status_repeats_mqc.html").read_text()
    assert "incomplete" in text and "failed" in text

    single = tmp_path / "single"
    build(single, [([10, 1], [1, 1])])
    one = bundle_package_report(single, effective_settings([]))
    summary = json.loads((one / "alpha_summary_mqc.json").read_text())
    entry = next(iter(summary["data"].values()))
    assert entry["n_valid"] == 1
    assert "ci_low" not in entry

    empty = tmp_path / "empty"
    publish_package(empty, count=2, base_seed=42, kind="generated", identity="none")
    set_repeat_state(empty, "0001", "failed", "exec failed", "pipeline")
    set_repeat_state(empty, "0002", "failed", "exec failed", "pipeline")
    write_long_tables(empty)
    none = bundle_package_report(empty, effective_settings([]))
    assert "no data" in (none / "status_repeats_mqc.html").read_text()
    assert not list(none.glob("composition_*"))
    assert not list(none.glob("beta_*heatmap*"))

