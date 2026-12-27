"""Public CLI checks using only shell checkpoints and saved reporting artifacts."""

import json
import re
import subprocess
from pathlib import Path

from samovar.config import _CHECKPOINT_HOOKS, _checkpoint_block


CLI = Path(__file__).resolve().parents[1] / "bin" / "samovar"


def _cli(*args, check=True):
    return subprocess.run([CLI, *args], check=check, capture_output=True, text=True)


def _summary(source):
    return Path(_cli("summary", source).stdout.strip()).read_text()


def _save(root, name, text):
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _journals(root):
    return sorted(root.glob(".log/exec/*/events.tsv"))


def test_summary_from_exec_and_specific_attempt_with_resume_redo_and_branch(tmp_path):
    root = tmp_path / "toy run"
    script = (
        'set -e\nout_dir="$2"\n'
        'export SAMOVAR_START="${SAMOVAR_START:-setup_reads}"\n'
        'export SAMOVAR_END="${SAMOVAR_END:-annotate_initial}"\n'
        + _CHECKPOINT_HOOKS
        + 'ckpt_event skipped score_sample_qc_full disabled "full configuration"\n'
        + _checkpoint_block("setup_reads", 'printf "first stage\\n"')
        + _checkpoint_block("qc_initial", 'printf "middle stage\\n"\n: # failure injection\nprintf "after middle\\n"')
        + _checkpoint_block("annotate_initial", 'printf "last stage\\n"')
        + _checkpoint_block("combine_initial", 'printf "outside stage\\n"')
    )
    pipeline = _save(root, ".log/samovar.sh", script)
    result = _cli("exec", "-d", root)
    assert "last stage" in result.stdout
    assert "outside stage" not in result.stdout
    success_log, = _journals(root)
    summary = _summary(root)
    assert summary == _summary(success_log)
    assert "Exec exit: **succeeded (exit 0)**" in summary
    assert "| `setup_reads` | succeeded |" in summary
    assert "| `combine_initial` | skipped | outside window |" in summary
    assert "| `score_sample_qc_full` | skipped | disabled (full configuration) |" in summary
    assert 'setup_reads["setup_reads: succeeded"]' in summary
    assert "setup_reads --> qc_initial" in summary

    resumed = _cli("exec", "-d", root, "--startpoint", "qc")
    assert "first stage" not in resumed.stdout
    assert "middle stage" not in resumed.stdout
    summary = _summary(root)
    assert "| `setup_reads` | skipped | outside window |" in summary
    assert "| `qc_initial` | skipped | checkpoint reused |" in summary

    runtime = root / "runtime/stages/qc_initial.json"
    old_runtime = runtime.read_bytes()
    checkpoint = root / ".log/checkpoints/qc_initial.done"
    old_checkpoint = checkpoint.read_text()
    hidden_log = _save(tmp_path, "unrelated.log", "content that must not be copied")
    pipeline.write_text(script.replace(
        ": # failure injection", f'printf "bad stage; log: %s\\n" "{hidden_log}" >&2\nbash -c "exit 7"',
    ))
    failed = _cli("exec", "-d", root, "--redo", check=False)
    assert failed.returncode == 7
    assert "bad stage" in failed.stderr
    assert "bad stage" not in failed.stdout
    assert "middle stage" in failed.stdout
    assert "middle stage" not in failed.stderr
    assert "Pipeline execution completed" not in failed.stdout
    assert "after middle" not in failed.stdout
    assert "last stage" not in failed.stdout
    assert not checkpoint.exists()
    assert runtime.read_bytes() == old_runtime

    # A previous checkpoint/artifact on disk cannot turn this attempt into a success.
    checkpoint.write_text(old_checkpoint)
    failure_log = _journals(root)[-1]
    assert sorted(p.name for p in failure_log.parent.iterdir()) == ["events.tsv"]
    snapshot = {p: p.read_bytes() for p in root.rglob("*") if p.is_file() and p.name != "summary.md"}
    summary = _summary(root)
    assert summary == _summary(failure_log)
    assert "Exec exit: **failed (exit 7)**" in summary
    failure_row = next(line for line in summary.splitlines() if "`qc_initial` | failed" in line)
    assert "Exit 7&#58; error details unavailable" in failure_row
    marker = re.search(r"events\.tsv#L(\d+)\)", failure_row)
    assert marker and failure_log.read_text().splitlines()[int(marker[1]) - 1] == "failed\tqc_initial\t7\t"
    assert "bad stage" not in summary
    assert "content that must not be copied" not in summary
    assert 'qc_initial["qc_initial: failed"]' in summary
    assert "| `annotate_initial` | unavailable |" in summary
    assert "| `qc_initial` |" in summary.split("### Checkpoint wall time")[1]
    assert snapshot == {p: p.read_bytes() for p in root.rglob("*") if p.is_file() and p.name != "summary.md"}
    assert "| `qc_initial` | succeeded |" in _summary(success_log)

    _save(root, "initial_reports/toy.out", "inert fixture")
    _save(root, ".log/checkpoints/combine_initial.done", "old\n")
    branch = tmp_path / "branch"
    _cli("branch", "--start-point", "combine_initial", root, branch)
    assert not (branch / ".log/exec").exists()
    assert len(_journals(root)) == 3
    summary = _summary(branch)
    assert "| `setup_reads` | succeeded | Saved checkpoint; attempt unknown |" in summary
    assert "| `qc_initial` | succeeded | Saved checkpoint; attempt unknown |" in summary
    assert "| `combine_initial` | unavailable |" in summary


def test_latest_attempt_fails_before_main_pipeline(tmp_path):
    root = tmp_path / "run"
    _save(root, ".log/samovar.sh", 'set -e\nout_dir="$2"\n' + _CHECKPOINT_HOOKS
          + _checkpoint_block("setup_reads", 'printf "main ran\\n"'))
    _cli("exec", "-d", root)
    old_log, = _journals(root)
    _save(root, ".generate/generate.sh",
          'printf "[checkpoint] done setup_reads\\n"\nprintf "pre-main error\\n" >&2\nexit 19\n')
    failed = _cli("exec", "-d", root, "--redo", check=False)
    assert failed.returncode == 19
    assert "pre-main error" in failed.stderr
    assert "main ran" not in failed.stdout
    log = _journals(root)[-1]
    assert log.read_text().endswith("invocation\tfinished\t19\n")
    summary = _summary(root)
    assert summary == _summary(log)
    assert "Exec exit: **failed (exit 19)**" in summary
    assert "No saved main pipeline start." in summary
    assert "| `setup_reads` | unavailable |" in summary
    assert "Exec exit: **succeeded (exit 0)**" in _summary(old_log)


def test_old_logs_and_colliding_destination(tmp_path):
    log = _save(tmp_path, "old [log].txt",
                "[checkpoint] done setup_reads\n[checkpoint] skip qc_initial\n"
                "[checkpoint] run annotate_initial\nError in rule some_job:\n")
    out = Path(_cli("summary", log).stdout.strip())
    assert out == log.with_name(log.name + ".summary.md")
    summary = out.read_text()
    assert "./old%20%5Blog%5D.txt" in summary
    assert "| `setup_reads` | succeeded |" in summary
    assert "| `qc_initial` | skipped | Saved log marker; reason unavailable |" in summary
    assert "| `annotate_initial` | unavailable | Started; no saved terminal marker |" in summary
    assert "| failed |" not in summary
    assert _cli("summary", tmp_path / "missing", check=False).returncode != 0

    root = tmp_path / "run"
    dest = _save(root, "summary.md", "leave me intact")
    _save(root, ".log/window.env", "exit 93")
    alias = root / ".log/alias.log"
    alias.symlink_to(dest)
    assert _cli("summary", alias, check=False).returncode != 0
    assert dest.read_text() == "leave me intact"
    engine_log = _save(root, ".snakemake/log/engine.log", "Error in rule mock")
    _save(root, ".log/checkpoints/setup_reads.done", "old\n")
    assert "| `setup_reads` | unavailable |" in _summary(engine_log)
    assert "| `setup_reads` | succeeded | Saved checkpoint" in _summary(root)

    dest.unlink()
    dest.mkdir()
    assert _cli("summary", root, check=False).returncode != 0
    assert not list(root.glob("summary.md.*.tmp"))


def test_saved_gates_and_incomplete_attempts(tmp_path):
    path = ".log/exec/1234567890123456789.Ab123456/"
    _save(tmp_path, ".log/checkpoints/sort_reads.done", "old\n")
    initial = ("invocation\tstarted\t\ninvocation\tmain\t\nstarted\tregenerate_reads\t\t\n"
               "succeeded\tregenerate_reads\t\t\n")
    journal = _save(tmp_path, path + "events.tsv", initial
                    + "skipped\tsort_reads\tno regenerated reads\t\ninvocation\tfinished\t0\n")
    assert "| `sort_reads` | skipped | no regenerated reads |" in _summary(tmp_path)
    journal.write_text(initial + "gate_failed\tregenerate_reads\t4\tregenerated reads check failed\n"
                       "invocation\tfinished\t4\n")
    summary = _summary(tmp_path)
    assert "| `regenerate_reads` | failed | Exit 4&#58; regenerated reads check failed |" in summary
    assert "| `sort_reads` | unavailable |" in summary
    journal.write_text(initial + "started\tsort_reads\t\t\nsucceeded\tsort_reads\t\t")
    summary = _summary(tmp_path)
    assert "Exec exit: **unavailable (no saved exit status)**" in summary
    assert "| `sort_reads` | unavailable | Started; no saved terminal event |" in summary


def test_saved_scores_comparisons_markdown_and_runtime(tmp_path):
    stage_payload = {"stage": "viz_initial", "summary": {
        "profile_quality_scores": [
            {"tool": "toy", "sample": "S|1", "rank": "rank-a", "method": "test", "truth_source": "reference", "f1": 0},
            {"tool": "toy", "truth_source": "reference", "tp": 0, "reason": "<not scorable>"},
            None,
        ],
        "binning_scores": {"invalid": True},
    }}
    _save(tmp_path, ".log/multiqc/viz_initial.samovar.json", json.dumps(stage_payload))
    _save(tmp_path, ".log/multiqc/viz_regenerated.samovar.json", "{bad")
    _save(tmp_path, "initial_annotations_plots/profile_quality_scores.csv", "f1,truth_source\n0.7,ignored\n")
    _save(tmp_path, "initial_annotations_plots/binning_scores.csv", "tool,truth_source,f1\nfallback,reference,0.5\n")
    _save(tmp_path, "regenerated_annotations_plots/quality_scores.csv", "annotator,accuracy\nlegacy tool,0.25\n")
    _save(tmp_path, "multiqc_samovar/beta/initial/concordance.json", json.dumps({
        "scorer": "test method", "pairs": [{"profile_a": "A", "profile_b": "B", "statistic": 0, "rank": "rank-a"}],
    }))
    report = "# Saved note\n<script>inert</script>\n"
    _save(tmp_path, "initial_annotations_plots/note.md", report)
    _save(tmp_path, "regenerated_annotations_plots/copied.md", report)
    _save(tmp_path, "methods.md", "Prepared method text\n")
    _save(tmp_path, ".log/configs/methods.md", "Prepared method text\n")
    _save(tmp_path, "runtime/stages/setup_reads.json", '{"elapsed_s": 0}')
    _save(tmp_path, "runtime/stages/qc_initial.json", '{"elapsed_s": NaN}')
    _save(tmp_path, "runtime/stages/annotate_initial.json", '{"elapsed_s": true}')
    _save(tmp_path, "initial_reports/runtime/samples/toy/rule/S.tsv", "s\tmax_rss\n2.5\tinvalid\n")
    summary = _summary(tmp_path)
    assert "### Metrics with stated truth" in summary
    assert "f1: 0 |" in summary and "ignored" not in summary
    assert "S&#124;1" in summary and "method: test" in summary
    assert "unavailable | &#60;not scorable&#62;" in summary
    assert "fallback" in summary and "binning_scores.csv" in summary
    assert "legacy tool" in summary and "unestablished" in summary
    assert "test method" in summary.split("### Comparisons")[1]
    assert "| 0 |  |" in summary.split("### Comparisons")[1]
    assert summary.count("    # Saved note") == 1
    assert "    <script>inert</script>" in summary
    assert summary.count("    Prepared method text") == 1
    assert "| `setup_reads` | 0.0 |" in summary
    assert "| initial | toy | rule | S | 2.5 |  |" in summary
    assert "NaN" not in summary


def test_repeat_status_reads_manifest_without_rebuilding_tables(tmp_path):
    manifest = {"schema": 1, "repeats": [
        {"repeat_id": "0001", "stages": {"pipeline": "succeeded"}},
        {"repeat_id": "0002", "stages": {"pipeline": "failed"}, "error": "failed | safe"},
    ]}
    path = _save(tmp_path, ".log/repeats.json", json.dumps(manifest))
    status = _save(tmp_path, "summary/status.json", '{"status":"complete"}')
    results = _save(tmp_path, "summary/results_long.csv", "existing data\n")
    child = tmp_path / "out_0001"
    _save(child, ".log/checkpoints/setup_reads.done", "old\n")
    summary = _summary(tmp_path)
    assert "Status: **incomplete**" in summary
    assert "Successful: **1** / Expected: **2**" in summary
    assert "| 0002 | failed &#124; safe |" in summary
    assert "](./summary/results_long.csv)" in summary
    assert "```mermaid" not in summary
    assert "```mermaid" in _summary(child)
    assert status.read_text() == '{"status":"complete"}'
    assert results.read_text() == "existing data\n"
    assert json.loads(path.read_text()) == manifest
    manifest["repeats"][0]["stages"] = {}
    path.write_text(json.dumps(manifest))
    assert "Status: **no data**" in _summary(tmp_path)
    path.write_text('{"schema":1,"repeats":[null]}')
    assert "Status: **unavailable**" in _summary(tmp_path)


def test_summary_reads_table_selection_and_custom_scores_without_rebuilding(tmp_path):
    _save(tmp_path, ".log/window.env", "exit 93")
    selection = _save(tmp_path, "regenerated/.regenerated_abundance/table_selection.json", json.dumps({
        "by_annotator": {"toy annotator": {
            "scorer": "stored method", "metric_name": "stored distance", "winner": "alpha",
            "score_matrix": {"alpha": {"beta": 0.125}},
            "candidates": [{"mode": "alpha", "metric": 0, "pvalue": 0.5, "ok": True},
                           {"mode": "beta", "ok": False, "error": "no score", "rank_value": 1e9}],
        }},
    }))
    custom = _save(tmp_path, "toy_scores/scores.csv",
                   "sample_id,metric,value,truth_source,reason\n"
                   "S,toy metric,0,stated reference,\nT,toy metric,,stated reference,not defined\n"
                   "U,count,5,,\n")
    snapshot = {p: p.read_bytes() for p in (selection, custom)}
    summary = _summary(tmp_path)
    truth, saved_comparisons = summary.split("### Comparisons", 1)
    assert "toy metric: 0.0" in truth and "not defined" in truth and "stated reference" in truth
    assert "count: 5.0" in truth.split("### Legacy or unestablished truth")[1]
    assert "stored method" in saved_comparisons and "| stored distance | 0.125 |" in saved_comparisons
    assert "| stored distance | 0 | 0.5 |" in saved_comparisons
    assert "no score" in saved_comparisons and "1000000000" not in saved_comparisons
    assert "table_selection.json)" in saved_comparisons
    assert not (tmp_path / "multiqc_samovar").exists()
    assert snapshot == {p: p.read_bytes() for p in snapshot}


def test_engine_diagnostics_do_not_infer_checkpoint_status(tmp_path):
    log = _save(tmp_path, 'engine.log',
                '[checkpoint] run qc_initial\nError in rule toy_job:\n'
                '    shell:\n        echo private-command\n'
                'Error in rule <bad>:\nElapsed time: 0:00:00.550354\n'
                'Elapsed time: arbitrary output\n')
    summary = _summary(log)
    assert '| `qc_initial` | unavailable |' in summary
    assert '| failed |' not in summary
    assert 'Error in rule `toy_job`' in summary and './engine.log#L2)' in summary
    assert 'Elapsed time: 0:00:00.550354' in summary and './engine.log#L6)' in summary
    assert 'private-command' not in summary and '<bad>' not in summary and 'arbitrary output' not in summary


def test_summary_respects_invalidated_families_and_saved_sample_ids(tmp_path):
    from samovar.stage_report import write_stage_report

    plots = tmp_path / 'initial_annotations_plots'
    _save(plots, 'quality_scores.csv', 'annotator,accuracy\noldread,0.5\n')
    _save(plots, 'binning_scores.csv', 'tool,ppv\noldbin,1\n')
    _save(plots, 'profile_quality_scores.csv',
          'annotator,sample,truth_source,f1\nA,01,fixture,0.75\nA,1,fixture,0\nA,NA,fixture,\n')
    report = write_stage_report(tmp_path, 'viz_initial')
    _save(plots, 'quality_scores.csv.stale', 'No current scores\n')
    _save(plots, 'binning_scores.csv.failed', '')
    for use_json in (True, False):
        if not use_json:
            report.unlink()
        summary = _summary(tmp_path)
        assert 'oldread' not in summary and 'oldbin' not in summary
        for sample, score in [('01', 'f1: 0.75'), ('1', 'f1: 0.0'), ('NA', 'unavailable')]:
            row, = [line for line in summary.splitlines() if f'sample: {sample};' in line]
            assert f'| fixture | {score} |' in row
