"""Checkpoints and optional .tmp cleanup for samovar exec."""

import os
import stat
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from samovar.exec_control import (
    CHECKPOINT_STEPS,
    cleanup_tmp,
    clear_checkpoints,
    listed_done,
    mark_done,
    should_skip,
)
from samovar.exec_control import main as exec_control_main


REPO = Path(__file__).resolve().parents[1]


def test_checkpoint_skip_mark_clear_and_redo(tmp_path, monkeypatch):
    assert "regenerate_reads" in CHECKPOINT_STEPS
    assert not should_skip(tmp_path, "annotate_initial")
    marker = mark_done(tmp_path, "annotate_initial")
    assert marker.is_file()
    assert should_skip(tmp_path, "annotate_initial")
    assert listed_done(tmp_path) == ["annotate_initial"]
    assert not should_skip(tmp_path, "annotate_initial", redo=True)
    monkeypatch.setenv("SAMOVAR_REDO", "1")
    assert not should_skip(tmp_path, "annotate_initial")
    monkeypatch.delenv("SAMOVAR_REDO")
    assert should_skip(tmp_path, "annotate_initial")
    clear_checkpoints(tmp_path, "annotate_initial")
    assert not should_skip(tmp_path, "annotate_initial")
    mark_done(tmp_path, "setup_reads")
    mark_done(tmp_path, "regenerate_reads")
    removed = clear_checkpoints(tmp_path)
    assert {p.name for p in removed} == {"setup_reads.done", "regenerate_reads.done"}
    assert listed_done(tmp_path) == []


def test_profile_checkpoint_reruns_when_outputs_are_gone(tmp_path):
    scoring = tmp_path / ".log" / "configs"
    scoring.mkdir(parents=True)
    (scoring / "config_scoring.yaml").write_text(
        "profile_inputs:\n  ext: {path: pred.csv}\nprofile_truth: {path: truth.csv}\n",
        encoding="utf-8",
    )
    mark_done(tmp_path, "combine_initial")
    mark_done(tmp_path, "viz_initial")
    mark_done(tmp_path, "setup_reads")
    assert not should_skip(tmp_path, "combine_initial")
    assert not should_skip(tmp_path, "viz_initial")
    assert should_skip(tmp_path, "setup_reads")
    (tmp_path / "initial_profiles").mkdir()
    scores = tmp_path / "initial_annotations_plots"
    scores.mkdir()
    (scores / "profile_quality_scores.csv").write_text("annotator\n", encoding="utf-8")
    assert should_skip(tmp_path, "combine_initial")
    assert should_skip(tmp_path, "viz_initial")
    assert exec_control_main(["skip", str(tmp_path), "viz_initial"]) == 0
    (scores / "profile_quality_scores.csv").unlink()
    assert exec_control_main(["skip", str(tmp_path), "viz_initial"]) == 1


def test_deleted_profiler_csv_reruns_annotate_and_downstream(tmp_path):
    reads = tmp_path / "initial_trimmed"
    reads.mkdir(parents=True)
    (reads / "A.fastq").write_text("@a|taxid:562\nACGT\n+\nIIII\n", encoding="utf-8")
    (reads / "B.fastq").write_text("@b|taxid:4932\nACGT\n+\nIIII\n", encoding="utf-8")
    configs = tmp_path / ".log" / "configs"
    configs.mkdir(parents=True)
    (configs / "config_init.yaml").write_text(
        "r1_dir: " + str(reads) + "\n"
        "run_config:\n"
        "  - {run_name: sylph-test, output_level: profile}\n",
        encoding="utf-8",
    )
    (configs / "config_scoring.yaml").write_text("{}\n", encoding="utf-8")
    reports = tmp_path / "initial_reports"
    reports.mkdir()
    (reports / "B_sylph-test.profile.csv").write_text("taxid,N_B\n4932,1\n", encoding="utf-8")
    (tmp_path / "initial_profiles").mkdir()
    scores = tmp_path / "initial_annotations_plots"
    scores.mkdir()
    (scores / "profile_quality_scores.csv").write_text("annotator\n", encoding="utf-8")
    for name in ("annotate_initial", "combine_initial", "viz_initial"):
        mark_done(tmp_path, name)
    assert not should_skip(tmp_path, "annotate_initial")
    assert not should_skip(tmp_path, "combine_initial")
    assert not should_skip(tmp_path, "viz_initial")
    assert exec_control_main(["skip", str(tmp_path), "annotate_initial"]) == 1
    assert not (tmp_path / ".log" / "checkpoints" / "combine_initial.done").is_file()
    assert not (tmp_path / ".log" / "checkpoints" / "viz_initial.done").is_file()
    (reports / "A_sylph-test.profile.csv").write_text("taxid,N_A\n562,1\n", encoding="utf-8")
    assert should_skip(tmp_path, "annotate_initial")
    from samovar.profile_pipeline import collect

    (reports / "A_sylph-test.profile.csv").unlink()
    try:
        collect(tmp_path, "initial", {})
    except ValueError as exc:
        assert "A_sylph-test.profile.csv" in str(exc)
    else:
        raise AssertionError("partial profiler output was collected")


def test_profiler_checkpoint_uses_manifest_sample_id(tmp_path):
    import yaml
    from samovar.config import write_reads_manifest
    from samovar.exec_control import missing_profiler_reports

    reads = tmp_path / 'initial_trimmed'
    reads.mkdir()
    r1 = reads / '1_full_R1.fastq'
    r2 = reads / '1_full_R2.fastq'
    for path in (r1, r2):
        path.write_text('@r\nA\n+\nI\n')
    rows = [{'sample_id': '1', 'library_id': 'illumina', 'path': str(path),
             'technology': 'illumina', 'layout': 'pe', 'mate': mate,
             'generation_id': '', 'repeat_id': ''} for path, mate in ((r1, 'R1'), (r2, 'R2'))]
    manifest = write_reads_manifest(str(tmp_path / 'reads_manifest.tsv'), rows)
    configs = tmp_path / '.log' / 'configs'
    configs.mkdir(parents=True)
    (configs / 'config_init.yaml').write_text(yaml.safe_dump({
        'r1_dir': str(reads), 'reads_manifest': manifest, 'manifest_annotations': True,
        'run_config': [{'run_name': 'bracken', 'output_level': 'profile'}]}))
    reports = tmp_path / 'initial_reports'
    reports.mkdir()
    (reports / '1_bracken.profile.csv').write_text('taxid,N_1\n562,1\n')
    assert missing_profiler_reports(tmp_path) == []
    (reports / '1_bracken.profile.csv').unlink()
    assert missing_profiler_reports(tmp_path) == ['initial_reports/1_bracken.profile.csv']


def test_partial_incremental_annotations_keep_completed_sentinels(tmp_path):
    reads = tmp_path / 'initial'
    reads.mkdir()
    (reads / 'A.fastq').write_text('@r\nA\n+\nI\n')
    configs = tmp_path / '.log' / 'configs'
    configs.mkdir(parents=True)
    (configs / 'config_init.yaml').write_text(
        f'r1_dir: {reads}\noutput_dir: {tmp_path / "initial_reports"}\n'
        'incremental_annotations: true\nrun_config:\n'
        '  - {run_name: k2, type: kraken2, output_level: read, cmd: kraken2}\n'
        '  - {run_name: other, type: kraken2, output_level: read, cmd: kraken2}\n')
    reports = tmp_path / 'initial_reports'
    reports.mkdir()
    sentinel = reports / 'A_k2.kraken2.ingested'
    sentinel.write_text('ok\n')
    (reports / 'A_k2.kraken2.report').write_text('report\n')
    annotations = tmp_path / 'initial_annotations'
    annotations.mkdir()
    (annotations / 'A.annotation.csv').write_text('seq\nr\n')
    (annotations / 'A.annotation.csv.tools').write_text('A_k2.kraken2.out\n')
    mark_done(tmp_path, 'annotate_initial')
    assert exec_control_main(['skip', str(tmp_path), 'annotate_initial']) == 1
    assert sentinel.read_text() == 'ok\n'
    (reads / 'B.fastq').write_text('@b\nA\n+\nI\n')
    assert exec_control_main(['skip', str(tmp_path), 'annotate_initial']) == 1
    (reports / 'B_k2.kraken2.ingested').write_text('empty\n')
    assert exec_control_main(['skip', str(tmp_path), 'annotate_initial']) == 1
    (reports / 'B_k2.kraken2.ingested').write_text('ok\n')
    with pytest.raises(ValueError, match='Incomplete incremental annotation tables.*B'):
        exec_control_main(['skip', str(tmp_path), 'annotate_initial'])
    assert sentinel.read_text() == 'ok\n'


def test_deleted_per_read_outputs_rerun_their_owner(tmp_path):
    reads = tmp_path / "initial"
    reads.mkdir()
    (reads / "A.fastq").write_text("@a|taxid:562\nACGT\n+\nIIII\n", encoding="utf-8")
    (reads / "E.fastq").write_text("", encoding="utf-8")
    configs = tmp_path / ".log" / "configs"
    configs.mkdir(parents=True)
    (configs / "config_init.yaml").write_text(
        "r1_dir: " + str(reads) + "\n"
        "output_dir: " + str(tmp_path / "initial_reports") + "\n"
        "incremental_annotations: true\n"
        "run_config:\n"
        "  - {run_name: k2, type: kraken2, output_level: read, cmd: kraken2}\n",
        encoding="utf-8",
    )
    reports = tmp_path / "initial_reports"
    reports.mkdir()
    (reports / "A_k2.kraken2.report").write_text("report\n", encoding="utf-8")
    (reports / "A_k2.kraken2.ingested").write_text("ok\n", encoding="utf-8")
    (tmp_path / "initial_annotations").mkdir()
    (tmp_path / "initial_annotations" / "combined_annotation_table.csv").write_text(
        "seq\n", encoding="utf-8"
    )
    plots = tmp_path / "initial_annotations_plots"
    plots.mkdir()
    (plots / "quality_scores.csv").write_text("annotator\n", encoding="utf-8")
    for name in ("annotate_initial", "combine_initial", "viz_initial"):
        mark_done(tmp_path, name)
    assert should_skip(tmp_path, "annotate_initial")
    assert should_skip(tmp_path, "combine_initial")
    assert should_skip(tmp_path, "viz_initial")

    (reports / "A_k2.kraken2.ingested").unlink()
    assert not should_skip(tmp_path, "annotate_initial")
    assert exec_control_main(["skip", str(tmp_path), "annotate_initial"]) == 1
    assert not (tmp_path / ".log" / "checkpoints" / "combine_initial.done").is_file()
    assert not (tmp_path / ".log" / "checkpoints" / "viz_initial.done").is_file()
    (reports / "A_k2.kraken2.ingested").write_text("ok\n", encoding="utf-8")
    mark_done(tmp_path, "combine_initial")
    mark_done(tmp_path, "viz_initial")
    assert should_skip(tmp_path, "annotate_initial")

    (plots / "quality_scores.csv").unlink()
    assert should_skip(tmp_path, "annotate_initial")
    assert should_skip(tmp_path, "combine_initial")
    assert not should_skip(tmp_path, "viz_initial")
    (plots / "quality_scores.csv").write_text("annotator\n", encoding="utf-8")

    (reads / "B.fastq").write_text("@b|taxid:4932\nACGT\n+\nIIII\n", encoding="utf-8")
    (reports / "B_k2.kraken2.ingested").write_text("ok\n", encoding="utf-8")
    (reports / "A_k2.kraken2.ingested").unlink()
    assert not should_skip(tmp_path, "annotate_initial")
    assert (reports / "B_k2.kraken2.ingested").exists()
    (reports / "A_k2.kraken2.ingested").write_text("ok\n", encoding="utf-8")
    (reports / "B_k2.kraken2.ingested").write_text("ok\n", encoding="utf-8")
    mark_done(tmp_path, "annotate_initial")
    mark_done(tmp_path, "combine_initial")
    mark_done(tmp_path, "viz_initial")

    (tmp_path / "initial_annotations" / "combined_annotation_table.csv").unlink()
    assert not should_skip(tmp_path, "annotate_initial")
    assert not (reports / "A_k2.kraken2.ingested").exists()
    assert not (reports / "B_k2.kraken2.ingested").exists()
    assert should_skip(tmp_path, "viz_initial")
    assert not should_skip(tmp_path, "combine_initial")
    (reports / "A_k2.kraken2.ingested").write_text("ok\n", encoding="utf-8")
    (reports / "B_k2.kraken2.ingested").write_text("ok\n", encoding="utf-8")
    (tmp_path / "initial_annotations" / "combined_annotation_table.csv").write_text(
        "seq\n", encoding="utf-8"
    )
    mark_done(tmp_path, "annotate_initial")
    monkeypatch = pytest.MonkeyPatch()
    monkeypatch.setenv("SAMOVAR_REDO", "1")
    try:
        assert exec_control_main(["skip", str(tmp_path), "annotate_initial"]) == 1
    finally:
        monkeypatch.undo()
    assert not (reports / "A_k2.kraken2.ingested").exists()
    assert not (reports / "B_k2.kraken2.ingested").exists()


@pytest.mark.optional
def test_exec_restores_deleted_profile_outputs(tmp_path):
    import os
    import sys

    work = tmp_path / "run"
    work.mkdir()
    (work / "pred.csv").write_text(
        "taxid,N_A,N_B\n562,600,100\n4932,300,200\n9606,100,700\n",
        encoding="utf-8",
    )
    (work / "truth.csv").write_text(
        "taxid,N_A,N_B\n562,0.6,0.1\n4932,0.3,0.2\n9606,0.1,0.7\n",
        encoding="utf-8",
    )
    cfg = work / "cfg.yaml"
    cfg.write_text(
        "profile_inputs:\n"
        "  ext: {path: " + str(work / "pred.csv") + ", kind: abundance, unit: counts, "
        "basis: reads, taxonomy: ncbi, rank: species, normalization: classified}\n"
        "profile_truth: {path: " + str(work / "truth.csv") + ", kind: abundance, "
        "unit: fraction, basis: reads, taxonomy: ncbi, rank: species, "
        "normalization: classified}\n",
        encoding="utf-8",
    )
    out = work / "out"
    env = os.environ.copy()
    env["PYTHON_PATH"] = sys.executable
    env["SAMOVAR_ROOT"] = str(REPO)
    prep = subprocess.run(
        [sys.executable, str(REPO / "bin" / "samovar_preprocess"),
         "--input_config", str(cfg), "--output_dir", str(out),
         "--endpoint", "viz_initial", "--cores", "1", "--no-multiqc"],
        cwd=REPO, env=env, text=True, capture_output=True,
    )
    assert prep.returncode == 0, prep.stdout + prep.stderr
    first = subprocess.run(
        ["bash", str(REPO / "bin" / "samovar_exec"), "--output_dir", str(out)],
        cwd=REPO, env=env, text=True, capture_output=True,
    )
    scores = out / "initial_annotations_plots" / "profile_quality_scores.csv"
    assert first.returncode == 0, first.stdout + first.stderr
    assert scores.is_file()
    assert (out / "initial_profiles").is_dir()
    import shutil
    shutil.rmtree(out / "initial_annotations_plots")
    shutil.rmtree(out / "initial_profiles")
    second = subprocess.run(
        ["bash", str(REPO / "bin" / "samovar_exec"), "--output_dir", str(out)],
        cwd=REPO, env=env, text=True, capture_output=True,
    )
    text = second.stdout + second.stderr
    assert second.returncode == 0, text
    assert "[checkpoint] run combine_initial" in text
    assert "[checkpoint] run viz_initial" in text
    assert scores.is_file()
    assert (out / "initial_profiles").is_dir()


def test_exec_control_cli_skip_mark_list(tmp_path):
    assert exec_control_main(["skip", str(tmp_path), "setup_reads"]) == 1
    assert exec_control_main(["mark", str(tmp_path), "setup_reads"]) == 0
    assert exec_control_main(["skip", str(tmp_path), "setup_reads"]) == 0
    assert exec_control_main(["list", str(tmp_path)]) == 0


def test_aggressive_only_removes_verified_input_copies(tmp_path, monkeypatch):
    root = tmp_path / "out"
    source = tmp_path / "source"
    source.mkdir()
    monkeypatch.setenv("SAMOVAR_INPUT_DIR", str(source))
    initial = root / "initial"
    initial.mkdir(parents=True)
    for name in ("copy_R1.fastq", "unique_R1.fastq", "different_R1.fastq"):
        (initial / name).write_bytes(b"reads")
    (source / "copy_R1.fastq").write_bytes(b"reads")
    (source / "different_R1.fastq").write_bytes(b"other")
    annotations = root / "initial_annotations"
    annotations.mkdir()
    (annotations / "combined_annotation_table.csv").write_text("seq,length\n")
    mark_done(root, "combine_initial")
    assert cleanup_tmp(root, "aggressive") == [str(initial / "copy_R1.fastq")]
    assert (source / "copy_R1.fastq").read_bytes() == b"reads"
    assert (initial / "unique_R1.fastq").exists()
    assert (initial / "different_R1.fastq").exists()


def test_cleanup_levels_and_checkup(tmp_path, capsys):
    from samovar.exec_control import run_checkup

    def write(rel):
        path = tmp_path / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("data\n")
        return path

    raw = write("initial_reports/a.kmer2.out")
    sample = write("initial_annotations/a.annotation.csv")
    reads = write("initial_trimmed/a_R1.fastq")
    synthetic = write("regenerated/a_R1.fastq")
    saved = [write(rel) for rel in (
        "initial/a_R1.fastq", "regenerated/a_R2.fastq.gz", ".hydra/.tmp/config.yaml",
        "initial_reports/a.profile.csv", "initial_reports/a.profile.csv.profile.json",
        "initial_reports/a.kraken2.report", "reprofiled_annotations/model.joblib",
        "initial_annotations/.membership/run/0.tsv", "initial_trimmed/b_R1.fastq",
        "initial_annotations/combined_annotation_table.csv", ".tmp/reference.fastq.gz",
    )]
    (tmp_path / "initial/reference").symlink_to(tmp_path / "initial_trimmed/b_R1.fastq")
    (tmp_path / "initial_reports/.tmp").symlink_to(tmp_path / ".hydra")
    (tmp_path / "regenerated_trimmed").symlink_to(tmp_path / "initial")
    assert not cleanup_tmp(tmp_path, "aggressive")
    mark_done(tmp_path, "combine_initial")
    mark_done(tmp_path, "combine_regenerated")
    assert not cleanup_tmp(tmp_path)
    assert set(cleanup_tmp(tmp_path, "intermediates")) == {str(raw), str(sample)}
    assert reads.exists() and synthetic.exists()
    assert cleanup_tmp(tmp_path, "aggressive") == [str(reads)]
    write("regenerated_annotations/combined_annotation_table.csv")
    mark_done(tmp_path, "combine_regenerated")
    assert cleanup_tmp(tmp_path, "aggressive") == [str(synthetic)]
    assert not cleanup_tmp(tmp_path, "aggressive")
    assert all(p.read_text() == "data\n" for p in saved)
    assert run_checkup(tmp_path, "viz_initial") == 0
    assert "Intentional cleanup" in capsys.readouterr().out
    assert run_checkup(tmp_path, "combine_initial") == 1
    (tmp_path / "initial_annotations/combined_annotation_table.csv").unlink()
    assert run_checkup(tmp_path, "setup_reads") == 1


def test_cleanup_cli_failure_preserves_intermediates(tmp_path):
    log = tmp_path / ".log"
    log.mkdir()
    (log / "samovar.sh").write_text("exit 12\n")
    scratch = tmp_path / ".tmp"
    scratch.mkdir()
    cmd = ["bash", str(REPO / "bin/samovar_exec"), "-o", str(tmp_path), "--cleanup-level"]
    assert subprocess.run(cmd + ["invalid"]).returncode == 2
    assert subprocess.run(cmd + ["aggressive"]).returncode == 12
    assert scratch.exists()


def test_cleanup_tmp_removes_scratch_keeps_log(tmp_path):
    (tmp_path / ".log" / "checkpoints").mkdir(parents=True)
    (tmp_path / ".log" / "checkpoints" / "setup_reads.done").write_text("keep\n")
    (tmp_path / ".generate").mkdir()
    (tmp_path / ".generate" / "generate.sh").write_text("echo hi\n")
    (tmp_path / ".tmp" / "nested").mkdir(parents=True)
    (tmp_path / ".tmp" / "nested" / "x").write_text("x")
    (tmp_path / ".iss_full").mkdir()
    (tmp_path / ".iss_full" / "pool.fasta").write_text(">a\nA\n")
    (tmp_path / "initial_reports" / "tmp_sample.out").mkdir(parents=True)
    leftover = tmp_path / "regenerated" / "s.iss.tmp.foo"
    leftover.parent.mkdir()
    leftover.write_text("tmp")
    (tmp_path / "reprofiled_annotations").mkdir()
    (tmp_path / "reprofiled_annotations" / "keep.csv").write_text("ok\n")

    removed = cleanup_tmp(tmp_path)
    assert (tmp_path / ".log" / "checkpoints" / "setup_reads.done").is_file()
    assert (tmp_path / ".generate" / "generate.sh").is_file()
    assert (tmp_path / "reprofiled_annotations" / "keep.csv").is_file()
    assert (tmp_path / "initial_reports" / "tmp_sample.out").is_dir()
    assert not (tmp_path / ".tmp").exists()
    assert not (tmp_path / ".iss_full").exists()
    assert not leftover.exists()
    assert any(".tmp" in path for path in removed)




def test_exec_redo_clears_checkpoints(tmp_path):
    log = tmp_path / ".log"
    ckpt = log / "checkpoints"
    ckpt.mkdir(parents=True)
    (ckpt / "setup_reads.done").write_text("old\n")
    iss = tmp_path / "regenerated" / ".process_annotations.done"
    iss.parent.mkdir()
    iss.touch()
    script = log / "samovar.sh"
    script.write_text("#!/bin/bash\necho ran\n")
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    result = subprocess.run(
        [
            "bash",
            str(REPO / "bin" / "samovar_exec"),
            "--output_dir",
            str(tmp_path),
            "--redo",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
        env={**os.environ, "PYTHONPATH": str(REPO / "src")},
    )
    assert "Clearing pipeline checkpoints" in result.stdout
    assert not (ckpt / "setup_reads.done").exists()
    assert not iss.exists()
    assert "Pipeline execution completed" in result.stdout


def test_clear_orphaned_iss_marker_preserves_external_files(tmp_path):
    run = tmp_path / "run"
    marker = run / "regenerated" / ".process_annotations.done"
    marker.parent.mkdir(parents=True)
    marker.touch()
    assert clear_checkpoints(run, "qc_generated") == []
    assert clear_checkpoints(run) == [marker]
    assert not marker.exists()
    assert clear_checkpoints(run) == []

    external = tmp_path / "external" / marker.name
    external.parent.mkdir()
    external.touch()
    marker.symlink_to(external)
    assert clear_checkpoints(run) == []
    assert external.is_file() and marker.is_symlink()
    other = tmp_path / "other"
    other.mkdir()
    (other / "regenerated").symlink_to(external.parent)
    assert clear_checkpoints(other) == []
    assert external.is_file()


def test_exec_requires_prepare_after_generate(tmp_path):
    gen = tmp_path / ".generate"
    gen.mkdir()
    (gen / "generate.sh").write_text("#!/bin/bash\necho generated\n")
    (gen / "generate.sh").chmod(0o755)
    (tmp_path / "initial").mkdir()
    (tmp_path / "initial" / "1_full_R1.fastq").write_text("@r\nA\n+\nI\n")
    result = subprocess.run(
        [
            "bash",
            str(REPO / "bin" / "samovar_exec"),
            "--output_dir",
            str(tmp_path),
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        env={**os.environ, "PYTHONPATH": str(REPO / "src")},
    )
    assert result.returncode == 1
    assert "samovar.sh is missing" in result.stdout
    assert "samovar prepare" in result.stdout
    assert "Skipping generate" in result.stdout


def test_exec_skips_generate_when_reads_exist(tmp_path):
    gen = tmp_path / ".generate"
    gen.mkdir()
    marker = tmp_path / "generated.flag"
    (gen / "generate.sh").write_text(f"#!/bin/bash\ntouch '{marker}'\n")
    (gen / "generate.sh").chmod(0o755)
    (tmp_path / "initial").mkdir()
    (tmp_path / "initial" / "1_full_R1.fastq").write_text("@r\nA\n+\nI\n")
    log = tmp_path / ".log"
    log.mkdir()
    (log / "samovar.sh").write_text("#!/bin/bash\necho ran-main\n")
    (log / "samovar.sh").chmod(0o755)
    result = subprocess.run(
        [
            "bash",
            str(REPO / "bin" / "samovar_exec"),
            "--output_dir",
            str(tmp_path),
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
        env={**os.environ, "PYTHONPATH": str(REPO / "src")},
    )
    assert "Skipping generate" in result.stdout
    assert "ran-main" in result.stdout
    assert not marker.exists()


def test_exec_cleanup_tmp_flag(tmp_path):
    log = tmp_path / ".log"
    log.mkdir()
    (log / "samovar.sh").write_text("#!/bin/bash\necho ran\n")
    scratch = tmp_path / ".tmp" / "junk"
    scratch.mkdir(parents=True)
    (scratch / "a").write_text("x")
    result = subprocess.run(
        [
            "bash",
            str(REPO / "bin" / "samovar_exec"),
            "--output_dir",
            str(tmp_path),
            "--cleanup-tmp",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
        env={**os.environ, "PYTHONPATH": str(REPO / "src")},
    )
    assert "Cleaning temporary directories" in result.stdout
    assert not (tmp_path / ".tmp").exists()
    assert log.is_dir()


def test_canonicalize_and_window():
    from samovar.exec_control import (
        canonicalize_step,
        check_startpoint,
        needs_regen_early_exit,
        resolve_window,
        step_in_window,
    )

    assert canonicalize_step("tables") == "combine_initial"
    assert canonicalize_step("abundance") == "abundance_tables"
    assert canonicalize_step("otu") == "abundance_tables"
    assert canonicalize_step("regenerated_tables") == "regenerate_tables"
    assert canonicalize_step("table_score") == "score_regenerated_tables"
    assert canonicalize_step("sample_qc") == "score_sample_qc_full"
    assert canonicalize_step("sample_qc_final") == "score_sample_qc_final"
    assert canonicalize_step("ML") == "reprofile"
    assert resolve_window("annotate", "tables") == (
        "annotate_initial",
        "combine_initial",
    )
    assert step_in_window("combine_initial", "tables", "viz")
    assert not step_in_window("setup_reads", "tables", "viz")
    assert not needs_regen_early_exit("tables", "viz_initial")
    assert needs_regen_early_exit("regenerate", "reannotate")
    assert not needs_regen_early_exit("reprofile", "viz_reprofiled")
    try:
        resolve_window("reprofile", "tables")
        raise AssertionError("expected start after end to fail")
    except ValueError:
        pass


def test_startpoint_require_reports(tmp_path):
    from samovar.exec_control import check_startpoint, main as exec_control_main

    gaps = check_startpoint(tmp_path, start="tables", end="viz")
    assert gaps
    reports = tmp_path / "initial_reports"
    reports.mkdir()
    (reports / "sample.out").write_text("x\n")
    assert check_startpoint(tmp_path, start="tables", end="viz") == []
    assert exec_control_main(["require", str(tmp_path), "--start", "tables", "--end", "viz"]) == 0
    assert exec_control_main(["active", "setup_reads", "--start", "tables", "--end", "viz"]) == 1
    assert exec_control_main(["active", "combine_initial", "--start", "tables", "--end", "viz"]) == 0
    assert exec_control_main(["needs-regen", "--start", "tables", "--end", "viz"]) == 1


def test_checkup_abundance_start(tmp_path):
    from samovar.exec_control import check_startpoint, main as exec_control_main

    gaps = check_startpoint(tmp_path, start="abundance_tables", end="score_regenerated_tables")
    assert gaps
    ab = tmp_path / "initial_abundance"
    ab.mkdir()
    pd.DataFrame({"taxid": [562, 9606], "N_s1": [10, 1], "N_s2": [8, 2]}).to_csv(
        ab / "table.csv", index=False
    )
    assert check_startpoint(tmp_path, start="abundance", end="regenerate_tables") == []
    rc = exec_control_main(
        [
            "checkup",
            str(tmp_path),
            "--start-point",
            "abundance_tables",
            "--end-point",
            "score_regenerated_tables",
        ]
    )
    assert rc == 0
    assert exec_control_main(["checkup", str(tmp_path), "--start", "regenerate_reads"]) == 1


def test_abundance_to_scored_tables_window(tmp_path):
    from samovar.abundance import materialize_observed_abundance, regenerated_abundance_dir
    from samovar.regenerate import stage_regenerate_tables
    from samovar.table_scorers import stage_score_regenerated_tables

    src = tmp_path / "gp.csv"
    pd.DataFrame({"taxid": [562, 9606], "CL3": [10, 1], "CC1": [8, 2]}).to_csv(src, index=False)
    materialize_observed_abundance(tmp_path)
    tables = stage_regenerate_tables(
        tmp_path, {"regeneration_mode": "direct", "table_reads_generator": "direct"}
    )
    assert tables
    assert regenerated_abundance_dir(tmp_path).joinpath("table.csv").is_file() or list(
        regenerated_abundance_dir(tmp_path).glob("*.csv")
    )
    ranked = stage_score_regenerated_tables(tmp_path, {"table_score": "shannon_ks"})
    assert ranked["scorer"] == "shannon_ks"
    assert (regenerated_abundance_dir(tmp_path) / "table_selection.json").is_file()



def test_exec_accepts_directory_flag(tmp_path):
    log = tmp_path / ".log"
    log.mkdir()
    (log / "samovar.sh").write_text(
        "#!/bin/bash\n"
        'if [[ "$1" != "--directory" || -z "$2" ]]; then\n'
        '  echo "expected --directory DIR" >&2\n'
        "  exit 1\n"
        "fi\n"
        "echo ok\n"
    )
    (log / "samovar.sh").chmod(0o755)
    result = subprocess.run(
        [
            "bash",
            str(REPO / "bin" / "samovar_exec"),
            "--directory",
            str(tmp_path),
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
        env={**os.environ, "PYTHONPATH": str(REPO / "src")},
    )
    assert "Running main SamovaR pipeline" in result.stdout
    assert "Pipeline execution completed" in result.stdout


def test_generate_pipeline_window_file(tmp_path):
    from samovar.config import AnnotatorConfig, PipelineConfig

    out = tmp_path / "out"
    (tmp_path / "reads").mkdir()
    config = PipelineConfig(
        input_dir=str(tmp_path / "reads"),
        output_dir=str(out),
        startpoint="tables",
        endpoint="viz",
        annotators=[
            AnnotatorConfig(
                run_name="dummy",
                type="constant9606",
                cmd="true",
                db_path=str(tmp_path),
            )
        ],
    )
    script_path = Path(config.generate_pipeline(str(out)))
    script = script_path.read_text()
    assert 'SAMOVAR_START="${SAMOVAR_START:-combine_initial}"' in script
    assert 'SAMOVAR_END="${SAMOVAR_END:-viz_initial}"' in script
    window = (out / ".log" / "window.env").read_text()
    assert "combine_initial" in window
    assert "viz_initial" in window
    assert "samovar.exec_control regen-reads" in script


def test_empty_regen_with_positive_abundance_is_an_error(tmp_path):
    run = tmp_path / "run"
    abund = run / "regenerated" / ".regenerated_abundance"
    abund.mkdir(parents=True)
    pd.DataFrame({"taxid": [562], "N_a": [2000], "N_b": [2000]}).to_csv(
        abund / "concat_weighted.csv", index=False
    )
    (run / "regenerated" / "a_concat_weighted.fastq").write_text("")
    (run / "regenerated" / "b_concat_weighted.fastq").write_text("")
    assert exec_control_main(["regen-reads", str(run)]) == 1

    sibling = tmp_path / "sibling"
    (sibling / "regenerated").mkdir(parents=True)
    pd.DataFrame({"taxid": [562], "N_a": [50]}).to_csv(
        sibling / "regenerated" / "concat_weighted.csv", index=False
    )
    (sibling / "regenerated" / "a_concat_weighted.fastq").write_text("")
    assert exec_control_main(["regen-reads", str(sibling)]) == 1

    zero = tmp_path / "zero"
    zero_ab = zero / "regenerated" / ".regenerated_abundance"
    zero_ab.mkdir(parents=True)
    pd.DataFrame({"taxid": [562], "N_a": [0]}).to_csv(zero_ab / "concat_weighted.csv", index=False)
    assert exec_control_main(["regen-reads", str(zero)]) == 3

    ok = tmp_path / "ok" / "regenerated"
    ok.mkdir(parents=True)
    ok.joinpath("a_concat_weighted_R1.fastq").write_text("@r\nAC\n+\nII\n")
    assert exec_control_main(["regen-reads", str(ok.parent)]) == 0


def test_model_lineage_change_invalidates_only_reprofiling(tmp_path):
    from samovar.exec_control import mark_done, should_skip, listed_done
    cfg = tmp_path / '.log/configs/config_reprofiling.yaml'
    cfg.parent.mkdir(parents=True)
    cfg.write_text('reprofiler: rfc2\n')
    scoring = cfg.with_name('config_scoring.yaml')
    scoring.write_text('consensus: {strategy: abstain}\nviz: {full: false}\nprofile_truth: null\n')
    models = tmp_path / 'reprofiled_annotations'
    models.mkdir()
    model = models / 'trained_model.joblib'
    model.write_bytes(b'fitted categorical model')
    mark_done(tmp_path, 'regenerate_reads')
    mark_done(tmp_path, 'reprofile')
    mark_done(tmp_path, 'viz_reprofiled')
    assert should_skip(tmp_path, 'reprofile')
    scoring.write_text('consensus: {strategy: mean}\nviz: {full: true}\nprofile_truth: null\n')
    assert should_skip(tmp_path, 'reprofile')
    model.write_bytes(b'changed schema')
    assert not should_skip(tmp_path, 'reprofile')
    assert 'regenerate_reads' in listed_done(tmp_path)
    assert 'viz_reprofiled' not in listed_done(tmp_path)
    mark_done(tmp_path, 'reprofile')
    assert should_skip(tmp_path, 'reprofile')
    cfg.write_text('reprofiler: rfc2\nresampling: {columns: [taxID_A]}\n')
    assert not should_skip(tmp_path, 'reprofile')
    mark_done(tmp_path, 'reprofile')
    scoring.write_text('profile_truth: {path: changed-truth.csv, kind: abundance}\n')
    assert not should_skip(tmp_path, 'reprofile')


def test_legacy_model_signature_stays_strict_until_actual_refit(tmp_path):
    import json
    from samovar.exec_control import mark_done, should_skip, _model_signature
    configs = tmp_path / '.log/configs'
    configs.mkdir(parents=True)
    scoring = configs / 'config_scoring.yaml'
    scoring.write_text('consensus: {strategy: abstain}\n')
    source = tmp_path / 'regenerated_annotations/combined_annotation_table.csv'
    source.parent.mkdir()
    source.write_text('seq,taxID_a,true\nr0,562,562\n')
    model = tmp_path / 'reprofiled_annotations/trained_model.joblib'
    model.parent.mkdir()
    model.write_bytes(b'fitted legacy fixture')
    mark_done(tmp_path, 'reprofile')
    signature = tmp_path / '.log/checkpoints/reprofile.signature.json'
    signature.write_text(json.dumps(_model_signature(tmp_path, version=1)))
    assert should_skip(tmp_path, 'reprofile')
    scoring.write_text('consensus: {strategy: mean}\n')
    assert not should_skip(tmp_path, 'reprofile')
    mark_done(tmp_path, 'reprofile')  # the pipeline writes this after fitting
    assert json.loads(signature.read_text())['version'] == 3
    assert should_skip(tmp_path, 'reprofile')
    source.write_text('seq,taxID_a,true\nr0,9606,9606\n')
    assert not should_skip(tmp_path, 'reprofile')
    mark_done(tmp_path, 'reprofile')
    saved = json.loads(signature.read_text())
    saved['version'] = 99
    signature.write_text(json.dumps(saved))
    with pytest.raises(ValueError, match='Unsupported model checkpoint schema'):
        should_skip(tmp_path, 'reprofile')


def test_cleanup_resume_with_positive_regeneration_and_cluster_inputs(tmp_path):
    import json
    from samovar.exec_control import regen_reads_status

    def write(name, data):
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(data)
        return path

    write(".log/configs/config_init.yaml", json.dumps({"run_config": [
        {"run_name": "km", "type": "kmer_cluster", "db_path": "."}
    ]}))
    trimmed = write("initial_trimmed/s_R1.fastq", "@r\nAC\n+\nII\n")
    write("initial_annotations/combined_annotation_table.csv", "seq,length\nr,2\n")
    write("regenerated/.regenerated_abundance/a.csv", "taxid,N_s\n562,1\n")
    generated = write("regenerated/s_R1.fastq", "@r\nAC\n+\nII\n")
    table = write("regenerated_annotations/combined_annotation_table.csv", "seq,length\nr,2\n")
    for step in ("combine_initial", "regenerate_reads", "sort_reads", "qc_generated",
                 "annotate_regenerated", "combine_regenerated"):
        mark_done(tmp_path, step)
    cleanup_tmp(tmp_path, "aggressive")
    assert trimmed.is_file()
    assert not generated.exists()
    assert regen_reads_status(tmp_path) == 0
    table.unlink()
    assert regen_reads_status(tmp_path) == 1
    table.write_text("seq,length\nr,2\n")
    clear_checkpoints(tmp_path, "qc_generated")
    assert regen_reads_status(tmp_path) == 1
    clear_checkpoints(tmp_path)
    assert regen_reads_status(tmp_path) == 1


def test_cleanup_receipt_only_reuses_current_combined_outputs(tmp_path):
    reads = tmp_path / "initial"
    reads.mkdir()
    (reads / "A.fastq").write_text("@a\nACGT\n+\nIIII\n")
    configs = tmp_path / ".log/configs"
    configs.mkdir(parents=True)
    (configs / "config_init.yaml").write_text(
        f"r1_dir: {reads}\nincremental_annotations: false\n"
        "run_config:\n  - {run_name: k2, type: kraken2, output_level: read, cmd: kraken2}\n"
    )
    reports = tmp_path / "initial_reports"
    reports.mkdir()
    report = reports / "A_k2.kraken2.report"
    report.write_text("report\n")
    (reports / "A_k2.kraken2.out").write_text("raw\n")
    cat = tmp_path / "initial_annotations/combined_annotation_table.csv"
    cat.parent.mkdir()
    cat.write_text("seq,taxID_k2\na,562\n")
    mark_done(tmp_path, "annotate_initial")
    mark_done(tmp_path, "combine_initial")
    assert cleanup_tmp(tmp_path, "intermediates")
    with (tmp_path / ".log/cleanup.jsonl").open("a") as stream:
        stream.write('{"interrupted"')
    assert should_skip(tmp_path, "annotate_initial")
    report.unlink()
    assert not should_skip(tmp_path, "annotate_initial")
    report.write_text("report\n")
    mark_done(tmp_path, "combine_initial")
    assert not should_skip(tmp_path, "annotate_initial")


def test_cleanup_blocks_partial_combine_after_redo(tmp_path):
    raw = tmp_path / "initial_reports"
    raw.mkdir()
    (raw / "A_length.length.out").write_text("length\n")
    (raw / "A_kraken.kraken2.out").write_text("taxid\n")
    cat = tmp_path / "initial_annotations/combined_annotation_table.csv"
    cat.parent.mkdir()
    cat.write_text("seq,taxID_kraken\na,562\n")
    mark_done(tmp_path, "combine_initial")
    (tmp_path / ".log/cleanup.jsonl").write_text('{"truncated"')
    cleanup_tmp(tmp_path, "intermediates")
    clear_checkpoints(tmp_path)
    assert exec_control_main(["require", str(tmp_path), "--start", "combine_initial"]) == 1
    assert (raw / "A_length.length.out").exists()
