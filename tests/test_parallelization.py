"""Scheduler caps, one Kaiju index load, and per-stage assembly threads."""

import threading
import time
from argparse import Namespace
from pathlib import Path

from samovar.annotators_wrapper import kaiju_multi_script, use_kaiju_multi
from samovar.assembly_profiling import assembly_stage_threads, run_megahit, run_prodigal
from samovar.config import AnnotatorConfig, PipelineConfig, _apply_translated_cli_flags
from samovar.memory import annotator_job_threads, annotator_mem_mb, job_mem_mb
from samovar.tool_spec import annotator_priority, scheduler_threads

import pytest


@pytest.mark.optional
def test_heavy_databases_take_the_whole_memory_ceiling():
    """Unmeasured Kraken2 still takes the ceiling. A found index is sized separately."""
    limit = 32_000
    cores = 32
    assert annotator_mem_mb("kraken2", 16, cores, limit) == limit
    assert annotator_mem_mb("krakenuniq", 16, cores, limit) == limit
    assert annotator_mem_mb("metax", 4, cores, limit) == limit
    assert annotator_mem_mb("flye", 4, cores, limit) == limit
    assert annotator_mem_mb("assembly", 16, cores, limit) < limit
    kaiju = annotator_mem_mb("kaiju", 8, cores, limit)
    assert kaiju == job_mem_mb(8, cores, limit)
    assert kaiju < limit
    assert annotator_priority("kaiju") > annotator_priority("kraken2")
    assert annotator_priority("kraken2") > annotator_priority("metax")
    assert annotator_priority("metax") > annotator_priority("gc")


def test_index_file_reserves_its_size_and_widths_a_lone_job(tmp_path):
    cores = 64
    mib = 1024 * 1024
    small = tmp_path / "nr.fmi"
    small.write_bytes(b"x" * (2 * mib))
    mem = annotator_mem_mb("kaiju", 32, cores, 10_000, db_path=str(small))
    assert mem == 3
    assert 2 * mem < 10_000
    assert annotator_job_threads("kaiju", cores, mem, 10_000, index_known=True) == 32

    lone = tmp_path / "k2"
    lone.mkdir()
    (lone / "hash.k2d").write_bytes(b"x" * (6 * mib))
    kmem = annotator_mem_mb("kraken2", 16, cores, 10, db_path=str(lone))
    assert kmem == 7
    assert 2 * kmem > 10
    assert annotator_job_threads("kraken2", cores, kmem, 10, index_known=True) == cores

    over = tmp_path / "over.fmi"
    over.write_bytes(b"x" * (20 * mib))
    over_mem = annotator_mem_mb("kaiju", 32, cores, 10, db_path=str(over))
    assert over_mem == 10
    assert annotator_job_threads("kaiju", cores, over_mem, 10, index_known=True) == cores

    assert annotator_mem_mb("kraken2", 16, cores, 10_000) == 10_000
    assert annotator_job_threads("kraken2", cores, 10_000, 10_000, index_known=False) == 16
    share = annotator_mem_mb("kaiju", 32, cores, 10_000)
    assert share == job_mem_mb(32, cores, 10_000)
    assert annotator_job_threads("kaiju", cores, share, 10_000, index_known=False) == 32
    assert annotator_mem_mb("metax", 4, cores, 10_000, db_path=str(lone)) == 10_000

    glob_dir = tmp_path / "kaiju"
    glob_dir.mkdir()
    (glob_dir / "only.fmi").write_bytes(b"x" * (2 * mib))
    assert annotator_mem_mb("kaiju", 8, cores, 10_000, db_path=str(glob_dir / "*.fmi")) == 3


@pytest.mark.optional
def test_scheduler_reserves_only_what_the_program_uses():
    assert scheduler_threads("gc", 200) == 1
    assert scheduler_threads("kmer_encoder", 200) == 8
    assert scheduler_threads("kmer2", 200) == 8
    assert scheduler_threads("metax", 200) == 4
    assert scheduler_threads("kraken2", 200) == 16
    assert scheduler_threads("kaiju", 200) == 32
    assert scheduler_threads("assembly", 200) == 16
    assert scheduler_threads("custom_tool", 200) == 8
    assert scheduler_threads("gc", 1) == 1
    assert scheduler_threads("kraken2", 4) == 4


@pytest.mark.optional
def test_assembly_stages_do_not_share_the_machine():
    assert assembly_stage_threads("megahit", 200) == 16
    assert assembly_stage_threads("flye", 200) == 16
    assert assembly_stage_threads("prodigal", 200) == 8
    assert assembly_stage_threads("anvio", 200) == 8
    assert assembly_stage_threads("gtdbtk", 200) == 8
    assert assembly_stage_threads("checkm2", 200) == 4
    assert assembly_stage_threads("identity", 3) == 3
    assert assembly_stage_threads("megahit", 2) == 2


def test_kaiju_multi_expands_one_fmi_glob(tmp_path):
    fmi = tmp_path / "kaiju.fmi"
    fmi.write_bytes(b"x")
    script = kaiju_multi_script(
        binary="kaiju-multi",
        nodes=str(tmp_path / "nodes.dmp"),
        database=str(tmp_path / "*.fmi"),
        r1=["/r/a_R1.fastq"],
        r2=[],
        outputs=["/o/a.out"],
        threads=2,
    )
    assert str(fmi) in script
    assert "*.fmi" not in script


def test_kaiju_multi_starts_at_two_samples():
    assert use_kaiju_multi(1) is False
    assert use_kaiju_multi(2) is True


def test_kaiju_batch_skips_ingested_and_nonempty_outputs(tmp_path):
    from samovar.annotators_wrapper import KaijuAnnotator

    reads = tmp_path / "reads"
    reports = tmp_path / "initial_reports"
    ann = tmp_path / "initial_annotations"
    reads.mkdir()
    reports.mkdir()
    ann.mkdir()
    for sample in ("S003", "S010", "S017", "S018"):
        (reads / f"{sample}_R1.fastq").write_text("@a\nA\n+\nI\n", encoding="utf-8")
        (reads / f"{sample}_R2.fastq").write_text("@a\nT\n+\nI\n", encoding="utf-8")
    kept = reports / "S017_kaiju-refseq.kaiju.out"
    kept.write_text("C\tr1\t562\n", encoding="utf-8")
    (reports / "S018_kaiju-refseq.kaiju.out").write_text("", encoding="utf-8")
    (ann / "S010.annotation.csv.tools").write_text(
        "S010_kaiju-refseq.kaiju.out\tkaiju\t1\t0\t562\t\n",
        encoding="utf-8",
    )
    kaiju = KaijuAnnotator(
        {"run_name": "kaiju-refseq", "cmd": "kaiju", "db_path": "/db/kaiju.fmi", "threads": 2},
        {},
    )
    script = kaiju.batch_shell(
        ["S003", "S010", "S017", "S018"], str(reads), str(reads), str(reports)
    )
    assert "S003_kaiju-refseq.kaiju.out" in script
    assert "S018_kaiju-refseq.kaiju.out" in script
    assert "S010_kaiju-refseq.kaiju.out" not in script
    assert "S017_kaiju-refseq.kaiju.out" not in script
    assert script.count("kaiju-multi") == 1


def test_kaiju_batch_groups_leave_committed_samples_out_of_the_shared_job(tmp_path):
    from samovar.annotators_wrapper import kaiju_batch_groups

    reports = tmp_path / "initial_reports"
    ann = tmp_path / "initial_annotations"
    reports.mkdir()
    ann.mkdir()
    (reports / "S017_kaiju-refseq.kaiju.out").write_text("C\tr1\t562\n", encoding="utf-8")
    (ann / "S010.annotation.csv.tools").write_text(
        "S010_kaiju-refseq.kaiju.out\tkaiju\t1\t0\t562\t\n",
        encoding="utf-8",
    )
    settled, pending = kaiju_batch_groups(
        ["S003", "S010", "S017"], "kaiju-refseq", str(reports), str(ann)
    )
    assert settled == ["S010", "S017"]
    assert pending == ["S003"]


def test_kaiju_multi_script_is_one_process():
    script = kaiju_multi_script(
        binary="kaiju-multi",
        nodes="/db/nodes.dmp",
        database="/db/kaiju.fmi",
        r1=["/r/s1_R1.fastq", "/r/s2_R1.fastq"],
        r2=["/r/s1_R2.fastq", "/r/s2_R2.fastq"],
        outputs=["/o/s1.out", "/o/s2.out"],
        threads=32,
        empty=["/o/empty.out"],
    )
    assert "kaiju-multi" in script
    assert script.count("kaiju-multi") == 1
    assert "-z 32" in script
    assert "/r/s1_R1.fastq,/r/s2_R1.fastq" in script
    assert "touch /o/empty.out" in script


@pytest.mark.optional
def test_metax_extra_does_not_repeat_threads():
    cfg = PipelineConfig(
        cores=200,
        annotators=[
            AnnotatorConfig(
                run_name="metax",
                type="metax",
                db_path="/db",
                cmd="custom.sh",
                extra="",
            )
        ],
    )
    _apply_translated_cli_flags(cfg, Namespace(custom_cli_flags={}))
    extra = cfg.annotators[0].extra or ""
    assert "-t" not in extra
    assert "200" not in extra


@pytest.mark.optional
def test_megahit_command_uses_the_stage_cap(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(
        "samovar.assembly_profiling.which_tool", lambda *args, **kwargs: "megahit"
    )
    monkeypatch.setattr(
        "samovar.assembly_profiling._run", lambda cmd, **kwargs: calls.append(list(cmd))
    )
    r1 = tmp_path / "sample_R1.fastq"
    r1.write_text("@r0\nACGT\n+\nIIII\n", encoding="utf-8")
    dest = tmp_path / "contigs.fa"
    run_megahit(str(r1), "", str(dest), threads=200)
    cmd = calls[0]
    assert cmd[cmd.index("-t") + 1] == "16"


@pytest.mark.optional
def test_assembler_memory_uses_the_job_budget(tmp_path, monkeypatch):
    from samovar.assembly_profiling import run_megahit, run_metaflye, run_spades

    monkeypatch.setenv("SAMOVAR_MEM_MB", "32000")
    monkeypatch.setenv("SAMOVAR_CORES", "32")
    cfg = tmp_path / "empty.json"
    cfg.write_text("{}", encoding="utf-8")
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    calls = []
    monkeypatch.setattr(
        "samovar.assembly_profiling.which_tool", lambda *args, **kwargs: args[0]
    )
    monkeypatch.setattr(
        "samovar.assembly_profiling._run", lambda cmd, **kwargs: calls.append(list(cmd))
    )
    r1 = tmp_path / "sample_R1.fastq"
    r1.write_text("@r0\nACGT\n+\nIIII\n", encoding="utf-8")
    run_megahit(str(r1), "", str(tmp_path / "mh.fa"), threads=16)
    run_spades(str(r1), "", "", str(tmp_path / "sp.fa"), threads=16)
    run_metaflye(str(r1), "", str(tmp_path / "fl.fa"), threads=16, extra=["-m", "9"])
    megahit, spades, flye = calls
    assert megahit[megahit.index("-m") + 1] == str(16000 * 1024 * 1024)
    assert spades[spades.index("-m") + 1] == "16"
    assert flye[flye.index("--asm-coverage") + 1] == "40"
    assert flye.count("-m") == 1
    assert flye[flye.index("-m") + 1] == "9"
    run_megahit(str(r1), "", str(tmp_path / "mh2.fa"), threads=16, extra=["-m", "5"])
    kept = calls[-1]
    assert kept.count("-m") == 1
    assert kept[kept.index("-m") + 1] == "5"
    cfg.write_text(
        '{"tools":{"megahit":{"flags":"-m 9","type":"assembler","exec":{"path":"megahit"}}}}',
        encoding="utf-8",
    )
    run_megahit(str(r1), "", str(tmp_path / "mh3.fa"), threads=16)
    imported = calls[-1]
    assert imported.count("-m") == 1
    assert imported[imported.index("-m") + 1] == "9"


@pytest.mark.optional
def test_prodigal_runs_genomes_together(tmp_path, monkeypatch):
    depth = {"now": 0, "max": 0}
    lock = threading.Lock()

    def fake_run(cmd, **kwargs):
        del cmd, kwargs
        with lock:
            depth["now"] += 1
            depth["max"] = max(depth["max"], depth["now"])
        time.sleep(0.05)
        with lock:
            depth["now"] -= 1

    monkeypatch.setattr("samovar.assembly_profiling.which_tool", lambda *a, **k: "prodigal")
    monkeypatch.setattr("samovar.assembly_profiling._run", fake_run)
    src = tmp_path / "mags"
    src.mkdir()
    for name in ("a", "b", "c"):
        (src / f"{name}.fa").write_text(f">{name}\nACGT\n", encoding="utf-8")
    run_prodigal(str(src), str(tmp_path / "genes"), threads=4)
    assert depth["max"] >= 2
    assert not list(Path(src).glob("*.faa"))
