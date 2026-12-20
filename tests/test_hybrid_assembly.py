"""Hybrid libraries survive the pipeline and reach native assembler CLIs."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

from samovar import assembly_profiling as ap
from samovar.camisim import _merge_hybrid_reads
from samovar.qc import trim_directory
from samovar.seqio import (
    assembly_read_libraries, drop_r2_if_source_single_end, iter_fastq_records,
    link_or_copy_reads, list_fastq_samples,
)


def _hybrid(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for tech, mate, seq in (("illumina", 1, "ACGT"), ("illumina", 2, "TGCA"), ("ont", 1, "ACGTACGT")):
        (directory / f"1_{tech}_R{mate}.fastq").write_text(
            f"@{tech}/{mate}|taxid:562|read_type:{tech}\n{seq}\n+\n{'I' * len(seq)}\n"
        )
    _merge_hybrid_reads({"illumina": [], "ont": []}, directory, 1)
    return directory / "1_full_R1.fastq"


@pytest.mark.parametrize("external", [False, True])
def test_hybrid_generation_staging_qc_and_assembly(tmp_path, monkeypatch, external):
    source = tmp_path / "source"
    _hybrid(source)
    if external:
        (source / "1_full_R1.fastq").unlink()
        (source / "1_ont_R1.fastq").rename(source / "1_ont.fastq")
    initial = tmp_path / "run" / "initial"
    assert link_or_copy_reads(source, initial) == 4
    trimmed = initial.with_name("initial_trimmed")
    trim_directory(initial, trimmed)
    assert list_fastq_samples(trimmed) == ["1_full"]
    assert (trimmed / "1_illumina_R2.fastq").is_file()
    calls = []

    def run(cmd):
        calls.append(cmd)
        short = Path(cmd[cmd.index("-1") + 1])
        mate = Path(cmd[cmd.index("-2") + 1])
        ont = Path(cmd[cmd.index("--nanopore") + 1])
        assert short.name == "1_illumina_R1.fastq"
        assert mate.name == "1_illumina_R2.fastq"
        assert len(list(iter_fastq_records(short))) == len(list(iter_fastq_records(mate))) == 1
        assert all("read_type:ont" in r[0] for r in iter_fastq_records(ont))
        work = Path(cmd[cmd.index("-o") + 1])
        work.mkdir(parents=True)
        (work / "contigs.fasta").write_text(">c\nACGT\n")

    monkeypatch.setattr(ap, "which_tool", lambda name: "/configured/spades.py")
    monkeypatch.setattr(ap, "_run", run)
    dest = tmp_path / "contigs.fa"
    ap.run_assembler(str(trimmed / "1_full_R1.fastq"), dest=str(dest), name="spades", extra=["--isolate"])
    assert calls[0][0] == "/configured/spades.py"
    assert "--isolate" in calls[0]
    assert dest.read_text() == ">c\nACGT\n"


@pytest.mark.parametrize("assembler,expected", [("megahit", "illumina"), ("flye", "ont"), ("spades", "both")])
def test_legacy_flattened_hybrid_routes_types(tmp_path, monkeypatch, assembler, expected):
    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    r1 = _hybrid(tmp_path / "reads")
    for path in r1.parent.glob("1_illumina*"):
        path.unlink()
    (r1.parent / "1_ont_R1.fastq").unlink()
    observed = []

    def run(cmd):
        read_args = ("-r",) if assembler == "megahit" else (("-s", "--nanopore") if assembler == "spades" else ("--nano-raw",))
        for flag in read_args:
            reads = Path(cmd[cmd.index(flag) + 1])
            observed.extend(r[0].split("read_type:")[1].strip() for r in iter_fastq_records(reads))
        work = Path(cmd[cmd.index("-o") + 1])
        work.mkdir(parents=True, exist_ok=True)
        name = {"spades": "contigs.fasta", "megahit": "final.contigs.fa", "flye": "assembly.fasta"}[assembler]
        (work / name).write_text(">c\nACGT\n")

    monkeypatch.setattr(ap, "which_tool", lambda name, default="": "/configured/" + name)
    monkeypatch.setattr(ap, "_run", run)
    ap.run_assembler(str(r1), dest=str(tmp_path / "contigs.fa"), name=assembler)
    assert set(observed) == ({"illumina", "ont"} if expected == "both" else {expected})
    assert len(observed) == (3 if expected == "both" else 2 if expected == "illumina" else 1)


@pytest.mark.parametrize("tech,assembler", [("ont", "megahit"), ("illumina", "flye"), ("ont", "spades")])
def test_incompatible_reads_rejected_before_launch(tmp_path, monkeypatch, tech, assembler):
    r1 = tmp_path / "sample.fastq"
    r1.write_text(f"@a|read_type:{tech}\nACGT\n+\nIIII\n")
    monkeypatch.setattr(ap, "_run", lambda cmd: pytest.fail("must reject before launching"))
    with pytest.raises(ValueError, match="requires"):
        ap.run_assembler(str(r1), dest=str(tmp_path / "out.fa"), name=assembler)


@pytest.mark.parametrize("gzip_reads", [False, True])
def test_regenerated_hybrid_retains_paired_library(tmp_path, monkeypatch, gzip_reads):
    from samovar import camisim
    from samovar.reads_generators import _simulate_camisim_sample

    def generate(config):
        _hybrid(Path(config).parent / "initial")
    monkeypatch.setattr(camisim, "run_from_config", generate)
    run = tmp_path / "run"
    _hybrid(run / "initial")
    out = run / "regenerated"
    out.mkdir()
    (tmp_path / "562.fa").write_text(">contig\nACGT\n")
    _simulate_camisim_sample("hybrid", {"562": 3}, {"562": str(tmp_path / "562.fa")}, str(out),
                             "1_full", "kraken2", model="hiseq", cpus=1, seed=42,
                             gzip_reads=gzip_reads, flags=[], ids=[], config={})
    drop_r2_if_source_single_end(out)
    assert list_fastq_samples(out) == ["1_full_kraken2"]
    ext = ".fastq.gz" if gzip_reads else ".fastq"
    assert (out / ("1_full_kraken2_illumina_R2" + ext)).is_file()
    with assembly_read_libraries(out / ("1_full_kraken2_R1" + ext)) as (r1, r2, ont, typed):
        assert typed and r2 and ont
        assert len(list(iter_fastq_records(r1))) == len(list(iter_fastq_records(r2))) == 1


def test_hybrid_mapping_uses_separate_presets(tmp_path, monkeypatch):
    r1 = _hybrid(tmp_path / "reads")
    calls = []
    commands = []

    def align(r1, r2, reference, dest, threads, preset, extra):
        calls.append((Path(r1).name, Path(r2).name if r2 else "", preset))
        Path(dest).write_text("bam")
    monkeypatch.setattr(ap, "_run_minimap2", align)
    monkeypatch.setattr(ap, "which_tool", lambda name: "/configured/" + name)
    monkeypatch.setattr(ap, "_run", lambda cmd: commands.append(cmd))
    ap.run_minimap2(str(r1), "", "contigs.fa", str(tmp_path / "map.bam"))
    assert calls == [("1_illumina_R1.fastq", "1_illumina_R2.fastq", "sr"), ("1_ont_R1.fastq", "", "map-ont")]
    assert commands[0][1] == "merge"
    assert commands[1][1] == "index"


def test_assembly_hybrid_shell_uses_configured_tools(tmp_path, monkeypatch):
    """Exercise the real shell/Python boundary with tiny native-CLI stand-ins."""
    r1 = _hybrid(tmp_path / "reads")
    log = tmp_path / "calls.jsonl"
    monkeypatch.setenv("HYBRID_TEST_LOG", str(log))
    script = r'''import json, os, sys
from pathlib import Path
args = sys.argv[1:]
name = Path(sys.argv[0]).name
with open(os.environ["HYBRID_TEST_LOG"], "a") as f:
    f.write(json.dumps([name] + args) + "\n")
def value(flag): return args[args.index(flag) + 1]
if name == "spades.py":
    out = Path(value("-o")); out.mkdir(parents=True)
    assert "--nanopore" in args and "-1" in args and "-2" in args
    (out / "contigs.fasta").write_text(">c\nACGT\n")
elif name == "minimap2":
    reads = Path(args[-1])
    print("@SQ\tSN:c\tLN:100")
    lines = reads.read_text().splitlines()
    for h, seq in zip(lines[::4], lines[1::4]):
        print(f"{h[1:]}\t0\tc\t1\t60\t{len(seq)}M\t*\t0\t0\t{seq}\t*")
elif name == "samtools":
    if args[0] == "sort": Path(value("-o")).write_text(sys.stdin.read())
    elif args[0] == "merge": Path(args[-3]).write_text(Path(args[-2]).read_text() + Path(args[-1]).read_text())
    elif args[0] == "view": Path(value("-o")).write_text(Path(args[-1]).read_text())
    elif args[0] == "index": Path(args[1] + ".bai").touch()
elif name == "kraken2":
    Path(value("--output")).write_text("C\tc\tBacteria (taxid 562)\t100\t562:1\n")
'''
    tools = {}
    for name in ("spades.py", "minimap2", "samtools", "kraken2"):
        exe = tmp_path / name
        exe.write_text(f"#!{sys.executable}\n" + script)
        exe.chmod(0o755)
        tools["spades" if name == "spades.py" else name] = {"exec": {"path": str(exe)}}
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"compilers": {"python": sys.executable}, "tools": tools}))
    monkeypatch.setenv("SAMOVAR_CONFIG", str(config))
    monkeypatch.setenv("PYTHON_PATH", sys.executable)
    out = tmp_path / "hybrid.out"
    subprocess.run(["bash", str(Path(ap.__file__).parents[1] / "annotators" / "custom.sh"),
                    "-i", str(r1), "-d", str(tmp_path / "db"), "-o", str(out),
                    "-p", "assembly_hybrid", "-t", "2"], check=True, capture_output=True, text=True)
    assert "\t562\n" in out.read_text()
    calls = [json.loads(line) for line in log.read_text().splitlines()]
    assert calls[0][0] == "spades.py"
    assert [c[c.index("-ax") + 1] for c in calls if c[0] == "minimap2"] == ["sr", "map-ont"]


@pytest.mark.optional
def test_hybrid_mapping_with_installed_minimap2_and_samtools(tmp_path):
    try:
        ap.which_tool("minimap2")
        samtools = ap.which_tool("samtools")
    except FileNotFoundError as exc:
        pytest.skip(str(exc))
    r1 = _hybrid(tmp_path / "reads")
    reference = tmp_path / "contigs.fa"
    reference.write_text(">c\n" + "ACGT" * 100 + "\n")
    bam = tmp_path / "map.bam"
    ap.run_minimap2(str(r1), "", str(reference), str(bam), threads=1)
    records = subprocess.check_output([samtools, "view", str(bam)], text=True).splitlines()
    assert len(records) == 3
    assert sum("read_type:illumina" in rec for rec in records) == 2
    assert sum("read_type:ont" in rec for rec in records) == 1
    assert bam.with_suffix(".bam.bai").is_file()


def test_partial_companions_do_not_drop_reads(tmp_path):
    r1 = _hybrid(tmp_path / "reads")
    (r1.parent / "1_ont_R1.fastq").unlink()
    with assembly_read_libraries(r1) as (short, mate, ont, typed):
        assert typed and not mate
        assert len(list(iter_fastq_records(short))) == 2
        assert len(list(iter_fastq_records(ont))) == 1


def test_ambiguous_read_types_fail(tmp_path):
    r1 = tmp_path / "sample_R1.fastq"
    for second in ("plain", "bad|read_type:unknown"):
        r1.write_text(f"@a|read_type:ont\nAC\n+\nII\n@{second}\nAC\n+\nII\n")
        with pytest.raises(ValueError):
            with assembly_read_libraries(r1):
                pytest.fail("ambiguous types must fail")


def _fastq(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("@a\nAC\n+\nII\n")
    return path


def _row(path, **fields):
    row = {
        "sample_id": "s",
        "path": str(path),
        "library_id": "lib",
        "technology": "illumina",
        "layout": "se",
        "mate": "",
        "generation_id": "",
        "repeat_id": "",
        "pool": "",
        "hybrid": "",
        "settings": "",
    }
    row.update(fields)
    return row


def test_manifest_columns_select_libraries_not_filenames(tmp_path):
    from samovar.config import write_reads_manifest

    reads = tmp_path / "initial"
    short = _fastq(reads / "misleading_R1.fastq")
    mate = _fastq(reads / "misleading_R2.fastq")
    long = _fastq(reads / "notes.fastq")
    dropped = _fastq(reads / "dropped.fastq")
    write_reads_manifest(tmp_path / "reads_manifest.tsv", [
        _row(short, library_id="short", layout="pe", mate="R1", hybrid="1"),
        _row(mate, library_id="short", layout="pe", mate="R2", hybrid="selected"),
        _row(long, library_id="long", technology="ont", hybrid="ont"),
        _row(dropped, library_id="skip", technology="illumina", hybrid="na"),
    ])
    with assembly_read_libraries(short) as (r1, r2, ont, typed):
        assert Path(r1).resolve() == short.resolve()
        assert Path(r2).resolve() == mate.resolve()
        assert Path(ont).resolve() == long.resolve()
        assert typed
        assert "dropped" not in ont and "dropped" not in r1
    copied = tmp_path / "run" / ".log"
    copied.mkdir(parents=True)
    text = (tmp_path / "reads_manifest.tsv").read_text(encoding="utf-8")
    for path in (short, mate, long, dropped):
        text = text.replace(str(path), f"initial/{path.name}")
    (copied / "reads_manifest.tsv").write_text(text, encoding="utf-8")
    staged = tmp_path / "run" / "initial" / "s__short_R1.fastq"
    staged.parent.mkdir(parents=True)
    staged.symlink_to(short)
    with assembly_read_libraries(staged) as (r1, r2, ont, typed):
        assert Path(r1).resolve() == short.resolve()
        assert Path(ont).resolve() == long.resolve()
        assert typed


def test_manifest_rejects_mixed_pool_and_two_long_types(tmp_path):
    from samovar.config import write_reads_manifest

    reads = tmp_path / "initial"
    one = _fastq(reads / "a.fastq")
    two = _fastq(reads / "b.fastq")
    manifest = tmp_path / "reads_manifest.tsv"
    write_reads_manifest(manifest, [
        _row(one, library_id="a", technology="ont", hybrid="ont", pool="p"),
        _row(two, library_id="b", technology="pacbio", hybrid="pacbio", pool=""),
    ])
    with pytest.raises(ValueError, match="mixed pooled and unpooled"):
        with assembly_read_libraries(one):
            pytest.fail("mixed pool must fail")
    write_reads_manifest(manifest, [
        _row(one, library_id="a", technology="ont", hybrid="ont"),
        _row(two, library_id="b", technology="pacbio", hybrid="pacbio"),
    ])
    with pytest.raises(ValueError, match="one short-read and one ONT"):
        with assembly_read_libraries(one):
            pytest.fail("two long types must fail")


def _record(path, ident, seq):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"@{ident}\n{seq}\n+\n{'I' * len(seq)}\n")
    return path


def test_pool_read_ids_escape_sample_and_library_separators(tmp_path):
    import csv
    from samovar.seqio import _pooled_fastq

    rows = []
    for index, (sample, library) in enumerate((("a__b", "x"), ("a", "b__x"))):
        source = tmp_path / f"{index}.fastq"
        source.write_text("@c\nACGT\n+\nIIII\n")
        rows.append({"path": str(source), "sample_id": sample, "library_id": library})
    pooled = Path(_pooled_fastq(rows, tmp_path / "pool.fastq", "R1"))
    with Path(str(pooled) + ".membership.tsv").open() as handle:
        membership = list(csv.DictReader(handle, delimiter="\t"))
    assert len({row["pooled_read_id"] for row in membership}) == 2
    assert [(row["sample_id"], row["library_id"], row["read_id"]) for row in membership] == [
        ("a__b", "x", "c"), ("a", "b__x", "c")
    ]
    single = Path(_pooled_fastq(rows[:1], tmp_path / "single.fastq", "R1"))
    assert single != Path(rows[0]["path"])
    with Path(str(single) + ".membership.tsv").open() as handle:
        single_membership = list(csv.DictReader(handle, delimiter="\t"))
    assert len(single_membership) == 1
    assert single_membership[0]["sample_id"] == "a__b"
    assert single_membership[0]["read_id"] == "c"


def test_pool_keeps_mates_and_pools_apart(tmp_path, monkeypatch):
    from samovar.config import write_reads_manifest

    reads = tmp_path / "initial"

    def add(path, sample, library, technology, layout, mate, pool, hybrid):
        return _row(
            path, sample_id=sample, library_id=library, technology=technology,
            layout=layout, mate=mate, pool=pool, hybrid=hybrid,
        )

    a1 = _record(reads / "a_R1.fastq", "a", "AC")
    a2 = _record(reads / "a_R2.fastq", "a", "TG")
    b1 = _record(reads / "b_R1.fastq", "a", "GG")
    b2 = _record(reads / "b_R2.fastq", "a", "CC")
    c1 = _record(reads / "c_R1.fastq", "c", "TT")
    c2 = _record(reads / "c_R2.fastq", "c", "AA")
    d1 = _record(reads / "d_R1.fastq", "d", "AT")
    d2 = _record(reads / "d_R2.fastq", "d", "TA")
    ont_a = _record(reads / "a_ont.fastq", "ont", "AAAA")
    ont_b = _record(reads / "b_ont.fastq", "ont", "CCCC")
    ont_c = _record(reads / "c_ont.fastq", "ont", "GGGG")
    dropped = _record(reads / "drop.fastq", "x", "NN")
    write_reads_manifest(tmp_path / "reads_manifest.tsv", [
        add(a1, "s1", "ill", "illumina", "pe", "R1", "p1", "illumina"),
        add(a2, "s1", "ill", "illumina", "pe", "R2", "p1", "illumina"),
        add(b1, "s2", "ill", "illumina", "pe", "R1", "p1", "illumina"),
        add(b2, "s2", "ill", "illumina", "pe", "R2", "p1", "illumina"),
        add(ont_a, "s1", "ont", "ont", "se", "", "p1", "ont"),
        add(ont_b, "s2", "ont", "ont", "se", "", "p1", "ont"),
        add(dropped, "s1", "skip", "illumina", "se", "", "p1", ""),
        add(c1, "s3", "ill", "illumina", "pe", "R1", "p2", "illumina"),
        add(c2, "s3", "ill", "illumina", "pe", "R2", "p2", "illumina"),
        add(d1, "s4", "ill", "illumina", "pe", "R1", "p2", "illumina"),
        add(d2, "s4", "ill", "illumina", "pe", "R2", "p2", "illumina"),
        add(ont_c, "s3", "ont", "ont", "se", "", "p2", "ont"),
    ])
    with assembly_read_libraries(a1, pool=True) as (r1, r2, ont, typed):
        assert typed
        assert [item[1].strip() for item in iter_fastq_records(r1)] == ["AC", "GG"]
        assert [item[1].strip() for item in iter_fastq_records(r2)] == ["TG", "CC"]
        assert [item[0].strip() for item in iter_fastq_records(r1)] == ["@s1__ill__a", "@s2__ill__a"]
        assert [item[1].strip() for item in iter_fastq_records(ont)] == ["AAAA", "CCCC"]
        membership = Path(str(r1) + ".membership.tsv").read_text(encoding="utf-8")
        assert membership.count("\ts1\t") == 1
        assert membership.count("\ts2\t") == 1
        assert "s3" not in membership
        assert "NN" not in Path(r1).read_text(encoding="utf-8")
    with assembly_read_libraries(c1, pool=True) as (r1, r2, ont, typed):
        assert [item[1].strip() for item in iter_fastq_records(r1)] == ["TT", "AT"]
        assert [item[1].strip() for item in iter_fastq_records(ont)] == ["GGGG"]
        assert "AC" not in Path(r1).read_text(encoding="utf-8")
    with assembly_read_libraries(a1) as (r1, r2, ont, typed):
        assert Path(r1).resolve() == a1.resolve()
        assert Path(ont).resolve() == ont_a.resolve()
    seen = {}

    def fake_megahit(short, mate, dest, threads=1, extra=None):
        seen["short"] = Path(short).read_text(encoding="utf-8")
        seen["mate"] = Path(mate).read_text(encoding="utf-8")
        Path(dest).write_text(">c\nAC\n", encoding="utf-8")
        return Path(dest)

    monkeypatch.setattr(ap, "run_megahit", fake_megahit)
    ap.run_assembler(str(a1), dest=str(tmp_path / "contigs.fa"), name="megahit")
    assert "s1__ill__a" in seen["short"] and "s2__ill__a" in seen["short"]
    assert "TG" in seen["mate"] and "AAAA" not in seen["short"]
    write_reads_manifest(tmp_path / "reads_manifest.tsv", [
        add(a1, "s1", "ill", "illumina", "pe", "R1", "p1", "illumina"),
        add(a2, "s1", "ill", "illumina", "pe", "R2", "p1", "illumina"),
        add(b1, "s2", "bgi", "bgi", "pe", "R1", "p1", "bgi"),
        add(b2, "s2", "bgi", "bgi", "pe", "R2", "p1", "bgi"),
    ])
    with pytest.raises(ValueError, match="one short-read and one ONT"):
        with assembly_read_libraries(a1, pool=True):
            pytest.fail("two short technologies must stay apart")


def test_routed_binning_uses_qc_inputs_and_restores_samples(tmp_path):
    import pandas as pd
    from samovar.config import write_reads_manifest
    from samovar.seqio import annotation_pool_rows
    from samovar.annotators_wrapper import run_pooled_annotation
    from samovar.combine_tables import finalize_annotations

    rows = []
    working = tmp_path / 'initial_trimmed'
    for sample in ('s1', 's2'):
        source = _fastq(tmp_path / 'source' / f'{sample}.fastq')
        _fastq(working / f'{sample}__lib.fastq')
        rows.append(_row(source, sample_id=sample, pool='p'))
    manifest = write_reads_manifest(tmp_path / 'manifest.tsv', rows)
    cfg = {'reads_manifest': manifest, 'r1_dir': str(working),
           'routing': {'constant_taxid': {'pool': 'pool'}},
           'annotation_dir': str(tmp_path / 'initial_annotations'),
           'output_dir': str(tmp_path / 'reports')}
    run = {'run_name': 'named_constant', 'type': 'constant_taxid', 'threads': 1}
    groups = annotation_pool_rows(cfg, run)
    assert len(groups) == 1
    assert all(Path(row['path']).parent == working for row in groups[0])
    sentinel = tmp_path / 'reports' / 'named_constant.routed.ingested'
    run_pooled_annotation(run, cfg, groups, sentinel, tmp_path / 'logs' / 'pool.log')
    finalize_annotations(cfg['annotation_dir'])
    cat = pd.read_csv(Path(cfg['annotation_dir']) / 'combined_annotation_table.csv')
    assert set(cat['sample']) == {'s1', 's2'}
    assert len(cat) == 2 and cat['seq'].is_unique
    assert set(cat['read_id']) == {'a'}
    assert set(cat['library_id']) == {'lib'}
    tax = next(column for column in cat if column.startswith('taxID_'))
    assert set(cat[tax]) == {9606}
    import yaml
    from samovar.profile_pipeline import profile_from_truth_table

    saved = tmp_path / '.log' / 'configs' / 'config_init.yaml'
    saved.parent.mkdir(parents=True)
    saved.write_text(yaml.safe_dump({**cfg, 'run_config': [run]}))
    truth = tmp_path / 'truth.tsv'
    truth.write_text('seq\ttaxid\na\t562\n')
    profile, _ = profile_from_truth_table(tmp_path, truth)
    assert list(profile.columns) == ['taxid', 'N_s1', 'N_s2']
    assert profile[['N_s1', 'N_s2']].sum().to_dict() == {'N_s1': 1, 'N_s2': 1}
    from samovar.exec_control import mark_done, should_skip

    mark_done(tmp_path, 'annotate_initial')
    assert should_skip(tmp_path, 'annotate_initial')
    next((Path(cfg['annotation_dir']) / '.membership').glob('*/*.tsv')).unlink()
    assert not should_skip(tmp_path, 'annotate_initial')
    cfg['routing'] = {'named_constant': {'pool': 'pool'}}
    with pytest.raises(ValueError, match='profiler depooling'):
        annotation_pool_rows(cfg, {**run, 'output_level': 'profile'})
    write_reads_manifest(tmp_path / 'manifest.tsv', [rows[0], {**rows[1], 'pool': ''}])
    with pytest.raises(ValueError, match='mixed pooled and unpooled'):
        annotation_pool_rows(cfg, run)


def test_pool_groups_validate_samples_and_defer_generation(tmp_path):
    from types import SimpleNamespace
    from samovar.seqio import configure_pool_groups, stage_pool_groups
    from samovar.config import write_reads_manifest, load_reads_manifest

    generated = tmp_path / '.generate' / 'generate.sh'
    generated.parent.mkdir()
    generated.touch()
    cfg = SimpleNamespace(output_dir=str(tmp_path), reads_rows=None)
    groups = {'p': ['s1', 's2']}
    configure_pool_groups(cfg, groups)
    rows = [_row(_fastq(tmp_path / 'source' / f'{s}.fastq'), sample_id=s) for s in ('s1', 's2')]
    manifest = write_reads_manifest(tmp_path / 'reads_manifest.tsv', rows)
    stage_pool_groups(manifest, str(tmp_path), groups)
    routed = load_reads_manifest(tmp_path / '.log' / 'inputs' / 'pooled_reads_manifest.tsv')
    assert {row['pool'] for row in routed} == {'p'}
    cfg.reads_rows = rows
    with pytest.raises(ValueError, match='mixed pooled and unpooled'):
        configure_pool_groups(cfg, {'p': ['s1']})
    with pytest.raises(ValueError, match='unknown or repeated'):
        configure_pool_groups(cfg, {'p': ['s1', 's1', 's2']})
    import yaml
    from samovar.seqio import validate_routing_resume

    cfg.pool_groups = groups
    cfg.routing = {'initial': {'constant_taxid': {'pool': 'pool'}}}
    saved = tmp_path / '.log' / 'configs' / 'config_init.yaml'
    saved.parent.mkdir(parents=True)
    saved.write_text(yaml.safe_dump({'routing': cfg.routing['initial'], 'pool_groups': groups}))
    ann = tmp_path / 'initial_annotations'
    ann.mkdir()
    (ann / 'combined_annotation_table.csv').write_text('seq,sample\n')
    validate_routing_resume(cfg)
    regenerated = tmp_path / 'regenerated_annotations'
    regenerated.mkdir()
    (regenerated / 'combined_annotation_table.csv').write_text('seq,sample\n')
    (saved.parent / 'config_reannotate.yaml').write_text(yaml.safe_dump({'routing': cfg.routing['initial']}))
    validate_routing_resume(cfg)  # Regenerated routing inherits the initial selection.
    cfg.routing['regenerated'] = {}
    with pytest.raises(ValueError, match='regenerated routing changed'):
        validate_routing_resume(cfg)
    cfg.routing = {}
    with pytest.raises(ValueError, match='routing changed'):
        validate_routing_resume(cfg)


@pytest.mark.mandatory
@pytest.mark.parametrize('with_ont', [False, True])
def test_linked_assembly_builds_once_and_maps_original_libraries(tmp_path, with_ont):
    import pandas as pd
    from samovar.config import write_reads_manifest
    from samovar.seqio import annotation_pool_rows
    from samovar.annotators_wrapper import run_pooled_annotation
    from samovar.combine_tables import finalize_annotations

    tmp_path = tmp_path / 'linked run'
    tmp_path.mkdir()
    working = tmp_path / 'working'
    rows = []
    for sample in ('s1', 's2'):
        for mate in ('R1', 'R2'):
            path = _record(working / f'{sample}__lib_{mate}.fastq', 'same|taxid:562|', 'ACGT')
            rows.append(_row(path, sample_id=sample, layout='pe', mate=mate, pool='p'))
        if with_ont:
            path = _record(working / f'{sample}__ont.fastq', 'same|taxid:562|', 'ACGTACGT')
            rows.append(_row(path, sample_id=sample, library_id='ont', technology='ont', pool='p'))
    manifest = write_reads_manifest(tmp_path / 'reads_manifest.tsv', rows)
    cfg = {'reads_manifest': manifest, 'r1_dir': str(working),
           'routing': {'assembly': {'pool': 'pool'}},
           'annotation_dir': str(tmp_path / 'initial_annotations'),
           'output_dir': str(tmp_path / 'reports')}
    run = {'run_name': 'linked', 'type': 'assembly', 'threads': 1,
           'extra': '--assembler identity --gene-caller identity --binner identity '
                    '--binner-qc identity --binner-combine identity --mag-taxonomy identity '
                    '--aligner identity --mag-quantifier identity'}
    groups = annotation_pool_rows(cfg, run)
    assert len(groups) == 1
    run_pooled_annotation(run, cfg, groups, tmp_path/'reports/linked.routed.ingested', tmp_path/'linked.log')
    finalize_annotations(cfg['annotation_dir'])
    cat = pd.read_csv(Path(cfg['annotation_dir'])/'combined_annotation_table.csv')
    assert len(cat) == cat.seq.nunique() == (4 if with_ont else 2)
    assert set(cat['sample']) == {'s1', 's2'}
    builds = list((tmp_path/'reports/pools').glob('*/*/*/contigs.fa'))
    assert len(builds) == 1
    assert builds[0].read_text().splitlines()[1] == 'ACGTACGT'
    mappings = list(builds[0].parent.glob('mapping/*/reads_to_mag.bam'))
    assert len(mappings) == (4 if with_ont else 2)
    for mapping in mappings:
        sample = mapping.parent.name.split('__')[0]
        assert all(line.startswith(sample+'__') for line in mapping.read_text().splitlines() if not line.startswith('@'))
