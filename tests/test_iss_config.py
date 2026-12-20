import os
import pytest
import argparse
from pathlib import Path
from src.samovar.iss_config import ISSTestConfig, setup_iss_test
import yaml


@pytest.mark.parametrize("names", [("0", "1"), ("1", "2"), ("patient_A", "batch-02")])
def test_abundance_sample_names_and_count_are_preserved(tmp_path, names):
    from samovar.iss_config import parse_args
    import pandas as pd
    table = tmp_path / "profile.csv"
    pd.DataFrame({"taxid": [562], **{"N_" + name: [1] for name in names}}).to_csv(table, index=False)
    args = parse_args(["--genome_dir", str(tmp_path), "--output_dir", str(tmp_path / "run"), "--abundance", str(table)])
    config = ISSTestConfig.from_args(args)
    assert config.n_samples == 2
    saved = yaml.safe_load(Path(config.generate_config(config.output_dir)).read_text())
    assert saved["sample_names"] == list(names) and saved["n_samples"] == 2
    args.n_samples = 3
    with pytest.raises(ValueError, match="differs"):
        ISSTestConfig.from_args(args)


@pytest.mark.parametrize("header", ["taxid,N_,N_ok", "taxid,N_a/b,N_ok", "taxid,N_a b,N_ok", "taxid,N_a,N_a"])
def test_abundance_rejects_ambiguous_or_unsafe_names_before_generation(tmp_path, header):
    from samovar.abundance import generation_sample_names
    table = tmp_path / "profile.csv"
    table.write_text(header + "\n562,1,1\n")
    with pytest.raises(ValueError, match="Invalid|Duplicate"):
        generation_sample_names(table)

def test_iss_config_from_args(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    
    args = argparse.Namespace(
        genome_dir="/path/to/genomes",
        output_dir=test_output_dir,
        host_genome="/path/to/host.fna",
        n_samples=5,
        total_reads=1000,
        host_fraction="0.1",
        seed=123,
        model="novaseq"
    )
    
    config = ISSTestConfig.from_args(args)
    assert config.genome_dir == str(Path("/path/to/genomes").resolve())
    assert config.output_dir == str(Path(test_output_dir).resolve())
    assert config.host_genome == str(Path("/path/to/host.fna").resolve())
    assert config.n_samples == 5
    assert config.total_reads == 1000
    assert config.host_fraction == "0.1"
    assert config.seed == 123
    assert config.model == "novaseq"

def test_iss_config_defaults(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    
    args = argparse.Namespace(
        genome_dir="/path/to/genomes",
        output_dir=test_output_dir,
        host_genome="/path/to/host.fna",
        n_samples=None,
        total_reads=None,
        host_fraction=None,
        seed=None,
        model=None
    )
    
    config = ISSTestConfig.from_args(args)
    assert config.genome_dir == str(Path("/path/to/genomes").resolve())
    assert config.output_dir == str(Path(test_output_dir).resolve())
    assert config.host_genome == str(Path("/path/to/host.fna").resolve())
    assert config.n_samples == 10  # default
    assert config.total_reads == 2000  # default
    assert config.host_fraction == "RANDOM"  # default
    assert config.seed == 42  # default
    assert config.model == "hiseq"  # default


def test_accessions_lock_selected_shared_paths_without_run_view(tmp_path, monkeypatch):
    from samovar.iss_config import _materialize_generate_accessions

    shared = tmp_path / "shared" / "processed"
    shared.mkdir(parents=True)
    first = shared / "GCF_000819615.1.fa.gz"
    second = shared / "GCF_000840245.1.fa.gz"
    first.write_text("first")
    second.write_text("second")
    monkeypatch.setenv("SAMOVAR_PROCESSED_GENOMES", str(shared))
    monkeypatch.setattr(
        "samovar.genome_fetcher.materialize_accessions",
        lambda *args, **kwargs: [str(first.resolve()), str(second.resolve())],
    )
    args = argparse.Namespace(
        accessions=["GCF_000819615.1", "GCF_000840245.1"],
        reindex=1,
        raw_genomes=0,
        output_dir=str(tmp_path / "run"),
        genomes=None,
        max_genome_mb=100,
        genome_skip_list=None,
    )
    _materialize_generate_accessions(args)
    assert args.genome_dir == str(shared)
    assert args.genomes == [str(first.resolve()), str(second.resolve())]
    assert not (tmp_path / "run" / ".genomes").exists()


def test_generate_config(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    
    config = ISSTestConfig(
        genome_dir="/path/to/genomes",
        output_dir=test_output_dir,
        host_genome="/path/to/host.fna",
        n_samples=5,
        total_reads=1000,
        host_fraction="0.1",
        seed=123,
        model="novaseq"
    )
    
    config_path = config.generate_config(test_output_dir)
    assert os.path.exists(config_path)
    
    with open(config_path, 'r') as f:
        config_content = yaml.safe_load(f)
        assert config_content['genome_dir'] == "/path/to/genomes"
        assert config_content['output_dir'] == str((Path(test_output_dir) / 'initial').resolve())
        assert config_content['host_genome'] == "/path/to/host.fna"
        assert config_content['n_samples'] == 5
        assert config_content['total_reads'] == 1000
        assert config_content['host_fraction'] == "0.1"
        assert config_content['seed'] == 123
        assert config_content['model'] == "novaseq"
        assert config_content['genomes'] == []
        assert config_content['max_genomes'] == 100.0

def test_generate_pipeline(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    
    config = ISSTestConfig(
        genome_dir="/path/to/genomes",
        output_dir=test_output_dir,
        host_genome="/path/to/host.fna"
    )
    
    pipeline_path = config.generate_pipeline(test_output_dir)
    assert os.path.exists(pipeline_path)
    
    with open(pipeline_path, 'r') as f:
        pipeline_content = f.read()
        assert "set -e" in pipeline_content
        assert "_runtime-env" in pipeline_content
        assert f"out_dir=\"{Path(test_output_dir).resolve()}\"" in pipeline_content
        assert '"$SNAKEMAKE" -s ' in pipeline_content
        assert '--directory "$out_dir"' in pipeline_content
        assert "workflow/iss_test/Snakefile" in pipeline_content
        assert "samovar/env" in pipeline_content
        assert "_runtime-env" in pipeline_content

def test_setup_iss_test(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    
    args = argparse.Namespace(
        genome_dir="/path/to/genomes",
        output_dir=test_output_dir,
        host_genome="/path/to/host.fna",
        n_samples=5,
        total_reads=1000,
        host_fraction="0.1",
        seed=123,
        model="novaseq"
    )
    
    result = setup_iss_test(args)
    assert 'config' in result
    assert 'pipeline' in result
    
    config_path = result['config']
    pipeline_path = result['pipeline']
    
    assert os.path.exists(config_path)
    assert os.path.exists(pipeline_path)
    
    # Verify config content
    with open(config_path, 'r') as f:
        config_content = yaml.safe_load(f)
        assert config_content['genome_dir'] == "/path/to/genomes"
        assert config_content['output_dir'] == str((Path(test_output_dir) / 'initial').resolve())
        assert config_content['host_genome'] == "/path/to/host.fna"
        assert config_content['n_samples'] == 5
        assert config_content['total_reads'] == 1000
        assert config_content['host_fraction'] == "0.1"
        assert config_content['seed'] == 123
        assert config_content['model'] == "novaseq"
    
    # Verify pipeline content
    with open(pipeline_path, 'r') as f:
        pipeline_content = f.read()
        assert "set -e" in pipeline_content
        assert "_runtime-env" in pipeline_content
        assert f"out_dir=\"{Path(test_output_dir).resolve()}\"" in pipeline_content
        assert '"$SNAKEMAKE" -s ' in pipeline_content
        assert '--directory "$out_dir"' in pipeline_content
        assert "workflow/iss_test/Snakefile" in pipeline_content


def test_parse_args_directory_alias():
    from samovar.iss_config import parse_args

    args = parse_args(["--directory", "out", "--genome_dir", "g"])
    assert args.output_dir == "out"


def test_parse_args_reindex_and_raw_genomes():
    from samovar.iss_config import parse_args

    args = parse_args(
        [
            "--output_dir",
            "out",
            "--accessions",
            "GCF_000819615.1",
            "GCF_000840245.1",
            "--reindex",
            "1",
            "--raw-genomes",
            "0",
        ]
    )
    assert args.accessions == ["GCF_000819615.1", "GCF_000840245.1"]
    assert args.reindex == 1
    assert args.raw_genomes == 0


def test_parse_args_reindex_defaults_to_database():
    from samovar.iss_config import parse_args

    args = parse_args(["--output_dir", "out"])
    assert args.reindex == 1


def test_parse_args_genome_skip_and_max_mb():
    from samovar.iss_config import parse_args

    args = parse_args(
        [
            "--output_dir",
            "out",
            "--genome_dir",
            "genomes",
            "--max-genome-mb",
            "inf",
            "--genome-skip-list",
            "9606,562",
        ]
    )
    assert args.max_genome_mb == float("inf")
    assert args.genome_skip_list == "9606,562"


def test_iss_config_writes_skip_list(tmp_path):
    from samovar.iss_config import ISSTestConfig

    cfg = ISSTestConfig(
        genome_dir="/path/to/genomes",
        output_dir=str(tmp_path),
        host_genome="",
        max_genome_mb=12.5,
        genome_skip_list="9606",
    )
    path = cfg.generate_config(str(tmp_path))
    data = yaml.safe_load(Path(path).read_text())
    assert data["max_genome_mb"] == 12.5
    assert data["genome_skip_list"] == "9606"


def test_iss_config_max_genomes_cli(tmp_path):
    from samovar.iss_config import parse_args

    args = parse_args(
        [
            "--output_dir",
            str(tmp_path),
            "--genome_dir",
            str(tmp_path),
            "--max-genomes",
            "2",
        ]
    )
    assert args.max_genomes == 2.0
    cfg = ISSTestConfig.from_args(args)
    assert cfg.max_genomes == 2.0
    data = yaml.safe_load(Path(cfg.generate_config(str(tmp_path))).read_text())
    assert data["max_genomes"] == 2.0
    inf_args = parse_args(
        ["--output_dir", str(tmp_path), "--max-genomes", "inf"]
    )
    assert inf_args.max_genomes == float("inf")


def test_parse_args_threads_maps_to_iss_cpus():
    from samovar.iss_config import parse_args

    args = parse_args(
        [
            "--output_dir",
            "out",
            "--threads",
            "8",
        ]
    )
    assert args.cores == 8
    assert "- - c" not in (args.extra_flags or "")

@pytest.mark.parametrize("field", ["reads_generator", "metagenome_generator"])
def test_generate_preflight_runs_before_custom_tool_validation(tmp_path, monkeypatch, field):
    from samovar.iss_config import parse_args
    import samovar.prepare_import as preflight
    import samovar.reads_generators as reads
    import samovar.metagenome_generators as meta

    args = parse_args(["--output_dir", str(tmp_path / "out"),
                       "--genome_dir", str(tmp_path), "--" + field, "custom_new"])
    calls = []
    monkeypatch.setattr(preflight, "offer_prepare_imports", lambda ns: calls.append(("offer", getattr(ns, field))))

    def validate(name):
        calls.append(("validate", name))
        raise ValueError("stop after preflight")

    module = reads if field == "reads_generator" else meta
    monkeypatch.setattr(module, "require_known_" + field, validate)
    with pytest.raises(ValueError, match="stop after preflight"):
        setup_iss_test(args)
    assert calls == [("offer", "custom_new"), ("validate", "custom_new")]


def test_generate_autoimport_flag():
    from samovar.iss_config import parse_args

    assert parse_args(["--output_dir", "out", "--autoimport", "0"]).autoimport == 0
    assert parse_args(["--output_dir", "out", "--autoimport", "1"]).autoimport == 1


def _abundance_args(tmp_path, *extra):
    from samovar.iss_config import parse_args

    table = tmp_path / "abundance.csv"
    table.write_text("taxid,N_A\n562,10\n", encoding="utf-8")
    genomes = tmp_path / "genomes"
    genomes.mkdir(exist_ok=True)
    return parse_args([
        "--output_dir", str(tmp_path / "run"),
        "--genome_dir", str(genomes),
        "-i", str(table),
        *extra,
    ])


def test_generate_from_table_keeps_the_iss_snakefile(tmp_path):
    result = setup_iss_test(_abundance_args(tmp_path))
    script = Path(result["pipeline"]).read_text(encoding="utf-8")
    data = yaml.safe_load(Path(result["config"]).read_text(encoding="utf-8"))
    assert "workflow/iss_test/Snakefile" in script
    assert "run_generate_from_yaml" not in script
    assert data["abundance_table"].endswith("abundance.csv")
    assert data["reads_generator"] == "iss"
    assert "table_reads_generator" not in data


def test_generate_from_table_uses_the_reads_contract(tmp_path):
    result = setup_iss_test(_abundance_args(tmp_path, "--reads-generator", "art"))
    script = Path(result["pipeline"]).read_text(encoding="utf-8")
    data = yaml.safe_load(Path(result["config"]).read_text(encoding="utf-8"))
    assert "run_generate_from_yaml" in script
    assert "iss_test/Snakefile" not in script
    assert data["reads_generator"] == "art"
    assert data["abundance_table"].endswith("abundance.csv")


def test_table_reads_generator_is_recorded_and_requires_the_table(tmp_path):
    result = setup_iss_test(_abundance_args(tmp_path, "--table-reads-generator", "direct"))
    script = Path(result["pipeline"]).read_text(encoding="utf-8")
    data = yaml.safe_load(Path(result["config"]).read_text(encoding="utf-8"))
    assert data["table_reads_generator"] == "direct"
    assert "apply_table_regenerator" in script
    assert "workflow/iss_test/Snakefile" in script
    from samovar.iss_config import parse_args

    bare = parse_args([
        "--output_dir", str(tmp_path / "out"),
        "--genome_dir", str(tmp_path / "genomes"),
        "--table-reads-generator", "bootstrap",
    ])
    with pytest.raises(SystemExit, match="requires -i"):
        setup_iss_test(bare)


def _named_generate_args(tmp_path, **extra):
    genomes = tmp_path / "genomes"
    genomes.mkdir(exist_ok=True)
    fasta = genomes / "562.fna"
    if not fasta.exists():
        fasta.write_text(">562\nACGT\n", encoding="utf-8")
    fields = dict(
        genome_dir=str(genomes),
        output_dir=str(tmp_path / "run"),
        host_genome="",
        n_samples=1,
        total_reads=20,
        host_fraction="0",
        seed=7,
        model="hiseq",
        autoimport=0,
        reads_generator="iss",
        generation="illumina",
    )
    fields.update(extra)
    return argparse.Namespace(**fields)


def test_named_generate_adds_resumes_and_refuses_a_conflict(tmp_path, monkeypatch):
    from samovar.config import generation_complete, write_generated_reads_manifest
    from samovar.exec_control import generate_pending

    def fastq(path, text):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    args = _named_generate_args(tmp_path)
    setup_iss_test(args)
    root = Path(args.output_dir)
    illumina = root / "generations" / "illumina"
    r1 = illumina / "1_full_R1.fastq"
    r2 = illumina / "1_full_R2.fastq"
    fastq(r1, "@illumina\nAC\n+\nII\n")
    truth = illumina / "truth.tsv"
    truth.write_text("562\t1\n", encoding="utf-8")
    checkpoint = root / ".log" / "checkpoints" / "setup_reads.done"
    checkpoint.parent.mkdir(parents=True)
    checkpoint.write_text("kept\n", encoding="utf-8")
    assert write_generated_reads_manifest(str(root), args) is None
    assert not (root / "reads_manifest.tsv").exists()
    kept = r1.read_bytes()
    setup_iss_test(args)
    assert r1.read_bytes() == kept
    assert truth.read_bytes() == b"562\t1\n"
    assert checkpoint.read_bytes() == b"kept\n"

    fastq(r2, "@illumina\nTG\n+\nII\n")
    write_generated_reads_manifest(str(root), args)
    manifest = (root / "reads_manifest.tsv").read_text(encoding="utf-8")
    script = (root / ".generate" / "generate.sh").read_text(encoding="utf-8")
    assert "illumina" in manifest
    assert generation_complete(root, "illumina")
    staged = root / "initial" / "1__illumina_R1.fastq"
    assert staged.read_bytes() == r1.read_bytes()
    assert (root / "initial" / "1__illumina_R2.fastq").read_bytes() == r2.read_bytes()
    staged_mtime = staged.stat().st_mtime_ns

    def _boom(_args):
        raise AssertionError("resume downloaded again")

    monkeypatch.setattr("samovar.iss_config._materialize_generate_accessions", _boom)
    setup_iss_test(args)
    assert (root / ".generate" / "generate.sh").read_text(encoding="utf-8") == script
    monkeypatch.undo()

    with pytest.raises(SystemExit, match="refusing to overwrite"):
        setup_iss_test(_named_generate_args(tmp_path, seed=8))
    assert r1.read_bytes() == kept
    assert r2.read_bytes() == b"@illumina\nTG\n+\nII\n"
    assert truth.read_bytes() == b"562\t1\n"
    assert checkpoint.read_bytes() == b"kept\n"
    assert (root / "reads_manifest.tsv").read_text(encoding="utf-8") == manifest

    ont_args = _named_generate_args(tmp_path, generation="ont", reads_generator="ont", model="nanosim")
    setup_iss_test(ont_args)
    assert r1.read_bytes() == kept
    assert truth.read_bytes() == b"562\t1\n"
    assert checkpoint.read_bytes() == b"kept\n"
    assert (root / "reads_manifest.tsv").read_text(encoding="utf-8") == manifest
    ont_r1 = root / "generations" / "ont" / "1_full_R1.fastq"
    fastq(ont_r1, "@ont\nGGG\n+\nIII\n")
    write_generated_reads_manifest(str(root), ont_args)
    text = (root / "reads_manifest.tsv").read_text(encoding="utf-8")
    assert "illumina" in text and "\tont\t" in text
    assert staged.stat().st_mtime_ns == staged_mtime
    assert staged.read_bytes() == kept
    assert (root / "initial" / "1__ont.fastq").read_bytes() == ont_r1.read_bytes()
    assert not checkpoint.exists()
    assert (root / ".log" / "reads_manifest.tsv").read_text() == text
    assert generate_pending(root) is False
    ont_r1.unlink()
    assert generate_pending(root) is True
    dispatcher = (root / ".generate" / "generate.sh").read_text(encoding="utf-8")
    assert "generation illumina is complete" in dispatcher
    assert "illumina.sh" in dispatcher and "ont.sh" in dispatcher


def test_named_generation_preserves_normalized_single_end_on_restage(tmp_path):
    from samovar.config import load_reads_manifest, write_generated_reads_manifest
    from samovar.seqio import normalize_single_end_read_ids, stage_manifest_rows

    args = _named_generate_args(tmp_path, generation='ont', reads_generator='ont', model='nanosim')
    setup_iss_test(args)
    root = Path(args.output_dir)
    src = root / 'generations/ont/1_full_R1.fastq'
    src.parent.mkdir(parents=True, exist_ok=True)
    src.write_text('@a/1\nAC\n+\nII\n')
    manifest = write_generated_reads_manifest(str(root), args)
    work = root / 'initial'
    copy, = normalize_single_end_read_ids(work)
    assert copy.read_text() == '@a\nAC\n+\nII\n'
    mtime = copy.stat().st_mtime_ns
    rows = load_reads_manifest(manifest)
    assert stage_manifest_rows(rows, work) == [copy]
    assert copy.stat().st_mtime_ns == mtime
    assert src.read_text().startswith('@a/1\n')
    copy.write_text('@a\nTT\n+\nII\n')
    with pytest.raises(ValueError, match='refusing to replace'):
        stage_manifest_rows(rows, work)


def test_named_generation_leaves_explicit_manifest_in_use(tmp_path):
    from samovar.config import record_reads_manifest, write_generated_reads_manifest

    args = _named_generate_args(tmp_path)
    setup_iss_test(args)
    root = Path(args.output_dir)
    log = root / '.log'
    external = tmp_path / 'chosen.tsv'
    external.write_text('selected input\n')
    record_reads_manifest(str(root), str(external), [])
    config = log / 'configs/config_init.yaml'
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(yaml.safe_dump({'reads_manifest': str(external)}))
    checkpoint = log / 'checkpoints/setup_reads.done'
    checkpoint.parent.mkdir(parents=True, exist_ok=True)
    checkpoint.touch()
    for mate in ('R1', 'R2'):
        source = root / f'generations/illumina/1_full_{mate}.fastq'
        source.parent.mkdir(parents=True, exist_ok=True)
        source.write_text('@a\nAC\n+\nII\n')
    assert write_generated_reads_manifest(str(root), args)
    assert checkpoint.exists()
    assert (log / 'reads_manifest.tsv').read_bytes() == external.read_bytes()
    assert not list((root / 'initial').glob('*.fastq'))


def test_named_generation_refreshes_derived_pool_on_append(tmp_path, monkeypatch):
    from samovar.config import load_reads_manifest, write_generated_reads_manifest

    args = _named_generate_args(tmp_path, generation='A')
    setup_iss_test(args)
    root = Path(args.output_dir)
    log = root / '.log'
    derived = log / 'inputs' / 'pooled_reads_manifest.tsv'
    config = log / 'configs' / 'config_init.yaml'
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(yaml.safe_dump({'reads_manifest': str(derived), 'pool_groups': {'p': ['1']},
                                      'pool_source_manifest': str(root / 'reads_manifest.tsv')}))
    checkpoint = log / 'checkpoints' / 'setup_reads.done'
    for name in ('A', 'B'):
        if name == 'B':
            args = _named_generate_args(tmp_path, generation=name)
            setup_iss_test(args)
            checkpoint.parent.mkdir(parents=True, exist_ok=True)
            checkpoint.touch()
        for mate in ('R1', 'R2'):
            src = root / 'generations' / name / f'1_full_{mate}.fastq'
            src.parent.mkdir(parents=True, exist_ok=True)
            src.write_text(f'@{name}\nAC\n+\nII\n')
        if name == 'A':
            write_generated_reads_manifest(str(root), args)
        else:
            from samovar.config import recover_named_manifests

            def interrupt(*args):
                raise OSError('interrupted')

            with monkeypatch.context() as m:
                m.setattr('samovar.seqio.stage_pool_groups', interrupt)
                with pytest.raises(OSError, match='interrupted'):
                    write_generated_reads_manifest(str(root), args)
            assert checkpoint.exists()
            assert {r['library_id'] for r in load_reads_manifest(str(root / 'reads_manifest.tsv'))} == {'A'}
            recover_named_manifests(str(root))
    assert not checkpoint.exists()
    assert {(r['library_id'], r['pool']) for r in load_reads_manifest(str(derived))} == {('A', 'p'), ('B', 'p')}
    assert (log / 'reads_manifest.tsv').read_bytes() == derived.read_bytes()


def test_old_pool_requires_prepare_before_new_generation(tmp_path):
    from samovar.config import admit_generation

    config = tmp_path / '.log/configs/config_init.yaml'
    config.parent.mkdir(parents=True)
    config.write_text(yaml.safe_dump({'pool_groups': {'p': ['1']}, 'reads_manifest': 'derived.tsv'}))
    with pytest.raises(ValueError, match='samovar prepare'):
        admit_generation(tmp_path, {'name': 'B'})
