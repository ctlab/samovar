import os
import shlex
import subprocess
import sys
import pytest
import argparse
from pathlib import Path
from src.samovar.config import PipelineConfig, setup_pipeline, AnnotatorConfig
import yaml

def test_pipeline_config_from_args_file(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    config_path = Path(test_output_dir) / "test_config.yaml"
    config_content = """
    input_dir: /path/to/input
    output_dir: /path/to/output
    read_length: 100
    coverage: 20
    email: test@example.com
    multiqc:
      sections: [composition, alpha]
      stages: [initial]
    resampling:
      tool: builtin
      columns: [taxID_kraken2, feat_kmer_cluster]
      groups:
        - name: all
          samples: [sample]
          dataset: regenerated
          size: 10
          mode: separate
    annotators:
      - run_name: k2-test
        type: kraken2
        cmd: /path/to/kraken2
        db_path: /path/to/kraken_db
        extra: --minK 2 --maxK 10
      - run_name: kaiju-test
        type: kaiju
        cmd: /path/to/kaiju
        db_path: /path/to/kaiju
    """
    with open(config_path, 'w') as f:
        f.write(config_content)
    args = argparse.Namespace(
        input_config=str(config_path),
        input_dir=None,
        output_dir=test_output_dir,
        kraken2=None,
        kaiju=None
    )
    config = PipelineConfig.from_args(args)
    assert config.multiqc["sections"] == ["composition", "alpha"]
    assert config.multiqc["stages"] == ["initial"]
    assert config.input_dir == str(Path("/path/to/input").resolve())
    assert config.output_dir == str(Path(test_output_dir).resolve())
    assert config.read_length == 100
    assert config.coverage == 20
    assert config.email == "test@example.com"
    assert config.resampling["columns"] == ["taxID_kraken2", "feat_kmer_cluster"]
    assert config.resampling["groups"][0]["size"] == 10
    assert len(config.annotators) == 2
    k2 = next(a for a in config.annotators if a.type == "kraken2")
    assert k2.run_name == "k2-test"
    assert k2.cmd == "/path/to/kraken2"
    assert k2.db_path == "/path/to/kraken_db"
    assert k2.extra == "--minK 2 --maxK 10"
    kaiju = next(a for a in config.annotators if a.type == "kaiju")
    assert kaiju.run_name == "kaiju-test"
    assert kaiju.cmd == "/path/to/kaiju"
    assert kaiju.db_path == "/path/to/kaiju"

def test_pipeline_config_uses_yaml_output_dir_when_cli_unset(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    config_path = Path(test_output_dir) / "test_config.yaml"
    config_path.write_text(
        """
input_dir: /path/to/input
output_dir: /from/yaml/out
annotators: []
"""
    )
    args = argparse.Namespace(
        input_config=str(config_path),
        input_dir=None,
        output_dir=None,
        kraken2=None,
        kaiju=None,
    )
    config = PipelineConfig.from_args(args)
    assert config.output_dir == str(Path("/from/yaml/out").resolve())


def test_pipeline_config_default_output_dir():
    args = argparse.Namespace(
        input_config=None,
        input_dir="/path/to/input",
        output_dir=None,
        kraken2=None,
        kaiju=None,
    )
    config = PipelineConfig.from_args(args)
    assert config.output_dir == str((Path.cwd() / "samovar_out").resolve())

def test_pipeline_config_from_args_cli(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    args = argparse.Namespace(
        input_config=None,
        input_dir="/path/to/input",
        output_dir=test_output_dir,
        kraken2=[["/path/to/kraken2 /path/to/kraken_db --minK 2 --maxK 10"]],
        kaiju=[["/path/to/kaiju /path/to/kaiju"]]
    )
    config = PipelineConfig.from_args(args)
    assert config.input_dir == str(Path("/path/to/input").resolve())
    assert config.output_dir == str(Path(test_output_dir).resolve())
    assert len(config.annotators) == 2
    k2 = next(a for a in config.annotators if a.type == "kraken2")
    assert k2.run_name == "kraken2"
    assert k2.cmd == "/path/to/kraken2"
    assert k2.db_path == "/path/to/kraken_db"
    assert k2.extra == "--minK 2 --maxK 10"
    kaiju = next(a for a in config.annotators if a.type == "kaiju")
    assert kaiju.run_name == "kaiju"
    assert kaiju.cmd == "/path/to/kaiju"
    assert kaiju.db_path == "/path/to/kaiju"

def test_prepare_rejects_colliding_sample_names(tmp_path, monkeypatch):
    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    reads = tmp_path / "reads"
    reads.mkdir()
    (reads / "sample_R1.fastq").write_text("@a\nA\n+\nI\n")
    (reads / "sample_1.fq").write_text("@b\nT\n+\nI\n")
    with pytest.raises(ValueError, match="Multiple R1 FASTQ files"):
        PipelineConfig.from_args(argparse.Namespace(
            input_config=None, input_dir=str(reads), output_dir=str(tmp_path / "out"),
        ))
    assert not (tmp_path / "out").exists()


def test_prepare_rejects_collision_with_existing_run(tmp_path, monkeypatch):
    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    first, second, out = (tmp_path / name for name in ("first", "second", "out"))
    first.mkdir()
    second.mkdir()
    (first / "sample_R1.fastq").write_text("@a\nA\n+\nI\n")
    (second / "sample_R1.fastq").write_text("@b\nT\n+\nI\n")
    (out / "initial").mkdir(parents=True)
    (out / "initial" / "sample_R1.fastq").symlink_to(first / "sample_R1.fastq")
    with pytest.raises(ValueError, match="Sample name collision"):
        PipelineConfig.from_args(argparse.Namespace(
            input_config=None, input_dir=str(second), output_dir=str(out),
        ))
    assert not (out / ".log").exists()


def test_generate_configs_preserves_existing_merge_manifest(tmp_path):
    configs = tmp_path / '.log' / 'configs'
    configs.mkdir(parents=True)
    merged = tmp_path / '.log' / 'inputs' / 'initial_merged_manifest.tsv'
    merged.parent.mkdir(parents=True)
    merged.write_text('manifest\n')
    (configs / 'config_init.yaml').write_text(yaml.safe_dump({'reads_manifest': str(merged)}))
    generator = tmp_path / '.generate'
    generator.mkdir()
    (generator / 'generate.sh').touch()
    config = PipelineConfig(input_dir='', output_dir=str(tmp_path))
    result = yaml.safe_load(Path(config.generate_configs(str(tmp_path))['init_annotator']).read_text())
    assert result['reads_manifest'] == str(merged)
    assert result['manifest_annotations'] is True


@pytest.mark.parametrize('inherited', [False, True])
def test_branch_preserves_inherited_manifest_annotation_mode(tmp_path, inherited):
    from samovar.branch import write_branch_meta

    configs = tmp_path / '.log' / 'configs'
    configs.mkdir(parents=True)
    (configs / 'config_init.yaml').write_text(yaml.safe_dump({'manifest_annotations': inherited}))
    annotations = tmp_path / 'initial_annotations'
    annotations.mkdir()
    (annotations / 'combined_annotation_table.csv').write_text('sample,seq\nA,r1\n')
    write_branch_meta(tmp_path, {'startpoint': 'reprofile'})
    config = PipelineConfig(input_dir='', output_dir=str(tmp_path), reads_manifest=str(tmp_path / 'reads_manifest.tsv'))
    path = config.generate_configs(str(tmp_path))['init_annotator']
    assert yaml.safe_load(Path(path).read_text())['manifest_annotations'] is inherited


def test_generate_configs(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    config = PipelineConfig(
        input_dir="/path/to/input",
        output_dir=test_output_dir,
        annotators=[
            AnnotatorConfig(
                run_name="k2-test",
                type="kraken2",
                cmd="/path/to/kraken2",
                db_path="/path/to/kraken_db",
                extra="--minK 2 --maxK 10"
            ),
            AnnotatorConfig(
                run_name="kaiju-test",
                type="kaiju",
                cmd="/path/to/kaiju",
                db_path="/path/to/kaiju",
                db_name="kaiju_db.fmi"
            )
        ]
    )
    configs = config.generate_configs(test_output_dir)
    configs_dir = Path(test_output_dir) / '.log' / 'configs'
    assert configs_dir.exists()
    assert configs_dir.is_dir()
    assert os.path.exists(configs['init_annotator'])
    assert os.path.exists(configs['annotation2iss'])
    assert os.path.exists(configs['reannotate'])
    assert os.path.exists(configs['scoring'])
    with open(configs['init_annotator'], 'r') as f:
        init_config = yaml.safe_load(f)
        assert init_config['r1_dir'] == str((Path(test_output_dir) / 'initial_trimmed').resolve())
        assert init_config['r2_dir'] == str((Path(test_output_dir) / 'initial_trimmed').resolve())
        assert init_config['output_dir'] == str((Path(test_output_dir) / 'initial_reports').resolve())
        assert len(init_config['run_config']) == 2
        k2_config = next(c for c in init_config['run_config'] if c['type'] == 'kraken2')
        assert k2_config['cmd'] == "/path/to/kraken2"
        kaiju_config = next(c for c in init_config['run_config'] if c['type'] == 'kaiju')
        assert kaiju_config['cmd'] == "/path/to/kaiju"
    with open(configs['annotation2iss'], 'r') as f:
        iss_config = yaml.safe_load(f)
        assert iss_config['gzip_genomes'] is True
        assert iss_config['gzip_reads'] is False
        assert iss_config['N_reads'] == 1000000
        assert iss_config['max_genomes'] == 100
        assert iss_config['max_genome_mb'] == 100
        assert iss_config['genome_skip_list'] == []


def test_pipeline_config_n_reads_cli_overrides_default(tmp_path):
    test_output_dir = str(tmp_path / "run")
    args = argparse.Namespace(
        input_config=None,
        input_dir="/path/to/input",
        output_dir=test_output_dir,
        kraken2=None,
        kaiju=None,
        N_reads=20000,
        max_genomes=20,
    )
    config = PipelineConfig.from_args(args)
    assert config.regeneration_n_reads == 20000
    assert config.max_genomes == 20
    configs = config.generate_configs(test_output_dir)
    with open(configs["annotation2iss"], "r") as f:
        iss_config = yaml.safe_load(f)
    assert iss_config["N_reads"] == 20000
    assert iss_config["max_genomes"] == 20


def test_pipeline_config_max_genomes_default(tmp_path, monkeypatch):
    monkeypatch.delenv("SAMOVAR_MAX_GENOMES", raising=False)
    args = argparse.Namespace(
        input_config=None,
        input_dir="/path/to/input",
        output_dir=str(tmp_path),
        kraken2=None,
        kaiju=None,
    )
    config = PipelineConfig.from_args(args)
    assert config.max_genomes == 100
    configs = config.generate_configs(str(tmp_path))
    with open(configs["annotation2iss"], "r") as f:
        iss_config = yaml.safe_load(f)
    assert iss_config["max_genomes"] == 100


def test_pipeline_config_genome_skip_and_max_mb_cli(tmp_path):
    args = argparse.Namespace(
        input_config=None,
        input_dir="/path/to/input",
        output_dir=str(tmp_path),
        kraken2=None,
        kaiju=None,
        max_genome_mb=50,
        genome_skip_list="9606,562",
    )
    config = PipelineConfig.from_args(args)
    assert config.max_genome_mb == 50
    assert "9606" in config.genome_skip_list
    assert "562" in config.genome_skip_list
    configs = config.generate_configs(str(tmp_path))
    with open(configs["annotation2iss"], "r") as f:
        iss_config = yaml.safe_load(f)
    assert iss_config["max_genome_mb"] == 50
    assert "9606" in iss_config["genome_skip_list"]


def test_generate_pipeline(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    config = PipelineConfig(
        input_dir="/path/to/input",
        output_dir=test_output_dir,
        annotators=[
            AnnotatorConfig(
                run_name="k2-test",
                type="kraken2",
                cmd="/path/to/kraken2",
                db_path="/path/to/kraken_db",
                extra="--minK 2 --maxK 10"
            ),
            AnnotatorConfig(
                run_name="kaiju-test",
                type="kaiju",
                cmd="/path/to/kaiju",
                db_path="/path/to/kaiju",
                db_name="kaiju_db.fmi"
            )
        ]
    )
    
    # Test pipeline generation
    pipeline_path = config.generate_pipeline(test_output_dir)
    assert os.path.exists(pipeline_path)
    
    # Read and verify pipeline content
    with open(pipeline_path, 'r') as f:
        pipeline_content = f.read()
        
        # Check basic structure
        assert "set -e" in pipeline_content
        assert "_runtime-env" in pipeline_content
        assert "samovar\" score annotators" in pipeline_content or "samovar score annotators" in pipeline_content
        assert "score profiles --pipeline-stage" in pipeline_content
        assert "score annotators --pipeline-stage" in pipeline_content
        assert "workflow/compare_annotations.py" not in pipeline_content
        assert "workflow/compare_annotations.R" not in pipeline_content
        assert "export R_PATH=" not in pipeline_content
        
        # Check config file paths
        assert f"out_dir=\"{Path(test_output_dir).resolve()}\"" in pipeline_content
        assert "_runtime-env" in pipeline_content
        assert 'exec_control skip "$out_dir"' in pipeline_content
        assert "visualization failed; continuing" not in pipeline_content
        assert "XDG_CONFIG_HOME" in pipeline_content
        assert "samovar/env" in pipeline_content
        assert "_runtime-env" in pipeline_content
        assert 'export PATH="$_SAMOVAR_CALLER_PATH"' in pipeline_content
        
        # Check snakemake commands
        assert '"$SNAKEMAKE" -s ' in pipeline_content
        assert '--directory "$out_dir"' in pipeline_content
        assert "workflow/annotators/Snakefile" in pipeline_content
        assert "workflow/abundance2iss/Snakefile" in pipeline_content
        
        # Check Python and R commands
        assert "workflow/combine_annotation_tables.py" in pipeline_content
        assert "samovar.combine_tables finalize" in pipeline_content
        init_yaml = Path(test_output_dir) / ".log" / "configs" / "config_init.yaml"
        assert "incremental_annotations: true" in init_yaml.read_text(encoding="utf-8")
        assert "score annotators" in pipeline_content
        assert "score profiles" in pipeline_content
        for stage in ("regenerated", "reprofiled"):
            marker = f'"$out_dir/{stage}_annotations_plots" \\\n'
            assert marker in pipeline_content
            follow = pipeline_content.split(marker, 1)[1].lstrip()
            assert follow.startswith('--show-top')
            assert f'--csv "$out_dir/{stage}_annotations/combined_annotation_table.csv"' not in pipeline_content
        assert "workflow/ML.py" in pipeline_content
        assert "--seed 42" in pipeline_content
        assert "samovar.seqio" in pipeline_content
        assert "link_or_copy_reads" in pipeline_content
        assert "normalize_single_end_read_ids" in pipeline_content
        assert "validate_fastq_directory" in pipeline_content
        assert "cp data/test_genomes" not in pipeline_content
        assert "samovar.genome_cache seed" in pipeline_content
        assert 'mkdir -p "$out_dir/genomes"' not in pipeline_content
        assert 'mkdir -p "$XDG_CACHE_HOME" "$SAMOVAR_RUN_GENOMES"' not in pipeline_content
        assert '--dest "$SAMOVAR_RUN_GENOMES"' in pipeline_content
        iss_yaml = yaml.safe_load(
            (Path(test_output_dir) / ".log" / "configs" / "config_annotation2iss.yaml").read_text()
        )
        assert iss_yaml["genome_dir"].endswith("/.genomes")
        assert not (Path(test_output_dir) / "genomes").exists()
        assert not (Path(test_output_dir) / ".genomes").exists()
        assert "export PYTHONPATH=" in pipeline_content
        assert "export SAMOVAR_ROOT=" in pipeline_content
        assert "samovar.exec_control" in pipeline_content
        assert "ckpt_skip" in pipeline_content
        assert "ckpt_finish" in pipeline_content
        assert 'SAMOVAR_START="${SAMOVAR_START:-setup_reads}"' in pipeline_content
        assert 'SAMOVAR_END="${SAMOVAR_END:-viz_reprofiled}"' in pipeline_content
        assert "exec_control require" in pipeline_content
        assert "exec_control active" in pipeline_content
        assert "samovar.stage_report" in pipeline_content
        assert "samovar.scorers run" in pipeline_content
        assert "SAMOVAR_MULTIQC" in pipeline_content
        for step in (
            "setup_reads",
            "qc_initial",
            "annotate_initial",
            "combine_initial",
            "viz_initial",
            "abundance_tables",
            "regenerate_tables",
            "score_regenerated_tables",
            "seed_genomes",
            "regenerate_reads",
            "sort_reads",
            "qc_generated",
            "annotate_regenerated",
            "combine_regenerated",
            "viz_regenerated",
            "reprofile",
            "viz_reprofiled",
        ):
            assert f"ckpt_skip {step}" in pipeline_content
            assert f"ckpt_finish {step}" in pipeline_content


def test_generate_pipeline_multiqc_flags(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    annotators = [
        AnnotatorConfig(
            run_name="k2-test",
            type="kraken2",
            cmd="/path/to/kraken2",
            db_path="/path/to/kraken_db",
        )
    ]
    off = PipelineConfig(
        input_dir="/path/to/input",
        output_dir=test_output_dir,
        annotators=annotators,
        run_multiqc=False,
    )
    off_text = Path(off.generate_pipeline(test_output_dir)).read_text()
    assert 'export SAMOVAR_MULTIQC="${SAMOVAR_MULTIQC:-0}"' in off_text
    on = PipelineConfig(
        input_dir="/path/to/input",
        output_dir=test_output_dir,
        annotators=annotators,
        run_multiqc=True,
    )
    on_text = Path(on.generate_pipeline(test_output_dir)).read_text()
    assert 'export SAMOVAR_MULTIQC="${SAMOVAR_MULTIQC:-1}"' in on_text
    assert "stage_report multiqc" in on_text


def test_setup_pipeline(tmp_path):
    test_output_dir = str(tmp_path / "run")
    os.makedirs(test_output_dir, exist_ok=True)
    
    args = argparse.Namespace(
        input_config=None,
        input_dir="/path/to/input",
        output_dir=test_output_dir,
        kraken2=[["/path/to/kraken2 /path/to/kraken_db --minK 2 --maxK 10"]],
        kaiju=[["/path/to/kaiju /path/to/kaiju kaiju_db.fmi"]]
    )

    result = setup_pipeline(args)
    
    # Check that all expected files exist
    assert 'configs' in result
    assert 'pipeline' in result
    
    configs = result['configs']
    pipeline_path = result['pipeline']
    
    assert os.path.exists(configs['init_annotator'])
    assert os.path.exists(configs['annotation2iss'])
    assert os.path.exists(configs['reannotate'])
    assert os.path.exists(pipeline_path)
    
    # Verify pipeline content
    with open(pipeline_path, 'r') as f:
        pipeline_content = f.read()
        assert f"out_dir=\"{Path(test_output_dir).resolve()}\"" in pipeline_content
        assert '--directory "$out_dir"' in pipeline_content


def test_generate_pipeline_resolves_tools_without_baking_env_bins(tmp_path, monkeypatch):
    env = tmp_path / "kaiju_env"
    (env / "bin").mkdir(parents=True)
    kaiju = env / "bin" / "kaiju"
    kaiju.write_text("#!/bin/sh\n")
    kaiju.chmod(0o755)
    extra = tmp_path / "other_env" / "bin"
    extra.mkdir(parents=True)
    monkeypatch.setattr(
        "samovar.paths.load_config",
        lambda: {
            "path": [str(extra.parent)],
            "tool_envs": {"kaiju": str(env)},
            "tools": {"kaiju": str(kaiju)},
        },
    )
    out = tmp_path / "out"
    (tmp_path / "reads").mkdir()
    config = PipelineConfig(
        input_dir=str(tmp_path / "reads"),
        output_dir=str(out),
        annotators=[
            AnnotatorConfig(
                run_name="kaiju-test",
                type="kaiju",
                cmd="kaiju",
                db_path=str(tmp_path / "db"),
            )
        ],
    )
    script = Path(config.generate_pipeline(str(out))).read_text()
    assert str(env / "bin") not in script
    assert str(extra) not in script
    assert "samovar/env" in script
    assert "_runtime-env" in script


def test_prepare_to_flags_embed_convert(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    out = tmp_path / "out"
    args = argparse.Namespace(
        input_config=None,
        input_dir=str(reads),
        output_dir=str(out),
        kraken2=[["kraken2 /tmp/k2"]],
        kaiju=None,
        to_mpa=True,
        to_cami=True,
        export_to=["kraken2"],
        export_taxdump="/tmp/taxdump",
        export_taxonomy="gtdb",
    )
    result = setup_pipeline(args)
    text = Path(result["pipeline"]).read_text()
    assert "samovar.abundance_correctors" in text
    assert "--to cami" in text
    assert "--to kraken2_mpa" in text
    assert "--to kraken2" in text
    assert text.count('"$out_dir/exports/initial"') == 1
    assert text.count('"$out_dir/exports/regenerated"') == 1
    assert text.count('"$out_dir/exports/reprofiled"') == 1
    assert "--taxdump /tmp/taxdump" in text
    assert "--taxonomy gtdb" in text
    cfg = PipelineConfig.from_args(args)
    assert cfg.export_formats == ["kraken2", "kraken2_mpa", "cami"]
    assert cfg.export_corrector == "logistic"


def test_prepare_without_to_flags_defaults_logistic_export(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    args = argparse.Namespace(
        input_config=None,
        input_dir=str(reads),
        output_dir=str(tmp_path / "out"),
        kraken2=[["kraken2 /tmp/k2"]],
        kaiju=None,
    )
    text = Path(setup_pipeline(args)["pipeline"]).read_text()
    assert "samovar.abundance_correctors" in text
    assert "--to abundance" in text
    assert "--export logistic" in text
    cfg = PipelineConfig.from_args(args)
    assert cfg.export_corrector == "logistic"
    assert cfg.export_formats == ["abundance"]


def test_prepare_no_export_skips_corrector(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    args = argparse.Namespace(
        input_config=None,
        input_dir=str(reads),
        output_dir=str(tmp_path / "out"),
        kraken2=[["kraken2 /tmp/k2"]],
        kaiju=None,
        skip_export=True,
    )
    text = Path(setup_pipeline(args)["pipeline"]).read_text()
    assert "samovar.abundance_correctors" not in text
    cfg = PipelineConfig.from_args(args)
    assert cfg.export_corrector == "off"


def test_prepare_yaml_export_formats(tmp_path):
    cfg = tmp_path / "p.yaml"
    cfg.write_text(
        "input_dir: /in\nexport_formats: [cami, mpa]\ntaxonomy: gtdb\nannotators: []\n",
        encoding="utf-8",
    )
    args = argparse.Namespace(
        input_config=str(cfg),
        input_dir=None,
        output_dir=str(tmp_path / "out"),
        kraken2=None,
        kaiju=None,
    )
    config = PipelineConfig.from_args(args)
    assert config.export_formats == ["cami", "kraken2_mpa"]
    assert config.export_taxonomy == "gtdb"


def test_prepare_preserves_tagged_hybrid_generator(tmp_path, monkeypatch):
    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    reads = tmp_path / "reads"
    reads.mkdir()
    (reads / "s_R1.fastq").write_text(
        "@short|taxid:562|read_type:illumina\nACGT\n+\nIIII\n"
        "@long|taxid:562|read_type:ont\nACGTACGT\n+\nIIIIIIII\n"
    )
    args = argparse.Namespace(input_config=None, input_dir=str(reads), output_dir=str(tmp_path / "out"))
    assert PipelineConfig.from_args(args).reads_generator == "hybrid"
    args.reads_generator = "iss"
    assert PipelineConfig.from_args(args).reads_generator == "iss"
    args.reads_generator = None
    config = tmp_path / "input.yaml"
    config.write_text(yaml.safe_dump({"input_dir": str(reads)}))
    args.input_config = str(config)
    assert PipelineConfig.from_args(args).reads_generator == "hybrid"
    config.write_text(yaml.safe_dump({"input_dir": str(reads), "reads_generator": "iss"}))
    assert PipelineConfig.from_args(args).reads_generator == "iss"


@pytest.mark.parametrize("mode, expected", [("hybrid", "hybrid"), ("ont", "nanosim"), ("illumina", "art"), ("wgsim", "wgsim"), ("table", "camisim")])
def test_prepare_inherits_pending_hybrid_generation(tmp_path, monkeypatch, mode, expected):
    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    out = tmp_path / "run"
    generated = out / ".generate" / "configs" / "camisim.yaml"
    generated.parent.mkdir(parents=True)
    generated.write_text(f"mode: {mode}\n")
    args = argparse.Namespace(input_config=None, input_dir=str(out / "initial"), output_dir=str(out))
    assert PipelineConfig.from_args(args).reads_generator == expected
    args.reads_generator = "iss"
    assert PipelineConfig.from_args(args).reads_generator == "iss"


@pytest.mark.parametrize("field,generator", [("reads_generator", g) for g in ["iss", "nanosim", "art", "wgsim", "hybrid"]] + [("metagenome_generator", "nanosim"), ("metagenome_generator", "hybrid")])
def test_prepare_inherits_generate_snapshot(tmp_path, monkeypatch, field, generator):
    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    source = tmp_path / "source"
    snapshot = source / ".hydra" / "config.yaml"
    snapshot.parent.mkdir(parents=True)
    snapshot.write_text(yaml.safe_dump({"generate": {"args": {field: generator}}}))
    # A stale CAMISIM YAML must not override the last recorded generate command.
    stale = source / ".generate" / "configs" / "camisim.yaml"
    stale.parent.mkdir(parents=True)
    stale.write_text("mode: hybrid\n")
    args = argparse.Namespace(input_config=None, input_dir=str(source / "initial"), output_dir=str(tmp_path / "new"))
    assert getattr(PipelineConfig.from_args(args), field) == generator
    args.reads_generator = "iss"
    assert PipelineConfig.from_args(args).reads_generator == "iss"


@pytest.mark.parametrize("field", ["reads_generator", "metagenome_generator"])
@pytest.mark.parametrize("legacy", [False, True])
def test_prepare_inherits_camisim_ont_mode(tmp_path, monkeypatch, field, legacy):
    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    if legacy:
        saved = tmp_path / ".generate" / "configs" / "camisim.yaml"
        payload = {field: "camisim", "mode": "ont"}
    else:
        saved = tmp_path / ".hydra" / "config.yaml"
        payload = {"generate": {"args": {field: "camisim", "camisim_mode": "ont"}}}
    saved.parent.mkdir(parents=True)
    saved.write_text(yaml.safe_dump(payload))
    args = argparse.Namespace(input_config=None, input_dir=str(tmp_path / "initial"), output_dir=str(tmp_path))
    assert getattr(PipelineConfig.from_args(args), field) == "nanosim"


@pytest.mark.parametrize("override", [False, True])
def test_viz_settings_yaml_cli_and_all_pipeline_stages(tmp_path, override):
    import shlex
    from samovar.repro import _argv_from_args

    source = tmp_path / "viz.yaml"
    source.write_text(yaml.safe_dump({"input_dir": "/path/to/reads", "viz": {
        "full": True, "opal": True, "metrics_sample": 50000, "metrics": ["accuracy", "tnr"], "style": "opal",
    }}))
    args = argparse.Namespace(input_config=str(source), input_dir=None, output_dir=str(tmp_path / "run with spaces"),
                              cores=2, viz_full=False if override else None,
                              viz_opal=False if override else None,
                              viz_style=["altair", "opal"] if override else None,
                              viz_metrics_sample=0 if override else None,
                              viz_metrics=["accuracy,f1"] if override else None)
    config = PipelineConfig.from_args(args)
    assert config.viz == {"style": ["altair", "opal"] if override else "opal",
                          "full": not override, "opal": not override,
                          "metrics_sample": 0 if override else 50000,
                          "metrics": ["accuracy", "f1"] if override else ["accuracy", "tnr"]}
    configs = config.generate_configs(config.output_dir)
    saved = yaml.safe_load(Path(configs["scoring"]).read_text())
    assert saved["viz"] == config.viz
    assert saved['consensus'] == config.consensus == {'strategy': 'abstain'}
    assert saved["cores"] == 2 and saved["seed"] == 42
    script = Path(config.generate_pipeline(config.output_dir)).read_text()
    calls = [line for line in script.splitlines() if line.strip().startswith("--config ")]
    assert len(calls) >= 3
    assert all(shlex.split(line)[-1] == configs["scoring"] for line in calls if configs["scoring"] in line)
    if override:
        argv = _argv_from_args("prepare", vars(args))
        assert "--no-viz-full" in argv and "--no-viz-opal" in argv
        assert argv[argv.index("--viz-metrics-sample") + 1] == "0"
        assert argv[argv.index("--viz-metrics") + 1] == "accuracy,f1"


@pytest.mark.parametrize("viz", [{"metrics_sample": -1}, {"metrics_sample": 1.5},
                                 {"style": "typo"}, {"style": []}, {"style": ["altair", "oops"]}, {"opal": "false"}, {"metrics": "typo"}, {"typo": True}])
def test_viz_settings_reject_invalid_values(viz):
    with pytest.raises(ValueError):
        PipelineConfig(viz=viz)


def test_prepare_offers_yaml_tool_before_validation(tmp_path, monkeypatch):
    import src.samovar.config as module
    import samovar.prepare_import as preflight

    conf = tmp_path / "input.yaml"
    conf.write_text("qc: custom_qc\nannotators: []\n")
    offered = []
    monkeypatch.setattr(preflight, "offer_prepare_imports", lambda ns: offered.append(ns.qc))

    def validate(name):
        assert name in offered
        return name

    monkeypatch.setattr(module, "require_known_qc", validate)
    args = argparse.Namespace(input_config=str(conf), input_dir=None,
                              output_dir=str(tmp_path / "out"), _offer_imports=True)
    assert PipelineConfig.from_args(args).qc == "custom_qc"


def test_prepare_offers_resolved_default_generator(tmp_path, monkeypatch):
    import samovar.prepare_import as preflight

    offered = []
    monkeypatch.setattr(preflight, "offer_prepare_imports", lambda ns: offered.append(ns))
    args = argparse.Namespace(input_config=None, input_dir=None,
                              output_dir=str(tmp_path / "out"), _offer_imports=True)
    setup_pipeline(args)
    assert offered[-1].reads_generator == "iss"
    assert offered[-1].workflow == "snakemake"


def test_interleaved_group_is_split_in_setup_reads(tmp_path):
    out = tmp_path / "run"
    out.mkdir()
    config = PipelineConfig(output_dir=str(out), interleaved=["illumina"])
    script = Path(config.generate_pipeline(str(out))).read_text()
    assert "deinterleave_marked_groups" in script
    assert script.count("illumina") >= 1
    plain = PipelineConfig(output_dir=str(tmp_path / "plain"))
    plain_script = Path(plain.generate_pipeline(str(tmp_path / "plain"))).read_text()
    assert "deinterleave_unmarked" in plain_script
    assert "deinterleave_marked_groups" not in plain_script
    conf = tmp_path / "in.yaml"
    conf.write_text("interleaved: [ont, ont]\n", encoding="utf-8")
    loaded = PipelineConfig.from_args(argparse.Namespace(
        input_config=str(conf), input_dir=None, output_dir=str(out), interleaved=None,
    ))
    assert loaded.interleaved == ["ont"]


def _fastq(path):
    path.write_text("@a\nACGT\n+\nIIII\n")
    return path


def _manifest(directory, rows):
    header = (
        "sample_id\tpath\tlibrary_id\ttechnology\tlayout\tmate\t"
        "generation_id\trepeat_id\tpool\thybrid\n"
    )
    body = "".join(
        "\t".join([
            row["sample_id"], row["path"], row["library_id"], row["technology"],
            row["layout"], row.get("mate", ""), row.get("generation_id", ""),
            row.get("repeat_id", ""), row.get("pool", ""), row.get("hybrid", ""),
        ]) + "\n"
        for row in rows
    )
    path = directory / "reads.tsv"
    path.write_text(header + body)
    return path


def test_reads_manifest_keeps_one_sample_with_two_libraries(tmp_path):
    illumina_r1 = _fastq(tmp_path / "s_ont_looking_R1.fastq")
    illumina_r2 = _fastq(tmp_path / "s_R2.fastq")
    ont = _fastq(tmp_path / "s_illumina.fastq")
    manifest = _manifest(tmp_path, [
        {"sample_id": "s", "path": illumina_r1.name, "library_id": "short",
         "technology": "illumina", "layout": "pe", "mate": "R1", "hybrid": "illumina"},
        {"sample_id": "s", "path": illumina_r2.name, "library_id": "short",
         "technology": "illumina", "layout": "pe", "mate": "R2", "hybrid": "illumina"},
        {"sample_id": "s", "path": ont.name, "library_id": "long",
         "technology": "ont", "layout": "se", "hybrid": "ont"},
    ])
    conf = tmp_path / "input.yaml"
    conf.write_text(f"reads_manifest: {manifest.name}\nannotators: []\n")
    config = PipelineConfig.from_args(argparse.Namespace(
        input_config=str(conf), input_dir=None, output_dir=str(tmp_path / "out"),
    ))
    assert [row["library_id"] for row in config.reads_rows] == ["short", "short", "long"]
    assert config.reads_rows[0]["technology"] == "illumina"
    assert config.reads_rows[2]["technology"] == "ont"
    assert {row["sample_id"] for row in config.reads_rows} == {"s"}


def test_reads_manifest_rejects_duplicate_incomplete_and_unknown(tmp_path):
    read = _fastq(tmp_path / "s_R1.fastq")
    conf = tmp_path / "input.yaml"

    def load(rows):
        manifest = _manifest(tmp_path, rows)
        conf.write_text(f"reads_manifest: {manifest.name}\nannotators: []\n")
        return PipelineConfig.from_args(argparse.Namespace(
            input_config=str(conf), input_dir=None, output_dir=str(tmp_path / "out"),
        ))

    with pytest.raises(ValueError, match="duplicate path"):
        load([
            {"sample_id": "s", "path": read.name, "library_id": "a",
             "technology": "illumina", "layout": "se"},
            {"sample_id": "s", "path": read.name, "library_id": "b",
             "technology": "ont", "layout": "se"},
        ])
    with pytest.raises(ValueError, match="needs both R1 and R2"):
        load([{
            "sample_id": "s", "path": read.name, "library_id": "short",
            "technology": "illumina", "layout": "pe", "mate": "R1",
        }])
    with pytest.raises(ValueError, match="unknown hybrid"):
        load([{
            "sample_id": "s", "path": read.name, "library_id": "a",
            "technology": "illumina", "layout": "se", "hybrid": "hic",
        }])
    with pytest.raises(ValueError, match="file not found"):
        load([{
            "sample_id": "s", "path": "missing.fastq", "library_id": "a",
            "technology": "ont", "layout": "se",
        }])
    with pytest.raises(ValueError, match="technology is required"):
        load([{
            "sample_id": "s", "path": read.name, "library_id": "a",
            "technology": "", "layout": "se",
        }])


def test_generated_manifest_roundtrip_and_stage(tmp_path):
    from samovar.config import load_reads_manifest, write_generated_reads_manifest
    from samovar.seqio import stage_manifest_rows

    initial = tmp_path / "initial"
    initial.mkdir()
    (initial / "1_illumina_R1.fastq").write_text("@a/1\nAA\n+\nII\n")
    (initial / "1_illumina_R2.fastq").write_text("@a/2\nTT\n+\nII\n")
    (initial / "1_ont.fastq").write_text("@long\nGGG\n+\nIII\n")
    (initial / "half_R1.fastq").write_text("@x\nA\n+\nI\n")
    args = argparse.Namespace(reads_generator="iss", seed=7, model="hiseq")
    written = write_generated_reads_manifest(str(tmp_path), args)
    assert written == str(tmp_path / "reads_manifest.tsv")
    assert write_generated_reads_manifest(str(tmp_path), args) is None
    rows = load_reads_manifest(written)
    assert [(row["sample_id"], row["library_id"], row["layout"], row["mate"]) for row in rows] == [
        ("1", "illumina", "pe", "R1"),
        ("1", "illumina", "pe", "R2"),
        ("1", "ont", "se", ""),
    ]
    assert rows[0]["settings"] == "base_seed=7;model=hiseq"
    assert "half" not in {row["sample_id"] for row in rows}
    for path in stage_manifest_rows(rows, initial):
        # QC materializes staged symlinks; these copies are not new libraries.
        contents = path.read_bytes()
        path.unlink()
        path.write_bytes(contents)
    assert write_generated_reads_manifest(str(tmp_path), args) is None
    assert load_reads_manifest(written) == rows
    staged = tmp_path / "staged"
    mixed = tmp_path / "mix.fastq"
    mixed.write_text("@a/1\nAA\n+\nII\n@a/2\nTT\n+\nII\n")
    stage_manifest_rows([
        *rows,
        {"sample_id": "s", "library_id": "short", "path": str(mixed), "layout": "interleaved", "mate": ""},
    ], staged)
    assert (staged / "1__illumina_R1.fastq").is_symlink()
    assert (staged / "1__ont.fastq").is_symlink()
    assert (staged / "s__short_R1.fastq").read_text().splitlines()[0] == "@a/1"
    assert (staged / "s__short_R2.fastq").read_text().splitlines()[0] == "@a/2"
    assert not (staged / "mix.fastq").exists()
    assert mixed.read_text().startswith("@a/1")
    config = PipelineConfig.from_args(argparse.Namespace(
        input_config=None, input_dir=None, output_dir=str(tmp_path),
    ))
    assert config.reads_rows[0]["sample_id"] == "1"
    script = Path(config.generate_pipeline(str(tmp_path / "pipe"))).read_text()
    assert "stage_manifest_rows" in script
    assert "link_or_copy_reads" not in script
    from samovar.repro import record_stage
    from omegaconf import OmegaConf
    record_stage("prepare", str(tmp_path / "pipe"), extra={"reads_manifest": written})
    saved = OmegaConf.to_container(OmegaConf.load(tmp_path / "pipe" / ".hydra" / "config.yaml"), resolve=False)
    assert saved["reads_manifest"] == written
    from samovar.iss_config import ISSTestConfig
    iss = ISSTestConfig(
        genome_dir="", output_dir=str(tmp_path / "iss"), host_genome="", n_samples=1,
    ).generate_pipeline(str(tmp_path / "iss"))
    assert "write_generated_reads_manifest" in Path(iss).read_text()

    from samovar.config import commit_generation
    hybrid = tmp_path / "hybrid"
    reads = hybrid / "generations" / "hybrid"
    reads.mkdir(parents=True)
    (reads / "1_full.fastq").write_text("@short|read_type:illumina\nAA\n+\nII\n@long|read_type:ont\nGGG\n+\nIII\n")
    commit_generation(hybrid, {"name": "hybrid", "samples": ["1"],
                      "library": {"technology": "hybrid", "layout": "se"}})
    generated = write_generated_reads_manifest(str(hybrid), argparse.Namespace(
        generation="hybrid", reads_generator="hybrid"))
    hybrid_rows = load_reads_manifest(generated)
    assert len(hybrid_rows) == 1
    assert hybrid_rows[0]["technology"] == "hybrid"
    assert hybrid_rows[0]["hybrid"] == ""
    with pytest.raises(ValueError, match="Legacy mixed hybrid.*separate samovar generate"):
        PipelineConfig.from_args(argparse.Namespace(input_config=None, input_dir=None, output_dir=str(hybrid)))
    benchmark = PipelineConfig.from_args(argparse.Namespace(
        input_config=None, input_dir=None, output_dir=str(hybrid), mode="benchmark"))
    assert benchmark.mode == "benchmark"


def test_generate_pipeline_manifest_command_survives_the_shell(tmp_path):
    from samovar.iss_config import ISSTestConfig

    out = tmp_path / "run"
    out.mkdir()
    (out / "1_illumina_R1.fastq").write_text("@a/1\nAA\n+\nII\n", encoding="utf-8")
    (out / "1_illumina_R2.fastq").write_text("@a/2\nTT\n+\nII\n", encoding="utf-8")
    script = Path(ISSTestConfig(
        genome_dir="", output_dir=str(out), host_genome="", n_samples=1,
        reads_generator="iss", seed=7, model="hiseq",
    ).generate_pipeline(str(out)))
    line = next(
        row for row in script.read_text(encoding="utf-8").splitlines()
        if "write_generated_reads_manifest" in row
    )
    assert "-c \"" in line
    subprocess.run(
        ["bash", "-c", f'out_dir={shlex.quote(str(out))}\nPYTHON_PATH={shlex.quote(sys.executable)}\n{line}'],
        check=True,
        cwd=tmp_path,
        env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[1] / "src")},
    )
    manifest = (out / "reads_manifest.tsv").read_text(encoding="utf-8")
    assert "iss" in manifest
    assert "base_seed=7;model=hiseq" in manifest


def test_directory_input_without_a_manifest_is_unchanged(tmp_path, monkeypatch):
    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    reads = tmp_path / "reads"
    reads.mkdir()
    (reads / "sample_R1.fastq").write_text("@a\nA\n+\nI\n")
    config = PipelineConfig.from_args(argparse.Namespace(
        input_config=None, input_dir=str(reads), output_dir=str(tmp_path / "out"),
    ))
    assert config.reads_manifest is None
    assert config.reads_rows is None
    assert config.input_dir == str(reads.resolve())


def test_consensus_policy_change_only_invalidates_report_checkpoints(tmp_path):
    from samovar.exec_control import mark_done, listed_done
    config = PipelineConfig(input_dir=str(tmp_path / 'reads'), output_dir=str(tmp_path))
    config.generate_configs(str(tmp_path))
    checkpoints = ['setup_reads', 'annotate_initial', 'reprofile',
                   'viz_initial', 'viz_regenerated', 'viz_reprofiled']
    for name in checkpoints:
        mark_done(tmp_path, name)
    config.consensus = {'strategy': 'mean', 'confidence': {
        'taxID_a': {'scale': 'probability', 'calibration': 'contract-probability-v1'}}}
    config.generate_configs(str(tmp_path))
    assert set(listed_done(tmp_path)) == {'setup_reads', 'annotate_initial', 'reprofile'}
    saved = yaml.safe_load((tmp_path / '.log/configs/config_scoring.yaml').read_text())
    assert saved['consensus'] == config.consensus


def test_prepare_seed_overrides_are_recorded_in_hydra(tmp_path):
    from samovar.config import setup_pipeline
    source = tmp_path / 'input.yaml'
    source.write_text(yaml.safe_dump({'input_dir': str(tmp_path / 'reads'), 'seed': 17}))
    args = argparse.Namespace(input_config=str(source), input_dir=None, output_dir=str(tmp_path / 'run'),
                              seed=0, tool_flags=[['table', '--seed 7'], ['reads', '--seed 11'], ['ml', '--seed 19']])
    setup_pipeline(args)
    snapshot = yaml.safe_load((tmp_path / 'run/.hydra/config.yaml').read_text())
    assert snapshot['effective_seeds'] == {'shared': 0, 'table_generators': {'concat_weighted': 7},
                                           'reads_generator': 11, 'reprofiler': 19}
    for key in ('annotation2iss', 'reprofiling', 'scoring'):
        assert snapshot['stage_configs'][key]['seed'] == 0


def test_prepare_redraws_both_table_score_copies_before_viz(tmp_path):
    import json
    from samovar.table_scorers import write_table_score_plots

    root = tmp_path / 'run'
    args = argparse.Namespace(input_config=None, input_dir='/path/to/reads', output_dir=str(root), cores=1,
                              viz_style=['altair'], viz_full=True)
    config = PipelineConfig.from_args(args)
    config.generate_configs(str(root))
    selection = root / 'regenerated/.regenerated_abundance/table_selection.json'
    selection.parent.mkdir(parents=True, exist_ok=True)
    payload = {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                      'candidates': [{'mode': 'direct', 'ks_statistic': 0.5}]}}}
    selection.write_text(json.dumps(payload))
    mirror = selection.parent / 'table_score_plots'
    write_table_score_plots(payload, mirror)
    assert not (root / '.log/checkpoints/viz_regenerated.done').exists()
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in selection.parent.rglob('*.json')}
    args.viz_style = ['cnsplots']
    PipelineConfig.from_args(args).generate_configs(str(root))
    for folder in (root / 'regenerated_annotations_plots', mirror):
        assert (folder / 'TableScore_toy_bars.png').is_file()
        assert not list(folder.glob('TableScore_*.html'))
    assert before == {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in before}


@pytest.mark.parametrize('failure', ['csv', 'mirror'])
@pytest.mark.parametrize('route', ['combined', 'staged', 'single'])
def test_prepare_after_failed_table_report_uses_last_published_selection(tmp_path, monkeypatch, route, failure):
    import json
    import pandas as pd
    from samovar import score_views, table_scorers

    root = tmp_path / 'run'
    args = argparse.Namespace(input_config=None, input_dir='/path/to/reads', output_dir=str(root), cores=1,
                              viz_style=['altair'])
    PipelineConfig.from_args(args).generate_configs(str(root))
    dest = root / 'regenerated/.regenerated_abundance'
    candidates = dest / '.table_candidates'
    primary, mirror = table_scorers.table_score_plot_dirs(dest)

    def result(value):
        return {'by_annotator': {'toy': {'metric_name': 'ks_statistic',
                                        'candidates': [{'mode': 'direct', 'ks_statistic': value}]}}}

    winner = dest / 'toy.csv'
    initial = pd.DataFrame({'taxid': [562, 9606], 'N_1': [1, 9], 'N_2': [3, 7]})
    replacement = pd.DataFrame({'taxid': [562, 9606], 'N_1': [9, 1], 'N_2': [7, 3]})
    table_scorers.publish_table_scores(result(0.25), dest, {}, candidates=candidates,
                                      winners={'toy': initial, 'old': initial})
    old_result = json.loads((dest / 'table_selection.json').read_text())
    unrelated = dest / 'notes.csv'
    unrelated.write_text('not managed')
    retired = dest / 'old.csv'
    old_csv = winner.read_bytes()
    before = {p: p.read_bytes() for folder in (primary, mirror) for p in folder.glob('*_mqc.json')}
    assert len(before) >= 2
    from samovar.abundance import observed_abundance_dir, write_abundance_dir
    from samovar.regenerate import regenerate_annotation_tables, stage_regenerate_tables

    observed = observed_abundance_dir(root)
    write_abundance_dir(observed, {'toy': replacement})
    modes = ['direct'] if route == 'single' else ['direct', 'bootstrap']
    cfg = {'table_reads_generators': modes, 'N': 2, 'N_reads': 10, 'seed': 1}
    for name in ['old', 'generated', *modes]:
        write_abundance_dir(candidates / name, {'old': initial})
    if route == 'single':
        with pytest.raises(ValueError, match='Published table selection'):
            regenerate_annotation_tables(observed, dest, cfg, select_best=True)
        assert winner.read_bytes() == old_csv
    if route != 'combined':
        stage_regenerate_tables(root, cfg)
        expected = ['generated'] if route == 'single' else modes
        current_tables = table_scorers.load_tables_by_mode_from_run(root)
        assert set(current_tables) == set(expected)
        assert all(set(tables) == {'toy'} for tables in current_tables.values())
        assert json.loads((dest / 'table_selection.json').read_text()) == old_result

    def score():
        if route == 'combined':
            return regenerate_annotation_tables(observed, dest, cfg, select_best=True)
        return table_scorers.stage_score_regenerated_tables(root, cfg)['tables']

    assert winner.read_bytes() == old_csv
    publish = score_views._publish

    def fail(page, staging, base):
        target = base / page.relative_to(staging)
        if failure == 'csv' and target == winner:
            raise PermissionError('csv blocked')
        if failure == 'mirror' and page.name.endswith('_mqc.json') and target.parent == mirror:
            raise PermissionError('mirror blocked')
        return publish(page, staging, base)

    with monkeypatch.context() as m:
        m.setattr(score_views, '_publish', fail)
        with pytest.raises(PermissionError, match=f'{failure} blocked'):
            score()
    assert winner.read_bytes() == old_csv
    assert json.loads((dest / 'table_selection.json').read_text()) == old_result
    pending = table_scorers.load_tables_by_mode_from_run(root)
    assert set(pending) == ({'generated'} if route == 'single' else set(modes))
    assert all(set(group) == {'toy'} for group in pending.values())
    actual = []
    draw = table_scorers.write_table_score_plots

    def record(payload, *a, **kw):
        actual.append(payload)
        return draw(payload, *a, **kw)

    monkeypatch.setattr(table_scorers, 'write_table_score_plots', record)
    args.viz_style = ['cnsplots']
    PipelineConfig.from_args(args).generate_configs(str(root))
    assert actual == [old_result]
    assert {p: p.read_bytes() for p in before} == before
    for folder in (primary, mirror):
        assert (folder / 'TableScore_toy_bars.png').is_file()
    assert retired.read_bytes() == old_csv
    if route == 'combined' and failure == 'mirror':
        current = table_scorers.stage_score_regenerated_tables(root, cfg)['tables']
    else:
        current = score()
    assert not retired.exists()
    assert unrelated.read_text() == 'not managed'
    published = json.loads((dest / 'table_selection.json').read_text())
    assert published['published_tables'] == ['toy']
    assert published['by_annotator'] != old_result['by_annotator']
    if route == 'single':
        assert not current and not published['winner_by_annotator']
        assert winner.read_bytes() == replacement.to_csv(index=False).encode() != old_csv
    else:
        assert winner.read_bytes() == current['toy'].to_csv(index=False).encode() != old_csv
    expected = tmp_path / 'expected'
    table_scorers._table_panels(published, expected, set())
    reports = {p.name: p.read_bytes() for p in expected.glob('*_mqc.json')}
    assert reports
    for folder in (primary, mirror):
        assert {p.name: p.read_bytes() for p in folder.glob('TableScore_*_mqc.json')} == reports
    if route == 'combined':
        loaded = table_scorers.load_tables_by_mode_from_run(root)
        assert set(loaded) == set(modes)
        assert all(set(tables) == {'toy'} for tables in loaded.values())
        reranked = table_scorers.stage_score_regenerated_tables(root, cfg)
        assert set(reranked['tables']) == {'toy'}


def test_legacy_candidate_name_does_not_authorize_csv_deletion(tmp_path):
    import json
    import pandas as pd
    from samovar.table_scorers import publish_table_scores, rank_methods_per_annotator

    dest = tmp_path / 'regenerated/.regenerated_abundance'
    dest.mkdir(parents=True)
    selection = dest / 'table_selection.json'
    source = pd.DataFrame({'taxid': [562, 9606], 'N_1': [1, 9], 'N_2': [3, 7]})
    alternative = pd.DataFrame({'taxid': [562, 9606], 'N_1': [5, 5], 'N_2': [4, 6]})
    ranked = rank_methods_per_annotator({'notes': source, 'old': source},
                                        {'A': {'notes': source, 'old': alternative}}, 'shannon_ks')
    assert 'notes' in ranked['by_annotator'] and set(ranked['winner_by_annotator']) == {'old'}
    selection.write_text(json.dumps({k: v for k, v in ranked.items() if k != 'tables'}))
    (dest / 'old.csv').write_text('old')
    (dest / 'notes.csv').write_text('keep')
    with pytest.raises(ValueError, match='fresh output directory'):
        publish_table_scores({'winner': 'new'}, dest, {}, winners={'new': alternative})
    assert {p.name for p in dest.glob('*.csv')} == {'old.csv', 'notes.csv'}
    assert (dest / 'notes.csv').read_text() == 'keep'
    assert (dest / 'old.csv').read_text() == 'old'
    (dest / 'notes.csv').rename(dest / 'user.csv')
    publish_table_scores({'winner': 'new'}, dest, {}, winners={'new': alternative})
    assert {p.name for p in dest.glob('*.csv')} == {'new.csv', 'user.csv'}
    assert (dest / 'user.csv').read_text() == 'keep'


def test_retry_after_mirror_failure_preserves_tied_winner_order(tmp_path, monkeypatch):
    import json
    import pandas as pd
    from samovar import regenerate, score_views, table_scorers
    from samovar.abundance import observed_abundance_dir, regenerated_abundance_dir, write_abundance_dir

    observed = observed_abundance_dir(tmp_path)
    dest = regenerated_abundance_dir(tmp_path)
    primary, mirror = table_scorers.table_score_plot_dirs(dest)
    original = pd.DataFrame({'taxid': [562, 9606], 'N_1': [1, 9], 'N_2': [2, 8]})
    write_abundance_dir(observed, {'toy': original})
    first = pd.DataFrame({'taxid': [562, 9606], 'N_1': [4, 6], 'N_2': [5, 5]})
    second = first.copy()
    second['N_1'] = [6, 4]
    candidates = {'direct': first, 'bootstrap': second}

    def supply(_source, target, config, _data):
        tables = {'toy': candidates[config['regeneration_mode']]}
        write_abundance_dir(target, tables)
        return tables

    publish = score_views._publish
    failed_winners = []

    def fail(page, staging, base):
        if page.name.endswith('_mqc.json') and (base / page.relative_to(staging)).parent == mirror:
            failed_winners.append((dest / 'toy.csv').read_bytes())
            raise PermissionError('mirror blocked')
        return publish(page, staging, base)

    cfg = {'table_reads_generators': list(candidates), 'table_score': 'shannon_ks'}
    with monkeypatch.context() as m:
        m.setattr(regenerate, '_regenerate_one_mode', supply)
        m.setattr(score_views, '_publish', fail)
        with pytest.raises(PermissionError, match='mirror blocked'):
            regenerate.regenerate_annotation_tables(observed, dest, cfg, select_best=True)
    assert not (dest / 'toy.csv').exists()
    result = table_scorers.stage_score_regenerated_tables(tmp_path, cfg)
    rows = result['by_annotator']['toy']['candidates']
    assert len(rows) == 2 and len({(r['rank_value'], r['pvalue']) for r in rows}) == 1
    assert json.loads((dest / 'table_selection.json').read_text())['winner'] == 'direct'
    assert failed_winners == [first.to_csv(index=False).encode()] == [(dest / 'toy.csv').read_bytes()]


def test_no_comparable_winner_preserves_complete_publication(tmp_path):
    import pandas as pd
    from samovar import table_scorers
    from samovar.abundance import observed_abundance_dir, regenerated_abundance_dir, write_abundance_dir

    observed = pd.DataFrame({'taxid': [562, 9606], 'N_1': [1, 9], 'N_2': [3, 7]})
    first = pd.DataFrame({'taxid': [562, 9606], 'N_1': [6, 4], 'N_2': [8, 2]})
    dest = regenerated_abundance_dir(tmp_path)
    candidates = dest / '.table_candidates'
    primary, mirror = table_scorers.table_score_plot_dirs(dest)
    write_abundance_dir(observed_abundance_dir(tmp_path), {'toy': observed})
    write_abundance_dir(candidates / 'A', {'toy': first})
    table_scorers.stage_score_regenerated_tables(tmp_path)

    def publication():
        files = [dest / 'toy.csv', dest / 'table_selection.json']
        for folder in (primary, mirror):
            assert list(folder.glob('TableScore_*_mqc.json'))
            files.extend(p for p in folder.iterdir() if p.is_file())
        return {p: p.read_bytes() for p in files}

    before = publication()
    for mode in ('A', 'B'):
        write_abundance_dir(candidates / mode, {'toy': observed})
    with pytest.raises(RuntimeError, match='No comparable winner'):
        table_scorers.stage_score_regenerated_tables(tmp_path)
    assert publication() == before
