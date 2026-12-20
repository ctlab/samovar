"""Fast integration tests for prepare / build / exec wiring (no real annotators)."""

import os
import json
import shutil
import stat
import subprocess
import sys
from pathlib import Path
from unittest.mock import patch

import pytest
import yaml

from samovar.build_database import build_database_from_config
from samovar.config import PipelineConfig, setup_pipeline
from samovar.version import get_version


REPO = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("override", ["missing", "existing", "unset"])
def test_cli_explicit_config_is_exclusive(tmp_path, override):
    root = tmp_path / "checkout"
    (root / "bin").mkdir(parents=True)
    (root / "build").mkdir()
    shutil.copyfile(REPO / "bin" / "samovar", root / "bin" / "samovar")
    (root / "src").symlink_to(REPO / "src", target_is_directory=True)
    shared = tmp_path / "shared"
    shared.mkdir()
    config = shared / "config.json"
    config.write_text("{}")
    # Exit before any application code if the shared environment is selected.
    (shared / "env").write_text("exit 77\n")
    pointer = root / "build" / "config_path"
    pointer.write_text(str(config))
    private = tmp_path / "private config.json"
    if override == "existing":
        private.write_text(json.dumps({"root": str(REPO), "compilers": {"python": sys.executable}}))
    env = os.environ.copy()
    env.pop("SAMOVAR_CONFIG", None)
    if override != "unset":
        env["SAMOVAR_CONFIG"] = str(private)
    result = subprocess.run(
        ["bash", str(root / "bin" / "samovar"), "tools", "import", "--help"],
        env=env, capture_output=True, text=True, timeout=30,
    )
    if override == "missing":
        assert result.returncode == 1
        assert "explicit SAMOVAR_CONFIG" in result.stderr
        assert str(private) in result.stderr
        assert not private.exists()
    elif override == "existing":
        assert result.returncode == 0, result.stderr
        assert "usage:" in result.stdout.lower()
    else:
        assert result.returncode == 77
    assert config.read_text() == "{}"
    assert pointer.read_text() == str(config)



def test_cli_help_lists_prepare_build_exec():
    result = subprocess.run(
        ["bash", str(REPO / "bin" / "samovar"), "help"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    out = result.stdout
    assert "prepare" in out
    assert "build" in out
    assert "exec" in out
    assert "reindex" in out
    assert "multiqc" in out
    assert "camisim" in out.lower()
    assert "--redo" in out
    assert "--cleanup-tmp" in out
    assert "--initial-ground-truth-table" in out
    assert "--regenerated-metagenomes" in out
    assert "convert" in out
    assert "apply" in out
    assert "merge" in out
    assert "methods" in out
    assert "update" in out
    assert f"SAMOVAR {get_version()}" in out


@pytest.mark.parametrize("kind, catalog, files", [
    ("kraken2", "kraken2", ("hash.k2d", "taxo.k2d", "opts.k2d")),
    ("kraken", "krakenunique", ("database.kdb",)),
])
def test_cli_build_if_missing_reuses_catalog_without_running_builder(tmp_path, kind, catalog, files):
    from samovar.paths import update_config

    db = tmp_path / "ready database"
    db.mkdir()
    for name in files:
        (db / name).write_text("index")
    update_config({"databases": {catalog: {"ready": {"path": str(db)}}}}, also_repo_build=False)
    result = subprocess.run([
        "bash", str(REPO / "bin/samovar"), "build", "--type", kind,
        "--config_path", str(tmp_path / "not-needed.yaml"), "--db_path", str(tmp_path / "unused"),
        "--index", "ready", "--if-missing",
    ], cwd=tmp_path, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert str(db) in result.stdout
    assert not (tmp_path / "unused").exists()


@pytest.mark.parametrize("flag", ["-h", "--help", "help"])
def test_cli_help_flags_print_version(flag):
    result = subprocess.run(
        ["bash", str(REPO / "bin" / "samovar"), flag],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    assert f"SAMOVAR {get_version()}" in result.stdout
    assert "prepare" in result.stdout


@pytest.mark.parametrize("flag", ["--version", "-V", "version"])
def test_cli_version_flags(flag):
    result = subprocess.run(
        ["bash", str(REPO / "bin" / "samovar"), flag],
        cwd=REPO,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0
    assert result.stdout.strip() == f"SAMOVAR {get_version()}"
    assert "prepare" not in result.stdout


def test_prepare_writes_pipeline_and_configs(tmp_path):
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "kraken2": [["kraken2 /tmp/kraken_db"]],
            "kaiju": [["kaiju /tmp/kaiju_db/kaiju_db.fmi"]],
        },
    )()
    (tmp_path / "reads").mkdir()
    result = setup_pipeline(args)
    pipeline = Path(result["pipeline"])
    assert pipeline.exists()
    text = pipeline.read_text()
    assert '"$SNAKEMAKE" -s ' in text
    assert '--directory "$out_dir"' in text
    assert "workflow/annotators/Snakefile" in text
    assert "workflow/combine_annotation_tables.py" in text
    assert "workflow/ML.py" in text
    assert str(tmp_path / "reads") in text
    init_cfg = yaml.safe_load(Path(result["configs"]["init_annotator"]).read_text())
    types = {run["type"] for run in init_cfg["run_config"]}
    assert types == {"kraken2", "kaiju"}
    cmds = {run["type"]: run["cmd"] for run in init_cfg["run_config"]}
    assert cmds["kraken2"] == "kraken2"
    assert cmds["kaiju"] == "kaiju"
    for run in init_cfg["run_config"]:
        assert Path(run["db_path"]).is_absolute()
    assert Path(init_cfg["r1_dir"]).is_absolute()
    used = Path(tmp_path / "out" / "used_citations.bib")
    assert used.is_file()
    bib = used.read_text()
    assert "Kraken 2" in bib or "Wood_" in bib
    assert "Kaiju" in bib or "Menzel" in bib


def test_prepare_wires_ground_truth_table_and_parse_genome(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    mapping = tmp_path / "reads_mapping.tsv"
    mapping.write_text("#anonymous_read_id\tgenome_id\ttax_id\tread_id\nS0R0/1\tg\t818\tr0/1\n")
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(reads),
            "output_dir": str(tmp_path / "out"),
            "dummy": [["dummy ."]],
            "initial_ground_truth_table": str(mapping),
            "regenerated_metagenomes": "parse-genome",
        },
    )()
    result = setup_pipeline(args)
    text = Path(result["pipeline"]).read_text()
    assert f'--truth-table "{mapping.resolve()}"' in text
    assert 'SAMOVAR_REGENERATED_METAGENOMES="parse-genome"' in text
    assert "from-genomes" not in text
    assert "SAMOVAR_INJECT_TAXID=" in text
    assert "${SAMOVAR_INJECT_TAXID:-1}" in text


def test_prepare_wires_regenerated_ground_truth_table(tmp_path):
    reads = tmp_path / "reads"
    reads.mkdir()
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(reads),
            "output_dir": str(tmp_path / "out"),
            "dummy": [["dummy ."]],
            "regenerated_metagenomes": "ground-truth-table",
        },
    )()
    result = setup_pipeline(args)
    text = Path(result["pipeline"]).read_text()
    assert "from-genomes" in text
    assert "regenerated_ground_truth.tsv" in text
    assert "--overwrite" in text
    assert 'SAMOVAR_REGENERATED_METAGENOMES="ground-truth-table"' in text
    assert "${SAMOVAR_INJECT_TAXID:-0}" in text
    initial = text.split("ckpt_skip combine_initial")[1].split("ckpt_skip viz_initial")[0]
    assert "--truth-table" not in initial
    regen = text.split("ckpt_skip combine_regenerated")[1].split("ckpt_skip viz_regenerated")[0]
    assert "--truth-table" in regen


def test_build_from_config_invokes_kaiju_indexers(tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    (genomes / "562.fna").write_text(">seq\n" + "ATGGAATTCGGT" * 8 + "TAA\n")
    cfg = tmp_path / "db.yaml"
    cfg.write_text(
        yaml.dump({"input_dir": [str(genomes)], "output_dir": str(tmp_path / "prep")})
    )
    db_path = tmp_path / "kaiju_db"

    def fake_run(cmd, check=True, text=True):
        class Result:
            returncode = 0

        (db_path / "nodes.dmp").write_text("1\t|\t1\t|\n")
        (db_path / "kaiju_db.fmi").write_text("fake")
        return Result()

    with patch("samovar.build_database.run_command", side_effect=fake_run), patch(
        "samovar.build_database.get_taxonomy_db"
    ) as get_tax, patch(
        "samovar.build_database.fetch_proteome", return_value=None
    ), patch(
        "samovar.build_database.fetch_gff", return_value=None
    ):
        get_tax.side_effect = lambda db_path="kraken_db", taxonomy_path=None: (
            Path(db_path).mkdir(parents=True, exist_ok=True)
        )
        build_database_from_config(str(cfg), db_type="kaiju", db_path=str(db_path))

    library = db_path / "library.faa"
    library_gz = db_path / "library.faa.gz"
    if library_gz.exists() and not library.exists():
        import gzip as _gzip
        content = _gzip.open(library_gz, "rt").read()
    else:
        assert library.exists()
        content = library.read_text()
    assert "_562" in content or content.startswith(">562")
    assert "*" not in content.replace(">\n", "")


def test_exec_runs_generated_samovar_sh(tmp_path):
    log = tmp_path / ".log"
    log.mkdir()
    script = log / "samovar.sh"
    marker = tmp_path / "ran"
    script.write_text(f"#!/bin/bash\necho ok > '{marker}'\n")
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    result = subprocess.run(
        ["bash", str(REPO / "bin" / "samovar_exec"), "--output_dir", str(tmp_path)],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    assert marker.exists()
    assert "Pipeline execution completed" in result.stdout


def test_exec_short_directory_warns_prepare_flags(tmp_path):
    log = tmp_path / ".log"
    log.mkdir()
    script = log / "samovar.sh"
    script.write_text("#!/bin/bash\nexit 0\n")
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    result = subprocess.run(
        [
            "bash",
            str(REPO / "bin" / "samovar_exec"),
            "-d",
            str(tmp_path),
            "--cores",
            "8",
            "-t",
            "4",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "Pipeline execution completed" in result.stdout
    assert "prepare has priority" in result.stderr
    assert "--cores" in result.stderr
    assert "-t" in result.stderr
    assert str(tmp_path) in result.stdout
