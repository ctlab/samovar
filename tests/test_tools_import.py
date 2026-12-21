import json
import stat
from pathlib import Path

import pytest

from samovar.annotators_wrapper import CustomAnnotator, get_annotator_instance
from samovar.main_config import parse_tool_entry
from samovar.paths import write_config, update_config
from samovar.tools_import import (
    format_import_status,
    format_status,
    import_database,
    import_tool,
    main as import_main,
)
from samovar.tool_spec import bare_tool_name


def _tool_row(tools: dict, name: str):
    if name in tools:
        return tools[name]
    for key, value in tools.items():
        if bare_tool_name(key) == name:
            return value
    raise KeyError(name)


def test_ensure_database_download_reuse_and_no_download(tmp_path, monkeypatch, capsys):
    from samovar.paths import load_config

    config = tmp_path / "install.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(config))
    dest = tmp_path / "database with spaces"
    write_config({"databases": {"kraken2": {"tiny": {
        "path": str(dest), "lazy-download": 'mkdir -p "$PREFIX/index"; for f in hash taxo opts; do printf index > "$PREFIX/index/$f.k2d"; done',
    }}}}, also_repo_build=False)
    monkeypatch.setattr("samovar.tools_import.update_config",
                        lambda updates, **kwargs: update_config(updates, also_repo_build=False))
    argv = ["--ensure", "--type", "database", "--tool", "kraken2", "--name", "tiny"]
    assert import_main([*argv, "--no-download"]) == 1
    assert not dest.exists()
    assert import_main(argv) == 0
    first = (dest / "index/hash.k2d").stat().st_mtime_ns
    assert import_main([*argv, "--no-download"]) == 0
    assert (dest / "index/hash.k2d").stat().st_mtime_ns == first
    from samovar.db_spec import lookup_database_record
    assert lookup_database_record(load_config(), "kraken2", "tiny")["path"] == str(dest / "index")
    assert str(dest / "index") in capsys.readouterr().out
    assert import_main(["--ensure", "--no-download", "--type", "database", "--tool", "kraken2",
                        "--name", "existing", "--exec-path", str(dest / "index")]) == 0
    assert lookup_database_record(load_config(), "kraken2", "existing")["path"] == str(dest / "index")


@pytest.mark.parametrize("recipe", ["exit 7", 'printf partial > "$PREFIX/hash.k2d"'])
def test_ensure_database_rejects_failed_or_incomplete_download(tmp_path, monkeypatch, recipe):
    config = tmp_path / "install.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(config))
    write_config({"databases": {"kraken2": {"tiny": {
        "path": str(tmp_path / "db"), "lazy-download": recipe,
    }}}}, also_repo_build=False)
    before = config.read_bytes()
    assert import_main(["--ensure", "--type", "database", "--tool", "kraken2", "-n", "tiny"]) == 1
    assert config.read_bytes() == before


def test_import_metaphlan_records_bowtie_dependencies(tmp_path, monkeypatch):
    metaphlan = tmp_path / "metaphlan"
    metaphlan.write_text("#!/bin/sh\nexit 0\n")
    metaphlan.chmod(metaphlan.stat().st_mode | stat.S_IEXEC)
    bowtie = tmp_path / "bowtie2"
    build = tmp_path / "bowtie2-build"
    for binary in (bowtie, build):
        binary.write_text("#!/bin/sh\nexit 0\n")
        binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    found = {"bowtie2": str(bowtie), "bowtie2-build": str(build)}
    monkeypatch.setattr(
        "samovar.install_ask.companion_executable",
        lambda primary, name: found.get(name, ""),
    )
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    monkeypatch.setattr(
        "samovar.tools_import.update_config",
        lambda updates, also_repo_build=True: update_config(updates, also_repo_build=False),
    )
    assert import_main(["-n", "metaphlan", "-t", "annotator", "--exec-path", str(metaphlan)]) == 0
    tools = json.loads(cfg.read_text())["tools"]
    bowtie_row = parse_tool_entry(_tool_row(tools, "bowtie2"), "bowtie2")
    build_row = parse_tool_entry(_tool_row(tools, "bowtie2-build"), "bowtie2-build")
    assert bowtie_row[2] == str(bowtie.resolve())
    assert bowtie_row[3] == "aligner"
    assert build_row[2] == str(build.resolve())
    assert build_row[3] == "aligner"


def test_import_megahit_records_plain_core(tmp_path, monkeypatch):
    megahit = tmp_path / "megahit"
    core = tmp_path / "megahit_core_no_hw_accel"
    for binary in (megahit, core):
        binary.write_text("#!/bin/sh\nexit 0\n")
        binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    monkeypatch.setattr(
        "samovar.tools_import.update_config",
        lambda updates, also_repo_build=True: update_config(updates, also_repo_build=False),
    )
    assert import_main(["-n", "megahit", "-t", "assembler", "--exec-path", str(megahit)]) == 0
    tools = json.loads(cfg.read_text())["tools"]
    row = parse_tool_entry(_tool_row(tools, "megahit_core_no_hw_accel"), "megahit_core_no_hw_accel")
    assert row[2] == str(core.resolve())
    assert row[3] == "assembler"


def test_import_hybrid_dictionary_is_stored(tmp_path, monkeypatch):
    binary = tmp_path / "myasm"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    assert import_main([
        "-n", "customasm", "-t", "assembler", "--exec-path", str(binary),
        "--hybrid", "illumina=short:pe,ont=long:ont",
    ]) == 0
    tools = json.loads(cfg.read_text())["tools"]
    row = _tool_row(tools, "customasm")
    assert row["hybrid"]["roles"] == {"illumina": "short:pe", "ont": "long:ont"}
    assert import_main([
        "-n", "customasm", "-t", "assembler", "--exec-path", str(binary),
        "--hybrid", "illumina=short:pe; echo hi",
    ]) == 1


def test_import_tool_writes_config(tmp_path, monkeypatch):
    binary = tmp_path / "mykaiju"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    spec = import_tool(
        name="kaiju",
        tool_type="a",
        env="",
        exec_name="kaiju",
        exec_path=str(binary),
        also_repo_build=False,
    )
    assert spec[2] == str(binary.resolve())
    assert spec[3] == "annotator"
    assert spec[1] == "bash"
    tools = json.loads(cfg.read_text())["tools"]
    loaded = parse_tool_entry(_tool_row(tools, "kaiju"), "kaiju")
    assert loaded[2] == spec[2]
    assert loaded[3] == "annotator"


def test_import_cli_conda_prefix(tmp_path, monkeypatch):
    prefix = tmp_path / "env"
    exe = prefix / "bin" / "simulator.py"
    exe.parent.mkdir(parents=True)
    exe.write_text("#!/bin/sh\n")
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    monkeypatch.setattr(
        "samovar.tools_import.update_config",
        lambda updates, also_repo_build=True: update_config(updates, also_repo_build=False),
    )
    rc = import_main(
        [
            "-n",
            "nanosim",
            "--env",
            "conda",
            "--exec",
            "simulator.py",
            "--exec-path",
            str(prefix),
            "--type",
            "meta",
        ]
    )
    assert rc == 0
    row = _tool_row(json.loads(cfg.read_text())["tools"], "nanosim")
    spec = parse_tool_entry(row, "nanosim")
    assert spec[0] == "conda"
    assert spec[3] == "metagenome_generator"
    assert Path(spec[2]).resolve() == prefix.resolve()


def test_import_flags_fifth_slot(tmp_path, monkeypatch):
    binary = tmp_path / "myboil.py"
    binary.write_text("def regenerate(annotation, metadata, config):\n    return {}\n")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    spec = import_tool(
        name="myboil",
        tool_type="table",
        exec_path=str(binary),
        flags="--log-mu 1 --foo bar",
        also_repo_build=False,
    )
    assert spec[3] == "table_reads_generator"
    assert spec[4] == "--log-mu 1 --foo bar"
    raw = _tool_row(json.loads(cfg.read_text())["tools"], "myboil")
    assert isinstance(raw, dict)
    assert raw["flags"] == "--log-mu 1 --foo bar"
    assert "exec" in raw
    spec4 = import_tool(
        name="plain",
        tool_type="table",
        exec_path=str(binary),
        also_repo_build=False,
    )
    assert len(spec4) == 4
    raw4 = _tool_row(json.loads(cfg.read_text())["tools"], "plain")
    assert raw4["flags"] == ""


def test_import_scoring_writes_inputs_slot(tmp_path, monkeypatch):
    script = tmp_path / "counts.py"
    script.write_text("def score(inputs, output_dir, config):\n    return None\n")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    spec = import_tool(
        name="counts",
        tool_type="viz",
        exec_path=str(script),
        also_repo_build=False,
    )
    assert spec[3] == "scoring"
    assert spec[5] == "*annotations"
    raw = _tool_row(json.loads(cfg.read_text())["tools"], "counts")
    assert raw["inputs"] == "*annotations"
    assert raw.get("flags") == ""
    spec2 = import_tool(
        name="table_score",
        tool_type="scoring",
        exec_path=str(script),
        inputs="*annotations/combined_annotation_table.csv",
        flags="--tag t",
        also_repo_build=False,
    )
    assert spec2[4] == "--tag t"
    assert spec2[5] == "*annotations/combined_annotation_table.csv"


def test_import_assembly_groups(tmp_path, monkeypatch):
    from samovar.main_config import normalize_tool_group

    assert normalize_tool_group("assembler") == "assembler"
    assert normalize_tool_group("prodigal") == "gene_caller"
    assert normalize_tool_group("gene-caller") == "gene_caller"
    assert normalize_tool_group("binner-qc") == "binner_qc"
    assert normalize_tool_group("binner-combine") == "binner_combine"
    assert normalize_tool_group("mag-taxonomy") == "mag_taxonomy"
    assert normalize_tool_group("aligner") == "aligner"
    assert normalize_tool_group("mag-quantifier") == "mag_quantifier"
    assert normalize_tool_group("taxon-quantifier") == "taxon_quantifier"
    assert normalize_tool_group("read-assigner") == "read_assigner"
    script = tmp_path / "dummy_assembler.py"
    script.write_text("def main(argv=None):\n    return 0\n")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    spec = import_tool(
        name="megahit",
        tool_type="assembler",
        exec_path=str(script),
        also_repo_build=False,
    )
    assert spec[3] == "assembler"


def test_import_table_scoring_group(tmp_path, monkeypatch):
    from samovar.main_config import normalize_tool_group

    assert normalize_tool_group("table-scoring") == "table_scoring"
    script = tmp_path / "bray_plugin.py"
    script.write_text(
        "def score_table(observed, generated, config):\n"
        "    return {'rank_value': 0.0, 'ok': True}\n"
    )
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    spec = import_tool(
        name="bray_plugin",
        tool_type="table-scoring",
        exec_path=str(script),
        also_repo_build=False,
    )
    assert spec[3] == "table_scoring"
    raw = _tool_row(json.loads(cfg.read_text())["tools"], "bray_plugin")
    assert raw["type"] == "table_scoring"


def test_import_sample_scoring_group(tmp_path, monkeypatch):
    from samovar.main_config import normalize_tool_group

    assert normalize_tool_group("sample-qc") == "sample_scoring"
    script = tmp_path / "qc_plugin.py"
    script.write_text(
        "def score_samples(generated, reference, config=None):\n"
        "    return {'s1': 1.0}\n"
    )
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    spec = import_tool(
        name="qc_plugin",
        tool_type="sample-score",
        exec_path=str(script),
        also_repo_build=False,
    )
    assert spec[3] == "sample_scoring"
    raw = _tool_row(json.loads(cfg.read_text())["tools"], "qc_plugin")
    assert raw["type"] == "sample_scoring"


def test_import_sample_filtering_group(tmp_path, monkeypatch):
    from samovar.main_config import normalize_tool_group

    assert normalize_tool_group("sample-filter") == "sample_filtering"
    script = tmp_path / "filt_plugin.py"
    script.write_text(
        "def filter_samples(table, scores, config=None):\n"
        "    return table\n"
    )
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    spec = import_tool(
        name="filt_plugin",
        tool_type="sample-filter",
        exec_path=str(script),
        also_repo_build=False,
    )
    assert spec[3] == "sample_filtering"
    raw = _tool_row(json.loads(cfg.read_text())["tools"], "filt_plugin")
    assert raw["type"] == "sample_filtering"


def test_imported_annotator_invokes_binary_not_custom_sh(tmp_path):
    script = tmp_path / "clf"
    script.write_text("#!/bin/sh\nexit 0\n")
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    inst = get_annotator_instance(
        "clf",
        {
            "run_name": "clf",
            "type": "clf",
            "cmd": str(script),
            "db_path": "/db",
            "threads": 4,
        },
        {},
    )
    assert isinstance(inst, CustomAnnotator)
    cmd = inst.get_snakemake_shell_cmd("a_R1.fastq", "a_R2.fastq", ["/tmp/out.out"])
    assert "custom.sh" not in cmd
    assert str(script) in cmd
    assert "-i a_R1.fastq" in cmd
    assert "-d /db" in cmd
    assert "-p clf" not in cmd


def test_nonexecutable_annotator_is_named_before_launch(tmp_path, capsys):
    script = tmp_path / "const562.py"
    script.write_text("#!/usr/bin/env python3\n")
    script.chmod(0o644)
    cfg = tmp_path / "config.json"
    from samovar.paths import write_config

    import os
    old = os.environ.get("SAMOVAR_CONFIG")
    os.environ["SAMOVAR_CONFIG"] = str(cfg)
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    try:
        import_tool(
            name="const562",
            tool_type="annotator",
            exec_path=str(script),
            also_repo_build=False,
        )
    finally:
        if old is None:
            os.environ.pop("SAMOVAR_CONFIG", None)
        else:
            os.environ["SAMOVAR_CONFIG"] = old
    warning = capsys.readouterr().err
    assert "Permission denied" in warning
    assert str(script) in warning
    from samovar.config import _portable_annotator_cmd

    os.environ["SAMOVAR_CONFIG"] = str(cfg)
    try:
        with pytest.raises(PermissionError, match="Permission denied") as named:
            _portable_annotator_cmd("const562")
        assert str(script) in str(named.value)
        with pytest.raises(PermissionError, match="Permission denied") as launched:
            get_annotator_instance(
                "const562",
                {
                    "run_name": "c562",
                    "type": "const562",
                    "cmd": "const562",
                    "db_path": ".",
                    "threads": 1,
                },
                {},
            )
        assert str(script) in str(launched.value)
    finally:
        if old is None:
            os.environ.pop("SAMOVAR_CONFIG", None)
        else:
            os.environ["SAMOVAR_CONFIG"] = old


def test_custom_annotator_appends_extra_flags(tmp_path):
    script = tmp_path / "clf"
    script.write_text("#!/bin/sh\nexit 0\n")
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    inst = get_annotator_instance(
        "clf",
        {
            "run_name": "clf",
            "type": "clf",
            "cmd": str(script),
            "db_path": "/db",
            "threads": 2,
            "extra": "--confidence 0.1 --keep-tmp",
        },
        {},
    )
    cmd = inst.get_snakemake_shell_cmd("a_R1.fastq", "a_R2.fastq", ["/tmp/out.out"])
    assert cmd.rstrip().endswith("--confidence 0.1 --keep-tmp")


def test_prepare_merges_import_and_launch_annotator_flags(tmp_path, monkeypatch):
    from samovar.config import PipelineConfig
    from samovar.paths import write_config
    from samovar.tools_import import import_tool

    binary = tmp_path / "myclf.py"
    binary.write_text("#!/usr/bin/env python3\n")
    binary.chmod(0o755)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    import_tool(
        name="myclf",
        tool_type="annotator",
        exec_path=str(binary),
        flags="--confidence 0.1",
        also_repo_build=False,
    )
    (tmp_path / "reads").mkdir()
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "cmd_myclf-test": [["myclf /db --threads 8"]],
            "tool_flags": [
                ["myclf", "--keep-tmp"],
                ["annotator", "--global-ann"],
            ],
        },
    )()
    config = PipelineConfig.from_args(args)
    assert len(config.annotators) == 1
    extra = config.annotators[0].extra or ""
    assert "--confidence 0.1" in extra
    assert "--threads 8" in extra
    assert "--keep-tmp" in extra
    assert "--global-ann" in extra
    yaml_text = Path(config.generate_configs(str(tmp_path / "out"))["init_annotator"]).read_text()
    assert "--confidence 0.1" in yaml_text
    assert "--keep-tmp" in yaml_text


def test_import_flags_translate_and_lazy_install(tmp_path, monkeypatch):
    binary = tmp_path / "myboil.py"
    binary.write_text("def regenerate(annotation, metadata, config):\n    return {}\n")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    import_tool(
        name="myboil",
        tool_type="table",
        exec_path=str(binary),
        flags="--log-mu 1",
        flags_translate="--threads:--n-jobs --cores:--n-jobs",
        lazy_install="pip install myboil",
        version="1.2.3",
        also_repo_build=False,
    )
    tools = json.loads(cfg.read_text())["tools"]
    assert "myboil:1.2.3" in tools
    rec = tools["myboil:1.2.3"]
    assert rec["lazy-install"] == "pip install myboil"
    assert rec["flags-translate"]["--threads"] == "--n-jobs"
    assert rec["type"] == "table_reads_generator"


def test_import_mem_flag_uses_flags_translate(tmp_path, monkeypatch):
    from samovar.tools_import import build_parser

    binary = tmp_path / "megahit"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(0o755)
    other = tmp_path / "mytool"
    other.write_text("#!/bin/sh\nexit 0\n")
    other.chmod(0o755)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    parsed = build_parser().parse_args(
        ["-n", "megahit", "-t", "assembler", "--exec-path", str(binary), "--mem", "16G"]
    )
    assert parsed.mem_mb == 16384
    import_tool(
        name="megahit",
        tool_type="assembler",
        exec_path=str(binary),
        mem_mb=parsed.mem_mb,
        also_repo_build=False,
    )
    rec = json.loads(cfg.read_text())["tools"]
    stored = next(iter(rec.values()))
    assert f"-m {16384 * 1024 * 1024}" in stored["flags"]
    with pytest.raises(ValueError, match="no --mem_mb"):
        import_tool(
            name="mytool",
            tool_type="annotator",
            exec_path=str(other),
            mem_mb=2048,
            also_repo_build=False,
        )
    import_tool(
        name="mytool",
        tool_type="annotator",
        exec_path=str(other),
        mem_mb=2048,
        flags_translate="--mem_mb:--memory@mb",
        also_repo_build=False,
    )
    rec = json.loads(cfg.read_text())["tools"]
    mytool = next(value for key, value in rec.items() if key.startswith("mytool"))
    assert "--memory 2048" in mytool["flags"]


def test_import_pytest_blocks_bad_table_tool(tmp_path, monkeypatch):
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    monkeypatch.setattr(
        "samovar.tools_import.update_config",
        lambda updates, also_repo_build=True: update_config(updates, also_repo_build=False),
    )
    bad = tmp_path / "nope.py"
    bad.write_text("def regenerate(data, metadata, config):\n    return 1\n")
    rc = import_main(
        [
            "-n",
            "nope",
            "--type",
            "table",
            "--exec-path",
            str(bad),
            "--pytest",
        ]
    )
    assert rc != 0
    loaded = json.loads(cfg.read_text())
    assert "nope" not in (loaded.get("tools") or {})


def test_import_pytest_accepts_identity_table(tmp_path, monkeypatch):
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    monkeypatch.setattr(
        "samovar.tools_import.update_config",
        lambda updates, also_repo_build=True: update_config(updates, also_repo_build=False),
    )
    good = Path(__file__).resolve().parents[1] / "src" / "samovar" / "baselines" / "identity_table.py"
    rc = import_main(
        [
            "-n",
            "echo_tab",
            "--type",
            "table",
            "--exec-path",
            str(good),
            "--pytest",
        ]
    )
    assert rc == 0
    spec = parse_tool_entry(_tool_row(json.loads(cfg.read_text())["tools"], "echo_tab"), "echo_tab")
    assert spec[3] == "table_reads_generator"


def test_contract_pytest_uses_configured_python(tmp_path, monkeypatch):
    from samovar import tool_contracts
    monkeypatch.setattr("samovar.paths.python_path", lambda: "/configured/python")
    monkeypatch.setattr(tool_contracts, "_contract_repo_root", lambda: tmp_path)
    tests = tmp_path / "tests"
    tests.mkdir()
    (tests / "test_tool_contracts.py").write_text("def test_dummy(): pass\n")
    captured = {}
    def fake_run(command, **kwargs):
        captured["command"] = command
        return __import__("subprocess").CompletedProcess(command, 0, stdout="passed", stderr="")
    monkeypatch.setattr(tool_contracts.subprocess, "run", fake_run)
    monkeypatch.setitem(tool_contracts.GROUP_TO_TESTNODE, "annotator", "tests/test_tool_contracts.py::test_dummy")
    tool_contracts.run_contract_pytest(str(tmp_path / "tool.py"), "annotator")
    assert captured["command"][:3] == ["/configured/python", "-m", "pytest"]


def test_import_pytest_maps_every_importable_group_to_one_contract_test():
    """``samovar tools import --pytest`` must hit exactly one contract test per group."""
    from samovar.main_config import TOOL_GROUPS
    from samovar.tool_contracts import GROUP_TO_TESTNODE, _contract_repo_root, default_tool_path

    skip = {"runtime", "compiler", "workflow"}
    missing = [g for g in TOOL_GROUPS if g not in skip and g not in GROUP_TO_TESTNODE]
    extra = [g for g in GROUP_TO_TESTNODE if g not in TOOL_GROUPS]
    assert missing == [], f"import --pytest has no contract test for {missing}"
    assert extra == [], f"GROUP_TO_TESTNODE has unknown groups {extra}"

    root = _contract_repo_root()
    src = (root / "tests" / "test_tool_contracts.py").read_text(encoding="utf-8")
    for group, node in GROUP_TO_TESTNODE.items():
        rel, func = node.split("::", 1)
        assert (root / rel).is_file(), f"{group}: missing {rel}"
        assert f"def {func}(" in src, f"{group}: {func} not defined in {rel}"
        assert default_tool_path(group).is_file(), f"{group}: baseline/example dest missing"




BIB_ONE = """@article{toyA2024,
  title={Toy annotator A},
  author={Doe, Jane},
  year={2024},
  journal={None}
}
"""

BIB_TWO = """@article{toyB2024,
  title={Toy annotator B},
  year={2024}
}
@inproceedings{toyBtalk,
  title={Talk},
  year={2023}
}
"""


def test_import_inline_bibtex_writes_registry_and_record(tmp_path, monkeypatch):
    binary = tmp_path / "myclf"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    spec = import_tool(
        name="myclf",
        tool_type="annotator",
        exec_path=str(binary),
        bibtex=[BIB_ONE],
        also_repo_build=False,
    )
    assert spec[3] == "annotator"
    rec = _tool_row(json.loads(cfg.read_text())["tools"], "myclf")
    assert rec["citation"] == ["myclf_toyA2024.bib"]
    registry = json.loads((tmp_path / "cite" / "citations.json").read_text())
    assert registry["myclf"] == ["myclf_toyA2024.bib"]
    assert "@article{toyA2024" in (tmp_path / "cite" / "myclf_toyA2024.bib").read_text()


def test_import_bibtex_file_and_idempotent_merge(tmp_path, monkeypatch):
    binary = tmp_path / "other"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    bib = tmp_path / "paper.bib"
    bib.write_text(BIB_TWO)
    extra = tmp_path / "note.txt"
    extra.write_text("@misc{note, title={Note}, year={2020}}\n")
    import_tool(
        name="other",
        tool_type="annotator",
        exec_path=str(binary),
        bibtex_file=[str(bib), str(extra)],
        also_repo_build=False,
    )
    import_tool(
        name="other",
        tool_type="annotator",
        exec_path=str(binary),
        bibtex_file=[str(bib)],
        also_repo_build=False,
    )
    rec = _tool_row(json.loads(cfg.read_text())["tools"], "other")
    assert rec["citation"] == ["other_paper.bib", "other_note.txt"]
    registry = json.loads((tmp_path / "cite" / "citations.json").read_text())
    assert registry["other"] == ["other_paper.bib", "other_note.txt"]
    linked = tmp_path / "cite" / "other_paper.bib"
    assert linked.is_file() or linked.is_symlink()
    assert "toyB2024" in linked.read_text()


def test_import_citations_do_not_drop_other_tools(tmp_path, monkeypatch):
    a = tmp_path / "a.py"
    a.write_text("#!/bin/sh\n")
    b = tmp_path / "b.py"
    b.write_text("#!/bin/sh\n")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    import_tool(
        name="alpha",
        tool_type="annotator",
        exec_path=str(a),
        bibtex=[BIB_ONE],
        also_repo_build=False,
    )
    import_tool(
        name="beta",
        tool_type="annotator",
        exec_path=str(b),
        bibtex=["@article{beta, title={B}, year={2021}}\n"],
        also_repo_build=False,
    )
    registry = json.loads((tmp_path / "cite" / "citations.json").read_text())
    assert "alpha" in registry and "beta" in registry
    assert registry["alpha"] == ["alpha_toyA2024.bib"]


def test_import_cli_bibtex_and_file(tmp_path, monkeypatch):
    binary = tmp_path / "cli_tool"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    monkeypatch.setattr(
        "samovar.tools_import.update_config",
        lambda updates, also_repo_build=True: update_config(updates, also_repo_build=False),
    )
    bib = tmp_path / "fromfile.bib"
    bib.write_text("@article{fromfile, title={F}, year={2019}}\n")
    rc = import_main(
        [
            "-n",
            "cli_tool",
            "--type",
            "annotator",
            "--exec-path",
            str(binary),
            "--bibtex",
            BIB_ONE,
            "--bibtex-file",
            str(bib),
        ]
    )
    assert rc == 0
    rec = _tool_row(json.loads(cfg.read_text())["tools"], "cli_tool")
    assert "cli_tool_toyA2024.bib" in rec["citation"]
    assert "cli_tool_fromfile.bib" in rec["citation"]


def test_import_without_bibtex_leaves_existing_cli(tmp_path, monkeypatch):
    """Database import still works when citation flags are unused."""
    from samovar.tools_import import import_database

    db = tmp_path / "idx"
    db.write_text("x")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}, "databases": {}}, also_repo_build=False)
    rec = import_database(
        name="toy",
        tool="kraken2",
        exec_path=str(db),
        also_repo_build=False,
    )
    assert rec["path"]
    assert (tmp_path / "cite" / "citations.json").is_file() is False


def test_prepare_used_citations_includes_imported_bibtex(tmp_path, monkeypatch):
    from samovar.citations import write_used_citations
    from samovar.config import AnnotatorConfig, PipelineConfig

    binary = tmp_path / "myclf"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    import_tool(
        name="myclf",
        tool_type="annotator",
        exec_path=str(binary),
        bibtex=[BIB_ONE],
        also_repo_build=False,
    )
    out = tmp_path / "run"
    pipe = PipelineConfig()
    pipe.output_dir = str(out)
    pipe.annotators = [
        AnnotatorConfig(run_name="myclf", type="myclf", db_path="/db", cmd=str(binary)),
    ]
    pipe.reads_generator = "iss"
    pipe.run_multiqc = False
    pipe.export_corrector = "off"
    pipe.scoring_tools = []
    path = write_used_citations(pipe, out)
    text = path.read_text()
    assert "Toy annotator A" in text
    assert "myclf" in text


def test_tools_status_ok_for_binary_in_another_conda_env(tmp_path, monkeypatch):
    """samovar tools --status must treat a recorded conda prefix as present."""
    import shutil as _shutil

    prefix = tmp_path / "envs" / "centrifuge"
    binary = prefix / "bin" / "centrifuge"
    binary.parent.mkdir(parents=True)
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(0o755)
    cfg = {
        "tools": {
            "centrifuge": ["conda", "", str(prefix), "annotator"],
        }
    }
    monkeypatch.setattr("samovar.paths.load_config", lambda: cfg)
    real_which = _shutil.which

    def fake_which(cmd, path=None):
        if cmd == "centrifuge":
            return None
        return real_which(cmd, path=path)

    monkeypatch.setattr("samovar.paths.shutil.which", fake_which)
    text = format_status(cfg)
    resolved = str(binary.resolve())
    assert f"centrifuge\tannotator\tok\t{resolved}" in text
    optional = text.split("Optional:", 1)[1]
    line = next(
        row
        for row in optional.splitlines()
        if row.strip().startswith("[") and "centrifuge" in row
    )
    assert line.strip().startswith("[ok")
    assert resolved in line


def test_import_status_lists_tools_and_databases(tmp_path, monkeypatch, capsys):
    binary = tmp_path / "mykaiju"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    db = tmp_path / "kraken2_db"
    db.mkdir()
    for marker in ("hash.k2d", "taxo.k2d", "opts.k2d"):
        (db / marker).write_text("index")
    cfg_path = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg_path))
    write_config({"root": str(tmp_path), "tools": {}, "databases": {}}, also_repo_build=False)
    import_tool(
        name="kaiju",
        tool_type="annotator",
        env="",
        exec_name="kaiju",
        exec_path=str(binary),
        also_repo_build=False,
    )
    import_database(
        name="phage_test",
        tool="kraken2",
        exec_path=str(db),
        also_repo_build=False,
    )
    assert import_main(["status"]) == 0
    out = capsys.readouterr().out
    assert out == format_status() + "\n"
    assert "Required:" in out
    assert "Databases" in out
    tool_line = next(line for line in out.splitlines() if line.endswith(str(binary.resolve())))
    assert "\tannotator\tok\t" in tool_line
    assert f"kraken2\tphage_test\tok\t{db.resolve()}" in out
    listed = format_import_status(
        {
            "databases": {
                "kraken2": {
                    "phage_test": {
                        "path": str(db),
                        "flags": "--memory-mapping",
                        "url": "https://example.test/db.tar.gz",
                        "lazy-download": "echo rebuild",
                        "type": "database",
                    }
                }
            }
        }
    )
    assert "kraken2\tphage_test\tok\t" in listed
    assert "--memory-mapping" in listed
    assert "https://example.test/db.tar.gz" in listed
    assert listed.rstrip().endswith("\tyes")


def _help_binary(path: Path, text: str) -> None:
    path.write_text(f"#!/bin/sh\nprintf '%s\\n' {text!r}\nexit 0\n")
    path.chmod(path.stat().st_mode | stat.S_IEXEC)


def test_import_warns_when_help_lacks_samovar_flags(tmp_path, monkeypatch, capsys):
    binary = tmp_path / "k2alt"
    _help_binary(binary, "usage: --db NAME --output FILE")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    monkeypatch.setenv("SAMOVAR_ROOT", str(tmp_path))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    import_tool(
        name="k2alt",
        tool_type="a",
        env="",
        exec_name="k2alt",
        exec_path=str(binary),
        also_repo_build=False,
    )
    err = capsys.readouterr().err
    assert "does not list -i and -o" in err
    assert "--flags-translate" in err


def test_import_flags_translate_skips_help_warning(tmp_path, monkeypatch, capsys):
    binary = tmp_path / "k2alt"
    _help_binary(binary, "usage: --db NAME --output FILE")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    monkeypatch.setenv("SAMOVAR_ROOT", str(tmp_path))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    import_tool(
        name="k2alt",
        tool_type="a",
        env="",
        exec_name="k2alt",
        exec_path=str(binary),
        flags_translate="--output:-o",
        also_repo_build=False,
    )
    assert "does not list" not in capsys.readouterr().err
    assert "(none)" in format_import_status({})


@pytest.mark.optional
def test_import_pytest_annotator_uses_db_path(tmp_path, monkeypatch, capsys):
    stub = tmp_path / "dbstub.sh"
    stub.write_text(
        "#!/usr/bin/env bash\n"
        "set -eu\n"
        'I=""; D=""; O=""\n'
        'while [[ $# -gt 0 ]]; do\n'
        '  case "$1" in\n'
        '    -i) I=$2; shift 2;;\n'
        '    -d) D=$2; shift 2;;\n'
        '    -o) O=$2; shift 2;;\n'
        "    *) if [[ $# -ge 2 ]]; then shift 2; else shift; fi;;\n"
        "  esac\n"
        "done\n"
        '[[ -f "$D/db.marker" ]] || { echo "ERROR: database not found in -d \'$D\'" >&2; exit 2; }\n'
        "{ printf 'seq\\ttaxID\\n'; awk 'NR%4==1{sub(/^@/,\"\");print $1\"\\t562\"}' \"$I\"; } > \"$O\"\n"
    )
    stub.chmod(stub.stat().st_mode | stat.S_IEXEC)
    db = tmp_path / "stubdb"
    db.mkdir()
    (db / "db.marker").write_text("ok\n")
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    monkeypatch.setenv("SAMOVAR_ROOT", str(tmp_path))
    monkeypatch.delenv("SAMOVAR_CONTRACT_DB", raising=False)
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    blocked = import_main(
        ["-n", "dbstub", "-t", "annotator", "--exec-path", str(stub), "--pytest"]
    )
    assert blocked == 1
    assert "contract needs a DB" in capsys.readouterr().err
    ok = import_main(
        [
            "-n",
            "dbstub",
            "-t",
            "annotator",
            "--exec-path",
            str(stub),
            "--db-path",
            str(db),
            "--pytest",
        ]
    )
    text = capsys.readouterr()
    assert ok == 0, text.err + text.out
    stored = json.loads(cfg.read_text())
    assert "dbstub" in stored["tools"] or any(
        str(key).startswith("dbstub") for key in stored["tools"]
    )



def test_import_camisim_checkout(tmp_path, monkeypatch):
    from samovar.tools_import import import_tool
    from samovar.main_config import iter_tools, tool_path
    from samovar.paths import load_config

    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    checkout = tmp_path / "CAMISIM"
    checkout.mkdir()
    (checkout / "main.nf").write_text("workflow {}\n")
    import_tool(name="camisim", tool_type="metagenome_generator", exec_path=str(checkout))
    assert tool_path(iter_tools(load_config())["camisim"], "camisim") == str(checkout)


def test_reserved_builtin_names_are_rejected_and_remove_deletes_them(tmp_path, monkeypatch):
    from samovar.main_config import apply_legacy_updates, set_tool
    from samovar.paths import _merge_existing_config, load_config
    from samovar.reprofilers import resolve_reprofiler

    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    script = tmp_path / "adapter.py"
    script.write_text(
        "def reprofile(regenerated, ground_truth, initial, config):\n"
        "    return {'tables': {}}\n",
        encoding="utf-8",
    )
    write_config(
        {"root": str(tmp_path), "tools": {"keep": ["", "bash", "/bin/true", "annotator"]}},
        also_repo_build=False,
    )
    reserved = (
        ("linear", "ml", "linear"),
        ("logistic", "ml", "linear"),
        ("rf", "reprofiler", "random_forest"),
        ("mantel", "concordance", "mantel"),
        ("direct", "table", "direct"),
        ("top", "sample-filter", "top"),
        ("bray_curtis", "sample-score", "bray_curtis"),
        ("illumina", "reads", "art"),
    )
    for name, typ, canon in reserved:
        with pytest.raises(ValueError, match="reserved") as caught:
            import_tool(name=name, tool_type=typ, exec_path=str(script), also_repo_build=False)
        assert canon in str(caught.value)
        assert import_main(["-n", name, "-t", typ, "--exec-path", str(script)]) == 1
    import_tool(name="linear_marker", tool_type="ml", exec_path=str(script), also_repo_build=False)
    import_tool(name="iss", tool_type="reads", exec_path=str(script), also_repo_build=False)
    assert resolve_reprofiler("linear_marker") == ("custom", "linear_marker")
    assert resolve_reprofiler("linear") == ("builtin", "linear")
    loaded = load_config()
    set_tool(loaded, "linear", path=str(script), group="reprofiler")
    set_tool(loaded, "linear:1", path=str(script), group="reprofiler")
    write_config(loaded, also_repo_build=False)
    assert import_main(["--remove", "-n", "linear"]) == 0
    stored = json.loads(cfg.read_text())["tools"]
    bare = {bare_tool_name(key) for key in stored}
    assert "linear" not in bare
    assert {"keep", "linear_marker", "iss"} <= bare
    assert import_main(["--remove", "-n", "linear"]) == 1
    memory = {
        "tools": {
            "linear": ["", "bash", str(script), "reprofiler"],
            "keep": ["", "bash", "/bin/true", "annotator"],
        }
    }
    apply_legacy_updates(memory, {"tools": {"linear": None}})
    assert "linear" not in memory["tools"] and "keep" in memory["tools"]
    disk = tmp_path / "disk.json"
    disk.write_text(
        json.dumps({
            "tools": {
                "linear": ["", "bash", str(script), "reprofiler"],
                "keep": ["", "bash", "/bin/true", "annotator"],
            }
        }),
        encoding="utf-8",
    )
    merged = _merge_existing_config(
        disk, {"tools": {"keep": memory["tools"]["keep"]}}, replace_tools=True
    )
    merged_bare = {bare_tool_name(key) for key in merged["tools"]}
    assert "linear" not in merged_bare and "keep" in merged_bare
def test_import_pytest_does_not_change_non_executable_tool_permissions(tmp_path, monkeypatch):
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    monkeypatch.setattr(
        "samovar.tools_import.update_config",
        lambda updates, also_repo_build=True: update_config(updates, also_repo_build=False),
    )
    binary = tmp_path / "native-tool"
    binary.write_text("#!/bin/sh\nexit 0\n")
    before = binary.stat().st_mode
    rc = import_main([
        "-n", "native_assembler", "--type", "assembler",
        "--exec-path", str(binary), "--pytest",
    ])
    assert rc != 0
    assert binary.stat().st_mode == before
    assert "native_assembler" not in (json.loads(cfg.read_text()).get("tools") or {})


def test_import_contract_exercises_flag_enabled_confidence(tmp_path, monkeypatch, capsys):
    from samovar.paths import write_config

    config = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(config))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    tool = tmp_path / "score_flag.py"
    tool.write_text(
        "from pathlib import Path\n"
        "def main(argv):\n"
        "    rows = 'seq\\ttaxID\\ttaxID_confidence\\nr0\\t562\\tbroken\\n' if '--emit-score' in argv "
        "else 'seq\\ttaxID\\nr0\\t562\\n'\n"
        "    Path(argv[argv.index('-o') + 1]).write_text(rows)\n"
    )
    tool.chmod(0o755)
    before = config.read_bytes()
    assert import_main(["--name", "score_flag", "--type", "annotator", "--exec-path", str(tool),
                        "--flags=--emit-score", "--pytest"]) == 1
    assert "Invalid native score" in capsys.readouterr().err
    assert config.read_bytes() == before
