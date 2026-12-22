import argparse
import shutil
from pathlib import Path

import pytest

from samovar.main_config import disk_payload, migrate_legacy, parse_tool_entry
from samovar.tool_spec import (
    apply_translated_flags,
    check_external_flags,
    heavy_db_tool,
    mem_cli_token,
    memory_tool_name,
    parse_flags_translate,
    parse_known_with_custom,
    parse_tool_record,
    record_to_spec,
)


def test_parse_flags_translate_cli_string():
    mapping = parse_flags_translate("--threads:--threads --cores:-t")
    assert mapping["--threads"] == "--threads"
    assert mapping["--cores"] == "-t"


def test_record_roundtrip_object_and_legacy_list():
    rec = parse_tool_record(
        ["", "bash", "/usr/bin/kraken2", "annotator"],
        "kraken2:2.1.3",
    )
    assert rec["exec"]["path"] == "/usr/bin/kraken2"
    assert rec["type"] == "annotator"
    assert rec["lazy-install"]
    assert rec["flags-translate"]["--threads"] == "--threads"
    spec = record_to_spec(rec, "kraken2")
    assert parse_tool_entry(spec, "kraken2")[2].endswith("kraken2")


def test_apply_translated_flags_kaiju():
    extra = apply_translated_flags(
        "",
        name="kaiju",
        canonical={"--threads": 8, "--cores": 8},
    )
    assert "-z 8" in extra
    # 1 is not True: boolean-flag form must not swallow integer thread counts
    one = apply_translated_flags("", name="kaiju", canonical={"--threads": 1})
    assert "-z 1" in one


def test_parse_known_with_custom_accepts_threads():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output_dir")
    args, leftover = parse_known_with_custom(
        parser, ["--output_dir", "out", "--threads", "4"]
    )
    assert leftover == []
    assert int(args.threads) == 4
    assert args.custom_cli_flags.get("--threads") == "4"


def test_disk_payload_does_not_probe_unversioned_tools(monkeypatch):
    def boom(*_args, **_kwargs):
        raise AssertionError("config write probed a tool version")

    monkeypatch.setattr("samovar.tool_spec.probe_tool_version", boom)
    cfg = migrate_legacy(
        {
            "root": "/opt/samovar",
            "tools": {
                "slow": {
                    "exec": {"env": "", "parser": "bash", "path": "/tmp/slow_tool.py"},
                    "type": "reprofiler",
                    "flags": "",
                }
            },
        }
    )
    payload = disk_payload(cfg)
    assert payload["tools"]["slow"]["version"] == "unknown"


def test_disk_payload_versions_tool_keys():
    cfg = migrate_legacy(
        {
            "root": "/opt/samovar",
            "tools": {
                "iss": {
                    "exec": {"env": "", "parser": "bash", "path": "/usr/bin/iss"},
                    "type": "reads_generator",
                    "lazy-install": "pip install insilicoseq",
                    "flags": "",
                    "flags-translate": {"--threads": "--cpus"},
                }
            },
        }
    )
    payload = disk_payload(cfg)
    keys = list(payload["tools"])
    assert any(k == "iss" or str(k).startswith("iss:") for k in keys)
    rec = next(payload["tools"][k] for k in keys if k == "iss" or str(k).startswith("iss:"))
    assert rec["flags-translate"]["--threads"] == "--cpus"
    assert "custom-flags" in payload


def test_check_external_flags_reports_unknown_option(tmp_path):
    exe = tmp_path / "fake-kraken"
    exe.write_text("#!/bin/sh\nprintf 'Unknown option: %s\\n' \"$1\" >&2\nexit 64\n")
    exe.chmod(0o755)
    with pytest.raises(ValueError, match="Unknown option: --not-a-real-flag"):
        check_external_flags(str(exe), "--not-a-real-flag")


def test_check_external_flags_allows_missing_input(tmp_path):
    exe = tmp_path / "fake-kraken"
    exe.write_text("#!/bin/sh\nprintf 'Need to specify input filenames!\\n' >&2\nexit 64\n")
    exe.chmod(0o755)
    check_external_flags(str(exe), "--confidence 0.2")


def test_check_external_flags_skips_missing_binary():
    check_external_flags("/no/such/samovar-tool", "--not-a-real-flag")
    check_external_flags("/path/to/kraken2", "--minK 2 --maxK 10")


def test_mem_cli_token_converts_units_and_flye_is_heavy():
    assert mem_cli_token("megahit", 16000) == f"-m {16000 * 1024 * 1024}"
    assert mem_cli_token("spades", 16000) == "-m 16"
    assert mem_cli_token("spades", 1) == "-m 1"
    assert mem_cli_token("flye", 32000) == "--asm-coverage 40"
    assert mem_cli_token("metaflye", 32000) == "--asm-coverage 40"
    assert mem_cli_token("kaiju", 32000) == ""
    assert mem_cli_token("megahit", 0) == ""
    assert heavy_db_tool("flye")
    assert heavy_db_tool("metaflye")
    assert not heavy_db_tool("megahit")
    assert memory_tool_name("assembly", "--assembler flye --binner anvio") == "flye"
    assert memory_tool_name("assembly", "--assembler megahit") == "assembly"


def test_installed_kraken2_rejects_unknown_flag():
    if not shutil.which("kraken2"):
        pytest.skip("kraken2 is not installed")
    with pytest.raises(ValueError, match="Unknown option"):
        check_external_flags("kraken2", "--not-a-real-flag")
    check_external_flags("kraken2", "--confidence 0.2")


@pytest.mark.parametrize("argv,expected", [([], 42), (["--seed", "0"], 0),
    (["--seed=7", "--seed", "19"], 19)])
def test_contract_seed_override(argv, expected):
    from samovar.tool_spec import seed_from_argv
    assert seed_from_argv(argv, 42) == expected


def test_invalid_contract_seed():
    from samovar.tool_spec import seed_from_argv
    for argv in (["--seed"], ["--seed=wrong"]):
        with pytest.raises(ValueError):
            seed_from_argv(argv, 42)


def test_seed_flags_preserve_missing_tool_defaults():
    from samovar.reads_generators import attach_reads_flags
    from samovar.metagenome_generators import attach_metagenome_flags
    from samovar.reprofilers import attach_reprofiler_flags
    for attach, name in [(attach_reads_flags, 'iss'), (attach_metagenome_flags, 'camisim'),
                         (attach_reprofiler_flags, 'rfc2')]:
        assert 'seed' not in attach(name, {})
        assert attach(name, {'seed': 42, 'extra_flags': '--seed=0'})['seed'] == 0
