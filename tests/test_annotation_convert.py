from __future__ import annotations

from pathlib import Path

import pandas as pd

from samovar.abundance import n_sample_columns
from samovar.annotation_convert import (
    convert_annotation,
    formats_from_prepare_args,
    main as convert_main,
    parse_export_formats,
)
from samovar.parse_annotators import Annotation
from samovar.paths import write_config
from samovar.tools_import import import_tool

from tests.test_kreport import write_mini_taxdump


def _ann_dir(tmp_path: Path) -> Path:
    ann = tmp_path / "ann"
    ann.mkdir()
    pd.DataFrame(
        {
            "seq": ["a", "b", "c"],
            "taxID_kaiju_0": [562, 562, 9606],
            "taxID_kraken2_0": [562, 9606, 9606],
        }
    ).to_csv(ann / "1.annotation.csv", index=False)
    return ann


def test_annotation_to_abundance_method():
    df = pd.DataFrame(
        {
            "seq": ["a", "b", "c"],
            "taxID_kaiju_0": ["562", "562", "9606"],
            "sample": ["1", "1", "1"],
        }
    )
    obj = Annotation.from_long_table(df)
    tables = obj.to_abundance()
    assert "kaiju" in tables
    kaiju = tables["kaiju"]
    assert "taxid" in kaiju.columns
    assert n_sample_columns(kaiju)
    assert int(kaiju[kaiju["taxid"].astype(str) == "562"]["N_1"].iloc[0]) == 2
    scaled = obj.to_abundance(n_reads=100)
    n1 = n_sample_columns(scaled["kaiju"])[0]
    assert int(scaled["kaiju"][n1].sum()) == 100
    long = obj.to("annotation")
    assert any(str(c).startswith("taxID") for c in long.columns)


def test_convert_cli_annotation_to_abundance(tmp_path):
    ann = _ann_dir(tmp_path)
    dest = tmp_path / "abund"
    rc = convert_main(["-i", str(ann), "-o", str(dest), "--to", "abundance"])
    assert rc == 0
    csvs = list(dest.glob("*.csv"))
    assert csvs
    kaiju = pd.read_csv(next(p for p in csvs if "kaiju" in p.name))
    assert "taxid" in kaiju.columns
    assert n_sample_columns(kaiju)


def test_convert_custom_converter(tmp_path, monkeypatch):
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    script = tmp_path / "toyconv.py"
    script.write_text(
        "from pathlib import Path\n"
        "from samovar.parse_annotators import Annotation\n"
        "\n"
        "def dump(annotation, dest, config):\n"
        "    dest = Path(dest)\n"
        "    dest.parent.mkdir(parents=True, exist_ok=True)\n"
        "    tables = annotation.to_abundance()\n"
        "    dest.write_text(','.join(tables) + '\\n')\n"
        "    return dest\n"
        "\n"
        "def load(path, config):\n"
        "    return Annotation.from_abundance_tables({})\n"
    )
    import_tool(
        name="toyfmt",
        tool_type="annotation-converter",
        exec_path=str(script),
        also_repo_build=False,
    )
    ann = _ann_dir(tmp_path)
    dest = tmp_path / "out.toy"
    written = convert_annotation(ann, dest, dest_format="toyfmt")
    assert Path(written).read_text().strip()
    assert "kaiju" in Path(written).read_text()


def test_convert_cli_annotation_to_kraken2(tmp_path, monkeypatch):
    monkeypatch.setenv("SAMOVAR_CACHE_DIR", str(tmp_path / "cache"))
    dump = write_mini_taxdump(tmp_path / "taxdump")
    ann = _ann_dir(tmp_path)
    dest = tmp_path / "kreports"
    rc = convert_main(
        ["-i", str(ann), "-o", str(dest), "--to", "kraken2", "--taxdump", str(dump)]
    )
    assert rc == 0
    reports = list(dest.rglob("*.kreport"))
    assert reports
    text = reports[0].read_text()
    parts = text.strip().splitlines()[0].split("\t")
    assert len(parts) == 6
    assert any("Escherichia" in p.read_text() for p in reports)


def test_convert_to_kraken2_mpa(tmp_path, monkeypatch):
    monkeypatch.setenv("SAMOVAR_CACHE_DIR", str(tmp_path / "cache"))
    dump = write_mini_taxdump(tmp_path / "taxdump")
    ann = _ann_dir(tmp_path)
    dest = tmp_path / "mpa"
    written = convert_annotation(
        ann, dest, dest_format="kraken2-mpa", taxdump=str(dump)
    )
    mpa_files = list(Path(written).rglob("*.mpa"))
    assert mpa_files
    assert "d__Bacteria" in mpa_files[0].read_text()
    assert "s__Escherichia_coli" in mpa_files[0].read_text()


def test_convert_cli_annotation_to_cami(tmp_path, monkeypatch):
    monkeypatch.setenv("SAMOVAR_CACHE_DIR", str(tmp_path / "cache"))
    dump = write_mini_taxdump(tmp_path / "taxdump")
    ann = _ann_dir(tmp_path)
    dest = tmp_path / "profiles"
    rc = convert_main(
        ["-i", str(ann), "-o", str(dest), "--to", "cami", "--taxdump", str(dump)]
    )
    assert rc == 0
    from tests.test_cami_profile import assert_rfc

    profiles = list(dest.glob("*.profile"))
    assert profiles
    for path in profiles:
        text = path.read_text()
        assert_rfc(text)
        assert "@Version:0.10.0" in text
        assert "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE" in text
        assert "2|||||561|562" in text


def test_convert_abundance_to_cami(tmp_path, monkeypatch):
    monkeypatch.setenv("SAMOVAR_CACHE_DIR", str(tmp_path / "cache"))
    dump = write_mini_taxdump(tmp_path / "taxdump")
    table = tmp_path / "kaiju.csv"
    pd.DataFrame({"taxid": [562, 0], "N_1": [4, 1]}).to_csv(table, index=False)
    dest = tmp_path / "sample.profile"
    written = convert_annotation(
        table,
        dest,
        source_format="abundance",
        dest_format="bioboxes",
        taxdump=str(dump),
    )
    text = Path(written).read_text()
    from tests.test_cami_profile import assert_rfc

    assert_rfc(text)
    assert "@SampleID:1" in text


def test_parse_export_formats_aliases():
    assert parse_export_formats("mpa", "cami", "kreport") == [
        "kraken2_mpa",
        "cami",
        "kraken2",
    ]
    assert parse_export_formats("cami,mpa", ["abundance"]) == ["cami", "kraken2_mpa", "abundance"]
    import argparse

    args = argparse.Namespace(to_mpa=True, to_cami=True, export_to=["kraken2"])
    assert formats_from_prepare_args(args) == ["kraken2", "kraken2_mpa", "cami"]


def test_convert_cli_multiple_to(tmp_path, monkeypatch):
    monkeypatch.setenv("SAMOVAR_CACHE_DIR", str(tmp_path / "cache"))
    dump = write_mini_taxdump(tmp_path / "taxdump")
    ann = _ann_dir(tmp_path)
    dest = tmp_path / "exports"
    rc = convert_main(
        [
            "-i",
            str(ann),
            "-o",
            str(dest),
            "--to",
            "cami",
            "--to",
            "mpa",
            "--taxdump",
            str(dump),
        ]
    )
    assert rc == 0
    assert list((dest / "cami").glob("*.profile"))
    assert list((dest / "kraken2_mpa").rglob("*.mpa"))


def _dump_for_conversion(root, ids, merged=(), deleted=()):
    root.mkdir()
    (root / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n" + "".join(
        f"{i}\t|\t1\t|\tspecies\t|\n" for i in ids))
    (root / "merged.dmp").write_text("".join(f"{i}\t|\t{j}\t|\n" for i, j in merged))
    (root / "delnodes.dmp").write_text("".join(f"{i}\t|\n" for i in deleted))
    (root / "VERSION").write_text("same-label\n")
    return root


def _forward_history(target, sources):
    import hashlib
    import json

    digest = hashlib.sha256()
    for name in ("merged.dmp", "delnodes.dmp", "nodes.dmp"):
        digest.update(name.encode())
        digest.update((target / name).read_bytes())
    path = target / "history.json"
    data = {"schema": "ncbi-forward-v1", "target_sha256": digest.hexdigest(), "evidence": "test fixture",
            "sources": {hashlib.sha256((root / "nodes.dmp").read_bytes()).hexdigest(): mapping
                        for root, mapping in sources.items()}}
    path.write_text(json.dumps(data))
    return ["--taxdump-history", str(path)]


def test_reconcile_each_annotation_release(tmp_path):
    import csv

    left = _dump_for_conversion(tmp_path / "left", [11, 12])
    right = _dump_for_conversion(tmp_path / "right", [17])
    target = _dump_for_conversion(tmp_path / "new", [12, 17], [(11, 14), (14, 17)])
    raw, out = tmp_path / "raw.csv", tmp_path / "converted.tsv"
    raw.write_text("seq,sample,true,taxID_A_0,taxID_A_0_confidence,feat_A_0_length,taxID_B_1\n"
                   '"a,b",01,11,11,0.70,11,17\nb,NA,12,12,,11,0\nc,NA,,11,,11,\n')
    opts = ["--from", "annotation", "--to", "annotation", "-i", str(raw), "-o", str(out),
            "--taxdump", str(target), "--source-taxdump", f"taxID_A_0={left}"]
    opts += _forward_history(target, {left: {"11": "17", "12": "12"}, right: {"17": "17"}})
    assert convert_main(opts) == 1
    assert not out.exists()
    opts.extend(["--source-taxdump", f"taxID_B_1={right}"])
    assert convert_main(opts) == 0
    assert out.read_text().splitlines()[1:] == [
        "a,b\t01\t11\t17\t0.70\t11\t17", "b\tNA\t12\t12\t\t11\t0", "c\tNA\t\t17\t\t11\t"]
    audit = Path(str(out) + ".taxdump.tsv")
    with audit.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert len({r["source_sha256"] for r in rows}) == 2
    assert {(r["old_taxid"], r["new_taxid"], r["calls"]) for r in rows
            if r["method"] == "merged"} == {("11", "17", "2")}
    assert {r["method"] for r in rows} == {"same", "merged", "unclassified"}
    assert convert_main(opts) == 1
    assert convert_main(opts + ["--to", "abundance"]) == 1


def test_taxdump_conversion_refuses_unknown_deleted_and_cycles(tmp_path):
    import csv

    original = _dump_for_conversion(tmp_path / "old", [11, 12, 13])
    new = _dump_for_conversion(tmp_path / "current", [8], [(11, 19), (19, 11)], [12])
    raw, out = tmp_path / "raw.tsv", tmp_path / "out.csv"
    raw.write_text("seq\ttaxID_A\na\t11\nb\t12\nc\t13\nd\t8\n")
    args = ["--from", "annotation", "--to", "annotation", "-i", str(raw), "-o", str(out),
            "--source-taxdump", f"taxID_A={original}", "--taxdump", str(new)]
    args += _forward_history(new, {original: {}})
    assert convert_main(args) == 1
    assert not out.exists()
    with Path(str(out) + ".taxdump.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert {r["method"] for r in rows} == {"deleted", "unknown_source", "unknown_target", "conflicting_history"}
    assert all(not r["new_taxid"] for r in rows)


def test_conversion_requires_continuity_and_pinned_history(tmp_path):
    original = _dump_for_conversion(tmp_path / "old", [11, 12])
    target = _dump_for_conversion(tmp_path / "current", [11, 12])
    raw, out = tmp_path / "raw.csv", tmp_path / "out.csv"
    raw.write_text("seq,taxID_A\na,11\n")
    args = ["--from", "annotation", "--to", "annotation", "-i", str(raw), "-o", str(out),
            "--source-taxdump", f"taxID_A={original}", "--taxdump", str(target)]
    assert convert_main(args) == 1
    args += _forward_history(target, {original: {"12": "12"}})
    assert convert_main(args) == 1
    assert not out.exists()
    assert "unverified_history" in Path(str(out) + ".taxdump.tsv").read_text()
    raw.write_text("seq,taxID_A\n")
    args[7] = str(tmp_path / "empty.csv")
    assert convert_main(args) == 0
    assert "predictions_only_truth_unverified" in (tmp_path / "empty.csv.taxdump.tsv").read_text()
    args[7] = str(tmp_path / "bad.csv")
    (target / "merged.dmp").write_text("15 | 12 |\n")
    assert convert_main(args) == 1
    assert not Path(args[7]).exists()
