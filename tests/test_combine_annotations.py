"""Tests for the C++ sort-merge annotation combiner."""

import csv
import os
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from samovar.parse_annotators import Annotation, extract_true_taxid
from samovar.annotation_io import depool_annotations, read_annotation_dir
from samovar.combine_tables import (
    ambiguous_sample_run_stems,
    apply_rank_level_csv,
    apply_species_level_csv,
    combine_with_cpp,
    ensure_combine_binary,
    finalize_annotations,
    ingest_annotator,
    ingest_pooled_annotators,
)


REPO = Path(__file__).resolve().parents[1]


def test_depool_keeps_fragments_and_annotation_columns(tmp_path):
    membership = tmp_path / "members.tsv"
    membership.write_text(
        "pooled_read_id\tread_id\tsample_id\tlibrary_id\tmate\n"
        "p1/1\tr/1\ts1\tshort\tR1\n"
        "p1/2\tr/2\ts1\tshort\tR2\n"
        "p2\tr\ts2\tont\tR1\n"
    )
    data = pd.DataFrame({"seq": ["p1", "p2"], "taxID_tool": [562, 0],
                         "feat_confidence": [0.8, 0.0], "true": [562, 9606]})
    result = depool_annotations(data, [membership])
    assert set(result) == {"s1", "s2"}
    assert result["s1"].iloc[0].to_dict() == {
        "seq": "p1", "taxID_tool": 562, "feat_confidence": 0.8,
        "true": 562, "library_id": "short", "read_id": "r",
    }
    assert result["s2"].iloc[0]["taxID_tool"] == 0
    assert result["s2"].iloc[0]["read_id"] == "r"
    with pytest.raises(ValueError, match="different read IDs"):
        depool_annotations(data.iloc[:1], [membership])
    membership.write_text(membership.read_text() + "p2\tr\ts2\tont\tR1\n")
    with pytest.raises(ValueError, match="duplicate"):
        depool_annotations(data, [membership])


@pytest.mark.parametrize("incremental", (True, False))
def test_pooled_outputs_reach_per_sample_cat_and_resume(tmp_path, incremental):
    from samovar.seqio import _pooled_fastq, iter_fastq_records, fastq_record_id

    outputs = []
    for index, samples in enumerate((("s1", "s2"), ("s3", "s4"))):
        folder = tmp_path / f"pool{index}"
        folder.mkdir()
        members = []
        ids = []
        for mate in (("R1", "R2") if index == 0 else ("R1",)):
            rows = []
            for sample in samples:
                src = folder / f"{sample}_{mate}.fastq"
                suffix = ("/1" if mate == "R1" else "/2") if index == 0 else ""
                src.write_text(f"@r{suffix}\nACGT\n+\nIIII\n")
                rows.append({"path": str(src), "sample_id": sample, "library_id": "short" if index == 0 else "ont"})
            pooled = _pooled_fastq(rows, folder / f"reads_{mate}.fastq", mate)
            members.append(Path(pooled + ".membership.tsv"))
            if mate == "R1":
                ids = [fastq_record_id(record[0]) for record in iter_fastq_records(pooled)]
        output = folder / "pool_test.custom_test.out"
        output.write_text("seq\ttaxID_A\ttaxID_B\tfeat_confidence\n" + "".join(
            f"{seq}{mate}\t{562 if i == 0 else 0}\t9606\t{'0.8' if i == 0 else ''}\n"
            for i, seq in enumerate(ids) for mate in (("/1", "/2") if index == 0 else ("",))))
        outputs.append((output, members))
    truth = tmp_path / "truth.tsv"
    truth.write_text("seq\ttaxid\nr/1\t562\nr/2\t562\n")
    annotation_dir = tmp_path / "ann"
    sentinel = tmp_path / "test.routed.ingested"
    for _ in range(2):
        reports = tmp_path / "batch_reports"
        ingest_pooled_annotators(outputs, annotation_dir, sentinel, truth_table=truth,
                                 reports_dir=None if incremental else reports)
        # A second tool returns real rows in one pool and a schema-only result
        # in the other. Both samples must keep the same tool column identities.
        assembly = []
        for index, (source, members) in enumerate(outputs):
            out = source.with_name('pool_assembly.assembly.out')
            ids = [line.split('\t')[0].removesuffix('/1') for line in source.read_text().splitlines()[1::2]] if index == 0 else []
            out.write_text('seq\ttaxID\tMAG_ID\n' + ''.join(f'{seq}\t562\tM0001\n' for seq in ids))
            assembly.append((out, members))
        ingest_pooled_annotators(assembly, annotation_dir, tmp_path / 'assembly.routed.ingested',
                                 require_complete=False, logical_name='routed_assembly.assembly.out',
                                 reports_dir=None if incremental else reports)
        if not incremental:
            combine_with_cpp(str(reports), str(annotation_dir), 1, truth_table=str(truth))
        finalize_annotations(annotation_dir, truth_table=truth)
        cat = pd.read_csv(annotation_dir / "combined_annotation_table.csv")
        assert len(cat) == 4
        assert set(cat["sample"]) == {"s1", "s2", "s3", "s4"}
        assert cat["seq"].is_unique
        assert set(cat["read_id"]) == {"r"}
        assert set(cat["library_id"]) == {"short", "ont"}
        assert set(cat["true"].astype(int)) == {562}
        tax = next(column for column in cat if column.startswith("taxID_") and column.endswith("_A"))
        tax_b = next(column for column in cat if column.startswith("taxID_") and column.endswith("_B"))
        confidence = next(column for column in cat if "confidence" in column)
        assert cat.set_index("sample").loc["s2", tax] == 0
        assert (cat[tax_b] == 9606).all()
        assert len([column for column in cat if column.startswith('taxID_')]) == 3
        assert cat.set_index("sample").loc["s1", confidence] == 0.8
        assert pd.isna(cat.set_index("sample").loc["s2", confidence])
        assert sentinel.is_file()


@pytest.fixture(scope="module")
def combiner():
    return ensure_combine_binary()


def _write_kaiju(path: Path, rows):
    with path.open("w", encoding="utf-8") as handle:
        for seq, taxid in rows:
            classified = "C" if str(taxid) not in {"0", ""} else "U"
            handle.write(f"{classified}\t{seq}\t{taxid}\n")


def _write_kraken2(path: Path, rows):
    with path.open("w", encoding="utf-8") as handle:
        for seq, taxid, length in rows:
            classified = "C" if str(taxid) not in {"0", ""} else "U"
            name = "unclassified" if str(taxid) in {"0", ""} else f"org (taxid {taxid})"
            handle.write(f"{classified}\t{seq}\t{name}\t{length}|{length}\t0:1\n")


def _write_custom(path: Path, rows):
    with path.open("w", encoding="utf-8") as handle:
        for seq, taxid in rows:
            handle.write(f"{seq}\t{taxid}\n")


def _write_features(path: Path, header, rows):
    with path.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(x) for x in row) + "\n")


def test_batch_combine_uses_recorded_sample_when_run_name_has_underscores(tmp_path):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    out_file = reports / "sample_one_kmcp_native.custom_kmcp.out"
    _write_custom(out_file, [("r1", "562")])
    (reports / "sample_one_kmcp_native.custom_kmcp.out.sample").write_text(
        "sample_one\n", encoding="utf-8"
    )
    combine_with_cpp(str(reports), str(out), 1)
    assert (out / "sample_one.annotation.csv").is_file()
    assert not (out / "sample_one_kmcp.annotation.csv").exists()
    frame = pd.read_csv(out / "sample_one.annotation.csv")
    assert frame["seq"].tolist() == ["r1"]
    assert ambiguous_sample_run_stems(
        ["sample", "sample_one"], ["one_kmcp", "kmcp"]
    ) == [("sample_one_kmcp", ("sample", "one_kmcp"), ("sample_one", "kmcp"))]
    bare = tmp_path / "bare"
    bare.mkdir()
    _write_custom(bare / "sample_one_kmcp_native.custom_kmcp.out", [("r1", "562")])
    guessed = tmp_path / "guessed"
    combine_with_cpp(str(bare), str(guessed), 1)
    assert (guessed / "sample_one_kmcp.annotation.csv").is_file()


def test_combine_merges_headered_features(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_kaiju(
        reports / "s1_kaiju.kaiju.out",
        [("readA|taxid:9606|", "9606"), ("readB|taxid:562|", "562")],
    )
    _write_features(
        reports / "s1_kmer2.kmer2.out",
        ["seq", "AA", "AT"],
        [
            ("readA|taxid:9606|", "2", "1"),
            ("readB|taxid:562|", "0", "3"),
        ],
    )
    subprocess.check_call([str(combiner), "-i", str(reports), "-o", str(out), "-s", "1"])
    df = pd.read_csv(out / "s1.annotation.csv")
    by_seq = df.set_index("seq")
    assert "taxID_kaiju_0" in df.columns
    assert "feat_kmer2_1_AA" in df.columns
    assert "feat_kmer2_1_AT" in df.columns
    assert not any(c.startswith("taxID_kmer2") for c in df.columns)
    assert int(by_seq.loc["readA|taxid:9606|", "feat_kmer2_1_AA"]) == 2
    assert int(by_seq.loc["readB|taxid:562|", "feat_kmer2_1_AT"]) == 3
    assert int(by_seq.loc["readB|taxid:562|", "taxID_kaiju_0"]) == 562


@pytest.mark.parametrize('incremental', [False, True])
def test_bound_confidence_survives_combine_and_restore(tmp_path, combiner, incremental):
    from samovar.annotation_columns import confidence_columns

    reports, ann = tmp_path / 'reports', tmp_path / 'ann'
    reports.mkdir()
    source = reports / 's1_demo.custom_demo.out'
    _write_features(source,
                    ['seq', 'taxID_species', 'taxID_genus', 'feat_gc',
                     'taxID_species_confidence', 'taxID_genus_confidence', 'feat_gc_confidence'],
                    [('a', '562', '561', '.4', '.9', '', '.8'),
                     ('b', '0', '561', '.5', '', '.6', '')])
    if incremental:
        _ingest(source, ann, reports / 'demo.ingested')
    else:
        subprocess.check_call([str(combiner), '-i', str(reports), '-o', str(ann), '-s', '1', '--chunk-rows', '1'])
    expected = {'taxID_demo_0_species_confidence': 'taxID_demo_0_species',
                'taxID_demo_0_genus_confidence': 'taxID_demo_0_genus',
                'feat_demo_0_gc_confidence': 'feat_demo_0_gc'}
    for restore in (False, True):
        data = pd.read_csv(ann / 's1.annotation.csv').set_index('seq')
        assert confidence_columns(data.columns) == expected
        assert data.loc['a', 'taxID_demo_0_species_confidence'] == .9
        assert pd.isna(data.loc['b', 'taxID_demo_0_species_confidence'])
        assert pd.isna(data.loc['a', 'taxID_demo_0_genus_confidence'])
        assert data.loc['a', 'feat_demo_0_gc_confidence'] == .8
        normalized = read_annotation_dir(ann)
        assert len(confidence_columns(normalized.columns)) == 3
        if not restore:
            finalize_annotations(ann)
            sidecar = ann / 's1.annotation.csv.tools'
            if incremental:
                assert sidecar.is_file()
            sidecar.unlink(missing_ok=True)  # Batch mode already has no sidecar.
            extra = reports / 's1_z.custom_z.out'
            _write_custom(extra, [('a', '562'), ('b', '4932')])
            _ingest(extra, ann, reports / 'z.ingested')


def test_combine_assembly_mag_id_feature(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_features(
        reports / "s1_assembly-test.assembly.out",
        ["seq", "taxID", "MAG_ID"],
        [
            ("readA|taxid:562|", "562", "mag1"),
            ("readB|taxid:9606|", "562", "mag1"),
        ],
    )
    subprocess.check_call([str(combiner), "-i", str(reports), "-o", str(out), "-s", "1"])
    df = pd.read_csv(out / "s1.annotation.csv")
    tax = [c for c in df.columns if str(c).startswith("taxID_")]
    feat = [c for c in df.columns if str(c).startswith("feat_")]
    assert len(tax) == 1
    assert any("MAG_ID" in c for c in feat)
    mag_col = next(c for c in feat if "MAG_ID" in c)
    assert set(df[mag_col].astype(str)) == {"mag1"}
    assert set(df[tax[0]].astype(str)) == {"562"}


def test_combine_keeps_mag_candidate_vector(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_features(
        reports / "s1_assembly-test.assembly.out",
        ["seq", "taxID", "MAG_ID", "MAG_vector"],
        [("readA|taxid:562|", "562", "M1", "M1=0.666667,M2=0.333333")],
    )
    subprocess.check_call([str(combiner), "-i", str(reports), "-o", str(out), "-s", "1"])
    df = pd.read_csv(out / "s1.annotation.csv")
    column = next(c for c in df.columns if "MAG_vector" in c)
    assert df.loc[0, column] == "M1=0.666667,M2=0.333333"


def test_combine_tool_with_tax_and_features(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_features(
        reports / "s1_hybrid.custom_hybrid.out",
        ["seq", "taxID", "taxID_species", "GC", "length"],
        [
            ("readA|taxid:562|", "562", "562", "0.5", "120"),
            ("readB|taxid:9606|", "9606", "9606", "0.4", "80"),
        ],
    )
    subprocess.check_call([str(combiner), "-i", str(reports), "-o", str(out), "-s", "1"])
    df = pd.read_csv(out / "s1.annotation.csv")
    tax = [c for c in df.columns if c.startswith("taxID_")]
    feat = [c for c in df.columns if c.startswith("feat_")]
    assert len(tax) == 2
    assert "feat_hybrid_0_GC" in feat or any("GC" in c for c in feat)
    assert any("length" in c for c in feat)
    assert int(df.loc[0, "length"]) in {120, 80}




def test_sort_merge_outer_join(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_kaiju(
        reports / "s1_kaiju.kaiju.out",
        [
            ("readB|taxid:562|", "562"),
            ("readA|taxid:9606|", "9606"),
            ("readA|taxid:9606|", "999"),
        ],
    )
    _write_kraken2(
        reports / "s1_kraken2.kraken2.out",
        [
            ("readC|taxid:4932|", "4932", "150"),
            ("readA|taxid:9606|", "9606", "126"),
        ],
    )
    subprocess.check_call(
        [
            str(combiner),
            "-i",
            str(reports),
            "-o",
            str(out),
            "-s",
            "1",
            "--chunk-rows",
            "2",
        ]
    )
    df = pd.read_csv(out / "s1.annotation.csv")
    df["seq"] = df["seq"].astype(str)
    assert set(df["seq"]) == {
        "readA|taxid:9606|",
        "readB|taxid:562|",
        "readC|taxid:4932|",
    }
    read_a = df[df["seq"] == "readA|taxid:9606|"]
    assert len(read_a) == 2
    assert set(int(x) for x in read_a["taxID_kaiju_0"]) == {9606, 999}
    assert set(int(x) for x in read_a["taxID_kraken2_1"]) == {9606}
    assert set(int(x) for x in read_a["length"]) == {126}
    by_seq = df.drop_duplicates("seq").set_index("seq")
    assert str(int(by_seq.loc["readB|taxid:562|", "taxID_kaiju_0"])) == "562"
    assert int(by_seq.loc["readB|taxid:562|", "taxID_kraken2_1"]) == 0
    assert int(by_seq.loc["readC|taxid:4932|", "taxID_kaiju_0"]) == 0
    assert str(int(by_seq.loc["readA|taxid:9606|", "true"])) == "9606"
    assert str(int(by_seq.loc["readC|taxid:4932|", "true"])) == "4932"
    assert int(by_seq.loc["readA|taxid:9606|", "feat_kraken2_1_length"]) == 126


def test_custom_ids_without_overlap_do_not_add_rows(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_kaiju(
        reports / "s1_kaiju.kaiju.out",
        [("readA|taxid:9606|", "9606"), ("readB|taxid:562|", "562")],
    )
    _write_custom(
        reports / "s1_other.custom_other.out",
        [("unknown-1", "1"), ("unknown-2", "2")],
    )
    subprocess.check_call([str(combiner), "-i", str(reports), "-o", str(out), "-s", "1"])
    df = pd.read_csv(out / "s1.annotation.csv")
    assert list(df["seq"]) == ["readA|taxid:9606|", "readB|taxid:562|"]
    assert "taxID_other_1" in df.columns
    assert set(int(x) for x in df["taxID_other_1"]) == {0}
    assert set(int(x) for x in df["taxID_kaiju_0"]) == {9606, 562}


def test_true_taxid_prefix_without_token(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_kaiju(
        reports / "1_kaiju.kaiju.out",
        [("Scer.fna-NC_001134.8_0_0", "0")],
    )
    subprocess.check_call(
        [str(combiner), "-i", str(reports), "-o", str(out), "-s", "1"]
    )
    df = pd.read_csv(out / "1.annotation.csv")
    assert str(int(df.loc[0, "true"])) == "4932"
    assert extract_true_taxid("Scer.fna-NC_001134.8_0_0") == "4932"


def test_truth_table_overrides_header_and_cami_ids(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_custom(
        reports / "sample_0_dummy.custom_dummy.out",
        [("S0R0", "9606"), ("S0R1", "9606"), ("readA|taxid:562|", "562")],
    )
    truth = tmp_path / "reads_mapping.tsv"
    truth.write_text(
        "#anonymous_read_id\tgenome_id\ttax_id\tread_id\n"
        "S0R0/1\tASV153.8\t818\tNZ_JBDQBI010000009.1-9644/1\n"
        "S0R1/1\tASV149.0\t762982\tNZ_GL883880.1-270717/1\n"
        "readA|taxid:562|\tignored\t9606\treadA\n",
        encoding="utf-8",
    )
    subprocess.check_call(
        [
            str(combiner),
            "-i",
            str(reports),
            "-o",
            str(out),
            "-s",
            "1",
            "--truth-table",
            str(truth),
        ]
    )
    df = pd.read_csv(out / "sample_0.annotation.csv")
    by_seq = df.set_index("seq")
    assert str(int(by_seq.loc["S0R0", "true"])) == "818"
    assert str(int(by_seq.loc["S0R1", "true"])) == "762982"
    assert str(int(by_seq.loc["readA|taxid:562|", "true"])) == "9606"


def test_truth_table_prefix_from_fasta_headers(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_custom(
        reports / "1_dummy.custom_dummy.out",
        [("NC_000913.3-0_0", "9606")],
    )
    truth = tmp_path / "gt.tsv"
    truth.write_text("seq\ttaxid\nNC_000913.3\t562\n", encoding="utf-8")
    subprocess.check_call(
        [
            str(combiner),
            "-i",
            str(reports),
            "-o",
            str(out),
            "--truth-table",
            str(truth),
        ]
    )
    df = pd.read_csv(out / "1.annotation.csv")
    assert str(int(df.loc[0, "true"])) == "562"


def _true_series(csv_path: Path) -> pd.Series:
    df = pd.read_csv(csv_path)
    return (
        df.assign(seq=df["seq"].astype(str))
        .set_index("seq")["true"]
        .map(lambda v: str(int(float(v))) if pd.notna(v) and str(v).strip() not in {"", "nan"} else "")
    )


def test_parse_genome_and_truth_table_agree_on_test_genomes(tmp_path, combiner):
    from samovar.ground_truth import append_from_genome_dir, iter_genome_truth_rows
    from samovar.seqio import is_fasta_name

    genomes = REPO / "data" / "test_genomes"
    truth = tmp_path / "gt.tsv"
    n = append_from_genome_dir(genomes / "meta", truth)
    n += append_from_genome_dir(genomes / "host", truth)
    assert n >= 3
    rows = []
    for folder in (genomes / "meta", genomes / "host"):
        for path in sorted(folder.iterdir()):
            if not path.is_file() or not is_fasta_name(path.name, protein=False):
                continue
            for token, tax in iter_genome_truth_rows(path):
                rows.append((f"{token}_0_0", "9606"))
    reports = tmp_path / "reports"
    reports.mkdir()
    _write_custom(reports / "1_dummy.custom_dummy.out", rows)
    parse_dir = tmp_path / "parse"
    table_dir = tmp_path / "table"
    subprocess.check_call(
        [str(combiner), "-i", str(reports), "-o", str(parse_dir), "-s", "1"]
    )
    subprocess.check_call(
        [
            str(combiner),
            "-i",
            str(reports),
            "-o",
            str(table_dir),
            "-s",
            "1",
            "--truth-table",
            str(truth),
        ]
    )
    parsed = _true_series(parse_dir / "1.annotation.csv")
    tabled = _true_series(table_dir / "1.annotation.csv")
    assert not (parsed == "").any()
    pd.testing.assert_series_equal(parsed, tabled, check_names=False)


def test_combine_with_cpp_accepts_gzipped_truth_table(tmp_path):
    import gzip as gzip_mod

    reports = tmp_path / "reports"
    reports.mkdir()
    _write_custom(reports / "s_dummy.custom_dummy.out", [("S0R0", "9606")])
    raw = tmp_path / "map.tsv"
    truth_gz = tmp_path / "map.tsv.gz"
    raw.write_text(
        "#anonymous_read_id\tgenome_id\ttax_id\tread_id\nS0R0/1\tg\t818\tr/1\n"
    )
    with raw.open("rb") as inn, gzip_mod.open(truth_gz, "wb") as out:
        out.write(inn.read())
    out_dir = tmp_path / "ann"
    combine_with_cpp(str(reports), str(out_dir), 1, truth_table=str(truth_gz))
    df = pd.read_csv(out_dir / "s.annotation.csv")
    assert str(int(df.loc[0, "true"])) == "818"


def test_ingest_accepts_gzipped_truth_table(tmp_path):
    import gzip as gzip_mod

    out_file = tmp_path / "s_dummy.custom_dummy.out"
    _write_custom(out_file, [("S0R0", "9606")])
    truth_gz = tmp_path / "map.tsv.gz"
    with gzip_mod.open(truth_gz, "wt", encoding="utf-8") as handle:
        handle.write("#anonymous_read_id\tgenome_id\ttax_id\tread_id\nS0R0/1\tg\t818\tr/1\n")
    ann = tmp_path / "ann"
    ingest_annotator(out_file, ann, tmp_path / "s.ingested", truth_table=str(truth_gz))
    df = pd.read_csv(ann / "s.annotation.csv")
    assert str(int(df.loc[0, "true"])) == "818"
    assert not list(ann.glob("*.lock"))
    assert (ann / ".tmp" / "locks" / "s.annotation.lock").is_file()
    assert (ann / ".tmp" / "locks" / "s.annotation.csv.lock").is_file()


def test_sample_name_keeps_underscores(tmp_path, combiner):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_kaiju(reports / "sample_0_kaiju-test.kaiju.out", [("r0|taxid:562|", "562")])
    _write_kaiju(reports / "sample_2_kaiju-test.kaiju.out", [("r2|taxid:818|", "818")])
    _write_kraken2(
        reports / "1_full_kraken2-test.kraken2.out",
        [("r1|taxid:9606|", "9606", "150")],
    )
    subprocess.check_call(
        [str(combiner), "-i", str(reports), "-o", str(out), "-s", "1"]
    )
    names = sorted(p.name for p in out.glob("*.annotation.csv"))
    assert names == [
        "1_full.annotation.csv",
        "sample_0.annotation.csv",
        "sample_2.annotation.csv",
    ]
    assert "562" in (out / "sample_0.annotation.csv").read_text()
    assert "818" in (out / "sample_2.annotation.csv").read_text()


@pytest.mark.optional
def test_large_tables_chunked_merge(tmp_path, combiner):
    n = 20000
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    kaiju = reports / "big_kaiju.kaiju.out"
    kraken = reports / "big_kraken2.kraken2.out"
    extra = "only_kraken|taxid:4932|"
    with kaiju.open("w", encoding="utf-8") as k, kraken.open("w", encoding="utf-8") as r:
        for i in range(n, 0, -1):
            seq = f"r{i:06d}|taxid:{562 if i % 2 == 0 else 9606}|"
            k.write(f"C\t{seq}\t{562 if i % 2 == 0 else 9606}\n")
            if i % 3 != 0:
                r.write(
                    f"C\t{seq}\torg (taxid {9606 if i % 2 else 562})\t100|100\t0:1\n"
                )
        r.write(f"C\t{extra}\torg (taxid 4932)\t80|80\t0:1\n")
    subprocess.check_call(
        [
            str(combiner),
            "-i",
            str(reports),
            "-o",
            str(out),
            "-s",
            "1",
            "--chunk-rows",
            "1023",
        ]
    )
    df = pd.read_csv(out / "big.annotation.csv")
    assert len(df) == n + 1
    assert df["seq"].is_monotonic_increasing
    assert df["seq"].is_unique
    only = df[df["seq"] == extra].iloc[0]
    assert int(only["taxID_kaiju_0"]) == 0
    assert int(only["taxID_kraken2_1"]) == 4932
    assert int(only["true"]) == 4932


@pytest.mark.optional
def test_python_wrapper_species_pass(tmp_path):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_kaiju(reports / "1_kaiju.kaiju.out", [("seq|taxid:511145|", "511145")])
    combine_with_cpp(str(reports), str(out), split_n=1, chunk_rows=1000)
    csv_path = out / "1.annotation.csv"
    apply_species_level_csv(str(csv_path), level="species")
    df = pd.read_csv(csv_path)
    mapped = str(int(df.loc[0, "taxID_kaiju_0"]))
    assert mapped in {"511145", "562"}


def test_python_wrapper_genus_helper_does_not_change_combine_output(tmp_path):
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    _write_kaiju(reports / "1_kaiju.kaiju.out", [("seq|taxid:511145|", "511145")])
    combine_with_cpp(str(reports), str(out), split_n=1, chunk_rows=1000)
    csv_path = out / "1.annotation.csv"
    df = pd.read_csv(csv_path)
    assert str(int(df.loc[0, "taxID_kaiju_0"])) == "511145"
    assert str(int(df.loc[0, "true"])) == "511145"
    copy = tmp_path / "viz.csv"
    copy.write_text(csv_path.read_text())
    apply_rank_level_csv(str(copy), level="genus", cache_path=str(tmp_path / "taxid_genera_map.tsv"))
    mapped = pd.read_csv(copy)
    assert str(int(mapped.loc[0, "taxID_kaiju_0"])) == "561"
    assert str(int(pd.read_csv(csv_path).loc[0, "taxID_kaiju_0"])) == "511145"
    cache = (tmp_path / "taxid_genera_map.tsv").read_text()
    assert "taxid|genera_taxid" in cache
    assert "511145|561" in cache


def test_matches_pandas_annotation_on_fixture_logs(tmp_path, combiner):
    data = REPO / "tests" / "data"
    reports = tmp_path / "reports"
    out = tmp_path / "ann"
    reports.mkdir()
    shutil.copy(data / "kaiju.log", reports / "1_kaiju.kaiju.out")
    shutil.copy(data / "kraken2.log", reports / "1_kraken2.kraken2.out")
    subprocess.check_call(
        [str(combiner), "-i", str(reports), "-o", str(out), "-s", "1"]
    )
    cpp = pd.read_csv(out / "1.annotation.csv").set_index("seq")
    py = Annotation(
        {
            str(reports / "1_kaiju.kaiju.out"): "kaiju",
            str(reports / "1_kraken2.kraken2.out"): "kraken2",
        },
        "(?<=taxid:)[0-9]+",
    ).export()
    assert set(cpp.index) == set(py.index)
    shared = cpp.join(py, lsuffix="_cpp", rsuffix="_py", how="inner")
    for seq in list(shared.index)[:50]:
        for col_cpp, col_py in (
            ("taxID_kaiju_0_cpp", "taxID_kaiju_0_py"),
            ("taxID_kraken2_1_cpp", "taxID_kraken2_1_py"),
        ):
            a = str(shared.loc[seq, col_cpp]).replace(".0", "")
            b = str(shared.loc[seq, col_py]).replace(".0", "")
            if a in {"", "nan"}:
                a = "0"
            if b in {"", "nan"}:
                b = "0"
            assert a == b, (seq, col_cpp, a, b)


@pytest.mark.optional
def test_tenbac_reports_merge(tmp_path, combiner):
    src = REPO / "samovar_10bac" / "initial_reports"
    if not src.exists():
        pytest.skip("samovar_10bac/initial_reports is not present")
    out = tmp_path / "ann"
    subprocess.check_call(
        [str(combiner), "-i", str(src), "-o", str(out), "-s", "1", "--chunk-rows", "4096"]
    )
    csvs = sorted(out.glob("*.annotation.csv"))
    assert csvs
    total = 0
    for path in csvs:
        with path.open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        assert rows
        assert "true" in rows[0]
        tax_cols = [c for c in rows[0] if c.startswith("taxID_")]
        assert len(tax_cols) >= 2
        total += len(rows)
        zeros = sum(1 for row in rows if (row.get("true") or "") == "0")
        assert zeros == 0
    assert total > 1000


def _same_table(left: Path, right: Path) -> None:
    a = pd.read_csv(left)
    b = pd.read_csv(right)
    a = a.reindex(sorted(a.columns), axis=1).sort_values(list(sorted(a.columns)), kind="mergesort")
    b = b.reindex(sorted(b.columns), axis=1).sort_values(list(sorted(b.columns)), kind="mergesort")
    a = a.reset_index(drop=True)
    b = b.reset_index(drop=True)
    pd.testing.assert_frame_equal(a, b, check_dtype=False)


def _ingest(path: Path, ann: Path, sentinel: Path, split_n: int = 1, truth: str = "") -> None:
    ingest_annotator(
        path,
        ann,
        sentinel,
        split_n=split_n,
        truth_table=truth or None,
    )


def test_custom_trailing_mate_suffix_joins_native_id(tmp_path, combiner):
    reports = tmp_path / "reports"
    reports.mkdir()
    _write_kaiju(reports / "s1_kaiju.kaiju.out", [("readA|taxid:9606|", "9606")])
    _write_custom(
        reports / "s1_w8ok.custom_w8ok.out",
        [("readA|taxid:9606|/1", "562"), ("readB/10", "111")],
    )
    out = tmp_path / "ann"
    subprocess.check_call([str(combiner), "-i", str(reports), "-o", str(out), "-s", "1"])
    df = pd.read_csv(out / "s1.annotation.csv").set_index("seq")
    col = next(name for name in df.columns if name.startswith("taxID_w8ok"))
    assert "readA|taxid:9606|/1" not in df.index
    assert int(df.loc["readA|taxid:9606|", col]) == 562
    assert int(df.loc["readB/10", col]) == 111
    from samovar.parse_annotators import read_custom_raw

    parsed = read_custom_raw(str(reports / "s1_w8ok.custom_w8ok.out"))
    assert set(parsed["seq"]) == {"readA|taxid:9606|", "readB/10"}


def test_append_matches_batch_for_both_orders(tmp_path, combiner):
    kaiju_s1 = [("readA|taxid:9606|", "9606"), ("readB|taxid:562|", "562")]
    kraken_s1 = [
        ("readA|taxid:9606|", "9606", "126"),
        ("readC|taxid:4932|", "4932", "150"),
    ]
    kaiju_s2 = [("readD|taxid:562|", "562")]
    kraken_s2 = [("readD|taxid:562|", "562", "80"), ("readE|taxid:9606|", "9606", "90")]
    batch_reports = tmp_path / "batch_reports"
    batch_reports.mkdir()
    _write_kaiju(batch_reports / "s1_kaiju.kaiju.out", kaiju_s1)
    _write_kraken2(batch_reports / "s1_kraken2.kraken2.out", kraken_s1)
    _write_kaiju(batch_reports / "s2_kaiju.kaiju.out", kaiju_s2)
    _write_kraken2(batch_reports / "s2_kraken2.kraken2.out", kraken_s2)
    batch = tmp_path / "batch"
    subprocess.check_call([str(combiner), "-i", str(batch_reports), "-o", str(batch), "-s", "1"])

    orders = (("kaiju", "kraken2"), ("kraken2", "kaiju"))
    for order in orders:
        ann = tmp_path / ("ann_" + "_".join(order))
        ann.mkdir()
        reports = tmp_path / ("rep_" + "_".join(order))
        reports.mkdir()
        written = {
            "kaiju": [
                ("s1_kaiju.kaiju.out", lambda path: _write_kaiju(path, kaiju_s1)),
                ("s2_kaiju.kaiju.out", lambda path: _write_kaiju(path, kaiju_s2)),
            ],
            "kraken2": [
                ("s1_kraken2.kraken2.out", lambda path: _write_kraken2(path, kraken_s1)),
                ("s2_kraken2.kraken2.out", lambda path: _write_kraken2(path, kraken_s2)),
            ],
        }
        for tool in order:
            for name, write in written[tool]:
                path = reports / name
                write(path)
                _ingest(path, ann, reports / (name[:-4] + ".ingested"))
                assert not path.exists()
        for sample in ("s1", "s2"):
            _same_table(ann / f"{sample}.annotation.csv", batch / f"{sample}.annotation.csv")


def test_append_regenerated_names_match_batch_split_two(tmp_path, combiner):
    reports = tmp_path / "reports"
    reports.mkdir()
    _write_kaiju(reports / "sample_0_k1.kaiju.out", [("readA|taxid:9606|", "9606")])
    _write_kraken2(
        reports / "sample_0_k1.kraken2.out",
        [("readA|taxid:9606|", "562", "100")],
    )
    _write_kaiju(reports / "sample_1_k1.kaiju.out", [("readB|taxid:562|", "562")])
    batch = tmp_path / "batch"
    subprocess.check_call([str(combiner), "-i", str(reports), "-o", str(batch), "-s", "2"])
    ann = tmp_path / "ann"
    ann.mkdir()
    for name in (
        "sample_1_k1.kaiju.out",
        "sample_0_k1.kraken2.out",
        "sample_0_k1.kaiju.out",
    ):
        src = reports / name
        copy = tmp_path / "one" / name
        copy.parent.mkdir(exist_ok=True)
        copy.write_bytes(src.read_bytes())
        _ingest(copy, ann, tmp_path / "one" / (name[:-4] + ".ingested"), split_n=2)
    _same_table(ann / "sample_0.annotation.csv", batch / "sample_0.annotation.csv")
    _same_table(ann / "sample_1.annotation.csv", batch / "sample_1.annotation.csv")
    truth = tmp_path / "truth.tsv"
    truth.write_text("seq\ttaxid\nreadA|taxid:9606|\t818\nreadB|taxid:562|\t562\n", encoding="utf-8")
    finalize_annotations(ann, truth_table=str(truth))
    combined = pd.read_csv(ann / "combined_annotation_table.csv")
    assert not list(ann.glob("*.annotation.csv"))
    got = read_annotation_dir(ann)
    assert set(got["sample"].astype(str)) == {"sample_0", "sample_1"}
    by_seq = combined.set_index("seq")
    assert str(int(by_seq.loc["readA|taxid:9606|", "true"])) == "818"


def test_append_resume_redo_and_failed_commit(tmp_path, combiner):
    ann = tmp_path / "ann"
    ann.mkdir()
    reports = tmp_path / "reports"
    reports.mkdir()
    kaiju = reports / "s1_kaiju.kaiju.out"
    _write_kaiju(kaiju, [("readA|taxid:9606|", "9606")])
    sentinel = reports / "s1_kaiju.ingested"
    _ingest(kaiju, ann, sentinel)
    assert sentinel.read_text(encoding="utf-8") == "ok\n"
    assert not kaiju.exists()
    csv_path = ann / "s1.annotation.csv"
    committed = csv_path.read_text(encoding="utf-8")
    sentinel.unlink()
    _ingest(kaiju, ann, sentinel)
    assert sentinel.is_file()
    assert csv_path.read_text(encoding="utf-8") == committed

    kaiju.write_text("C\treadA|taxid:9606|\t562\n", encoding="utf-8")
    _ingest(kaiju, ann, sentinel)
    redone = pd.read_csv(csv_path)
    assert int(redone.loc[0, "taxID_kaiju_0"]) == 562

    bad = reports / "s1_extra.kaiju.out"
    bad.write_text("C\treadA|taxid:9606|\tNOT_TAX\n", encoding="utf-8")
    before = csv_path.read_text(encoding="utf-8")
    with pytest.raises(subprocess.CalledProcessError):
        _ingest(bad, ann, reports / "s1_extra.ingested")
    assert bad.is_file()
    assert csv_path.read_text(encoding="utf-8") == before
    assert not (reports / "s1_extra.ingested").exists()


def test_add_after_finalize_keeps_previous_columns(tmp_path, combiner):
    ann = tmp_path / "ann"
    ann.mkdir()
    reports = tmp_path / "reports"
    reports.mkdir()
    kaiju = reports / "s1_kaiju.kaiju.out"
    kraken = reports / "s1_kraken2.kraken2.out"
    extra = reports / "s1_extra.custom_extra.out"
    _write_kaiju(kaiju, [("readA|taxid:9606|", "9606")])
    _write_kraken2(kraken, [("readA|taxid:9606|", "562", "40")])
    _write_custom(extra, [("readA|taxid:9606|", "111")])
    hold = tmp_path / "hold"
    hold.mkdir()
    for path in (kaiju, kraken, extra):
        shutil.copy(path, hold / path.name)
    batch = tmp_path / "batch"
    subprocess.check_call([str(combiner), "-i", str(hold), "-o", str(batch), "-s", "1"])
    _ingest(kaiju, ann, reports / "s1_kaiju.ingested")
    _ingest(kraken, ann, reports / "s1_kraken2.ingested")
    finalize_annotations(ann)
    assert not (ann / "s1.annotation.csv").exists()
    assert (ann / "s1.annotation.csv.tools").is_file()
    _ingest(extra, ann, reports / "s1_extra.ingested")
    _same_table(ann / "s1.annotation.csv", batch / "s1.annotation.csv")
    finalize_annotations(ann)
    combined = pd.read_csv(ann / "combined_annotation_table.csv")
    assert any(name.startswith("taxID_kaiju_") for name in combined.columns)
    assert any(name.startswith("taxID_kraken2_") for name in combined.columns)
    assert any(name.startswith("taxID_extra_") for name in combined.columns)

    bare = tmp_path / "bare"
    bare.mkdir()
    reports2 = tmp_path / "reports2"
    reports2.mkdir()
    for name, write in (
        ("s1_kaiju.kaiju.out", lambda path: _write_kaiju(path, [("readA|taxid:9606|", "9606")])),
        ("s1_kraken2.kraken2.out", lambda path: _write_kraken2(path, [("readA|taxid:9606|", "562", "40")])),
    ):
        path = reports2 / name
        write(path)
        _ingest(path, bare, reports2 / (name[:-4] + ".ingested"))
    finalize_annotations(bare)
    (bare / "s1.annotation.csv.tools").unlink()
    extra2 = reports2 / "s1_extra.custom_extra.out"
    _write_custom(extra2, [("readA|taxid:9606|", "111")])
    _ingest(extra2, bare, reports2 / "s1_extra.ingested")
    restored = pd.read_csv(bare / "s1.annotation.csv")
    row = restored.iloc[0]
    assert int(row[[c for c in restored.columns if c.startswith("taxID_kaiju_")][0]]) == 9606
    assert int(row[[c for c in restored.columns if c.startswith("taxID_kraken2_")][0]]) == 562
    assert int(row[[c for c in restored.columns if c.startswith("taxID_extra_")][0]]) == 111


@pytest.mark.parametrize("keep_other", [False, True])
def test_finalize_only_keeps_old_columns_for_retained_samples(tmp_path, combiner, keep_other):
    dest = tmp_path / "combined_annotation_table.csv"
    dest.write_text("seq,taxID_kraken2_0,sample\na,562,s1\n" + ("b,4932,s2\n" if keep_other else ""))
    (tmp_path / "s1.annotation.csv").write_text("seq,taxID_kaiju_0,taxID_kraken2_1\na,0,562\n")
    finalize_annotations(tmp_path)
    table = pd.read_csv(dest).set_index("sample")
    assert table.loc["s1", "taxID_kraken2_1"] == 562
    assert len(table) == 1 + keep_other
    assert ("taxID_kraken2_0" in table) == keep_other
    if keep_other:
        assert table.loc["s2", "taxID_kraken2_0"] == 4932


def test_append_one_sample_is_serialized(tmp_path, combiner):
    import threading

    ann = tmp_path / "ann"
    ann.mkdir()
    reports = tmp_path / "reports"
    reports.mkdir()
    kaiju = reports / "s1_kaiju.kaiju.out"
    kraken = reports / "s1_kraken2.kraken2.out"
    _write_kaiju(kaiju, [("readA|taxid:9606|", "9606"), ("readB|taxid:562|", "562")])
    _write_kraken2(kraken, [("readA|taxid:9606|", "9606", "40")])
    batch = tmp_path / "batch"
    batch.mkdir()
    hold = tmp_path / "hold"
    hold.mkdir()
    shutil.copy(kaiju, hold / kaiju.name)
    shutil.copy(kraken, hold / kraken.name)
    subprocess.check_call([str(combiner), "-i", str(hold), "-o", str(batch), "-s", "1"])
    errors = []

    def run(path, sentinel):
        try:
            _ingest(path, ann, sentinel)
        except Exception as exc:
            errors.append(exc)

    threads = [
        threading.Thread(target=run, args=(kaiju, reports / "s1_kaiju.ingested")),
        threading.Thread(target=run, args=(kraken, reports / "s1_kraken2.ingested")),
    ]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert errors == []
    _same_table(ann / "s1.annotation.csv", batch / "s1.annotation.csv")


def test_combined_initial_without_a_model_is_not_copied(tmp_path):
    from samovar.reprofilers import EmptyReprofileError, run_builtin_reprofiler

    src = tmp_path / "ann"
    src.mkdir()
    original = pd.DataFrame(
        {
            "seq": ["a", "b"],
            "taxID_kaiju_0": [1, 2],
            "true": [1, 2],
            "sample": ["s1", "s2"],
        }
    )
    original.to_csv(src / "combined_annotation_table.csv", index=False)
    dest = tmp_path / "out"
    with pytest.raises(EmptyReprofileError, match="taxid_SAMOVAR"):
        run_builtin_reprofiler(
            "random_forest",
            pd.DataFrame(),
            {},
            None,
            {"initial_dir": str(src), "output_dir": str(dest)},
        )
    assert pd.read_csv(src / "combined_annotation_table.csv").to_dict("list") == original.to_dict("list")
    assert not dest.exists()
    assert list(src.glob("*reprofiled*")) == []


def test_empty_annotator_output_skips_and_finalize_still_writes(tmp_path):
    ann = tmp_path / "ann"
    reports = tmp_path / "reports"
    reports.mkdir()
    empty = reports / "s1_custom.custom_empty.out"
    empty.write_text("\n# comment only\n", encoding="utf-8")
    sentinel = reports / "s1_custom.ingested"
    _ingest(empty, ann, sentinel)
    assert sentinel.read_text(encoding="utf-8") == "empty\n"
    assert empty.is_file()
    assert not (ann / "s1.annotation.csv").exists()
    dest = finalize_annotations(ann)
    assert dest.read_text(encoding="utf-8") == "seq,length,true,read_type,sample\n"
    assert read_annotation_dir(ann).empty

    kaiju = reports / "s1_kaiju.kaiju.out"
    _write_kaiju(kaiju, [("readA|taxid:9606|", "9606")])
    _ingest(kaiju, ann, reports / "s1_kaiju.ingested")
    other = reports / "s1_blank.custom_blank.out"
    other.write_text("", encoding="utf-8")
    _ingest(other, ann, reports / "s1_blank.ingested")
    finalize_annotations(ann)
    combined = pd.read_csv(ann / "combined_annotation_table.csv")
    assert int(combined.loc[0, [c for c in combined.columns if c.startswith("taxID_kaiju_")][0]]) == 9606


def test_parallel_samples_have_private_native_workspaces(tmp_path, combiner):
    from concurrent.futures import ThreadPoolExecutor
    reports = tmp_path / 'reports'; reports.mkdir()
    annotations = tmp_path / 'annotations'
    paths = []
    for sample in range(4):
        path = reports / f's{sample}_kaiju.kaiju.out'
        _write_kaiju(path, [(f'r{i}', 562 + sample) for i in range(3000)])
        paths.append(path)
    def ingest(path):
        return ingest_annotator(path,annotations,path.with_suffix('.ingested'))
    with ThreadPoolExecutor(max_workers=4) as executor:
        outputs = list(executor.map(ingest, paths))
    for sample, output in enumerate(outputs):
        frame = pd.read_csv(output)
        assert len(frame) == 3000
        assert set(frame['taxID_kaiju_0']) == {562 + sample}
    assert not list(annotations.glob('.combine_*'))
    assert not list(annotations.glob('.tmp/combine_*'))


def test_parallel_append_same_sample_keeps_both_tools(tmp_path, combiner):
    """Two combines of one CSV run one after the other and both columns remain."""
    parent = tmp_path / "ann"
    parent.mkdir()
    out = parent / "s1.annotation.csv"
    kaiju = tmp_path / "s1_kaiju.kaiju.out"
    kraken = tmp_path / "s1_k2.kraken2.out"
    _write_kaiju(kaiju, [(f"r{i}", 562) for i in range(4000)])
    _write_kraken2(kraken, [(f"r{i}", 9606, 40) for i in range(4000)])
    procs = [
        subprocess.Popen(
            [str(combiner), "--add", str(src), "--name", src.name, "--out", str(out)]
        )
        for src in (kaiju, kraken)
    ]
    assert [proc.wait() for proc in procs] == [0, 0]
    frame = pd.read_csv(out)
    assert len(frame) == 4000
    assert set(frame["taxID_kaiju_1"]) == {562}
    assert set(frame["taxID_kraken2_0"]) == {9606}


def test_parallel_append_without_shared_tmp(tmp_path, combiner):
    """Two --add processes omit --tmp and must not share ann_0/run_0.tsv."""
    parent = tmp_path / "ann"
    parent.mkdir()
    procs = []
    for sample in (1, 2):
        src = tmp_path / f"s{sample}_kaiju.kaiju.out"
        _write_kaiju(src, [(f"r{i}", 562 + sample) for i in range(200)])
        out = parent / f"s{sample}.annotation.csv"
        procs.append(
            subprocess.Popen(
                [
                    str(combiner),
                    "--add",
                    str(src),
                    "--name",
                    src.name,
                    "--out",
                    str(out),
                ]
            )
        )
    codes = [proc.wait() for proc in procs]
    assert codes == [0, 0]
    for sample in (1, 2):
        frame = pd.read_csv(parent / f"s{sample}.annotation.csv")
        assert len(frame) == 200
        assert set(frame["taxID_kaiju_0"]) == {562 + sample}


def test_remove_scratch_retries_a_busy_directory(monkeypatch):
    import errno

    from samovar.combine_tables import _remove_scratch

    sleeps = []
    monkeypatch.setattr(
        "samovar.combine_tables.time.sleep", lambda seconds: sleeps.append(seconds)
    )
    calls = {"n": 0}

    def busy_then_removed(path, ignore_errors=False, **kwargs):
        calls["n"] += 1
        if calls["n"] < 3 and not ignore_errors:
            raise OSError(errno.EBUSY, "busy")

    monkeypatch.setattr("samovar.combine_tables.shutil.rmtree", busy_then_removed)
    _remove_scratch(Path("scratch"))
    assert calls["n"] == 3
    assert sleeps == [0.25, 0.25]

    def missing(path, ignore_errors=False, **kwargs):
        raise OSError(errno.ENOENT, "missing")

    monkeypatch.setattr("samovar.combine_tables.shutil.rmtree", missing)
    _remove_scratch(Path("already-gone"))

    def denied(path, ignore_errors=False, **kwargs):
        raise OSError(errno.EACCES, "denied")

    monkeypatch.setattr("samovar.combine_tables.shutil.rmtree", denied)
    with pytest.raises(OSError) as caught:
        _remove_scratch(Path("denied"))
    assert caught.value.errno == errno.EACCES

    def stays_busy(path, ignore_errors=False, **kwargs):
        if not ignore_errors:
            raise OSError(errno.ENOTEMPTY, "busy")

    monkeypatch.setattr("samovar.combine_tables.shutil.rmtree", stays_busy)
    sleeps.clear()
    _remove_scratch(Path("leftover"))
    assert sleeps == [0.25, 0.25, 0.25, 0.25]


def test_ingest_survives_a_busy_scratch_and_keeps_the_read_file_on_other_errors(
    tmp_path, monkeypatch
):
    import errno

    monkeypatch.setattr("samovar.combine_tables.time.sleep", lambda seconds: None)
    ann = tmp_path / "ann"
    out = tmp_path / "s_kaiju.kaiju.out"
    sentinel = tmp_path / "s.ingested"
    _write_kaiju(out, [("r1", 562)])

    def stays_busy(path, ignore_errors=False, **kwargs):
        if not ignore_errors:
            raise OSError(errno.EBUSY, "busy")

    monkeypatch.setattr("samovar.combine_tables.shutil.rmtree", stays_busy)
    csv = ingest_annotator(out, ann, sentinel)
    assert sentinel.read_text(encoding="utf-8") == "ok\n"
    assert not out.exists()
    frame = pd.read_csv(csv)
    assert frame["seq"].tolist() == ["r1"]
    assert int(frame.loc[0, "taxID_kaiju_0"]) == 562

    again = tmp_path / "s_kraken2.kraken2.out"
    again_sentinel = tmp_path / "s2.ingested"
    _write_kraken2(again, [("r1", 9606, 40)])

    def denied(path, ignore_errors=False, **kwargs):
        raise OSError(errno.EACCES, "denied")

    monkeypatch.setattr("samovar.combine_tables.shutil.rmtree", denied)
    with pytest.raises(OSError) as caught:
        ingest_annotator(again, ann, again_sentinel)
    assert caught.value.errno == errno.EACCES
    assert again.is_file()
    assert not again_sentinel.exists()
    kept = pd.read_csv(ann / "s.annotation.csv")
    assert kept["seq"].tolist() == ["r1"]
    kraken_cols = [name for name in kept.columns if name.startswith("taxID_kraken2_")]
    assert len(kraken_cols) == 1
    assert int(kept.loc[0, kraken_cols[0]]) == 9606

    monkeypatch.undo()
    ingest_annotator(again, ann, again_sentinel)
    recovered = pd.read_csv(ann / "s.annotation.csv")
    assert recovered["seq"].tolist() == ["r1"]
    assert int(recovered.loc[0, "taxID_kaiju_0"]) == 562
    recovered_kraken = [name for name in recovered.columns if name.startswith("taxID_kraken2_")]
    assert recovered_kraken == kraken_cols
    assert int(recovered.loc[0, recovered_kraken[0]]) == 9606


def test_missing_annotator_output_includes_rule_log(tmp_path):
    out = tmp_path / "2_full.custom_k2alt.out"
    log = tmp_path / "logs" / "2_full.custom_k2alt.log"
    log.parent.mkdir()
    log.write_text("Unknown option: i\nOption o is ambiguous\n")
    with pytest.raises(FileNotFoundError, match="Unknown option: i") as caught:
        ingest_annotator(out, tmp_path, tmp_path / "s.ingested")
    text = str(caught.value)
    assert "Annotator output is missing" in text
    assert "Option o is ambiguous" in text


@pytest.mark.parametrize('incremental', [False, True])
def test_native_scores_bind_only_to_their_own_call(tmp_path, combiner, incremental):
    from samovar.annotation_columns import confidence_columns
    from samovar.annotators_wrapper import KaijuAnnotator, Kraken2Annotator

    reports, ann = tmp_path / 'reports', tmp_path / 'ann'
    reports.mkdir()
    kaiju = reports / 's1_kaiju.kaiju.out'
    kraken = reports / 's1_kraken2.kraken2.out'
    kaiju.write_text('U\ta\t0\nC\tb\t562\t238\t562,561,\tp1,p2,\tMA,\n'
                     'C\tc\t561\t0\t561,\tp3,\tMC,\n')
    kraken.write_text('C\tb\t562\t126|126\t562:92 |:| 0:92\n'
                      'U\ta\t0\t126|126\t0:91\nC\tc\tgenus (taxid 561)\t126\t561:92\n')
    for name, cls, path in [('kaiju', KaijuAnnotator, kaiju), ('kraken2', Kraken2Annotator, kraken)]:
        obj = cls(dict(run_name=name, cmd=name, db_path='.'), {})
        frame = obj.parse_output(str(path)).set_index('seq')
        assert str(frame.loc['b', 'taxID']) == '562'
        if name == 'kaiju':
            assert frame.loc['b', 'taxID_confidence'] == 238
            assert pd.isna(frame.loc['a', 'taxID_confidence'])
        else:
            assert not confidence_columns(frame.columns)
    if incremental:
        for path in (kaiju, kraken):
            _ingest(path, ann, reports / (path.name + '.ingested'))
    else:
        subprocess.check_call([str(combiner), '-i', str(reports), '-o', str(ann), '-s', '1', '--chunk-rows', '1'])
    for restore in (False, True):
        data = pd.read_csv(ann / 's1.annotation.csv').set_index('seq')
        col = 'taxID_kaiju_0_confidence'
        assert confidence_columns(data.columns) == {col: 'taxID_kaiju_0'}
        assert data.loc['b', col] == 238 and data.loc['c', col] == 0
        assert pd.isna(data.loc['a', col])
        assert data.loc['b', 'taxID_kraken2_1'] == 562
        assert data.loc['c', 'taxID_kraken2_1'] == 561
        if not restore:
            finalize_annotations(ann)
            (ann / 's1.annotation.csv.tools').unlink(missing_ok=True)
            extra = reports / 's1_z.custom_z.out'
            _write_custom(extra, [('a', '562'), ('b', '4932')])
            _ingest(extra, ann, reports / 'z.ingested')
