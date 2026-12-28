from pathlib import Path

import pytest

from samovar.alignment_calls import align, best_hits, combine, read_taxids


def test_best_reported_hit_and_abstention():
    mapping = {"a": "2", "b": "3", "c": "2"}
    raw = ["q0\ta\t8", "q0\tb\t9", "q1\tb\t9", "q1\ta\t9.0",
           "q2\ta\t4", "q2\tc\t4", "q3\ta\t1", "q3\tb\t1", "q3\tc\t5"]
    assert best_hits(raw, mapping, 4, False) == {
        0: ("3", "9"), 1: (None, "9.0"), 2: ("2", "4"), 3: ("2", "5")}
    sam = ["@HD\tVN:1", "q0\t0\ta\t1\t42\t4M\t*\t0\t0\tACGT\tIIII\tAS:i:0",
           "q0\t256\tb\t1\t255\t4M\t*\t0\t0\tACGT\tIIII\tAS:i:-6"]
    assert best_hits(sam, mapping, 2, True) == {0: ("2", "0")}
    for bad in ["q0\tmissing\t5", "q0\ta\tNaN", "q1\ta\t2"]:
        with pytest.raises(ValueError):
            best_hits([bad], mapping, 1, False)
    with pytest.raises(ValueError, match="native"):
        best_hits(["q0\t0\ta"], mapping, 1, True)


def test_paired_concordance_has_no_fabricated_score():
    a, b = ("2", "-6"), ("3", "0")
    assert combine([a, b]) == combine([None, None]) == ("0", "")
    assert combine([(None, "0"), b]) == ("0", "")
    assert combine([None, a]) == a
    assert combine([b, b]) == ("3", "")


def test_fragment_keys_and_bad_mapping(tmp_path, monkeypatch):
    mapping = tmp_path / "taxids.tsv"
    mapping.write_text("ref\t901\nref\t902\n")
    with pytest.raises(ValueError, match="duplicate"):
        read_taxids(mapping)
    mapping.write_text("ref\t901\n")
    r1, r2 = tmp_path / "a.fq", tmp_path / "b.fq"
    for m, path in enumerate([r1, r2], 1):
        path.write_text(f"@opaque/10/{m}\nACGT\n+\nIIII\n")
    dest = tmp_path / "calls"
    def run(argv, check):
        query = Path(argv[argv.index("-query")+1])
        assert query.read_text() == ">q0\nACGT\n"
        Path(argv[argv.index("-out")+1]).write_text("q0\tref\t22.1\n")
    monkeypatch.setattr("samovar.alignment_calls.subprocess.run", run)
    monkeypatch.setattr("samovar.alignment_calls.resolve_executable", lambda *a, **k: "blastn")
    align("blastbin", [r1, r2], tmp_path, dest, 1)
    assert dest.read_text().splitlines()[-1] == "opaque/10\t901\t"
    r2.write_text("@other/2\nACGT\n+\nIIII\n")
    with pytest.raises(ValueError, match="mismatched"):
        align("blastbin", [r1, r2], tmp_path, dest, 1)
    assert dest.read_text().splitlines()[-1] == "opaque/10\t901\t"
