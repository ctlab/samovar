"""Offline selection and catalog tests plus optional native skani validation."""
import csv
from pathlib import Path

import pytest

from samovar.MAG import ani, homology
from samovar.assembly_profiling import assembly_slot_extra, parse_slot_extra


@pytest.mark.parametrize("hits, decision, ref", [
    ({}, "novel", ""),
    ({"M1": (96, 100, 100)}, "novel", ""),
    ({"M1": (97, 70, 70)}, "matched", "M1"),
    ({"M1": (100, 10, 100)}, "insufficient_coverage", ""),
    ({"M1": (100, 100, 10)}, "insufficient_coverage", ""),
    ({"M1": (99, 99, 99), "M2": (99, 80, 80)}, "ambiguous", ""),
    ({"M1": (99, 99, 60), "M2": (98, 80, 80)}, "matched", "M2"),
])
def test_directional_matching(hits, decision, ref):
    for order in (hits, dict(reversed(list(hits.items())))):
        assert ani.decide(order, 97, 70) == (decision, ref)


def test_mag_slot_requires_explicit_thresholds():
    assert assembly_slot_extra() == ""
    opts = dict(mag_homology="skani", mag_min_ani=97, mag_min_af=70)
    assert parse_slot_extra(assembly_slot_extra(**opts)) == {"binners": [], **opts}
    for change in (dict(mag_min_ani=None), dict(mag_min_af=0), dict(mag_min_ani=101),
                   dict(mag_min_af=float("nan")), dict(mag_mode="map-initial"), dict(mag_homology="tetra")):
        with pytest.raises(ValueError, match="mag-min"):
            assembly_slot_extra(**{**opts, **change})


def test_catalog_contract_ani(tmp_path, monkeypatch):
    queries = tmp_path / "queries"
    queries.mkdir()
    catalog = tmp_path / "catalog/catalog.tsv"
    dest = tmp_path / "out.tsv"
    args = ["-c", str(queries), "-o", str(dest), "--catalog", str(catalog),
            "--mag-homology", "skani", "--mag-min-ani", "97", "--mag-min-af", "70"]
    assert homology.main(args) == 0
    assert len(dest.read_text().splitlines()) == 1
    monkeypatch.setattr(ani, "resolve_executable", lambda *a, **kw: "/test/skani")
    monkeypatch.setattr(ani.subprocess, "check_output", lambda *a, **k: ani.VERSION)
    identity = (100., 100., 100.)

    def measurements(binary, query, refs, threads):
        assert binary == "/test/skani"
        if query.stem == "tiny":
            return None, {}
        hits = {key: identity for key, path in refs.items() if path.read_text() == query.read_text()}
        return identity, hits

    monkeypatch.setattr(ani, "_dist", measurements)
    for name, seq in [("a", "ACGT"), ("other", "CCGG"), ("same", "ACGT"), ("tiny", "T")]:
        (queries / f"{name}.fa").write_text(f">c\n{seq}\n")
    for run in range(2):
        assert homology.main(args) == 0
        with dest.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        assert [row["mag_id"] for row in rows] == ["M0001", "M0002", "M0001", ""]
        assert [row["match"] for row in rows] == [str(run), str(run), "1", "0"]
        assert all(row["rms_z"] == "" for row in rows)
        assert len(homology.load_catalog(catalog)) == 2
        evidence = Path(str(dest) + ".ani.tsv").read_text()
        assert "unsupported" in evidence and ani.VERSION in evidence


@pytest.mark.optional
def test_native_skani_rejects_local_overlap(tmp_path):
    import shutil
    if not shutil.which("skani"):
        pytest.skip("skani 0.4.0 required")
    genome = Path(__file__).resolve().parents[1] / "data/test_genomes/meta/562.fna"
    sequence = homology.read_fasta_sequence(genome)
    short = tmp_path / "fragment.fa"
    short.write_text(">fragment\n" + sequence[:len(sequence)//8] + "\n")
    catalog = [{"mag_id": "M0001"}]
    exact, fragment = homology.assign_ids([genome, short], catalog, backend="skani",
                                         min_ani=97, min_af=70, references={"M0001": genome})
    assert exact["reference"] == "M0001"
    assert fragment["status"] == "insufficient_coverage" and not fragment["mag_id"]
    assert fragment["hits"]["M0001"][2] < 70


def test_configured_skani_parser_and_catalog_isolation(tmp_path, monkeypatch):
    from samovar.tools_import import import_tool

    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "local.yaml"))
    exe = tmp_path / "configured-binary"
    exe.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys
if sys.argv[1:] == ['--version']:
    print('skani 0.4.0')
    sys.exit()
assert sys.argv[1:7] == ['dist', '-t', '1', '--min-af', '0', '-q']
q = sys.argv[7]
print('Ref_file\\tQuery_file\\tANI\\tAlign_fraction_ref\\tAlign_fraction_query')
for path in Path(sys.argv[9]).read_text().splitlines():
    if Path(path).read_text() == Path(q).read_text():
        print(path, q, 100, 91, 98, sep='\\t')
""")
    exe.chmod(0o700)
    import_tool(name="skani", tool_type="mag_homology", exec_path=str(exe), also_repo_build=False)
    for name, seq in [("a", "ACGT"), ("b", "GCTT")]:
        catalog = tmp_path / (name + ".tsv")
        query = tmp_path / (name + ".fa")
        query.write_text(">bin\n" + seq + "\n")
        for i in range(2):
            row, = homology.stabilize_mags(query, catalog, tmp_path / "out", backend="skani",
                                          min_ani=97, min_af=70)
            assert row["match"] == i and row["mag_id"] == "M0001"
        assert row["hits"]["M0001"] == (100, 98, 91)
    with pytest.raises(ValueError, match="Missing MAG reference"):
        homology.main(["-c", str(query), "-o", "unused", "-r", str(tmp_path / "missing")])
    with pytest.raises(ValueError, match="in place"):
        homology.main(["-c", str(query), "-o", "unused", "-r", str(catalog),
                       "--catalog", str(tmp_path / "a.tsv")])


def test_output_cannot_erase_catalog_representatives(tmp_path):
    catalog = tmp_path / "catalog.tsv"
    stored = homology.catalog_fasta_dir(catalog)
    stored.mkdir()
    original = stored / "M0001.fa"
    original.write_text(">a\nACGT\n")
    alias = tmp_path / "alias"
    alias.symlink_to(stored, target_is_directory=True)
    with pytest.raises(ValueError, match="separate"):
        homology.stabilize_mags(tmp_path / "query", catalog, alias)
    assert original.read_text() == ">a\nACGT\n" and not catalog.exists()
