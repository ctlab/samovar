from fractions import Fraction

import pytest

from samovar.reverse_bracken import inputs, main, posterior, reference_species, reverse_table, species_counts


def test_reverse_toy_probabilities_and_zero_evidence(tmp_path):
    prior = tmp_path / "estimates"
    prior.write_text("taxonomy_id\ttaxonomy_lvl\tnew_est_reads\n901\tS\t30\n902\tS\t10\n")
    dist = tmp_path / "distribution"
    dist.write_text("mapped_taxid\tterms\n900\t901:1:4 902:1:2\n901\t901:3:4\n"
                    "903\t901:1:6 902:1:2\n904\t905:2:5\n0\t901:1:4\n")
    calls = reverse_table(dist, {"0", "900", "901", "903", "904"}, species_counts(prior), {"901", "902", "905"})
    # 7.5 / (7.5 + 5), distinct from the 0.75 abundance prior.
    assert calls == {"900": ("901", .6), "901": ("901", 1.0), "903": ("0", ""), "904": ("0", "")}
    assert posterior({"2": Fraction(1, 3), "3": Fraction(2, 6)}) == ("0", "")
    assert posterior({}) == ("0", "")


def test_reverse_rejects_bad_evidence(tmp_path):
    path = tmp_path / "dist"
    for terms in ("901:2:1", "901:0:0", "901:1:2 901:1:2", "902:1:2"):
        path.write_text(f"mapped_taxid\tterms\n900\t{terms}\n")
        with pytest.raises(ValueError):
            reverse_table(path, {"900"}, {"901": 8}, {"901", "902"})
    path.write_text("taxonomy_id\ttaxonomy_lvl\tnew_est_reads\n901\tG\t30\n")
    with pytest.raises(ValueError):
        species_counts(path)


def test_reverse_keeps_fragment_identity_and_length(tmp_path):
    a = tmp_path / "a.fq"
    good = "@s/1\nACGT\n+\nIIII\n"
    a.write_text(good)
    assert inputs(a) == ({"s"}, 4)
    for bad in (good * 2, good + "@other\nACG\n+\nIII\n", ""):
        a.write_text(bad)
        with pytest.raises(ValueError):
            inputs(a)
    with pytest.raises(SystemExit):
        main(["-i", "R1", "-I", "R2", "-d", "db", "-t", "1", "-o", "out"])


def test_reference_rank_and_inactive_labels(tmp_path):
    (tmp_path / "taxonomy").mkdir()
    (tmp_path / "taxonomy/nodes.dmp").write_text("901 | 900 | species | \n902 | 901 | strain | \n")
    index = tmp_path / "seqid2taxid.map"
    index.write_text("a\t901\nb\t902\n")
    with pytest.raises(ValueError, match="species"):
        reference_species(tmp_path)
    index.write_text("a\t901\n")
    refs = reference_species(tmp_path)
    dist = tmp_path / "dist"
    dist.write_text("mapped_taxid\tterms\n901\t901:2:2\n")
    assert reverse_table(dist, {"0"}, {"901": 1}, refs) == {}
    dist.write_text("mapped_taxid\tterms\n901\t901:2:2\n902\t902:1:2\n")
    with pytest.raises(ValueError, match="reference"):
        reverse_table(dist, {"901"}, {"901": 1}, refs)


def test_single_thread_when_pipeline_omits_t(monkeypatch):
    calls = []
    monkeypatch.setattr("samovar.reverse_bracken.classify", lambda *args: calls.append(args))
    main(["-i", "R1", "-d", "db", "-o", "out"])
    assert calls[0][3:] == (1, 1)
