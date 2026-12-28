"""Small deterministic references. Neither a database nor a simulator is required."""
import hashlib

import pytest

from samovar.regeneration_reference import marker_paths, simulate_reference, validate_settings
from samovar.regenerate import library_templates


def test_rank_override_measures_realized_identity_and_preserves_input(tmp_path, monkeypatch):
    monkeypatch.setattr("samovar.parse_annotators.taxid_ncbi_rank", lambda x: "genus" if x == "561" else None)
    reference = tmp_path / "source.fa"
    text = ">first\n" + "ACGT" * 2500 + "\n>second\nNNNN\n"
    reference.write_text(text)
    dest = tmp_path / "copy.fa"
    policy = {"default": 1, "by_rank": {"genus": .98}}
    a = simulate_reference(reference, dest, "561", policy, 42)
    rows = dest.read_text().splitlines()
    assert rows[-2:] == [">second", "NNNN"]
    changes = sum(x != y for x, y in zip(rows[1], text.splitlines()[1]))
    assert 0 < changes == a["substitutions"] < 10000
    assert a["realized_identity"] == 1 - changes / 10000
    assert a["source"] == "by_rank" and a["requested_rank"] == "genus"
    assert a["simulated_fasta_sha256"] == hashlib.sha256(dest.read_bytes()).hexdigest()
    assert a == simulate_reference(reference, dest, "561", policy, 42)
    assert a != simulate_reference(reference, dest, "561", policy, 43)
    default = simulate_reference(reference, dest, "999", policy, 42)
    assert default["source"] == "default" and default["realized_identity"] == 1
    assert reference.read_text() == text
    with pytest.raises(ValueError, match="No regeneration ANI"):
        simulate_reference(reference, dest, "999", {"by_rank": {"genus": .98}}, 42)


@pytest.mark.parametrize("policy", [{}, {"default": True}, {"default": 98}, {"default": float("nan")},
                                    {"by_rank": {}}, {"by_rank": {"species": 0}}, {"by_rank": {"typo": 1}}])
def test_invalid_ani_policy(policy):
    with pytest.raises(ValueError):
        validate_settings({"ani": policy})


def test_marker_selection_requires_one_mapped_reference(tmp_path):
    mapping = tmp_path / "map.tsv"
    fasta = tmp_path / "marker.fna"
    source = {"mapping": str(mapping), "release": "fixture"}
    table = "requested_taxid\tfasta\n561\tmarker.fna\n"
    mapping.write_text(table)
    fasta.write_text(">a|taxid:562|\nACGT\n")
    assert marker_paths(source, ["561"]) == {"561": str(fasta)}
    with pytest.raises(ValueError, match="Missing 16S"):
        marker_paths(source, ["999"])
    mapping.write_text(table + "561\tmarker.fna\n")
    with pytest.raises(ValueError, match="one 16S"):
        marker_paths(source, ["561"])
    mapping.write_text(table)
    for bad in (">a\nAC-G\n", ">a\nAC\n>b\nGT\n", ""):
        fasta.write_text(bad)
        with pytest.raises(ValueError, match="ungapped"):
            marker_paths(source, ["561"])
    with pytest.raises(ValueError, match="Genome ANI"):
        validate_settings({"ani": {"default": .98}, "silva_16s": source})
    with pytest.raises(ValueError, match="reads manifest"):
        library_templates({"regeneration": {"silva_16s": source}})


def test_marker_rejects_mixed_and_unsupported_templates():
    from samovar.regenerate import community_libraries

    cfg = {"regeneration": {"silva_16s": {"release": "demo", "mapping": "map.tsv"}}}
    lib = dict(library_id="s", reads_generator="iss", weight=1, pool="")
    for values in ([lib, dict(lib, library_id="t")], [dict(lib, hybrid="short")],
                   [dict(lib, reads_generator="nanosim")]):
        with pytest.raises(ValueError, match="ISS"):
            community_libraries(cfg, {"sample": values}, "sample")


def test_silva_accession_and_resume_validation(tmp_path):
    import json
    from samovar.genome_index import _file_sha256
    from samovar.regeneration_reference import validate_exec_references

    mapping = tmp_path / "map.tsv"
    fasta = tmp_path / "marker.fa"
    fasta.write_text(">AB123.1.1450 Bacteria\nACGT\n")
    mapping.write_text("requested_taxid\tactual_taxid\tfasta\n561\t562\tmarker.fa\n")
    source = {"mapping": str(mapping), "release": "demo"}
    actual = {}
    marker_paths(source, ["561"], actual)
    assert actual == {"561": "562"}
    plan = {"configuration": {"regeneration": {"silva_16s": source}},
            "references": {"561": {"path": str(fasta), "fasta_sha256": _file_sha256(fasta)}},
            "mapping_sha256": _file_sha256(mapping)}
    (tmp_path / "regenerated").mkdir()
    (tmp_path / "regenerated/.regeneration.json").write_text(json.dumps(plan))
    validate_exec_references(tmp_path)
    fasta.write_text(">a|taxid:4932|\nACGT\n")
    with pytest.raises(ValueError, match="Ambiguous"):
        marker_paths(source, ["561"])
    with pytest.raises(ValueError, match="reference changed"):
        validate_exec_references(tmp_path)
    mapping.write_text("")
    with pytest.raises(ValueError, match="mapping changed"):
        validate_exec_references(tmp_path)


def test_merged_reference_identity_and_changed_ani_source(tmp_path):
    import json
    from samovar.genome_index import _file_sha256
    from samovar.merge import _merge_regeneration_plans
    from samovar.regeneration_reference import validate_exec_references

    a, b, out = [tmp_path / name for name in ("a", "b", "merged")]
    source = tmp_path / "source.fa"
    source.write_text(">a\nACGT\n")
    rel = "regenerated/.regeneration.json"
    plan = {"configuration": {"regeneration": {"ani": {"default": .98}}}, "communities": [],
            "references": {"561": {"path": str(source), "fasta_sha256": _file_sha256(source)}}}
    for path in (a, b, out):
        (path / "regenerated").mkdir(parents=True)
        (path / rel).write_text(json.dumps(plan))
    validate_exec_references(a)
    source.write_text(">a\nACGA\n")
    with pytest.raises(ValueError, match="reference changed"):
        validate_exec_references(a)
    plan.update(mapping_sha256="abc", truth_basis="mapped_16s_marker",
                configuration={"regeneration": {"silva_16s": {"mapping": "map.tsv"}}})
    for path in (a, b):
        (path / rel).write_text(json.dumps(plan))
    _merge_regeneration_plans([a, b], out, [{}, {}])
    merged = json.loads((out / rel).read_text())
    assert merged["mapping_sha256"] == "abc" and merged["truth_basis"] == "mapped_16s_marker"
