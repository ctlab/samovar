"""Independent sample profiles, GT semantics and correction through public contracts."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from samovar.abundance import input_to_abundance_tables, load_table_input
from samovar.annotation_convert import dump_builtin, load_builtin
from samovar.parse_annotators import Annotation
from samovar.profiles import (change_basis, load_profile, metadata, read_counts,
                              read_profiles, validate, write_profiles)
from samovar.scores import profile_scores


def table(values, ids=("562", "4932"), sample="s"):
    return pd.DataFrame({"taxid": list(ids), "N_" + sample: list(values)})


@pytest.fixture
def external_kraken_profiler(tmp_path, monkeypatch):
    import os
    import shutil
    import sys

    folder = tmp_path / "external profiler space's Ω"
    folder.mkdir()
    wrapper = folder / "kraken2_profile.py"
    shutil.copyfile(Path(__file__).parent / "data/kraken2_profile_wrapper.py", wrapper)
    fake = folder / "native kraken2"
    fake.write_text(f'#!{sys.executable}\n' + '''import json, sys
from pathlib import Path
args = sys.argv[1:]
db = Path(args[args.index('--db') + 1])
(db / 'argv.json').write_text(json.dumps(args))
if (db / 'fail').exists():
    raise SystemExit(7)
Path(args[args.index('--report') + 1]).write_text((db / 'report').read_text())
''')
    fake.chmod(0o755)
    config = Path(os.environ["SAMOVAR_CONFIG"])
    cfg = json.loads(config.read_text())
    cfg['tools'] = {key: value for key, value in cfg['tools'].items() if key.split(':')[0] != 'kraken2'}
    cfg.get('tool_envs', {}).pop('kraken2', None)
    cfg["tools"]["kraken2"] = {"type": "annotator", "exec": {"path": str(fake)}}
    config.write_text(json.dumps(cfg))
    foreign = folder / "foreign"
    foreign.mkdir()
    for name in ("python", "python3", "kraken2"):
        path = foreign / name
        path.write_text("#!/bin/sh\nexit 91\n")
        path.chmod(0o755)
    monkeypatch.setenv("PATH", str(foreign) + os.pathsep + os.environ["PATH"])
    db = folder / "database"
    db.mkdir()
    (db / "report").write_text("30\t3\t3\tU\t0\tunclassified\n"
                              "70\t7\t0\tR\t1\troot\n"
                              "70\t7\t3\tG\t561\t  genus\n"
                              "40\t4\t4\tS\t562\t    species\n")
    reads = folder / "reads.fastq"
    reads.write_text("@read\nACGT\n+\nIIII\n")
    return wrapper, db, reads


@pytest.mark.parametrize("paired", [False, True])
def test_external_profiler_import_and_production_launch(external_kraken_profiler, paired, capsys):
    import subprocess
    from samovar.tools_import import main as import_main
    from samovar.annotators_wrapper import get_annotator_instance
    from argparse import Namespace
    from samovar.config import PipelineConfig

    wrapper, db, reads = external_kraken_profiler
    argv = ["--name", "external_profile", "--type", "profiler", "--exec-path", str(wrapper),
            "--tool-version", "test", "--db-path", str(db)]
    assert import_main(argv) == 0
    settings = wrapper.parent / "prepare.yaml"
    settings.write_text(__import__("yaml").safe_dump({"annotators": [dict(
        type="external_profile", cmd="external_profile", run_name="named_profile", db_path=str(db))]}))
    cfg = PipelineConfig.from_args(Namespace(input_config=str(settings), input_dir=None,
                                            output_dir=str(wrapper.parent / "run"), kraken2=None, kaiju=None))
    if paired:
        import shlex
        cfg = PipelineConfig.from_args(Namespace(input_config=None, input_dir=None,
            output_dir=str(wrapper.parent / 'cli_run'), kraken2=None, kaiju=None,
            cmd_named_profile=[[shlex.join(['external_profile', str(db)])]]))
    ann = cfg.annotators[0]
    assert ann.output_level == "profile"
    assert "not on PATH" not in capsys.readouterr().err
    tool = get_annotator_instance(ann.type, vars(ann), {})
    out = Path(tool.get_expected_outputs("patient_A", str(wrapper.parent))[0])
    command = tool.get_snakemake_shell_cmd(str(reads), str(reads) if paired else "", [str(out)])
    subprocess.run(["bash", "-e", "-c", command], check=True)
    frame, info = load_profile(out)
    assert dict(zip(frame.taxid, frame.N_patient_A)) == {"0": 3, "561": 3, "562": 4}
    assert info["identity"] == "named_profile" and info["database"] == str(db)
    assert info["rank"] == "taxid" and info["normalization"] == "all"
    args = json.loads((db / "argv.json").read_text())
    assert ("--paired" in args) == paired
    assert not list((wrapper.parent / ".tmp").iterdir())


@pytest.mark.parametrize("mode", ["empty", "no_hits", "blank", "malformed", "negative", "duplicate", "failure"])
def test_external_profiler_empty_and_failed_results(external_kraken_profiler, mode):
    import subprocess
    from samovar.paths import python_path
    wrapper, db, reads = external_kraken_profiler
    if mode == "empty":
        reads.write_text("")
    elif mode == "no_hits":
        (db / "report").write_text("100\t1\t1\tU\t0\tunclassified\n")
    elif mode == "failure":
        (db / "fail").touch()
    else:
        report = {"blank": "", "malformed": "broken\n", "negative": "0\t1\t-1\tS\t562\tspecies\n",
                  "duplicate": "50\t1\t1\tS\t562\tspecies\n" * 2}[mode]
        (db / "report").write_text(report)
    out = wrapper.parent / "result.csv"
    result = subprocess.run([python_path(), str(wrapper), "-i", str(reads), "-d", str(db),
                             "-o", str(out), "-t", "2"], capture_output=True, text=True)
    if mode in {"empty", "no_hits"}:
        assert result.returncode == 0, result.stderr
        frame, _ = load_profile(out)
        assert frame.empty if mode == "empty" else frame.taxid.tolist() == ["0"]
    else:
        assert result.returncode != 0
        assert not out.exists() and not Path(str(out) + ".profile.json").exists()
    assert not list((wrapper.parent / ".tmp").iterdir())


def test_sylph_native_profile_uses_explicit_taxonomy_and_organism_abundance(tmp_path):
    mapping = tmp_path / "genomes.syldb.taxonomy.tsv"
    mapping.write_text("Genome_file\ttaxid\ng1.fna\t562\ng2.fna\t562\n")
    raw = tmp_path / "native.tsv"
    header = "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\n"
    raw.write_text(header + "reads_R1.fq\tg1.fna\t25\t60\nreads_R1.fq\tg2.fna\t75\t40\n")
    settings = {"genome_taxonomy": str(mapping), "sample": "original_sample"}
    frame, info = load_profile(raw, settings)
    assert frame.to_dict("list") == {"taxid": ["562"], "N_original_sample": [100.]}
    assert (info["unit"], info["basis"], info["normalization"]) == ("percent", "organisms", "classified")
    assert info["rank"] == "taxid"
    mapping.write_text("Genome_file\ttaxid\ng1.fna\t511145\ng2.fna\t83333\n")
    from samovar.profiles import at_rank
    frame, info = load_profile(raw, settings)
    species, _ = at_rank(frame, info, "species", Path(__file__).parent / "data/taxdump")
    assert species.taxid.tolist() == ["562"] and species.N_original_sample.item() == 100
    mapping.write_text("Genome_file\ttaxid\ng1.fna\t562\ng2.fna\t562\n")
    raw.write_text(header)
    frame, _ = load_profile(raw, {**settings, "format": "sylph"})
    assert frame.empty and list(frame) == ["taxid", "N_original_sample"]
    raw.write_text(header + "reads_R1.fq\tunknown.fna\t100\t100\n")
    with pytest.raises(ValueError, match="lack explicit taxonomy"):
        load_profile(raw, settings)
    raw.write_text(header + "a\tg1.fna\t50\t50\nb\tg2.fna\t50\t50\n")
    with pytest.raises(ValueError, match="one Sylph sample"):
        load_profile(raw, settings)
    raw.write_text(header + "a\tg1.fna\t-1\t100\n")
    with pytest.raises(ValueError, match="nonnegative"):
        load_profile(raw, settings)
    raw.write_text(header + "a\tg1.fna\t33.3334\t0\na\tg2.fna\t33.3334\t0\na\tg1.fna\t33.3333\t0\n")
    frame, _ = load_profile(raw, settings)
    assert frame.N_original_sample.sum() == pytest.approx(100)
    with pytest.raises(ValueError, match="NCBI abundance"):
        load_profile(raw, {**settings, "taxonomy": "gtdb"})
    mapping.write_text("Genome_file\ttaxid\ng1.fna\tSGB1\ng2.fna\t562\n")
    with pytest.raises(ValueError, match="positive NCBI taxids"):
        load_profile(raw, settings)


def annotation(frame, name="mpa", **info):
    return Annotation.from_abundance_tables({name: frame}, {name: metadata(info)})


def test_mixed_annotation_keeps_both_channels_and_roundtrip(tmp_path):
    obj = Annotation.from_long_table(pd.DataFrame({"seq": ["r1", "r2"], "sample": ["s", "s"], "taxID_kaiju_0": [562, 562]}))
    obj.add_profiles({"mpa_ref": table([25, 75])}, {"mpa_ref": metadata(dict(unit="percent", basis="organisms", database="ref"))})
    got = input_to_abundance_tables(obj)
    assert set(got) == {"kaiju", "mpa_ref"}
    assert len(obj.DataFrame) == 2 and "seq" not in got["mpa_ref"]
    dest = tmp_path / "profiles"
    dump_builtin(obj, dest, "abundance")
    loaded = load_table_input(dest)
    assert loaded.DataFrame.empty
    assert loaded.profile_metadata["mpa_ref"]["basis"] == "organisms"
    pd.testing.assert_frame_equal(input_to_abundance_tables(loaded)["mpa_ref"], got["mpa_ref"], check_dtype=False)
    # Conversion caches must not introduce a second copy of the read output.
    assert set(input_to_abundance_tables(obj)) == set(got)


@pytest.mark.parametrize("stage", ["initial", "regenerated", "reprofiled"])
def test_report_contract_preserves_mixed_profiles_without_truth(tmp_path, stage):
    from samovar.profiles import report_profiles
    obj = Annotation.from_long_table(pd.DataFrame({"seq": ["r1", "r2"], "sample": ["s", "s"],
        "taxID_kaiju_0": [562, 0], "taxID_kaiju_1": [4932, 4932]}))
    obj.add_profiles({"mpa": table([20, 70])}, {"mpa": metadata(dict(unit="percent", basis="organisms",
        database="markers", unassigned_by_sample={"s": 0.1}))})
    obj.abundance_tables["kaiju"] = table([2, 0])  # old conversion cache, not a new profiler
    config = {"run_config": [dict(run_name="kaiju", type="kaiju", db_path="refseq")]}
    rows = report_profiles(obj, tmp_path, stage, config)
    tables, metas = read_profiles(tmp_path)
    assert set(tables) == {"taxID_kaiju_0", "taxID_kaiju_1", "mpa"}
    assert tables["taxID_kaiju_0"].set_index("taxid").N_s.to_dict() == {"0": 1, "562": 1}
    assert metas["taxID_kaiju_0"]["unassigned_by_sample"] == {"s": 0.5}
    assert metas["taxID_kaiju_1"]["database"] == "refseq"
    assert metas["mpa"]["unit"] == "percent" and metas["mpa"]["basis"] == "organisms"
    assert all(row["stage"] == stage for row in rows.values())
    assert len(rows) == 3 and "seq" not in tables["mpa"]
    # Independent units/bases stay separate, and rebuilding cannot change counts.
    before = {p.name: p.read_bytes() for p in tmp_path.iterdir()}
    report_profiles(obj, tmp_path, stage, config)
    assert before == {p.name: p.read_bytes() for p in tmp_path.iterdir()}


def test_report_contract_empty_unclassified_unresolved_and_invalid_metadata(tmp_path):
    from samovar.profiles import report_profiles
    obj = Annotation.from_abundance_tables(
        {"empty": table([], ids=()), "unknown": table([5], ids=("0",)),
         "native": table([100], ids=("unmapped:SGB1",))},
        {"empty": metadata(), "unknown": metadata({"normalization": "all"}),
         "native": metadata({"unit": "percent", "basis": "organisms"})})
    rows = list(report_profiles(obj, tmp_path, "initial").values())
    assert [r["status"] for r in rows] == ["empty", "all-unclassified", "available"]
    assert rows[2]["unresolved_fraction"] == 1
    assert rows[0]["unassigned_fraction"] is None
    obj.profile_metadata["empty"]["unassigned_by_sample"] = {"s": 1.0}
    assert report_profiles(obj, tmp_path, "initial")["0"]["status"] == "all-unclassified"
    obj.profile_metadata["native"]["unassigned_by_sample"] = {"absent": 0.1}
    with pytest.raises(ValueError, match="unknown samples"):
        report_profiles(obj, tmp_path, "initial")


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -1, "broken"])
def test_invalid_values_are_errors(value):
    with pytest.raises((ValueError, TypeError)):
        validate(table([value, 1]))


def test_presence_is_binary_and_empty_sample_is_preserved(tmp_path):
    with pytest.raises(ValueError, match="0 or 1"):
        validate(table([0.1, 1]), {"kind": "presence"})
    frame = table([], ids=())
    write_profiles(tmp_path, {"gt": frame}, {"gt": metadata({"kind": "presence"})})
    tables, metas = read_profiles(tmp_path)
    assert list(tables["gt"]) == ["taxid", "N_s"] and tables["gt"].empty
    scores = profile_scores(table([1, 0]), tables["gt"], metadata(), metas["gt"]).iloc[0]
    assert scores.fp == 1 and scores.fn == scores.tp == 0
    assert np.isnan(scores.recall) and np.isnan(scores.l1_norm)


def test_profile_scores_count_taxa_not_artificial_reads():
    pred = table([1, 99], ids=("562", "9606"))
    gt = table([1, 1], ids=("562", "4932"))
    score = profile_scores(pred, gt, metadata(), metadata({"kind": "presence"})).iloc[0]
    assert (score.tp, score.fp, score.fn) == (1, 1, 1)
    assert score.precision == score.recall == score.f1 == 0.5
    assert np.isnan(score.bray_curtis)
    with pytest.raises(ValueError, match="sample identities"):
        profile_scores(pred, gt.rename(columns={"N_s": "N_other"}), metadata(), metadata())
    with pytest.raises(ValueError, match="basis"):
        profile_scores(pred, gt, metadata(), metadata({"basis": "organisms"}))


def test_prepare_reuses_generate_genomes_as_profile_references(tmp_path, monkeypatch):
    import yaml
    from argparse import Namespace

    from samovar.config import PipelineConfig
    from samovar.paths import write_config
    from samovar.profiles import reference_lengths

    monkeypatch.setenv("SAMOVAR_CONFIG", str(tmp_path / "config.json"))
    write_config({"root": str(tmp_path), "tools": {}, "custom-flags": []}, also_repo_build=False)
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    _write_fasta(genomes / "562.fna", 12)
    _write_fasta(genomes / "4932.fna", 8)
    host = tmp_path / "9606.fna"
    _write_fasta(host, 16)
    other = tmp_path / "other.fna"
    _write_fasta(other, 4)
    out = tmp_path / "out"
    cfg_dir = out / ".generate" / "configs"
    cfg_dir.mkdir(parents=True)
    (cfg_dir / "iss_config.yaml").write_text(yaml.safe_dump({
        "genome_dir": str(genomes),
        "genomes": [str(genomes / "562.fna"), str(genomes / "4932.fna")],
        "host_genome": str(host),
    }), encoding="utf-8")
    (tmp_path / "reads").mkdir()
    config = PipelineConfig.from_args(Namespace(
        input_config=None, input_dir=str(tmp_path / "reads"), output_dir=str(out),
        threads=None, cores=1, mem_mb=None, custom_cli_flags={},
    ))
    assert config.profile_references["562"].endswith("562.fna")
    assert config.profile_references["4932"].endswith("4932.fna")
    assert config.profile_references["9606"].endswith("9606.fna")
    assert reference_lengths({"562", "4932"}, out / "genomes", {
        "profile_references": config.profile_references,
    }) == {"562": 12, "4932": 8}

    spec = tmp_path / "refs.yaml"
    spec.write_text(yaml.safe_dump({"profile_references": {"562": str(other)}}), encoding="utf-8")
    kept = PipelineConfig.from_args(Namespace(
        input_config=str(spec), input_dir=str(tmp_path / "reads"), output_dir=str(out),
        threads=None, cores=1, mem_mb=None, custom_cli_flags={},
    ))
    assert kept.profile_references == {"562": str(other.resolve())}

    (cfg_dir / "iss_config.yaml").write_text(yaml.safe_dump({
        "genomes": [str(genomes / "562.fna"), str(genomes / "562.fasta")],
    }), encoding="utf-8")
    _write_fasta(genomes / "562.fasta", 6)
    bare = tmp_path / "bare"
    (bare / "reads").mkdir(parents=True)
    bare_out = tmp_path / "bare_out"
    (bare_out / ".generate" / "configs").mkdir(parents=True)
    (bare_out / ".generate" / "configs" / "iss_config.yaml").write_text(
        (cfg_dir / "iss_config.yaml").read_text(), encoding="utf-8"
    )
    skipped = PipelineConfig.from_args(Namespace(
        input_config=None, input_dir=str(bare / "reads"), output_dir=str(bare_out),
        threads=None, cores=1, mem_mb=None, custom_cli_flags={},
    ))
    assert "562" not in (skipped.profile_references or {})


def test_profile_pin_does_not_create_a_genome_directory(tmp_path):
    from samovar.profiles import reference_lengths

    source = tmp_path / "reference.fa"
    _write_fasta(source, 8)
    (tmp_path / ".log").mkdir()
    assert reference_lengths({"562"}, tmp_path / "genomes", {"profile_references": {"562": str(source)}}) == {"562": 8}
    pin = json.loads((tmp_path / ".log" / "profile_references.json").read_text())
    assert pin["562"]["length"] == 8
    assert not (tmp_path / "genomes").exists()
    assert not (tmp_path / ".genomes").exists()


def test_length_conversion_and_exact_fragment_allocation():
    frame = table([50, 50])
    info = metadata(dict(unit="percent", basis="organisms"))
    reads, rm = change_basis(frame, info, "reads", {"562": 1000, "4932": 3000})
    assert reads.N_s.tolist() == [0.25, 0.75]
    back, _ = change_basis(reads, rm, "organisms", {"562": 1000, "4932": 3000})
    assert back.N_s.tolist() == [0.5, 0.5]
    counts, cm = read_counts(frame, info, 101, {"562": 1000, "4932": 3000})
    assert counts.N_s.tolist() == [25, 76] and cm["basis"] == "reads"
    with pytest.raises(ValueError, match="reference lengths"):
        read_counts(frame, info, 100, {"562": 1000})


def _write_fasta(path, bases):
    path.write_text(f">{path.stem}\n" + ("ACGT" * ((bases + 3) // 4))[:bases] + "\n")


def test_profile_reference_selection_is_pinned_and_changes_fail(tmp_path):
    from samovar.profiles import reference_lengths
    source = tmp_path / "reference.fa"
    _write_fasta(source, 8)
    selected = tmp_path / "genomes"
    config = {"profile_references": {"562": str(source)}}
    assert reference_lengths({"562"}, selected, config) == {"562": 8}
    pin = json.loads((selected / ".profile_references.json").read_text())
    assert Path(pin["562"]["path"]) == source.resolve()
    assert pin["562"]["length"] == 8
    assert reference_lengths({"562"}, selected, config) == {"562": 8}
    _write_fasta(source, 4)
    with pytest.raises(ValueError, match="reference changed"):
        reference_lengths({"562"}, selected, config)


def test_explicit_genome_choice_sets_basis_conversion(tmp_path):
    from samovar.profile_pipeline import align_truth
    from samovar.profiles import reference_lengths
    from samovar.scores import profile_scores
    reads = {"562": 0.5, "4932": 0.5}
    lengths_x = {"562": 2_000_000, "4932": 3_000_000}
    org = {tax: reads[tax] / lengths_x[tax] for tax in reads}
    scale = sum(org.values())
    org = {tax: value / scale for tax, value in org.items()}
    pred = pd.DataFrame({"taxid": list(org), "N_A": [org[tax] * 100 for tax in org]})
    truth = pd.DataFrame({"taxid": ["562", "4932"], "N_A": [0.5, 0.5]})
    pred_meta = metadata(dict(unit="percent", basis="organisms", taxonomy="ncbi", rank="species", normalization="classified"))
    truth_meta = metadata(dict(unit="fraction", basis="reads", taxonomy="ncbi", rank="species", normalization="classified"))
    genomes = {}
    for name, n in (("562_X", 2_000_000), ("562_Y", 6_000_000), ("4932", 3_000_000)):
        path = tmp_path / f"{name}.fna"
        _write_fasta(path, n)
        genomes[name] = path
    yeast = str(genomes["4932"])

    def bc(choice):
        folder = tmp_path / f"genomes_{choice}"
        config = {"profile_references": {"562": str(genomes[f"562_{choice}"]), "4932": yeast}}
        converted_pred, pm, converted_truth, tm = align_truth(pred, pred_meta, truth, truth_meta, folder, config)
        return float(profile_scores(converted_pred, converted_truth, pm, tm).bray_curtis.iloc[0])

    assert bc("X") == pytest.approx(0.0)
    assert bc("Y") == pytest.approx(0.2666666666666666)
    pin = json.loads((tmp_path / "genomes_Y" / ".genomes" / ".profile_references.json").read_text())
    assert not (tmp_path / "genomes_Y" / "genomes").exists()
    assert pin["562"]["length"] == 6_000_000
    assert pin["562"]["path"].endswith("562_Y.fna")
    ambiguous = tmp_path / "both"
    ambiguous.mkdir()
    _write_fasta(ambiguous / "562_X.fna", 20)
    _write_fasta(ambiguous / "562_Y.fna", 60)
    assert reference_lengths({"562"}, ambiguous)["562"] == 20
    with pytest.raises(ValueError, match="profile_references"):
        reference_lengths({"562"}, tmp_path / "empty")


def test_profile_score_keeps_taxa_without_a_selected_genome(tmp_path):
    from samovar.profile_pipeline import align_truth

    genome = tmp_path / "562.fna"
    _write_fasta(genome, 1000)
    pred = pd.DataFrame({"taxid": ["562", "561"], "N_A": [80.0, 20.0]})
    truth = pd.DataFrame({"taxid": ["562", "561", "564"], "N_A": [0.7, 0.2, 0.1]})
    pred_meta = metadata(dict(unit="percent", basis="organisms", taxonomy="ncbi", rank="species", normalization="classified"))
    truth_meta = metadata(dict(unit="fraction", basis="reads", taxonomy="ncbi", rank="species", normalization="classified"))
    converted_pred, pm, converted_truth, tm = align_truth(
        pred,
        pred_meta,
        truth,
        truth_meta,
        tmp_path / "run",
        {"profile_references": {"562": str(genome)}},
    )
    assert set(converted_truth.taxid.astype(str)) == {"562", "561", "564"}
    kept = converted_truth.set_index("taxid")
    assert kept.loc["561", "N_A"] == pytest.approx(0.2)
    assert kept.loc["564", "N_A"] == pytest.approx(0.1)
    assert set(tm["unweighted_taxids"]) == {"561", "564"}
    scored = profile_scores(converted_pred, converted_truth, pm, tm)
    assert int(scored.tp.iloc[0]) == 2
    assert int(scored.fn.iloc[0]) == 1


def test_incompatible_taxonomy_and_unassigned_length_are_explicit_errors():
    with pytest.raises(ValueError, match="taxonomy"):
        profile_scores(table([1, 2]), table([1, 2]), metadata(), metadata({"taxonomy": "gtdb"}))
    with pytest.raises(ValueError, match="unassigned mass"):
        change_basis(table([30, 50]), metadata(dict(unit="percent", basis="organisms", normalization="all")), "reads", {"562": 1000, "4932": 3000})


def test_native_metaphlan_retains_unresolved_taxa_and_avoids_clade_doublecount(tmp_path):
    path = tmp_path / "mpa.txt"
    path.write_text("#clade_name\tNCBI_tax_id\trelative_abundance\n"
                    "k__Bacteria\t2\t100\n"
                    "k__Bacteria|s__E_coli\t2|562\t70\n"
                    "k__Bacteria|s__unknown\t2|\t30\n")
    frame, meta = load_profile(path, {"sample": "real_sample"})
    assert meta["basis"] == "organisms" and meta["unit"] == "percent"
    assert frame.N_real_sample.sum() == 100 and len(frame) == 2
    assert any(t.startswith("unmapped:") for t in frame.taxid)


def test_cami_multiple_samples_including_empty(tmp_path):
    path = tmp_path / "gold.profile"
    path.write_text("@SampleID:empty\n@TaxonomyID:ncbi\n@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE\n"
                    "@SampleID:other\n@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE\n"
                    "562\tspecies\t562\tE_coli\t100\n")
    frame, meta = load_profile(path)
    assert list(frame) == ["taxid", "N_empty", "N_other"]
    assert frame.N_empty.sum() == 0 and frame.N_other.sum() == 100
    assert load_builtin(path, "cami").DataFrame.empty


def test_typed_cami_roundtrip_preserves_identity_units_and_unassigned_mass(tmp_path):
    obj = annotation(table([30, 50]), unit="percent", basis="organisms", normalization="all", database="marker-db")
    path = dump_builtin(obj, tmp_path / "export.profile", "cami")
    back = load_builtin(path, "cami")
    assert set(back.abundance_tables) == {"mpa"}
    assert back.profile_metadata["mpa"]["basis"] == "organisms"
    assert back.profile_metadata["mpa"]["database"] == "marker-db"
    assert back.abundance_tables["mpa"].N_s.sum() == 80


@pytest.mark.parametrize("mode, expected", [("table", [0.25, 0.75]), ("illumina", [0.5, 0.5])])
def test_camisim_boundary_does_not_apply_genome_length_twice(tmp_path, monkeypatch, mode, expected):
    from samovar import camisim
    from samovar.reads_generators import _simulate_camisim_sample
    import yaml
    genomes = {}
    for tax, length in (("562", 1000), ("4932", 3000)):
        path = tmp_path / (tax + ".fna")
        path.write_text(">chr\n" + "A" * length + "\n")
        genomes[tax] = str(path)
    monkeypatch.setattr(camisim, "default_generate_config", lambda **kw: {"mode": mode})
    def run(path):
        cfg = yaml.safe_load(Path(path).read_text())
        assert [cfg["communities"][0][tax] for tax in ("562", "4932")] == expected
        # Stop at the simulator boundary after checking the actual serialized input.
        raise RuntimeError("boundary checked")
    monkeypatch.setattr(camisim, "run_from_config", run)
    with pytest.raises(RuntimeError, match="boundary checked"):
        _simulate_camisim_sample("camisim", {"562": 25, "4932": 75}, genomes, tmp_path / "out", "s", "mpa",
            model="hiseq", cpus=1, seed=42, gzip_reads=False, flags=[], ids=[], config={})


def test_ratio_correction_saved_apply_and_held_out_bias(tmp_path):
    from samovar.abundance_correctors import run_export
    training_table = table([80, 20, 10], ids=("562", "4932", "9606"))
    training_table["N_empty"] = 0
    train = annotation(training_table)
    truth = table([40, 60])
    held_out = annotation(table([40, 10, 5], ids=("562", "4932", "9606")))
    target = table([20, 30])
    model = tmp_path / "model.json"
    cfg = dict(reference=train, reference_truth=(truth, metadata()), profile_model=str(model))
    run_export("profile_ratio", held_out, tmp_path / "first", cfg)
    corrected, metas = read_profiles(tmp_path / "first")
    result = corrected["mpa_profile_ratio"]
    before = profile_scores(held_out.abundance_tables["mpa"], target, metadata(), metadata()).iloc[0]
    after = profile_scores(result, target, metas["mpa_profile_ratio"], metadata()).iloc[0]
    assert after.l1_norm < before.l1_norm
    assert result.loc[result.taxid == "9606", "N_s"].item() == 0
    payload = json.loads(model.read_text())
    assert payload["profiles"]["mpa"]["factors"]["9606"] == 0
    assert payload["profiles"]["mpa"]["factors"]["562"] == pytest.approx(0.55)
    assert payload["profiles"]["mpa"]["factors"]["4932"] == pytest.approx(3.3)
    assert "N_empty" in train.abundance_tables["mpa"]
    nonempty = training_table.copy()
    nonempty.loc[0, "N_empty"] = 1
    with pytest.raises(ValueError, match="profile/truth samples differ"):
        run_export("profile_ratio", held_out, tmp_path / "mismatch", {
            "reference": annotation(nonempty), "reference_truth": (truth, metadata())})
    before_mtime = model.stat().st_mtime_ns
    run_export("profile_ratio", held_out, tmp_path / "loaded", {"profile_model": str(model)})
    assert model.stat().st_mtime_ns == before_mtime
    pd.testing.assert_frame_equal(read_profiles(tmp_path / "loaded")[0]["mpa_profile_ratio"], result)
    unseen = annotation(table([40, 10, 5, 2], ids=("562", "4932", "9606", "2886930")))
    run_export("profile_ratio", unseen, tmp_path / "unseen", {"profile_model": str(model)})
    assert read_profiles(tmp_path / "unseen")[0]["mpa_profile_ratio"].query("taxid == '2886930'").N_s.item() > 0
    with pytest.raises(ValueError, match="basis"):
        run_export("profile_ratio", annotation(table([50, 50]), basis="organisms"), tmp_path / "bad", {"profile_model": str(model)})


def test_ratio_rejects_corrupt_saved_coefficients(tmp_path):
    from samovar.abundance_correctors import run_export
    target = annotation(table([1, 2]))
    path = tmp_path / "model.json"
    run_export("profile_ratio", target, tmp_path / "trained", {
        "reference": target, "reference_truth": (table([1, 2]), metadata()), "profile_model": str(path)})
    payload = json.loads(path.read_text())
    payload["profiles"]["mpa"]["factors"]["562"] = -1
    path.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="coefficient"):
        run_export("profile_ratio", target, tmp_path / "bad", {"profile_model": str(path)})


def test_profile_input_prepare_does_not_create_per_read_model(tmp_path):
    from samovar.config import PipelineConfig, AnnotatorConfig
    c = PipelineConfig(output_dir=str(tmp_path), annotators=[AnnotatorConfig(
        run_name="mpa_ref", type="custom", cmd="unused", db_path=".", output_level="profile")])
    script = Path(c.generate_pipeline(str(tmp_path))).read_text()
    assert "samovar.profiles collect" in script and "samovar.profiles correct" in script
    assert "ML.py" not in script and "samovar.combine_tables finalize" not in script
    cfg = __import__("yaml").safe_load((tmp_path / ".log/configs/config_reannotate.yaml").read_text())
    assert cfg["run_config"][0]["output_level"] == "profile"
    imported = PipelineConfig(output_dir=str(tmp_path / "imported"), annotators=[],
                              profile_inputs={"external": {"path": "profile.csv"}})
    with pytest.raises(ValueError, match="matching run_name"):
        imported.generate_pipeline(imported.output_dir)
    imported.endpoint = "viz_initial"
    script = Path(imported.generate_pipeline(imported.output_dir)).read_text()
    assert "Using supplied sample profiles" in script

def test_bracken_profile_uses_estimated_read_counts(tmp_path):
    raw = tmp_path / 'sample.bracken.tsv'
    header = 'name\ttaxonomy_id\ttaxonomy_lvl\tnew_est_reads\tfraction_total_reads\n'
    raw.write_text(header + 'Ecoli\t562\tS\t25\t0.9\nYeast\t4932\tS\t75\t0.1\n')
    frame, info = load_profile(raw, {'sample': 'original'})
    assert frame.to_dict('list') == {'taxid': ['562', '4932'], 'N_original': [25., 75.]}
    assert (info['unit'], info['basis'], info['rank']) == ('counts', 'reads', 'species')
    raw.write_text(header)
    frame, _ = load_profile(raw, {'format': 'bracken', 'sample': 'original'})
    assert frame.empty and list(frame) == ['taxid', 'N_original']
    raw.write_text(header + 'Ecoli\t562\tS\t-1\t0.9\n')
    with pytest.raises(ValueError, match='nonnegative'):
        load_profile(raw, {'format': 'bracken'})
    raw.write_text(header + 'Ecoli\t562\tG\t1\t0.9\n')
    with pytest.raises(ValueError, match='species'):
        load_profile(raw, {'format': 'bracken'})


def test_bracken_estimator_configured_python_empty_threshold_and_failure(tmp_path, monkeypatch):
    import subprocess
    from samovar.profiles import run_bracken
    from samovar.paths import python_path
    report = tmp_path / 'sample report.txt'
    report.write_text('100\t12\t0\tR\t1\troot\n100\t12\t12\tS\t562\t  Ecoli\n')
    (tmp_path / 'database126mers.kmer_distrib').write_text('distribution')
    output = tmp_path / 'raw.tsv'
    script = str(tmp_path / 'program with spaces.py')
    Path(script).touch()
    monkeypatch.setattr('samovar.paths.resolve_executable', lambda *a, **k: script)
    calls = []
    def run(argv, **kwargs):
        calls.append(argv)
        assert kwargs['check']
        raise subprocess.CalledProcessError(2, argv)
    monkeypatch.setattr(subprocess, 'run', run)
    with pytest.raises(subprocess.CalledProcessError):
        run_bracken(report, tmp_path, output, 126, 10)
    assert calls[0][:2] == [python_path(), script]
    assert calls[0][calls[0].index('-i')+1] == str(report)
    calls.clear()
    run_bracken(report, tmp_path, output, 126, 13)
    assert not calls and load_profile(output, {'format': 'bracken'})[0].empty
    report.write_text('broken report\n')
    with pytest.raises(ValueError, match='Malformed'):
        run_bracken(report, tmp_path, output, 126)
    with pytest.raises(FileNotFoundError):
        run_bracken(report, tmp_path, output, 100)


def test_motus3_profile_preserves_species_unknowns_mass_and_roundtrip(tmp_path):
    raw = tmp_path / 'native.motus'
    raw.write_text('# motus version 3.1.0\n#consensus_taxonomy\tNCBI_tax_id\toriginal\n'
                   'Ecoli [ref_mOTU_v3_1]\t562\t0.2\n'
                   'Other Ecoli [ref_mOTU_v3_2]\t562\t0.1\n'
                   'unknown Clostridiales [meta_mOTU_v3_3]\t186802\t0.3\n'
                   'Novel [ext_mOTU_v3_4]\tNA\t0.1\nunassigned\tNA\t0.3\n')
    frame, info = load_profile(raw)
    assert frame.set_index('taxid').N_original.to_dict() == {
        '562': pytest.approx(0.3), 'unmapped:meta_mOTU_v3_3': 0.3,
        'unmapped:ext_mOTU_v3_4': 0.1, '0': 0.3}
    assert (info['unit'], info['basis'], info['normalization']) == ('fraction', 'organisms', 'all')
    assert info['unassigned_by_sample'] == {'original': 0.3}
    obj = Annotation.from_abundance_tables({'motus_db': frame}, {'motus_db': info})
    dump_builtin(obj, tmp_path/'exported', 'abundance')
    loaded = load_table_input(tmp_path/'exported')
    pd.testing.assert_frame_equal(input_to_abundance_tables(loaded)['motus_db'], frame, check_dtype=False)
    assert loaded.profile_metadata['motus_db']['native_header'] == info['native_header']
    raw.write_text('#consensus_taxonomy\tNCBI_tax_id\toriginal\n')
    empty, _ = load_profile(raw)
    assert empty.empty and list(empty) == ['taxid', 'N_original']


@pytest.mark.parametrize('body', [
    '#consensus_taxonomy\tsample\nEcoli\t1\n',
    '# call: motus profile -c\n#consensus_taxonomy\tNCBI_tax_id\tsample\n',
    '#consensus_taxonomy\tNCBI_tax_id\tsample\nEcoli [ref_mOTU_v3_1]\t562\t-0.1\n',
    '#consensus_taxonomy\tNCBI_tax_id\tsample\nEcoli [ref_mOTU_v3_1]\t562\tnan\n',
    '#consensus_taxonomy\tNCBI_tax_id\tsample\nEcoli [ref_mOTU_v3_1]\t562\t1.1\n',
    '#consensus_taxonomy\tNCBI_tax_id\tsample\nGenus\t562\t1\n',
    '#consensus_taxonomy\tNCBI_tax_id\tsample\na [ref_mOTU_v3_1]\t562\t.2\na [ref_mOTU_v3_1]\t562\t.2\n',
])
def test_motus3_rejects_incompatible_or_broken_profiles(tmp_path, body):
    raw = tmp_path/'bad.motus'; raw.write_text(body)
    with pytest.raises(ValueError):
        load_profile(raw, {'format': 'motus'})


@pytest.mark.parametrize('paired', [False, True])
def test_motus3_runner_configured_companions_and_private_paths(tmp_path, monkeypatch, paired):
    from samovar.profiles import run_motus
    import subprocess
    db = tmp_path/'database with spaces'; db.mkdir()
    (db/'db_mOTU_versions').write_text('motus\t3.1.0\n')
    (db/'db_mOTU_DB_NR.fasta.bwt').touch()
    tool = tmp_path/'configured tool'; tool.touch()
    monkeypatch.setattr('samovar.paths.resolve_executable', lambda *a, **k: str(tool))
    reads = tmp_path/'reads with spaces.fastq'
    reads.write_text('@r\nACGT\n+\nIIII\n')
    out = tmp_path/'output with spaces/raw.motus'
    calls = []
    def run(argv, *, cwd, env, check):
        calls.append(argv)
        assert check and argv[0] == str(tool)
        assert argv[argv.index('-t')+1] == '2'
        assert argv[argv.index('-g')+1] == '1'
        assert ('-f' in argv and '-r' in argv) == paired
        assert ('-s' in argv) != paired
        work = Path(cwd)
        assert (work/'db_mOTU').resolve() == db
        assert str(tool) in (work/'bin/bwa').read_text()
        assert env['PATH'].split(':')[0] == str(work/'bin')
        (work/'profile.tsv').write_text('#consensus_taxonomy\tNCBI_tax_id\ts\nEcoli [ref_mOTU_v3_1]\t562\t1\n')
    monkeypatch.setattr(subprocess, 'run', run)
    run_motus(reads, reads if paired else None, db, out, 's', 2, flags='-g 1')
    assert load_profile(out)[0].taxid.tolist() == ['562']
    assert not list((out.parent/'.tmp/motus').iterdir())
    reads.write_text(''); calls.clear()
    run_motus(reads, None, db, out, 's')
    assert load_profile(out)[0].empty and not calls
    with pytest.raises(SystemExit):
        run_motus(reads, None, db, out, 's', flags='-c')
    (db/'db_mOTU_DB_NR.fasta.bwt').unlink()
    with pytest.raises(FileNotFoundError):
        run_motus(reads, None, db, out, 's')


@pytest.mark.parametrize('outcome', ['failed', 'missing', 'broken'])
def test_motus3_native_errors_preserve_prior_output(tmp_path, monkeypatch, outcome):
    import subprocess
    from samovar.profiles import run_motus
    db = tmp_path/'db'; db.mkdir()
    (db/'db_mOTU_versions').write_text('motus\t3.1.0\n')
    (db/'db_mOTU_DB_NR.fasta.bwt').touch()
    tool = tmp_path/'motus'; tool.touch()
    monkeypatch.setattr('samovar.paths.resolve_executable', lambda *a, **k: str(tool))
    reads = tmp_path/'reads.fastq'; reads.write_text('@r\nACGT\n+\nIIII\n')
    out = tmp_path/'out'; out.write_text('previous result')
    def run(argv, **kwargs):
        if outcome == 'failed':
            raise subprocess.CalledProcessError(2, argv)
        if outcome == 'broken':
            (Path(kwargs['cwd'])/'profile.tsv').write_text('unexpected output')
    monkeypatch.setattr(subprocess, 'run', run)
    error = {'failed': subprocess.CalledProcessError, 'missing': FileNotFoundError, 'broken': ValueError}[outcome]
    with pytest.raises(error):
        run_motus(reads, None, db, out, 's')
    assert out.read_text() == 'previous result'
    assert not list((tmp_path/'.tmp/motus').iterdir())
    (db/'db_mOTU_versions').write_text('motus\t4.0.0\n')
    with pytest.raises(ValueError, match='version 3'):
        run_motus(reads, None, db, out, 's')


def test_missing_profile_input_is_a_prepare_error(tmp_path):
    import subprocess
    import sys

    truth = tmp_path / "truth.csv"
    truth.write_text("taxid,N_A,N_B\n4932,1,1\n562,1,1\n9606,1,1\n", encoding="utf-8")
    missing = tmp_path / "nope.csv"
    cfg = tmp_path / "missing.yaml"
    cfg.write_text(
        "profile_inputs:\n"
        "  ext:\n"
        "    basis: reads\n"
        "    kind: abundance\n"
        "    normalization: classified\n"
        f"    path: {missing}\n"
        "    rank: species\n"
        "    taxonomy: ncbi\n"
        "    unit: counts\n"
        "profile_truth:\n"
        "  basis: reads\n"
        "  kind: abundance\n"
        "  normalization: all\n"
        f"  path: {truth}\n"
        "  rank: species\n"
        "  taxonomy: ncbi\n"
        "  unit: counts\n",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [sys.executable, "bin/samovar_preprocess", "--input_config", str(cfg),
         "--output_dir", str(tmp_path / "out"), "--endpoint", "viz_initial", "--cores", "1"],
        cwd=Path(__file__).resolve().parents[1],
        text=True,
        capture_output=True,
    )
    text = proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert "profile_inputs ext" in text
    assert str(missing) in text
    assert "Traceback" not in text


def test_profile_sample_mismatch_is_a_prepare_error(tmp_path):
    import subprocess
    import sys

    from samovar.profiles import validate_profile_settings

    profiles = tmp_path / "profiles"
    profiles.mkdir()
    bracken = profiles / "A.bracken.tsv"
    bracken.write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
        "Escherichia coli\t562\tS\t71976\t0\t71976\t0.60255\n"
        "Saccharomyces cerevisiae\t4932\tS\t36146\t0\t36146\t0.30260\n"
        "Homo sapiens\t9606\tS\t11331\t0\t11331\t0.09486\n",
        encoding="utf-8",
    )
    truth = tmp_path / "truth_counts.csv"
    truth.write_text("taxid,N_A,N_B\n4932,36214,24062\n562,71983,12031\n9606,11803,83907\n", encoding="utf-8")
    cfg = tmp_path / "mismatch.yaml"
    cfg.write_text(
        "profile_inputs:\n"
        "  ext:\n"
        "    basis: reads\n"
        "    format: bracken\n"
        "    kind: abundance\n"
        "    normalization: classified\n"
        f"    path: {bracken}\n"
        "    rank: species\n"
        "    sample: A\n"
        "    taxonomy: ncbi\n"
        "    unit: counts\n"
        "profile_truth:\n"
        "  basis: reads\n"
        "  kind: abundance\n"
        "  normalization: all\n"
        f"  path: {truth}\n"
        "  rank: species\n"
        "  taxonomy: ncbi\n"
        "  unit: counts\n",
        encoding="utf-8",
    )
    proc = subprocess.run(
        [sys.executable, "bin/samovar_preprocess", "--input_config", str(cfg),
         "--output_dir", str(tmp_path / "out"), "--endpoint", "viz_initial", "--cores", "1"],
        cwd=Path(__file__).resolve().parents[1],
        text=True,
        capture_output=True,
    )
    text = proc.stdout + proc.stderr
    assert proc.returncode == 1
    assert "profile_inputs ext samples (A)" in text
    assert "profile_truth samples (A, B)" in text
    assert "Traceback" not in text
    matched = truth.with_name("truth_A.csv")
    matched.write_text("taxid,N_A\n4932,1\n562,1\n9606,1\n", encoding="utf-8")
    block = {
        "profile_inputs": {"ext": {
            "basis": "reads", "format": "bracken", "kind": "abundance",
            "normalization": "classified", "path": str(bracken), "rank": "species",
            "sample": "A", "taxonomy": "ncbi", "unit": "counts",
        }},
        "profile_truth": {
            "basis": "reads", "kind": "abundance", "normalization": "all",
            "path": str(matched), "rank": "species", "taxonomy": "ncbi", "unit": "counts",
        },
    }
    inputs, truth_desc, _corrector, _refs = validate_profile_settings(block)
    assert set(inputs) == {"ext"}
    assert truth_desc["path"] == str(matched)


@pytest.mark.optional
def test_profile_only_rejects_unused_initial_ground_truth(tmp_path):
    import os
    import subprocess
    import sys

    pred = tmp_path / "pred.csv"
    truth = tmp_path / "truth.csv"
    pred.write_text(
        "taxid,N_A,N_B\n562,600,100\n4932,300,200\n9606,100,700\n",
        encoding="utf-8",
    )
    truth.write_text(
        "taxid,N_A,N_B\n562,0.6,0.1\n4932,0.3,0.2\n9606,0.1,0.7\n",
        encoding="utf-8",
    )
    missing = tmp_path / "does_not_exist.tsv"
    malformed = tmp_path / "malformed.txt"
    malformed.write_text("only_one_column\n", encoding="utf-8")
    fields = "kind: abundance, taxonomy: ncbi, rank: species, normalization: classified"
    notruth = tmp_path / "cfg_notruth.yaml"
    withtruth = tmp_path / "cfg_truth.yaml"
    notruth.write_text(
        f"profile_inputs:\n  ext: {{path: {pred}, unit: counts, basis: reads, {fields}}}\n",
        encoding="utf-8",
    )
    withtruth.write_text(
        notruth.read_text(encoding="utf-8")
        + f"profile_truth: {{path: {truth}, unit: fraction, basis: reads, {fields}}}\n",
        encoding="utf-8",
    )
    repo = Path(__file__).resolve().parents[1]
    env = os.environ.copy()
    env["PYTHON_PATH"] = sys.executable
    env["SAMOVAR_ROOT"] = str(repo)

    def prepare(name, cfg, *extra):
        out = tmp_path / f"out_{name}"
        proc = subprocess.run(
            [sys.executable, str(repo / "bin" / "samovar_preprocess"),
             "--input_config", str(cfg), "--output_dir", str(out),
             "--endpoint", "viz_initial", "--cores", "1", *extra],
            cwd=repo, env=env, text=True, capture_output=True,
        )
        return proc, out

    from argparse import Namespace

    from samovar.config import PipelineConfig

    def rejected(cfg, path):
        try:
            PipelineConfig.from_args(Namespace(
                input_config=str(cfg), output_dir=str(tmp_path / "unused"),
                initial_ground_truth_table=str(path),
            ))
        except ValueError as exc:
            return str(exc)
        raise AssertionError("prepare accepted a seq→taxid table without FASTQ")

    for cfg, path in ((notruth, missing), (notruth, malformed), (withtruth, missing)):
        text = rejected(cfg, path)
        assert "--initial-ground-truth-table" in text
        assert str(path) in text
        if path.is_file():
            assert "not a seq→taxid table" in text
        else:
            assert "file does not exist" in text
    valid = tmp_path / "reads_mapping.tsv"
    valid.write_text("seq\ttaxid\nr1\t562\n", encoding="utf-8")
    text = rejected(withtruth, valid)
    assert str(valid) in text
    assert "no FASTQ" in text
    assert "profile_truth" in text
    proc, _out = prepare("missing_cli", notruth, "--initial-ground-truth-table", str(missing))
    cli = proc.stdout + proc.stderr
    assert proc.returncode == 1, cli
    assert "file does not exist" in cli
    assert "Traceback" not in cli

    proc, out = prepare("control", withtruth)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    script = (out / ".log" / "samovar.sh").read_text(encoding="utf-8")
    assert "--truth-table" not in script


def test_taxid_profiles_score_without_a_taxdump(tmp_path):
    import samovar.profile_pipeline as pipe

    pred = pd.DataFrame({"taxid": ["562"], "N_A": [2.0]})
    truth = pd.DataFrame({"taxid": ["562"], "N_A": [2.0]})
    info = metadata({"rank": "taxid", "normalization": "all"})
    converted_pred, pm, converted_truth, tm = pipe.align_truth(
        pred, info, truth, info, tmp_path, {}
    )
    assert pm["rank"] == "taxid"
    assert tm["rank"] == "taxid"
    assert list(converted_pred["taxid"]) == ["562"]
    scores = profile_scores(converted_pred, converted_truth, pm, tm)
    assert float(scores["l1_norm"].iloc[0]) == 0.0


def test_empty_fastq_sample_scores_as_empty_abundance(tmp_path, monkeypatch):
    import samovar.profile_pipeline as pipe

    monkeypatch.setattr(
        pipe, "at_rank",
        lambda table, info, rank, taxdump=None: (table, {**info, "rank": rank}),
    )
    reads = tmp_path / "initial"
    reads.mkdir()
    (reads / "A.fastq").write_text("@r1|taxid:562\nACGT\n+\nIIII\n", encoding="utf-8")
    (reads / "E.fastq").write_text("", encoding="utf-8")
    ann = tmp_path / "initial_annotations"
    ann.mkdir()
    pd.DataFrame({"seq": ["r1"], "taxID_kraken2_0": [562]}).to_csv(ann / "A.csv", index=False)
    assert pipe.score(tmp_path, "initial", {})
    scores = pd.read_csv(tmp_path / "initial_annotations_plots" / "profile_quality_scores.csv")
    assert set(scores["sample"]) == {"A", "E"}
    empty = scores.loc[scores["sample"] == "E"].iloc[0]
    assert "empty abundance has no quantitative composition" in empty["reason"]
    assert "presence metric undefined" in empty["reason"]
    assert float(empty["l1_norm"]) != float(empty["l1_norm"])

    omitted = tmp_path / "omitted"
    (omitted / "initial").mkdir(parents=True)
    (omitted / "initial" / "A.fastq").write_text(
        "@r1|taxid:562\nACGT\n+\nIIII\n", encoding="utf-8"
    )
    (omitted / "initial" / "B.fastq").write_text(
        "@r2|taxid:562\nACGT\n+\nIIII\n", encoding="utf-8"
    )
    (omitted / "initial_annotations").mkdir()
    pd.DataFrame({"seq": ["r1"], "taxID_kraken2_0": [562]}).to_csv(
        omitted / "initial_annotations" / "A.csv", index=False
    )
    with pytest.raises(ValueError, match="sample identities differ"):
        pipe.score(omitted, "initial", {})


def test_reprofiled_per_read_uses_the_initial_sample_id(tmp_path, monkeypatch):
    import samovar.profile_pipeline as pipe
    from samovar.profiles import metadata, write_profiles

    monkeypatch.setattr(
        pipe, "at_rank",
        lambda table, info, rank, taxdump=None: (table, {**info, "rank": rank}),
    )
    reads = tmp_path / "initial"
    reads.mkdir()
    (reads / "A.fastq").write_text(
        "@r1|taxid:562\nACGT\n+\nIIII\n@r2|taxid:562\nACGT\n+\nIIII\n",
        encoding="utf-8",
    )
    ann = tmp_path / "reprofiled_annotations"
    ann.mkdir()
    pd.DataFrame({"seq": ["r1", "r2"], "taxID_kraken2_0": [562, 562],
                  "taxid_SAMOVAR": [562, 562]}).to_csv(
        ann / "A_reprofiled.csv", index=False
    )
    fields = metadata({
        "kind": "abundance", "unit": "counts", "basis": "reads",
        "taxonomy": "ncbi", "rank": "species", "normalization": "all",
    })
    write_profiles(
        tmp_path / "reprofiled_profiles",
        {"ext": pd.DataFrame({"taxid": ["562"], "N_A": [2.0]})},
        {"ext": fields},
    )
    tables, _meta = pipe.stage_tables(tmp_path, "reprofiled")
    assert list(tables["kraken2"].columns) == ["taxid", "N_A"]
    assert pipe.score(tmp_path, "reprofiled", {})
    scores = pd.read_csv(tmp_path / "reprofiled_annotations_plots" / "profile_quality_scores.csv")
    assert set(scores["sample"]) == {"A"}
    assert set(scores["annotator"]) == {"kraken2", "ext", "SAMOVAR"}
    assert set(scores["ground_truth"]) == {"reads"}


def test_three_ground_truths_score_independently(tmp_path):
    from samovar.profile_pipeline import score
    from samovar.profiles import metadata, write_profiles

    reads = tmp_path / "initial"
    reads.mkdir()
    (reads / "A.fastq").write_text(
        "@r1|taxid:9606\nACGT\n+\nIIII\n@r2|taxid:9606\nACGT\n+\nIIII\n",
        encoding="utf-8",
    )
    mapping = tmp_path / "map.tsv"
    mapping.write_text(
        "seq\ttaxid\nr1|taxid:9606\t562\nr2|taxid:9606\t562\n",
        encoding="utf-8",
    )
    truth = tmp_path / "truth.csv"
    truth.write_text("taxid,N_A\n4932,1\n", encoding="utf-8")
    fields = metadata({
        "kind": "abundance", "unit": "counts", "basis": "reads",
        "taxonomy": "ncbi", "rank": "species", "normalization": "all",
    })
    write_profiles(
        tmp_path / "initial_profiles",
        {"ext": pd.DataFrame({"taxid": ["562"], "N_A": [2.0]})},
        {"ext": fields},
    )
    assert score(tmp_path, "initial", {
        "initial_ground_truth_table": str(mapping),
        "profile_truth": {**fields, "path": str(truth)},
    })
    scores = pd.read_csv(tmp_path / "initial_annotations_plots" / "profile_quality_scores.csv")
    assert set(scores["ground_truth"]) == {"reads", "per-read-table", "profile_truth"}
    assert set(scores["annotator"]) == {"ext"}
    presence = truth.with_name("presence.csv")
    presence.write_text("taxid,N_A\n562,1\n", encoding="utf-8")
    assert score(tmp_path, "initial", {
        "profile_truth": {**fields, "path": str(presence), "kind": "presence",
                          "unit": "binary", "basis": "presence"},
    })
    present = pd.read_csv(tmp_path / "initial_annotations_plots" / "profile_quality_scores.csv")
    present = present[present["ground_truth"] == "profile_truth"]
    assert present["reason"].str.contains("presence gold standard").all()
    assert present["bray_curtis"].isna().all()


def test_requested_and_realized_regenerated_truth_remain_distinct(tmp_path):
    from samovar.profile_pipeline import score
    from samovar.profiles import metadata, write_profiles

    reads = tmp_path / "regenerated_trimmed"
    reads.mkdir()
    (reads / "A_tool.fastq").write_text(
        "@r1|taxid:562\nACGT\n+\nIIII\n@r2|taxid:9606\nACGT\n+\nIIII\n"
    )
    requested = tmp_path / "regenerated/.regenerated_abundance"
    requested.mkdir(parents=True)
    (requested / "tool.csv").write_text("taxid,N_A\n562,3\n9606,1\n")
    fields = metadata({"rank": "taxid", "normalization": "all"})
    write_profiles(tmp_path / "regenerated_profiles", {
        "tool": pd.DataFrame({"taxid": ["562", "9606"], "N_A_tool": [1, 1]})
    }, {"tool": fields})
    assert score(tmp_path, "regenerated", {})
    result = pd.read_csv(tmp_path / "regenerated_annotations_plots/profile_quality_scores.csv")
    assert set(result.ground_truth) == {"reads", "requested"}
    assert result.set_index("ground_truth").loc["reads", "l1_norm"] == pytest.approx(0)
    assert result.set_index("ground_truth").loc["requested", "l1_norm"] == pytest.approx(0.5)


def test_regenerated_profile_scoring_requires_realized_truth(tmp_path):
    from samovar.profile_pipeline import score
    from samovar.profiles import metadata, write_profiles

    write_profiles(
        tmp_path / "regenerated_profiles",
        {"tool": pd.DataFrame({"taxid": ["562"], "N_A": [1]})},
        {"tool": metadata({"rank": "taxid", "normalization": "all"})},
    )
    with pytest.raises(ValueError, match="no realized read-level ground truth"):
        score(tmp_path, "regenerated", {})


def test_regenerated_partial_zero_truth_requires_an_independent_complete_source(tmp_path):
    from samovar.profile_pipeline import ground_truths

    cat = tmp_path / "regenerated_annotations" / "combined_annotation_table.csv"
    cat.parent.mkdir()
    cat.write_text("seq,sample,true,taxID_tool\nr1,A,101,0\nr2,A,0,102\n")
    with pytest.raises(ValueError, match="no realized read-level ground truth"):
        ground_truths(tmp_path, "regenerated", {})

    # An intact post-QC source can recover the entire reference, not a row-wise mix.
    trimmed = tmp_path / "regenerated_trimmed"
    trimmed.mkdir()
    (trimmed / "A.fastq").write_text("@r1|taxid:102\nA\n+\nI\n@r2|taxid:102\nA\n+\nI\n")
    (source, table, _), = ground_truths(tmp_path, "regenerated", {})
    assert source == "reads" and table.set_index("taxid")["N_A"].to_dict() == {"102": 2}

    # A zero prediction is an abstention and does not invalidate complete truth.
    cat.write_text("seq,sample,true,taxID_tool\nr1,A,101,0\nr2,A,102,102\n")
    (source, table, _), = ground_truths(tmp_path, "regenerated", {})
    assert source == "per-read" and table.set_index("taxid")["N_A"].to_dict() == {"101": 1, "102": 1}


@pytest.mark.parametrize("ids", [
    ["r1"], ["wrong", "other"], ["r1", "r1"], ["r1", "r2", "extra"],
])
def test_regenerated_fallback_checks_fragment_set(tmp_path, ids):
    from samovar.profile_pipeline import ground_truths

    cat = tmp_path / "regenerated_annotations" / "combined_annotation_table.csv"
    cat.parent.mkdir()
    cat.write_text("seq,sample,true,taxID_tool\nr1,A,101,0\nr2,A,0,102\n")
    reads = tmp_path / "regenerated_trimmed" / "A.fastq"
    reads.parent.mkdir()
    reads.write_text("".join(f"@{key}|taxid:102\nA\n+\nI\n" for key in ids))
    with pytest.raises(ValueError, match="fragment"):
        ground_truths(tmp_path, "regenerated", {})


def test_regenerated_fallback_preserves_library_and_original_fragment_ids(tmp_path, monkeypatch):
    from samovar import profile_pipeline as pipeline

    cat = tmp_path / "regenerated_annotations" / "combined_annotation_table.csv"
    cat.parent.mkdir()
    header = "seq,sample,library_id,read_id,true,taxID_tool\n"
    rows = "p1,A,01,r/1,0,0\np2,A,02,r/1,101,102\n"
    cat.write_text(header + rows)
    libraries = []
    for library, taxon in [("02", 102), ("01", 101)]:
        path = tmp_path / f"{library}.fastq"
        path.write_text(f"@r|taxid:{taxon}/1\nA\n+\nI\n")
        libraries.append(("A", library, path))
    monkeypatch.setattr(pipeline, "_read_libraries", lambda *_: libraries)
    (source, table, _), = pipeline.ground_truths(tmp_path, "regenerated", {})
    assert source == "reads" and table.set_index("taxid")["N_A"].to_dict() == {"101": 1, "102": 1}
    for invalid in (rows.replace(",02,", ",03,"), rows.replace("p2,A", "p2,B"),
                    rows.replace(",02,", ",01,")):
        cat.write_text(header + invalid)
        with pytest.raises(ValueError, match="fragment"):
            pipeline.ground_truths(tmp_path, "regenerated", {})


@pytest.mark.parametrize("leftover", ["A", "B"])
def test_regenerated_truth_and_predictions_share_complete_cat(tmp_path, leftover):
    from samovar.profile_pipeline import ground_truths, stage_tables

    ann = tmp_path / "regenerated_annotations"
    reads = tmp_path / "regenerated_trimmed"
    ann.mkdir()
    reads.mkdir()
    rows = {"A": "a,A,0,101", "B": "b,B,102,102"}
    header = "seq,sample,true,taxID_tool\n"
    (ann / "combined_annotation_table.csv").write_text(header + "\n".join(rows.values()) + "\n")
    (ann / f"{leftover}.annotation.csv").write_text(header + rows[leftover] + "\n")
    for sample, tax in [("A", 101), ("B", 102)]:
        (reads / f"{sample}.fastq").write_text(f"@{sample.lower()}|taxid:{tax}\nA\n+\nI\n")
    (source, truth, _), = ground_truths(tmp_path, "regenerated", {})
    assert source == "reads"
    predictions, = stage_tables(tmp_path, "regenerated")[0].values()
    for table in (truth, predictions):
        assert table[["N_A", "N_B"]].sum().tolist() == [1, 1]


def test_regenerated_exact_ids_are_distinct_but_ambiguous_aliases_fail(tmp_path):
    from samovar.profile_pipeline import ground_truths

    cat = tmp_path / "regenerated_annotations" / "combined_annotation_table.csv"
    cat.parent.mkdir()
    reads = tmp_path / "regenerated_trimmed" / "A.fastq"
    reads.parent.mkdir()
    reads.write_text("@r|taxid:102\nA\n+\nI\n@r|taxid:101\nA\n+\nI\n")
    header = "seq,sample,true,taxID_tool\n"
    cat.write_text(header + "r|taxid:101,A,101,0\nr|taxid:102,A,0,102\n")
    (_, truth, _), = ground_truths(tmp_path, "regenerated", {})
    assert truth.set_index("taxid")["N_A"].to_dict() == {"101": 1, "102": 1}
    cat.write_text(header + "r,A,101,0\nr|taxid:102,A,0,102\n")
    with pytest.raises(ValueError, match="ambiguous"):
        ground_truths(tmp_path, "regenerated", {})


def test_profile_r2_uses_aligned_fractions_and_rejects_zero_variance():
    from samovar.profiles import metadata
    from samovar.scores import profile_scores

    info = metadata({"rank": "taxid", "normalization": "all"})
    truth = pd.DataFrame({"taxid": ["562", "9606"], "N_s": [3, 1]})
    prediction = pd.DataFrame({"taxid": ["562", "9606"], "N_s": [2, 2]})
    row = profile_scores(prediction, truth, info, info).iloc[0]
    assert row.r2 == pytest.approx(0)
    assert row.l1_norm == pytest.approx(0.5)
    assert row.bray_curtis == pytest.approx(0.25)
    flat = profile_scores(prediction, prediction, info, info).iloc[0]
    assert pd.isna(flat.r2) and "zero variance" in flat.reason
    binary = prediction.assign(N_s=[1, 1])
    presence = profile_scores(prediction, binary, info, {**info, "kind": "presence"})
    assert pd.isna(presence.iloc[0].r2)


def test_profile_scoring_keeps_false_taxa_and_unclassified_mass():
    from samovar.profiles import metadata
    from samovar.scores import profile_scores

    info = metadata({"rank": "taxid", "normalization": "all"})
    truth = pd.DataFrame({"taxid": ["0", "562", "9606"], "N_s": [0, 3, 1]})
    prediction = pd.DataFrame({"taxid": ["0", "562", "999"], "N_s": [1, 2, 1]})
    row = profile_scores(prediction, truth, info, info).iloc[0]
    assert row.fp == 1
    assert row.fn == 1
    assert row.jaccard == pytest.approx(1 / 3)
    assert row.l1_norm == pytest.approx(1)
    assert row.bray_curtis == pytest.approx(0.5)


def test_profile_scoring_preserves_missing_truth_as_unavailable(tmp_path):
    from samovar.profile_pipeline import score
    from samovar.profiles import metadata, write_profiles

    fields = metadata({"rank": "taxid", "normalization": "all"})
    write_profiles(tmp_path / "initial_profiles", {
        "tool": pd.DataFrame({"taxid": ["562"], "N_A": [1], "N_B": [1]})
    }, {"tool": fields})
    truth = tmp_path / "truth.csv"
    truth.write_text("taxid,N_A\n562,1\n")
    assert score(tmp_path, "initial", {"profile_truth": {**fields, "path": str(truth)}})
    result = pd.read_csv(tmp_path / "initial_annotations_plots/profile_quality_scores.csv").set_index("sample")
    assert result.loc["A", "f1"] == 1
    assert pd.isna(result.loc["B", "f1"])
    assert result.loc["B", "reason"] == "no ground truth for this sample"


def test_profile_comparison_includes_annotators_on_each_stage(tmp_path, monkeypatch):
    import samovar.profile_pipeline as pipe
    from samovar.profiles import metadata, write_profiles
    from samovar.repeats import publish_package, set_repeat_state, write_long_tables
    from samovar.scores import score_annotators

    monkeypatch.setattr(
        pipe, "at_rank",
        lambda table, info, rank, taxdump=None: (table, {**info, "rank": rank}),
    )
    fields = metadata({
        "kind": "abundance", "unit": "counts", "basis": "reads",
        "taxonomy": "ncbi", "rank": "species", "normalization": "classified",
    })
    pkg = tmp_path / "pkg"
    publish_package(pkg, count=1, base_seed=1, kind="generated", identity="mix")
    child = pkg / "out_0001"
    set_repeat_state(pkg, "0001", "succeeded", stage="pipeline")
    reads = "@r1|taxid:562\nACGT\n+\nIIII\n"
    for stage in ("initial", "regenerated", "reprofiled"):
        read_stage = "initial" if stage == "reprofiled" else stage
        folder = child / read_stage
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "A.fastq").write_text(reads, encoding="utf-8")
        ann = child / f"{stage}_annotations"
        ann.mkdir()
        name = "A_reprofiled.csv" if stage == "reprofiled" else "A.csv"
        table = pd.DataFrame({"seq": ["r1"], "taxID_kraken2_0": [562], "true": [562]})
        if stage == 'reprofiled':
            table['taxid_SAMOVAR'] = [562]
        table.to_csv(ann / name, index=False)
        write_profiles(
            child / f"{stage}_profiles",
            {"ext": pd.DataFrame({"taxid": ["562"], "N_A": [1.0]})},
            {"ext": fields},
        )
        assert pipe.score(child, stage, {})
        scores = pd.read_csv(child / f"{stage}_annotations_plots" / "profile_quality_scores.csv")
        assert set(scores["annotator"]) == ({"kraken2", "ext", "SAMOVAR"} if stage == "reprofiled" else {"kraken2", "ext"})
        assert set(scores.loc[scores["annotator"] == "kraken2", "rank"]) == {"taxid"}
        assert set(scores.loc[scores["annotator"] == "ext", "rank"]) == {"species"}
        assert (child / f"{stage}_annotations_plots" / "views/altair/profile_quality_scores-1.html").is_file()
        assert not (child / f"{stage}_profiles" / "kraken2.csv").exists()
        read = score_annotators(table, ["taxID_kraken2_0"], include_consensus=False)
        assert "ext" not in set(read["annotator"].astype(str))
        assert not read.empty
    plots = child / "initial_annotations_plots"
    (plots / "quality_scores.csv").write_text(
        "annotator,schema,accuracy,r2\nkraken2,read-quality-v1,1,1\n",
        encoding="utf-8",
    )
    profiles = pd.read_csv(write_long_tables(pkg)["profiles"])
    for stage in ("initial", "regenerated", "reprofiled"):
        assert set(profiles.loc[profiles["phase"] == stage, "run_name"]) == ({"kraken2", "ext", "SAMOVAR"} if stage == "reprofiled" else {"kraken2", "ext"})
    figures = pkg / "summary" / "figures"
    assert (figures / "annotators.png").is_file()
    assert (figures / "profilers.png").is_file()


def test_materialize_keeps_selected_genome_taxid(tmp_path):
    from samovar.profile_pipeline import materialize
    from samovar.profiles import write_profiles

    genome = tmp_path / "genomes" / "2886930.fna"
    genome.parent.mkdir()
    genome.write_text(">phix\nACGTACGTAC\n")
    table = pd.DataFrame({"taxid": ["2886930"], "N_A": [100.0]})
    info = {
        "kind": "abundance",
        "unit": "percent",
        "basis": "organisms",
        "taxonomy": "ncbi",
        "rank": "taxid",
        "normalization": "classified",
    }
    write_profiles(tmp_path / "initial_profiles", {"sylph": table}, {"sylph": info})
    materialize(
        tmp_path,
        {"profile_references": {"2886930": str(genome)}, "N_reads": 20},
    )
    written = pd.read_csv(tmp_path / "initial_abundance" / "sylph.csv")
    assert set(written["taxid"].astype(str)) == {"2886930"}
    assert int(written["N_A"].sum()) == 20


def test_ratio_mixed_read_and_native_profiles_keep_distinct_identities(tmp_path):
    from samovar.abundance_correctors import run_export
    read_data = pd.DataFrame({'seq': ['r1', 'r2', 'r3', 'r4'], 'sample': ['s'] * 4,
                              'taxID_kaiju_0': [562, 562, 4932, 4932]})
    mixed = Annotation.from_long_table(read_data)
    mixed.add_profiles({'mpa': table([3, 1])}, {'mpa': metadata()})
    truth = table([1, 3])
    path = tmp_path / 'profile_ratio.json'
    run_export('profile_ratio', mixed, tmp_path / 'train', {
        'reference': mixed, 'reference_truth': (truth, metadata()),
        'profile_rank': 'taxid', 'profile_model': str(path)})
    run_export('profile_ratio', mixed, tmp_path / 'applied', {'profile_model': str(path)})
    result, metas = read_profiles(tmp_path / 'applied')
    assert set(result) == {'kaiju_profile_ratio', 'mpa_profile_ratio'}
    assert metas['kaiju_profile_ratio']['source_identity'] == 'kaiju'
    assert metas['mpa_profile_ratio']['source_identity'] == 'mpa'
    assert not any('SAMOVAR' in name for name in result)
    for values in result.values():
        assert values.set_index('taxid').loc['562', 'N_s'] == pytest.approx(.25)
