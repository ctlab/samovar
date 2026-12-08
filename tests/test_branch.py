"""samovar branch copies a run up to --start-point; prepare cannot change annotators."""

from __future__ import annotations

from argparse import Namespace
from pathlib import Path

import pytest
import yaml

from samovar.branch import (
    copy_run_until,
    main as branch_main,
    paths_produced_before,
    reject_annotator_change,
)
from samovar.config import record_reads_manifest, setup_pipeline
from samovar.exec_control import listed_done, mark_done


def _ns(**kwargs):
    base = {
        "input_config": None,
        "input_dir": None,
        "output_dir": None,
        "add_annotator": False,
        "kraken2": None,
        "kaiju": None,
        "dummy": None,
        "cores": 1,
        "no_multiqc": True,
        "run_multiqc": False,
        "startpoint": None,
        "table_reads_generator": None,
        "use_test_genomes": False,
    }
    base.update(kwargs)
    return Namespace(**base)


def _seed_run(root: Path, *, dummy: bool = True) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    reads = root / "reads"
    reads.mkdir()
    (reads / "1_full_R1.fastq").write_text("@r\nA\n+\nI\n")
    (reads / "1_full_R2.fastq").write_text("@r\nT\n+\nI\n")
    out = root / "run"
    setup_pipeline(
        _ns(
            input_dir=str(reads),
            output_dir=str(out),
            dummy=[["dummy"]] if dummy else None,
            run_multiqc=False,
        )
    )
    for step in (
        "setup_reads",
        "qc_initial",
        "annotate_initial",
        "combine_initial",
        "viz_initial",
        "abundance_tables",
        "regenerate_tables",
        "seed_genomes",
    ):
        mark_done(out, step)
    (out / "initial").mkdir(exist_ok=True)
    (out / "initial" / "1_full_R1.fastq").write_text("@r\nA\n+\nI\n")
    (out / "initial" / "1_full_R2.fastq").write_text("@r\nT\n+\nI\n")
    (out / "initial_trimmed").mkdir(exist_ok=True)
    (out / "initial_reports").mkdir(exist_ok=True)
    (out / "initial_reports" / "1.out").write_text("ok\n")
    (out / "initial_annotations").mkdir(exist_ok=True)
    (out / "initial_annotations" / "1.csv").write_text("taxid,n\n1,1\n")
    abund = out / "initial_abundance"
    abund.mkdir(exist_ok=True)
    (abund / "dummy.csv").write_text("taxid,N_1_full\n1,10\n")
    regen = out / "regenerated" / ".regenerated_abundance"
    regen.mkdir(parents=True)
    (regen / "dummy.csv").write_text("taxid,N_1_full\n1,10\n")
    (out / "regenerated" / "1_full_dummy_R1.fastq").write_text("@r\nA\n+\nI\n")
    (out / "regenerated_annotations").mkdir(exist_ok=True)
    (out / "regenerated_annotations" / "1.csv").write_text("taxid,n\n1,1\n")
    return out


def test_paths_produced_before_skips_later_fastq():
    rels = paths_produced_before("regenerate_tables")
    assert "initial_abundance" in rels
    assert "initial" in rels
    assert "initial_profiles" in rels
    assert "regenerated" not in rels
    assert "regenerated_profiles" not in rels
    assert not any(r.startswith("regenerated") for r in rels)
    later = paths_produced_before("reprofile")
    assert "initial_profiles" in later
    assert "regenerated_profiles" in later
    assert "reprofiled_profiles" not in later


def test_copy_run_until_keeps_early_drops_later(tmp_path):
    src = _seed_run(tmp_path / "src")
    (src / "initial_profiles").mkdir()
    (src / "initial_profiles" / "sylph.csv").write_text("taxid,N_A\n562,1\n")
    (src / "regenerated_profiles").mkdir()
    (src / "regenerated_profiles" / "sylph.csv").write_text("taxid,N_A\n562,1\n")
    dest = tmp_path / "branch"
    assert branch_main(
        ["--start-point", "regenerate_tables", str(src), str(dest)]
    ) == 0
    assert (dest / "initial_abundance" / "dummy.csv").is_file()
    assert (dest / "initial_profiles" / "sylph.csv").is_file()
    assert not (dest / "regenerated_profiles").exists()
    assert (dest / "initial" / "1_full_R1.fastq").is_file()
    assert not (dest / "regenerated" / "1_full_dummy_R1.fastq").exists()
    assert not (dest / "regenerated" / ".regenerated_abundance" / "dummy.csv").exists()
    assert (dest / ".log" / "checkpoints" / "abundance_tables.done").is_file()
    assert not (dest / ".log" / "checkpoints" / "regenerate_tables.done").exists()
    assert not (dest / ".log" / "checkpoints" / "seed_genomes.done").exists()
    meta = yaml.safe_load((dest / ".log" / "branch.yaml").read_text())
    assert meta["startpoint"] == "regenerate_tables"
    assert "dummy" in meta["annotators"]


def test_missing_typed_profile_is_an_error(tmp_path):
    from samovar.exec_control import startpoint_gaps
    from samovar.profile_pipeline import correct

    src = _seed_run(tmp_path / "src")
    cfg = src / ".log" / "configs"
    cfg.mkdir(parents=True, exist_ok=True)
    (cfg / "config_scoring.yaml").write_text("profile_inputs:\n  sylph: {}\n")
    with pytest.raises(ValueError, match="initial_profiles"):
        correct(src, {})
    gaps = startpoint_gaps(src, "reprofile")
    assert any("regenerated_profiles" in gap for gap in gaps)


def test_branch_prepare_merges_hydra_rejects_new_annotator(tmp_path):
    src = _seed_run(tmp_path / "src")
    dest = tmp_path / "branch"
    copy_run_until(src, dest, "regenerate_tables")
    original_abund = (dest / "initial_abundance" / "dummy.csv").read_text()

    second = setup_pipeline(
        _ns(
            output_dir=str(dest),
            table_reads_generator=["bootstrap"],
            run_multiqc=False,
        )
    )
    assert Path(second["pipeline"]).name == "samovar.sh"
    window = (dest / ".log" / "window.env").read_text()
    assert "SAMOVAR_START=regenerate_tables" in window
    assert (dest / "initial_abundance" / "dummy.csv").read_text() == original_abund
    iss = (dest / ".log" / "configs" / "config_annotation2iss.yaml").read_text()
    assert "bootstrap" in iss

    with pytest.raises(ValueError, match="cannot change initial annotators"):
        reject_annotator_change(
            dest,
            _ns(output_dir=str(dest), **{"cmd_kraken2-test": [["kraken2 toy"]]}),
        )

    with pytest.raises(SystemExit):
        setup_pipeline(
            _ns(
                output_dir=str(dest),
                **{"cmd_kraken2-test": [["kraken2 toy"]]},
            )
        )


def test_branch_materializes_linked_reads_and_profiles(tmp_path):
    src = _seed_run(tmp_path / "source")
    external = tmp_path / "external"
    external.mkdir()
    linked_read = external / "read.fastq"
    linked_read.write_text("@r\nAC\n+\nII\n")
    initial = src / "initial" / "linked_R1.fastq"
    initial.symlink_to(linked_read)
    profile_file = external / "profile.csv"
    profile_file.write_text("taxid,N_s\n562,1\n")
    profiles = src / "initial_profiles"
    profiles.mkdir()
    (profiles / "tool.csv").symlink_to(profile_file)
    dest = tmp_path / "branch"
    copy_run_until(src, dest, "regenerate_tables")
    assert not (dest / "initial" / "linked_R1.fastq").is_symlink()
    assert not (dest / "initial_profiles" / "tool.csv").is_symlink()
    linked_read.unlink()
    profile_file.unlink()
    assert (dest / "initial" / "linked_R1.fastq").read_text() == "@r\nAC\n+\nII\n"
    assert (dest / "initial_profiles" / "tool.csv").read_text() == "taxid,N_s\n562,1\n"


def test_branch_prepare_uses_copied_reads_after_source_removed(tmp_path):
    src = _seed_run(tmp_path / 'source')
    dest = tmp_path / 'branch'
    copy_run_until(src, dest, 'regenerate_tables')
    import shutil
    shutil.rmtree(tmp_path / 'source')
    setup_pipeline(_ns(output_dir=str(dest), run_multiqc=False))
    config = yaml.safe_load((dest / '.log' / 'configs' / 'config_init.yaml').read_text())
    assert config['r1_dir'] == str(dest / 'initial_trimmed')
    assert (dest / 'initial' / '1_full_R1.fastq').read_text() == '@r\nA\n+\nI\n'


def test_branch_prepare_respects_explicit_input(tmp_path):
    from samovar.branch import maybe_merge_branch_prepare
    src = _seed_run(tmp_path / 'source')
    dest = tmp_path / 'branch'
    copy_run_until(src, dest, 'regenerate_tables')
    new_reads = tmp_path / 'new-input'
    new_reads.mkdir()
    args, branched = maybe_merge_branch_prepare(_ns(output_dir=str(dest), input_dir=str(new_reads)))
    assert branched
    assert args.input_dir == str(new_reads)


def test_branch_preserves_inherited_input_config(tmp_path, monkeypatch):
    import samovar.branch as branch
    src = _seed_run(tmp_path / 'source')
    dest = tmp_path / 'branch'
    copy_run_until(src, dest, 'regenerate_tables')
    config = str(tmp_path / 'input.yaml')
    monkeypatch.setattr(branch, 'load_prepare_hydra_args', lambda _: {'input_config': config})
    args, branched = branch.maybe_merge_branch_prepare(_ns(output_dir=str(dest)))
    assert branched
    assert args.input_config == str(dest / '.log' / 'branch_input.yaml')
    assert args.input_dir == str(dest / "initial")
    assert args._use_branch_initial is True


def test_branch_prepare_keeps_reordered_initial_over_external_config(tmp_path, monkeypatch):
    import samovar.branch as branch

    src = _seed_run(tmp_path / "src")
    external = src.parent / "reads"
    dest = tmp_path / "branch"
    copy_run_until(src, dest, "regenerate_tables")
    (dest / "initial" / "1_full_R1.fastq").write_text("@r\nGG\n+\nII\n")
    config_path = tmp_path / "input.yaml"
    config_path.write_text(f"input_dir: {external}\n", encoding="utf-8")
    real_hydra = branch.load_prepare_hydra_args

    def hydra_with_external_config(out_dir):
        data = real_hydra(out_dir)
        data["input_config"] = str(config_path)
        data["input_dir"] = str(external)
        return data

    monkeypatch.setattr(branch, "load_prepare_hydra_args", hydra_with_external_config)
    setup_pipeline(_ns(output_dir=str(dest), startpoint="regenerate_tables", run_multiqc=False))
    recorded = yaml.safe_load((dest / ".hydra" / "config.yaml").read_text())
    assert recorded["prepare"]["args"]["input_dir"] == str(dest / "initial")
    assert (dest / "initial" / "1_full_R1.fastq").read_text() == "@r\nGG\n+\nII\n"


def test_branch_keeps_the_reads_manifest_copy(tmp_path):
    src = _seed_run(tmp_path / "src")
    manifest = tmp_path / "reads.tsv"
    manifest.write_text("sample_id\tpath\ns\t/a\n", encoding="utf-8")
    rows = [{"sample_id": "s", "path": "/a"}]
    record_reads_manifest(src, manifest, rows)
    dest = tmp_path / "branch"
    copy_run_until(src, dest, "regenerate_tables")
    assert (dest / ".log" / "reads_manifest.tsv").read_text(encoding="utf-8") == manifest.read_text(encoding="utf-8")
    stamp = (dest / ".log" / "artifact_schemas.json").read_text(encoding="utf-8")
    assert '"schema_version": 1' in stamp


def test_changed_manifest_hash_clears_read_checkpoints_only_after_a_stamp(tmp_path):
    run = tmp_path / "run"
    mark_done(run, "setup_reads")
    manifest = tmp_path / "reads.tsv"
    manifest.write_text("sample_id\tpath\ns\t/a\n", encoding="utf-8")
    rows = [{"sample_id": "s", "path": "/a"}]
    record_reads_manifest(run, manifest, rows)
    assert listed_done(run) == ["setup_reads"]
    record_reads_manifest(run, manifest, rows)
    assert listed_done(run) == ["setup_reads"]
    record_reads_manifest(run, manifest, [{"sample_id": "s", "path": "/b"}])
    assert listed_done(run) == []


def test_branch_localizes_manifest_truth_and_resampling_input(tmp_path):
    import shutil
    import json
    from samovar.config import write_reads_manifest, load_reads_manifest

    src = _seed_run(tmp_path / 'source')
    external = tmp_path / 'external'
    external.mkdir()
    fastq = external / 'sample.fastq'
    fastq.write_text('@r|taxid:562\nACGT\n+\nIIII\n')
    manifest = write_reads_manifest(str(external / 'reads.tsv'), [
        {'sample_id': 'S', 'library_id': 'ont', 'technology': 'ont', 'layout': 'se',
         'mate': '', 'path': str(fastq), 'pool': 'p', 'settings': 'reads_generator=nanosim'}])
    cfg = src / '.log/configs/config_init.yaml'
    init = yaml.safe_load(cfg.read_text())
    init['reads_manifest'] = manifest
    cfg.write_text(yaml.safe_dump(init))
    scoring_path = src / '.log/configs/config_scoring.yaml'
    scoring = yaml.safe_load(scoring_path.read_text())
    policy = {'strategy': 'mean', 'confidence': {
        'taxID_dummy': {'scale': 'probability', 'calibration': 'contract-probability-v1'}}}
    scoring['consensus'] = policy
    scoring_path.write_text(yaml.safe_dump(scoring))
    resampling = external / 'resampling.yaml'
    resampling.write_text('columns: [taxID_dummy]\n')
    snapshot = src / '.hydra/config.yaml'
    saved = yaml.safe_load(snapshot.read_text())
    saved['prepare']['args']['resampling_config'] = str(resampling)
    snapshot.write_text(yaml.safe_dump(saved))
    dest = tmp_path / 'branch'
    copy_run_until(src, dest, 'regenerate_tables')
    shutil.rmtree(src.parent)
    shutil.rmtree(external)
    inputs = yaml.safe_load((dest / '.log/branch_input.yaml').read_text())
    assert inputs['consensus'] == policy
    rows = load_reads_manifest(inputs['reads_manifest'])
    assert rows[0]['sample_id'] == 'S' and rows[0]['pool'] == 'p'
    assert Path(rows[0]['path']).is_relative_to(dest)
    assert Path(rows[0]['path']).read_text().startswith('@r|taxid:562')
    hydra = yaml.safe_load((dest / '.hydra/config.yaml').read_text())
    assert Path(hydra['prepare']['args']['resampling_config']).read_text() == 'columns: [taxID_dummy]\n'
    stamp = json.loads((dest / '.log/artifact_schemas.json').read_text())
    assert stamp['reads_manifest']['schema_version'] == 1
    assert 'combine_initial' in listed_done(dest)


def test_full_export_reproduce_keeps_inputs_after_original_and_extraction_removed(tmp_path, monkeypatch):
    import shutil
    from samovar.repro import export_run, reproduce
    from samovar.config import write_reads_manifest, load_reads_manifest
    source = _seed_run(tmp_path / 'source')
    truth = source / '.log' / 'bootstrap_truth.tsv'
    truth.write_text('seq\ttaxid\nr\t562\n')
    cfgpath = source / '.log/configs/config_init.yaml'
    cfg = yaml.safe_load(cfgpath.read_text())
    cfg['truth_table'] = str(truth)
    cfg['reads_manifest'] = write_reads_manifest(str(source / '.log/inputs/owned_manifest.tsv'), [
        {'sample_id':'S', 'library_id':'short', 'technology':'illumina', 'layout':'pe',
         'mate':mate, 'path':str(source / 'initial' / f'1_full_{mate}.fastq')}
        for mate in ('R1','R2')])
    cfgpath.write_text(yaml.safe_dump(cfg))
    archive = tmp_path / 'full.tgz'
    export_run(source, archive, mode='full')
    shutil.rmtree(source.parent)
    captured = []
    monkeypatch.setattr('samovar.repro.compare_tools', lambda snap: [])
    def replay(stage, block, output_dir, **kwargs):
        if stage == 'prepare':
            inputs = yaml.safe_load(Path(block['args']['input_config']).read_text())
            read = Path(inputs['input_dir']) / '1_full_R1.fastq'
            assert read.read_text() == '@r\nA\n+\nI\n'
            assert Path(inputs['initial_ground_truth_table']).read_text() == 'seq\ttaxid\nr\t562\n'
            rows = load_reads_manifest(inputs['reads_manifest'])
            assert len(rows) == 2
            assert all(Path(row['path']).is_file() and Path(row['path']).is_relative_to(Path(output_dir)) for row in rows)
            captured.append(read)
        return 0
    monkeypatch.setattr('samovar.repro.run_recorded_stage', replay)
    assert reproduce(archive, str(tmp_path / 'reproduced'), install=False) == 0
    assert captured and captured[0].is_file()  # Temporary archive extraction has gone.
