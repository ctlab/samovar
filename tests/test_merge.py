"""samovar merge unions completed runs; sample names must be distinct."""

from __future__ import annotations

import os
import subprocess
from argparse import Namespace
from pathlib import Path

import pandas as pd
import pytest
import yaml

from samovar.config import setup_pipeline
from samovar.exec_control import CHECKPOINT_STEPS, listed_done, mark_done
from samovar.merge import (
    SAMPLE_NAME_ERROR,
    MergeError,
    main as merge_main,
    merge_runs,
)

REPO = Path(__file__).resolve().parents[1]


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


def _ann_csv(sample: str, taxid: int = 562) -> str:
    return (
        "seq,taxID_dummy,length,sample,true\n"
        f"{sample}_r0,{taxid},12,{sample},{taxid}\n"
        f"{sample}_r1,{taxid},12,{sample},{taxid}\n"
    )


def _fastq(dest: Path, sample: str) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    rec = f"@{sample}|taxid:562\nACGTACGTACGT\n+\nIIIIIIIIIIII\n"
    (dest / f"{sample}_R1.fastq").write_text(rec)
    (dest / f"{sample}_R2.fastq").write_text(rec)


def _seed_run(root: Path, sample: str) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    reads = root / "reads"
    _fastq(reads, sample)
    out = root / "run"
    setup_pipeline(
        _ns(
            input_dir=str(reads),
            output_dir=str(out),
            dummy=[["dummy"]],
            run_multiqc=False,
        )
    )
    _fastq(out / "initial", sample)
    _fastq(out / "initial_trimmed", sample)
    reports = out / "initial_reports"
    reports.mkdir(parents=True, exist_ok=True)
    (reports / f"{sample}.out").write_text("ok\n")
    ann = out / "initial_annotations"
    ann.mkdir(parents=True, exist_ok=True)
    (ann / f"{sample}.annotation.csv").write_text(_ann_csv(sample))
    (ann / "combined_annotation_table.csv").write_text(_ann_csv(sample))
    abund = out / "initial_abundance"
    abund.mkdir(parents=True, exist_ok=True)
    (abund / "dummy.csv").write_text(f"taxid,N_{sample}\n562,2\n")
    regen_ab = out / "regenerated" / ".regenerated_abundance"
    regen_ab.mkdir(parents=True, exist_ok=True)
    (regen_ab / "dummy.csv").write_text(f"taxid,N_{sample}\n562,2\n")
    _fastq(out / "regenerated", f"{sample}_k1")
    regen_ann = out / "regenerated_annotations"
    regen_ann.mkdir(parents=True, exist_ok=True)
    (regen_ann / f"{sample}_k1.annotation.csv").write_text(_ann_csv(f"{sample}_k1"))
    (regen_ann / "combined_annotation_table.csv").write_text(_ann_csv(f"{sample}_k1"))
    for step in CHECKPOINT_STEPS:
        mark_done(out, step)
    return out


def test_cli_help_lists_merge():
    result = subprocess.run(
        ["bash", str(REPO / "bin" / "samovar"), "help"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "merge" in result.stdout
    assert "--mode initial" in result.stdout
    assert "--mode regenerated" in result.stdout


def test_merge_renames_duplicate_samples_consistently(tmp_path):
    a = _seed_run(tmp_path / "a", "same")
    b = _seed_run(tmp_path / "b", "same")
    for source in (a, b):
        logs = source / "initial_reports/logs"
        logs.mkdir()
        (logs / "kaiju-multi.log").write_text(str(source))
    dest = tmp_path / "out"
    meta = merge_runs([a, b], dest, "regenerated")
    combined = pd.read_csv(dest / "initial_annotations/combined_annotation_table.csv")
    assert set(combined['sample']) == {'run1__same', 'run2__same'}
    regen = pd.read_csv(dest / 'regenerated_annotations/combined_annotation_table.csv')
    assert set(regen['sample']) == {'run1__same_k1', 'run2__same_k1'}
    abundance = pd.read_csv(dest / 'regenerated/.regenerated_abundance/dummy.csv')
    assert set(abundance.columns) == {'taxid', 'N_run1__same', 'N_run2__same'}
    for index, source in enumerate((a, b), 1):
        target = meta['sample_maps'][str(source)]['same']
        assert (dest / 'initial' / f'{target}_R1.fastq').is_file()
        assert (source / 'initial/same_R1.fastq').is_file()
        assert (dest / f'.log/merge_sources/run{index}/initial_reports/logs/kaiju-multi.log').read_text() == str(source)


def test_merge_initial_unions_annotations_redoes_downstream(tmp_path):
    a = _seed_run(tmp_path / "a", "s1")
    b = _seed_run(tmp_path / "b", "s2")
    dest = tmp_path / "merged_initial"
    meta = merge_runs([a, b], dest, "initial")
    assert meta["mode"] == "initial"
    assert meta["next_step"] == "viz_initial"
    assert set(meta["samples"]) >= {"s1", "s2"}
    assert (dest / "initial" / "s1_R1.fastq").is_file()
    assert (dest / "initial" / "s2_R1.fastq").is_file()
    assert (dest / "initial_annotations" / "s1.annotation.csv").is_file()
    assert (dest / "initial_annotations" / "s2.annotation.csv").is_file()
    combined = pd.read_csv(dest / "initial_annotations" / "combined_annotation_table.csv")
    assert set(combined["sample"]) == {"s1", "s2"}
    assert not (dest / "regenerated_annotations").exists()
    assert not (dest / "initial_abundance").exists()
    done = set(listed_done(dest))
    assert "combine_initial" in done
    assert "viz_initial" not in done
    assert "abundance_tables" not in done
    assert "reprofile" not in done
    assert (dest / ".log" / "merge.yaml").is_file()
    assert (dest / ".log" / "samovar.sh").is_file()


def test_merge_regenerated_unions_both_combined_tables(tmp_path):
    a = _seed_run(tmp_path / "a", "s1")
    b = _seed_run(tmp_path / "b", "s2")
    dest = tmp_path / "merged_regen"
    meta = merge_runs([a, b], dest, "regenerated")
    assert meta["mode"] == "regenerated"
    assert meta["next_step"] == "viz_regenerated"
    init = pd.read_csv(dest / "initial_annotations" / "combined_annotation_table.csv")
    regen = pd.read_csv(
        dest / "regenerated_annotations" / "combined_annotation_table.csv"
    )
    assert set(init["sample"]) == {"s1", "s2"}
    assert {"s1_k1", "s2_k1"} <= set(regen["sample"])
    abund = pd.read_csv(dest / "regenerated" / ".regenerated_abundance" / "dummy.csv")
    assert "N_s1" in abund.columns and "N_s2" in abund.columns
    observed = pd.read_csv(dest / "initial_abundance" / "dummy.csv")
    assert "N_s1" in observed.columns and "N_s2" in observed.columns
    done = set(listed_done(dest))
    assert "combine_regenerated" in done
    assert "viz_regenerated" not in done
    assert "reprofile" not in done


def test_merge_regenerated_skips_shared_table_score_plots(tmp_path):
    a = _seed_run(tmp_path / "a", "s1")
    b = _seed_run(tmp_path / "b", "s2")
    for run in (a, b):
        plots = run / "regenerated" / ".regenerated_abundance" / "table_score_plots"
        plots.mkdir(parents=True)
        (plots / "TableScore_kaiju.png").write_bytes(b"\x89PNG\r\n")
        (plots / "TableScore_quality_scores_mqc.json").write_text("{}\n")
    dest = tmp_path / "merged_regen"
    merge_runs([a, b], dest, "regenerated")
    assert not (dest / "regenerated" / ".regenerated_abundance" / "table_score_plots").exists()
    abund = pd.read_csv(dest / "regenerated" / ".regenerated_abundance" / "dummy.csv")
    assert "N_s1" in abund.columns and "N_s2" in abund.columns


def test_merge_regenerated_alias_and_cli(tmp_path):
    a = _seed_run(tmp_path / "a", "left")
    b = _seed_run(tmp_path / "b", "right")
    dest = tmp_path / "cli_out"
    rc = merge_main(
        [
            "--mode",
            "regen",
            "--output_dir",
            str(dest),
            str(a),
            str(b),
        ]
    )
    assert rc == 0
    data = yaml.safe_load((dest / ".log" / "merge.yaml").read_text())
    assert data["mode"] == "regenerated"


def test_merge_needs_two_runs(tmp_path):
    a = _seed_run(tmp_path / "a", "s1")
    with pytest.raises(MergeError, match="two or more"):
        merge_runs([a], tmp_path / "out", "initial")


def _exec_env():
    env = os.environ.copy()
    env["PATH"] = str(REPO / "bin") + os.pathsep + env.get("PATH", "")
    env["PYTHONPATH"] = str(REPO / "src") + os.pathsep + env.get("PYTHONPATH", "")
    return env


@pytest.mark.optional
def test_merge_initial_exec_rebuilds_abundance(tmp_path):
    a = _seed_run(tmp_path / "a", "s1")
    b = _seed_run(tmp_path / "b", "s2")
    dest = tmp_path / "merged_initial"
    merge_runs([a, b], dest, "initial")
    proc = subprocess.run(
        [
            "bash",
            str(REPO / "bin" / "samovar"),
            "exec",
            "--output_dir",
            str(dest),
            "--startpoint",
            "abundance_tables",
            "--endpoint",
            "abundance_tables",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        env=_exec_env(),
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    dummy = dest / "initial_abundance" / "dummy.csv"
    assert dummy.is_file()
    table = pd.read_csv(dummy)
    cols = list(table.columns)
    assert any("s1" in str(c) for c in cols)
    assert any("s2" in str(c) for c in cols)


@pytest.mark.optional
def test_merge_regenerated_exec_starts_at_reprofile(tmp_path):
    a = _seed_run(tmp_path / "a", "s1")
    b = _seed_run(tmp_path / "b", "s2")
    dest = tmp_path / "merged_regen"
    merge_runs([a, b], dest, "regenerated")
    proc = subprocess.run(
        [
            "bash",
            str(REPO / "bin" / "samovar"),
            "exec",
            "--output_dir",
            str(dest),
            "--startpoint",
            "reprofile",
            "--endpoint",
            "reprofile",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        env=_exec_env(),
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert (dest / "reprofiled_annotations").is_dir()
    assert list((dest / "reprofiled_annotations").glob("*.csv")) or (
        dest / "reprofiled_annotations" / "trained_model.joblib"
    ).is_file()


def test_merge_rejects_different_database_under_same_annotator_name(tmp_path):
    from samovar.merge import assert_matching_annotators

    sources = [tmp_path / 'a', tmp_path / 'b']
    for i, src in enumerate(sources):
        folder = src / '.log/configs'
        folder.mkdir(parents=True)
        (folder / 'config_init.yaml').write_text(yaml.safe_dump({'run_config': [
            {'run_name': 'k2', 'type': 'kraken2', 'cmd': 'kraken2', 'db_path': f'/db/{i}'}
        ]}))
    with pytest.raises(MergeError, match='different annotator definitions'):
        assert_matching_annotators(sources)


def test_merge_sample_mapping_requires_artifacts(tmp_path):
    from samovar.merge import _sample_maps

    with pytest.raises(MergeError, match='no sample artifacts'):
        _sample_maps([tmp_path], 'initial', False)


def test_merge_retains_typed_profiles_and_rejects_incompatible_units(tmp_path):
    from samovar.profiles import write_profiles, read_profiles
    a = _seed_run(tmp_path / 'a', 'same')
    b = _seed_run(tmp_path / 'b', 'same')
    for run in (a,b):
        write_profiles(run / 'initial_profiles',
                       {'native': pd.DataFrame({'taxid':['562'], 'N_same':[1.]})},
                       {'native': {'unit':'fraction', 'basis':'organisms', 'rank':'species'}})
        cfg = run / '.log/configs/config_scoring.yaml'
        cfg.write_text(yaml.safe_dump({'profile_inputs': {'native': {'path': str(run / 'initial_profiles/native.csv')}}}))
    out = tmp_path / 'merged'
    merge_runs([a,b], out, 'initial')
    tables, metas = read_profiles(out / 'initial_profiles')
    assert set(tables['native']) == {'taxid','N_run1__same','N_run2__same'}
    assert metas['native']['basis'] == 'organisms'
    scoring = yaml.safe_load((out / '.log/configs/config_scoring.yaml').read_text())
    assert scoring['profile_inputs']['native']['path'] == str(out / 'initial_profiles/native.csv')
    from samovar.profiles import validate_profile_settings
    validate_profile_settings(scoring)
    assert not (out / 'reprofiled_profiles').exists()
    write_profiles(b / 'initial_profiles',
                   {'native': pd.DataFrame({'taxid':['562'], 'N_same':[1.]})},
                   {'native': {'unit':'counts', 'basis':'reads', 'rank':'species'}})
    protected = tmp_path / 'protected'
    protected.mkdir()
    (protected / 'keep').write_text('existing destination')
    with pytest.raises(MergeError, match='profile metadata'):
        merge_runs([a,b], protected, 'initial', force=True)
    assert (protected / 'keep').read_text() == 'existing destination'


def test_merge_localizes_pooled_manifests_and_keeps_biological_samples(tmp_path):
    from samovar.config import write_reads_manifest, load_reads_manifest
    a = _seed_run(tmp_path / 'a', 'same')
    b = _seed_run(tmp_path / 'b', 'same')
    for run in (a,b):
        from samovar.seqio import _library_scope
        for path in (run/'initial_annotations').glob('*.csv'):
            frame = pd.read_csv(path)
            frame['library_id'] = 'illumina'
            frame['read_id'] = frame.seq
            frame['seq'] = [_library_scope('same','illumina')+'__'+str(value) for value in frame.read_id]
            frame.to_csv(path,index=False)
        rows = [{'sample_id':'same', 'library_id':'illumina', 'technology':'illumina',
                 'layout':'pe', 'mate':mate, 'path':str(run/'initial'/f'same_{mate}.fastq'),
                 'pool':'p'} for mate in ('R1','R2')]
        manifest = write_reads_manifest(str(run/'reads_manifest.tsv'),rows)
        config = run/'.log/configs/config_init.yaml'
        cfg = yaml.safe_load(config.read_text())
        cfg.update(reads_manifest=manifest, routing={'annotator':{'pool':'pool'}})
        config.write_text(yaml.safe_dump(cfg))
    out = tmp_path/'merged'
    merge_runs([a,b],out,'initial')
    cfg=yaml.safe_load((out/'.log/configs/config_init.yaml').read_text())
    rows=load_reads_manifest(cfg['reads_manifest'])
    assert {row['sample_id'] for row in rows}=={'run1__same','run2__same'}
    assert len({row['pool'] for row in rows})==2
    assert all(Path(row['path']).is_relative_to(out) and Path(row['path']).is_file() for row in rows)
    merged = pd.read_csv(out/'initial_annotations/combined_annotation_table.csv')
    assert merged.seq.is_unique
    assert list(merged.seq) == [_library_scope(sample,lib)+'__'+str(read)
                               for sample,lib,read in zip(merged['sample'],merged.library_id,merged.read_id)]
    inputs=yaml.safe_load((out/'.log/branch_input.yaml').read_text())
    assert len(load_reads_manifest(inputs['reads_manifest']))==4


def test_force_keeps_destination_on_incompatible_marker_provenance(tmp_path):
    import json
    a, b = [_seed_run(tmp_path / name, name) for name in ('a', 'b')]
    dest = tmp_path / 'out'
    dest.mkdir()
    prior = dest / 'previous.txt'
    prior.write_text('keep')
    rel = 'regenerated/.regeneration.json'
    plan = dict(schema_version=1, configuration={'regeneration': {'silva_16s': {'mapping': 'map.tsv'}}},
                communities=[], mapping_sha256='abc', truth_basis='mapped_16s_marker')
    (a / rel).write_text(json.dumps(plan))
    for key in ('mapping_sha256', 'truth_basis'):
        (b / rel).write_text(json.dumps(dict(plan, **{key: 'different'})))
        with pytest.raises(MergeError, match=key):
            merge_runs([a, b], dest, 'regenerated', force=True)
        assert prior.read_text() == 'keep'
        assert list(dest.iterdir()) == [prior]
