"""Generate → prepare (dummy annotator) → exec integrity.

B21: both generate contracts must run end-to-end:

- known ground truth: bundled ``data/test_genomes`` keep ``taxid:`` in headers
- unknown ground truth: a copy of those genomes with true taxid stripped
  (headers and numeric / ``Ecoli.fna``-style names)
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pandas as pd
import pytest
import yaml

from samovar.parse_annotators import extract_true_taxid
from samovar.paths import repo_root
from samovar.paths import test_genomes_dir as bundled_genomes_dir
from samovar.seqio import annotation_pool_rows, is_fasta_name, open_text

KNOWN_TRUE_TAXIDS = {"562", "4932", "9606", "2886930"}


def _run(cmd, cwd, env, timeout=600):
    proc = subprocess.run(
        cmd,
        cwd=cwd,
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"command failed ({proc.returncode}): {' '.join(cmd)}\n"
            f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
        )
    return proc


def _env(root: Path):
    env = os.environ.copy()
    env["PATH"] = str(root / "bin") + os.pathsep + env.get("PATH", "")
    env["PYTHONPATH"] = str(root / "src") + os.pathsep + env.get("PYTHONPATH", "")
    env["SAMOVAR_TAXDUMP"] = str(root / "tests" / "data" / "taxdump")
    env.setdefault("NCBI_EMAIL", "test@samovar.com")
    return env


def _true_tokens(series: pd.Series) -> pd.Series:
    out = []
    for val in series:
        if val is None or (isinstance(val, float) and pd.isna(val)):
            out.append("")
            continue
        text = str(val).strip()
        if text.lower() in {"", "nan", "none", "<na>"}:
            out.append("")
            continue
        try:
            num = str(int(float(text)))
        except (TypeError, ValueError):
            out.append("")
            continue
        out.append("" if num == "0" else num)
    return pd.Series(out, index=series.index)


def _rewrite_fasta_without_true_taxid(src: Path, dest: Path, contig_prefix: str) -> None:
    """Copy nucleotide FASTA, dropping taxid: tokens and recognisable prefixes."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open_text(src) as inn, open_text(dest, "wt") as out:
        for line in inn:
            if line.startswith(">"):
                n += 1
                out.write(f">{contig_prefix}_c{n}\n")
            else:
                out.write(line if line.endswith("\n") else line + "\n")


def copy_test_genomes_without_true_taxid(dest: Path) -> tuple[Path, Path]:
    """Return ``(meta_dir, host_fasta)`` with no recoverable true taxid."""
    genomes = bundled_genomes_dir()
    meta_src = genomes / "meta"
    host_src = genomes / "host" / "9606.fna"
    meta_out = dest / "meta"
    host_out = dest / "host"
    meta_out.mkdir(parents=True)
    host_out.mkdir(parents=True)
    for i, path in enumerate(sorted(meta_src.iterdir())):
        if not path.is_file() or not is_fasta_name(path.name, protein=False):
            continue
        _rewrite_fasta_without_true_taxid(path, meta_out / f"org{i}.fna", f"org{i}")
    host_fa = host_out / "host.fna"
    _rewrite_fasta_without_true_taxid(host_src, host_fa, "host")
    return meta_out, host_fa


def _prepare_exec(
    root: Path,
    env: dict,
    out: Path,
    meta: Path,
    host: Path,
) -> None:
    samovar = str(root / "bin" / "samovar")
    _run(
        [
            samovar,
            "generate",
            "--genome_dir",
            str(meta),
            "--host_genome",
            str(host),
            "--output_dir",
            str(out),
            "--n_samples",
            "1",
            "--total_reads",
            "40",
            "--cores",
            "1",
        ],
        cwd=root,
        env=env,
    )
    _run(
        [
            samovar,
            "prepare",
            "--output_dir",
            str(out),
            "--test-genomes",
            "--dummy",
            "dummy",
            "--N_reads",
            "40",
            "--autoimport",
            "0",
            "--no-feature-importance",
            "--endpoint",
            "reprofile",
            "--scoring",
            "none",
            "--no-multiqc",
        ],
        cwd=root,
        env=env,
    )
    _run([samovar, "exec", "--output_dir", str(out)], cwd=root, env=env, timeout=900)


def _assert_core_outputs(out: Path) -> Path:
    initial = out / "initial"
    r1 = list(initial.glob("*_R1.fastq")) + list(initial.glob("*_R1.fastq.gz"))
    assert r1, f"ISS did not write reads under {initial}"
    reports = out / "initial_reports"
    assert reports.is_dir()
    products = (
        list(reports.glob("*.csv"))
        + list(reports.glob("*.out"))
        + list(reports.glob("*.ingested"))
    )
    assert products, f"no annotator output under {reports}"
    ann = out / "initial_annotations"
    tables = list(ann.glob("*.annotation.csv")) or list(ann.glob("combined_annotation_table*.csv"))
    assert tables, f"no annotation table under {ann}"
    return tables[0]


def test_copy_test_genomes_strips_taxid_tokens(tmp_path):
    meta, host = copy_test_genomes_without_true_taxid(tmp_path / "anon")
    files = list(meta.glob("*.fna"))
    assert files
    assert host.is_file()
    for path in files + [host]:
        assert not path.stem.isdigit()
        first = path.open().readline()
        assert first.startswith(">")
        assert "taxid:" not in first.lower()
        token = first[1:].split()[0]
        assert extract_true_taxid(token) == ""
        assert extract_true_taxid(f"{token}_0_0") == ""


@pytest.mark.optional
def test_integrity_known_ground_truth_after_generate(tmp_path):
    """Bundled test genomes keep taxid: in headers; combine fills ``true``."""
    root = repo_root()
    genomes = bundled_genomes_dir()
    meta = genomes / "meta"
    host = genomes / "host" / "9606.fna"
    assert meta.is_dir(), f"missing {meta}"
    assert host.is_file(), f"missing {host}"
    out = tmp_path / "samovar_known_gt"
    _prepare_exec(root, _env(root), out, meta, host)
    table = _assert_core_outputs(out)
    df = pd.read_csv(table)
    filled = _true_tokens(df["true"])
    assert (filled != "").mean() > 0.9
    assert set(filled[filled != ""]) <= KNOWN_TRUE_TAXIDS
    assert (out / "reprofiled_annotations" / "trained_model.joblib").is_file()
    assert list((out / "regenerated_annotations").glob("*.csv"))
    json_dir = out / ".log" / "multiqc"
    assert (json_dir / "setup_reads.samovar.json").is_file()


@pytest.mark.optional
def test_integrity_unknown_ground_truth_stripped_genomes(tmp_path):
    """Same generate/prepare/exec path after stripping true taxid from genomes."""
    root = repo_root()
    meta, host = copy_test_genomes_without_true_taxid(tmp_path / "anon_genomes")
    sample = next(meta.glob("*.fna"))
    header = sample.read_text().splitlines()[0]
    assert "taxid:" not in header.lower()
    assert extract_true_taxid(header.lstrip(">")) == ""
    assert extract_true_taxid(f"{header.lstrip('>')}_0_0") == ""

    out = tmp_path / "samovar_unknown_gt"
    _prepare_exec(root, _env(root), out, meta, host)
    table = _assert_core_outputs(out)
    df = pd.read_csv(table)
    filled = _true_tokens(df["true"])
    assert (filled == "").all(), f"expected unknown true, got {sorted(set(filled))}"


def test_resampling_prepare_exec_reads_real_combined_tables(tmp_path):
    import json

    root = repo_root()
    env = _env(root)
    out = tmp_path / 'resampling'
    initial = out / 'initial_annotations'
    regen = out / 'regenerated_annotations'
    initial.mkdir(parents=True)
    regen.mkdir()
    reads = out / 'initial'
    reads.mkdir()
    (reads / 'sample.fastq').write_text('@r1\nACGT\n+\nIIII\n')
    pd.DataFrame({'seq': ['a', 'b', 'c', 'd'], 'sample': ['sample'] * 4,
                  'taxID_dummy_0': [562, 562, 9606, 9606], 'length': [4] * 4}).to_csv(
                      initial / 'combined_annotation_table.csv', index=False)
    pd.DataFrame({'seq': [f'r{i}' for i in range(20)], 'sample': ['regenerated'] * 20,
                  'taxID_dummy': [562, 9606] * 10, 'true': [562, 9606] * 10,
                  'length': [4] * 20}).to_csv(regen / 'combined_annotation_table.csv', index=False)
    config = tmp_path / 'resampling.yaml'
    config.write_text('tool: builtin\nmode: separate\ncolumns: [taxID_dummy_0]\n'
                      'groups:\n  - {name: all, samples: [sample], dataset: regenerated, size: 20}\n')
    samovar = str(root / 'bin' / 'samovar')
    _run([samovar, 'prepare', '--input_dir', str(reads), '--output_dir', str(out),
          '--dummy', 'dummy', '--autoimport', '0', '--no-feature-importance',
          '--no-multiqc', '--scoring', 'none', '--no-gpu', '--reprofiler', 'rfc2',
          '--resampling-config', str(config), '--startpoint', 'reprofile', '--endpoint', 'reprofile'], root, env)
    _run([samovar, 'exec', '--output_dir', str(out)], root, env)
    result = out / 'reprofiled_annotations'
    table = pd.read_csv(result / 'resampled_training_table.csv')
    assert len(table) == 20 and table['draw_id'].is_unique
    assert set(table['true']) == {562, 9606}
    report = json.loads((result / 'resampling.json').read_text())
    assert report['columns'] == ['taxid_dummy']
    assert (result / 'trained_model_all.joblib').is_file()
    assert list(result.glob('*reprofiled*.csv'))


def test_append_pooled_generation_recounts_without_second_prepare(tmp_path):
    """A completed abundance checkpoint must not hide the second named library."""
    root = repo_root()
    env = _env(root)
    genomes = bundled_genomes_dir()
    out = tmp_path / 'run'
    pools = tmp_path / 'pools.yaml'
    pools.write_text("pool_groups: {p: ['1', '2']}\nrouting: {initial: {annotator: {pool: pool}}}\n")

    def cli(command, *args):
        _run([str(root / 'bin/samovar'), command, '--output_dir', str(out), *args], root, env)

    for name, seed in [('A', '19'), ('B', '23')]:
        cli('generate', '--generation', name, '--seed', seed, '--n_samples', '2',
            '--total_reads', '40', '--host_fraction', '0', '--cores', '1',
            '--genome_dir', str(genomes / 'meta'), '--host_genome', str(genomes / 'host/9606.fna'))
        if name == 'A':
            cli('prepare', '--input_config', str(pools), '--test-genomes', '--dummy', 'dummy',
                '--autoimport', '0', '--endpoint', 'abundance_tables', '--scoring', 'none',
                '--no-multiqc', '--cores', '1')
        cli('exec')
        cat = pd.read_csv(out / 'initial_annotations/combined_annotation_table.csv', dtype=str)
        libraries = ['A'] if name == 'A' else ['A', 'B']
        assert cat.groupby(['sample', 'library_id']).size().to_dict() == {
            (sample, library): 40 for sample in ['1', '2'] for library in libraries
        }
        taxid, = [col for col in cat if col.lower().startswith('taxid_')]
        assert set(cat[taxid]) == {'9606'}
        table, = (out / 'initial_abundance').glob('*.csv')
        counts = pd.read_csv(table, dtype={'taxid': str}).set_index('taxid')
        assert counts.to_dict() == {f'N_{sample}': {'9606': 40 * len(libraries)} for sample in ['1', '2']}
        config = yaml.safe_load((out / '.log/configs/config_init.yaml').read_text())
        pool, = annotation_pool_rows(config, config['run_config'][0])
        assert {row['sample_id'] for row in pool} == {'1', '2'}
        assert {row['library_id'] for row in pool} == set(libraries)
