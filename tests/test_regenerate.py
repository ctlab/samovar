"""Tests for metagenome annotation table regeneration modes."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from samovar.annotation_io import read_annotation_dir
from samovar.regenerate import (
    is_concat_mode,
    is_direct_mode,
    normalize_regeneration_mode,
    regenerate_annotation_tables,
    regenerate_bootstrap,
    regenerate_concat,
    regenerate_glm_python,
    regenerate_preserve,
    regenerate_vae,
    resolve_regeneration_mode,
    sample_names_from_abundance_columns,
    synthetic_sample_names,
    write_samovar_config_defaults,
    _correlation_matrix,
)
from samovar.table2iss import (
    _sample_tables_from_abundance_dir,
    process_annotation_tables,
    samovar_annotation_regenerate,
)


@pytest.fixture
def toy_annotation_dir(tmp_path):
    ann = tmp_path / "annotations"
    ann.mkdir()
    pd.DataFrame(
        {
            "seq": ["a", "b", "c"],
            "taxID_kaiju_0": [562, 562, 9606],
            "taxID_kraken2_0": [562, 9606, 9606],
            "true": [562, 562, 9606],
        }
    ).to_csv(ann / "1.annotation.csv", index=False)
    pd.DataFrame(
        {
            "seq": ["a", "b"],
            "taxID_kaiju_0": [562, 9606],
            "taxID_kraken2_0": [9606, 9606],
            "true": [562, 9606],
        }
    ).to_csv(ann / "2.annotation.csv", index=False)
    return ann


@pytest.fixture
def test_data_dir():
    return Path("data/test_annotations")


def _n_matrix(df):
    out = df.copy()
    out["taxid"] = out["taxid"].astype(str)
    cols = sorted(c for c in out.columns if str(c).startswith("N_"))
    return out.set_index("taxid")[cols].sort_index()


def _fake_iss(cmd, **kwargs):
    """Emit requested pairs with ISS source IDs so composition splitting is realistic."""
    class Result:
        returncode = 0

    if isinstance(cmd, (list, tuple)) and cmd and Path(str(cmd[0])).name == "iss":
        output = cmd[cmd.index("--output") + 1]
        os.makedirs(os.path.dirname(output) or ".", exist_ok=True)
        with open(f"{output}_R1.fastq", "w") as r1, open(f"{output}_R2.fastq", "w") as r2:
            if "--readcount_file" in cmd:
                lines = Path(cmd[cmd.index("--readcount_file") + 1]).read_text().splitlines()
                sources = [(line.split()[0], int(line.split()[1])) for line in lines if line.strip()]
            else:
                fasta = Path(cmd[cmd.index("--genomes") + 1])
                source = next(line[1:].split()[0] for line in fasta.read_text().splitlines() if line.startswith(">"))
                sources = [(source, int(cmd[cmd.index("--n_reads") + 1]))]
            for source, total in sources:
                for i in range(total // 2):
                    r1.write(f"@{source}_{i}_0/1\nACGT\n+\nIIII\n")
                    r2.write(f"@{source}_{i}_0/2\nTGCA\n+\nIIII\n")
    return Result()


def test_normalize_regeneration_mode_aliases():
    assert normalize_regeneration_mode(None) == "direct"
    assert normalize_regeneration_mode("preserve") == "direct"
    assert normalize_regeneration_mode("exact") == "direct"
    assert is_direct_mode("preserve")
    assert normalize_regeneration_mode("glm") == "glm"
    assert normalize_regeneration_mode("samovar") == "samovar"
    assert normalize_regeneration_mode("boil") == "samovar"
    assert normalize_regeneration_mode("camisim") == "camisim-table"
    assert normalize_regeneration_mode("camisim-table") == "camisim-table"
    with pytest.raises(ValueError):
        normalize_regeneration_mode("unknown")
    assert resolve_regeneration_mode("unknown") == ("custom", "unknown")
    assert resolve_regeneration_mode("concat") == ("builtin", "concat")
    assert resolve_regeneration_mode("concat_weighted") == ("builtin", "concat_weighted")
    assert resolve_regeneration_mode("concat-weighted") == ("builtin", "concat_weighted")
    assert is_concat_mode("concat")
    assert is_concat_mode("concat_weighted")
    assert not is_concat_mode("direct")
    assert resolve_regeneration_mode("cami") == ("builtin", "camisim-table")
    assert not is_direct_mode("glm")
    assert not is_direct_mode("camisim-table")
    assert not is_direct_mode("myboil")


def test_preserve_keeps_observed_counts(toy_annotation_dir):
    data = read_annotation_dir(toy_annotation_dir)
    tables = regenerate_preserve(data, n_reads=1000, rescale=False)
    kaiju = tables["kaiju"]
    assert set(kaiju.columns) == {"taxid", "N_1", "N_2"}
    row562 = kaiju[kaiju["taxid"] == "562"]
    assert int(row562["N_1"].iloc[0]) == 2
    assert int(kaiju[kaiju["taxid"] == "9606"]["N_1"].iloc[0]) == 1
    assert int(row562["N_2"].iloc[0]) == 1


def test_parse_max_genomes_unlimited_and_cap():
    from samovar.regenerate import (
        UNLIMITED_MAX_GENOMES,
        cap_abundance_table,
        cap_generate_genome_rows,
        parse_max_genomes,
    )

    assert parse_max_genomes(None, default_from_env=False) == UNLIMITED_MAX_GENOMES
    assert parse_max_genomes("inf", default_from_env=False) == UNLIMITED_MAX_GENOMES
    assert parse_max_genomes(0, default_from_env=False) == UNLIMITED_MAX_GENOMES
    assert parse_max_genomes(3, default_from_env=False) == 3.0
    frame = pd.DataFrame(
        {"taxid": ["1", "2", "3"], "N_a": [10, 4, 1], "N_b": [8, 3, 0]}
    )
    capped = cap_abundance_table(frame, 1)
    assert list(capped["taxid"].astype(str)) == ["1"]
    rows = [
        {"genome_ID": "a", "host": "0"},
        {"genome_ID": "b", "host": "0"},
        {"genome_ID": "h", "host": "1"},
    ]
    kept = cap_generate_genome_rows(rows, 1)
    assert [r["genome_ID"] for r in kept] == ["a", "h"]


def test_preserve_max_genomes_keeps_top_taxa(toy_annotation_dir):
    data = read_annotation_dir(toy_annotation_dir)
    tables = regenerate_preserve(data, max_genomes=1)
    kaiju = tables["kaiju"]
    assert len(kaiju) == 1


def test_regenerate_annotation_tables_honors_max_genomes(toy_annotation_dir, tmp_path):
    out = tmp_path / "regen"
    tables = regenerate_annotation_tables(
        toy_annotation_dir,
        out,
        config={"regeneration_mode": "direct", "max_genomes": 1, "seed": 1},
        select_best=False,
    )
    first = next(iter(tables.values()))
    assert len(first) <= 1


@pytest.mark.parametrize("size,target", [(200, 150), (300, 100), (300, 500), (3, 1)])
def test_rescale_distributes_remainder_without_losing_rows(size, target):
    data = pd.DataFrame({"taxid": range(1, size + 1), "N_equal": 1,
                         "N_skew": range(size), "N_empty": 0})
    for source in (data, data.iloc[::-1].reset_index(drop=True)):
        table = regenerate_preserve(source, n_reads=target, rescale=True, max_genomes=size)["table"]
        assert table[["N_equal", "N_skew", "N_empty"]].sum().tolist() == [target, target, 0]
        assert (table[["N_equal", "N_skew", "N_empty"]] >= 0).all().all()
        assert table.N_equal.max() <= int(np.ceil(target / size))
        assert set(table.loc[table.N_equal > 0, "taxid"].astype(int)) == set(source.taxid[:target])


def test_rescale_awards_remainder_once_for_duplicate_taxids():
    data = pd.DataFrame({"taxid": [562, 562, 9606], "N_s": [1, 1, 1]})
    table = regenerate_preserve(data, n_reads=1, rescale=True)["table"]
    assert table.N_s.tolist() == [1]
    assert int(table.taxid.iloc[0]) == 562


def test_preserve_rescale_when_requested(toy_annotation_dir):
    data = read_annotation_dir(toy_annotation_dir)
    tables = regenerate_preserve(data, n_reads=100, rescale=True)
    kaiju = tables["kaiju"]
    assert int(kaiju["N_1"].sum()) == 100


def test_bootstrap_produces_n_synthetic_columns(toy_annotation_dir):
    data = read_annotation_dir(toy_annotation_dir)
    tables = regenerate_bootstrap(
        data, n_samples=4, n_reads=200, seed=1, rescale=True
    )
    kaiju = tables["kaiju"]
    n_cols = [c for c in kaiju.columns if c.startswith("N_")]
    assert len(n_cols) == 4
    for col in n_cols:
        assert int(kaiju[col].sum()) == 200


def test_bootstrap_does_not_rescale_by_default(toy_annotation_dir):
    data = read_annotation_dir(toy_annotation_dir)
    tables = regenerate_bootstrap(
        data, n_samples=4, n_reads=200, seed=1, rescale=False
    )
    kaiju = tables["kaiju"]
    n_cols = [c for c in kaiju.columns if c.startswith("N_")]
    assert len(n_cols) == 4
    for col in n_cols:
        assert int(kaiju[col].sum()) != 200


def _cosine(a, b) -> float:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    na = np.linalg.norm(a)
    nb = np.linalg.norm(b)
    if na == 0 or nb == 0:
        return 0.0
    return float(np.dot(a, b) / (na * nb))


@pytest.mark.optional
def test_bootstrap_mimics_real_samples_with_error(test_data_dir):
    if not test_data_dir.exists():
        pytest.skip("data/test_annotations missing")
    data = read_annotation_dir(test_data_dir)
    n_obs = max(int(data["sample"].nunique()) if "sample" in data.columns else 1, 1)
    direct = regenerate_preserve(data, rescale=False)
    boot = regenerate_bootstrap(
        data, n_samples=n_obs, seed=3, rescale=False, error_scale=0.08
    )
    differed = False
    similar = False
    for name in direct:
        d = _n_matrix(direct[name])
        b = _n_matrix(boot[name])
        shared = [c for c in d.columns if c in b.columns]
        assert shared
        if not d[shared].equals(b[shared]):
            differed = True
        for col in shared:
            idx = d.index.union(b.index)
            u = d[col].reindex(idx).fillna(0)
            v = b[col].reindex(idx).fillna(0)
            if _cosine(u, v) >= 0.75:
                similar = True
    assert differed
    assert similar


@pytest.mark.optional
def test_vae_produces_n_synthetic_columns(toy_annotation_dir):
    data = read_annotation_dir(toy_annotation_dir)
    tables = regenerate_vae(data, n_samples=3, n_reads=150, seed=2, latent_dim=2)
    kaiju = tables["kaiju"]
    n_cols = [c for c in kaiju.columns if c.startswith("N_")]
    assert len(n_cols) == 3
    assert kaiju["taxid"].nunique() >= 1


def test_glm_python_changes_profile_vs_direct(toy_annotation_dir):
    data = read_annotation_dir(toy_annotation_dir)
    direct = regenerate_preserve(data, rescale=False)["kaiju"]
    glm = regenerate_glm_python(data, n_samples=2, n_reads=100, seed=3)["kaiju"]
    assert glm.shape[1] == 3
    assert "N_1" in glm.columns
    assert "N_2" in glm.columns
    assert not _n_matrix(direct).equals(_n_matrix(glm))


@pytest.mark.optional
def test_glm_uses_cluster_walk_not_copy(toy_annotation_dir):
    data = read_annotation_dir(toy_annotation_dir)
    glm = regenerate_glm_python(
        data, n_samples=2, seed=11, min_cluster_size=1, rescale=False
    )["kaiju"]
    n_cols = [c for c in glm.columns if str(c).startswith("N_")]
    assert n_cols
    assert (glm[n_cols].fillna(0) >= 0).all().all()
    assert glm["taxid"].nunique() >= 1


def test_generative_modes_do_not_force_n_reads(toy_annotation_dir, tmp_path):
    for mode in ("bootstrap", "vae", "glm"):
        tables = regenerate_annotation_tables(
            toy_annotation_dir,
            tmp_path / mode,
            {
                "regeneration_mode": mode,
                "N": 2,
                "N_reads": 999,
                "seed": 0,
                "rescale_abundance": False,
            },
        )
        for table in tables.values():
            n_cols = [c for c in table.columns if str(c).startswith("N_")]
            for col in n_cols:
                assert int(table[col].sum()) != 999


def test_regenerate_annotation_tables_writes_csvs(toy_annotation_dir, tmp_path):
    out = tmp_path / "abundance"
    tables = regenerate_annotation_tables(
        toy_annotation_dir,
        out,
        {"regeneration_mode": "bootstrap", "N": 2, "N_reads": 50, "seed": 0},
    )
    assert tables
    assert list(out.glob("*.csv"))
    assert "kaiju" in tables


def test_python_modes_are_self_contained(toy_annotation_dir, tmp_path, monkeypatch):
    monkeypatch.delenv("SAMOVAR_R_REGENERATE", raising=False)
    monkeypatch.delenv("SAMOVAR_ANNOTATION_REGENERATE_R", raising=False)
    monkeypatch.setattr("samovar.table2iss.annotation_regenerate_r", lambda: None)
    for mode in ("direct", "bootstrap", "vae", "glm", "camisim-table"):
        out = tmp_path / mode
        tables = regenerate_annotation_tables(
            toy_annotation_dir,
            out,
            {"regeneration_mode": mode, "N": 2, "seed": 1},
        )
        assert tables
        for table in tables.values():
            assert "taxid" in table.columns
            n_cols = [c for c in table.columns if str(c).startswith("N_")]
            assert n_cols
    try:
        tables = regenerate_annotation_tables(
            toy_annotation_dir,
            tmp_path / "out",
            {"regeneration_mode": "samovar", "N": 1, "N_reads": 50},
        )
        assert tables
        assert all("taxid" in t.columns for t in tables.values())
    except (ValueError, RuntimeError, FileNotFoundError) as exc:
        assert "samovar" in str(exc).lower() or "optional r" in str(exc).lower()


def test_samovar_annotation_regenerate_direct_integration(toy_annotation_dir, tmp_path):
    out = tmp_path / "out"
    cfg = tmp_path / "cfg.yaml"
    cfg.write_text(
        "regeneration_mode: direct\nN_reads: 1000\noutput_dir: "
        + str(out).replace("\\", "/")
    )
    samovar_annotation_regenerate(
        annotation_dir=str(toy_annotation_dir),
        config_samovar=str(cfg),
        output_dir=str(out),
    )
    kaiju = pd.read_csv(out / "kaiju.csv")
    assert "taxid" in kaiju.columns
    assert int(kaiju[kaiju["taxid"] == 562]["N_1"].iloc[0]) == 2


@pytest.mark.optional
def test_real_toy_annotations_direct(test_data_dir, tmp_path):
    if not test_data_dir.exists():
        pytest.skip("data/test_annotations missing")
    out = tmp_path / "direct"
    regenerate_annotation_tables(
        test_data_dir,
        out,
        write_samovar_config_defaults({"regeneration_mode": "direct"}),
    )
    files = list(out.glob("*.csv"))
    assert len(files) >= 2
    for path in files:
        df = pd.read_csv(path)
        assert "taxid" in df.columns
        n_cols = [c for c in df.columns if c.startswith("N_")]
        assert n_cols
        assert df[n_cols].sum().sum() > 0


@pytest.mark.optional
def test_real_toy_annotations_generative_modes(test_data_dir, tmp_path):
    if not test_data_dir.exists():
        pytest.skip("data/test_annotations missing")
    for mode in ("bootstrap", "vae", "glm", "camisim-table"):
        out = tmp_path / mode
        regenerate_annotation_tables(
            test_data_dir,
            out,
            {
                "regeneration_mode": mode,
                "N": 5,
                "N_reads": 500,
                "seed": 7,
                "rescale_abundance": True,
            },
        )
        for path in out.glob("*.csv"):
            df = pd.read_csv(path)
            n_cols = [c for c in df.columns if c.startswith("N_")]
            assert len(n_cols) == 5
            for col in n_cols:
                assert int(df[col].sum()) == 500


def test_sample_names_from_abundance_columns():
    cols = ["N_synth_1", "N_synth_2"]
    assert sample_names_from_abundance_columns(cols) == ["synth_1", "synth_2"]
    assert sample_names_from_abundance_columns(cols, ["a", "b"]) == ["a", "b"]


def test_synthetic_sample_names_stable_with_n():
    assert synthetic_sample_names(["1", "2"], None) == ["1", "2"]
    assert synthetic_sample_names(["1", "2"], 2) == ["1", "2"]
    assert synthetic_sample_names(["1", "2"], 1) == ["1"]
    assert synthetic_sample_names(["1", "2"], 5) == ["1", "2", "1_r2", "2_r2", "1_r3"]


def test_glm_corrcoef_single_taxon_is_finite():
    data = pd.DataFrame(
        {
            "sample": ["a", "a", "b"],
            "taxID_kaiju_0": [562, 562, 562],
        }
    )
    tables = regenerate_glm_python(data, n_samples=3, n_reads=20, seed=0)
    kaiju = tables["kaiju"]
    n_cols = [c for c in kaiju.columns if c.startswith("N_")]
    assert n_cols == ["N_a", "N_b", "N_a_r2"]
    assert not kaiju[n_cols].isna().any().any()


def test_correlation_matrix_guards_nan():
    import numpy as np

    constant = np.ones((2, 3))
    corr = _correlation_matrix(np.log1p(constant))
    assert corr.shape == (2, 2)
    assert np.isfinite(corr).all()
    assert corr[0, 0] == 1.0
    single = _correlation_matrix(np.log1p(np.array([[1.0, 2.0, 3.0]])))
    assert single.shape == (1, 1)
    assert single[0, 0] == 1.0


@pytest.mark.parametrize(
    "mode,n_samples,expected_samples",
    [
        ("direct", None, ["1", "2"]),
        ("bootstrap", 3, ["1", "2", "1_r2"]),
        ("vae", 3, ["1", "2", "1_r2"]),
        ("glm", 3, ["1", "2", "1_r2"]),
    ],
)
def test_process_annotation_tables_modes_compatible_with_iss(
    toy_annotation_dir, tmp_path, mode, n_samples, expected_samples
):
    from unittest.mock import patch

    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    for taxid in ("562", "9606"):
        (genome_dir / f"{taxid}.fa").write_text(f">{taxid}\nATCGATCG\n")

    reads = tmp_path / "reads"
    ann_files = sorted(toy_annotation_dir.glob("*.annotation.csv"))
    regen_cfg = {
        "regeneration_mode": mode,
        "N_reads": 40,
        "seed": 0,
        "rescale_abundance": False,
    }
    if n_samples is not None:
        regen_cfg["N"] = n_samples

    direct_tables = regenerate_annotation_tables(
        toy_annotation_dir,
        tmp_path / "direct_tables",
        {"regeneration_mode": "direct"},
    )
    if mode != "direct":
        gen_tables = regenerate_annotation_tables(
            toy_annotation_dir, tmp_path / "gen_tables", regen_cfg
        )
        differed = False
        for name in direct_tables:
            if not _n_matrix(direct_tables[name]).equals(_n_matrix(gen_tables[name])):
                differed = True
            n_cols = [c for c in gen_tables[name].columns if str(c).startswith("N_")]
            assert "taxid" in gen_tables[name].columns
            assert n_cols
        assert differed, f"{mode} tables should differ from direct"

    with patch("samovar.table2iss.subprocess.run", side_effect=_fake_iss) as mocked:
        process_annotation_tables(
            table_paths=[str(p) for p in ann_files],
            genome_dir=str(genome_dir),
            output_dir=str(reads),
            annotation_dir=str(toy_annotation_dir),
            regeneration_config=regen_cfg,
            seed=regen_cfg["seed"],
        )
    iss_cmds = [
        list(c.args[0])
        for c in mocked.call_args_list
        if c.args and isinstance(c.args[0], (list, tuple)) and c.args[0] and Path(str(c.args[0][0])).name == "iss"
    ]
    assert iss_cmds
    for cmd in iss_cmds:
        assert "--seed" in cmd

    for sample in expected_samples:
        for annotator in ("kaiju", "kraken2"):
            assert (reads / f"{sample}_{annotator}_R1.fastq").exists()
            assert (reads / f"{sample}_{annotator}_R2.fastq").exists()

    if mode == "direct":
        sample_tables = _sample_tables_from_abundance_dir(
            reads / ".regenerated_abundance", None
        )
        assert sorted(sample_tables) == sorted(expected_samples)
        direct_from_disk = pd.read_csv(reads / ".regenerated_abundance" / "kaiju.csv")
        assert _n_matrix(direct_tables["kaiju"]).equals(_n_matrix(direct_from_disk))
    else:
        sample_tables = _sample_tables_from_abundance_dir(
            reads / ".regenerated_abundance", None
        )
        assert sorted(sample_tables) == sorted(expected_samples)


def test_process_annotation_tables_samovar_mode_feeds_iss(
    toy_annotation_dir, tmp_path, monkeypatch
):
    from unittest.mock import patch

    script = tmp_path / "annotation_regenerate.R"
    script.write_text("# optional R regenerator\n")
    monkeypatch.setattr("samovar.table2iss.annotation_regenerate_r", lambda: script)

    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    for taxid in ("562", "9606"):
        (genome_dir / f"{taxid}.fa").write_text(f">{taxid}\nATCGATCG\n")

    reads = tmp_path / "reads"
    ann_files = sorted(toy_annotation_dir.glob("*.annotation.csv"))

    def fake_run(cmd, **kwargs):
        if isinstance(cmd, (list, tuple)) and cmd and Path(str(cmd[0])).name == "iss":
            return _fake_iss(cmd, **kwargs)
        output_dir = cmd[cmd.index("--output_dir") + 1]
        os.makedirs(output_dir, exist_ok=True)
        pd.DataFrame(
            {"taxid": [562, 9606], "N_1": [12, 8], "N_2": [3, 17]}
        ).to_csv(Path(output_dir) / "kaiju.csv", index=False)
        pd.DataFrame(
            {"taxid": [562, 9606], "N_1": [1, 19], "N_2": [10, 10]}
        ).to_csv(Path(output_dir) / "kraken2.csv", index=False)

        class Result:
            returncode = 0

        return Result()

    with patch("samovar.table2iss._resolve_r_executable", return_value=("R", None)), \
         patch("samovar.table2iss.require_compatible_samovar_r"), \
         patch("samovar.table2iss.subprocess.run", side_effect=fake_run):
        process_annotation_tables(
            table_paths=[str(p) for p in ann_files],
            genome_dir=str(genome_dir),
            output_dir=str(reads),
            annotation_dir=str(toy_annotation_dir),
            regeneration_config={"regeneration_mode": "samovar", "N": 2},
        )

    for sample in ("1", "2"):
        for annotator in ("kaiju", "kraken2"):
            assert (reads / f"{sample}_{annotator}_R1.fastq").exists()
    sample_tables = _sample_tables_from_abundance_dir(
        reads / ".regenerated_abundance", None
    )
    assert sorted(sample_tables) == ["1", "2"]
    kaiju = pd.read_csv(reads / ".regenerated_abundance" / "kaiju.csv")
    direct = regenerate_annotation_tables(
        toy_annotation_dir,
        tmp_path / "direct_tables",
        {"regeneration_mode": "direct"},
    )["kaiju"]
    assert not _n_matrix(direct).equals(_n_matrix(kaiju))


def test_bootstrap_seed_reproducible_but_not_constant():
    rng = np.random.default_rng(0)
    taxa = [562, 9606, 28901, 1423]
    rows = []
    for sample in ("1", "2", "3"):
        for _ in range(40):
            rows.append(
                {
                    "seq": f"{sample}_{len(rows)}",
                    "sample": sample,
                    "taxID_kaiju_0": int(rng.choice(taxa, p=[0.5, 0.3, 0.15, 0.05])),
                }
            )
    data = pd.DataFrame(rows)
    a = regenerate_bootstrap(data, n_samples=4, seed=11, rescale=False, error_scale=0.2)
    b = regenerate_bootstrap(data, n_samples=4, seed=11, rescale=False, error_scale=0.2)
    c = regenerate_bootstrap(data, n_samples=4, seed=99, rescale=False, error_scale=0.2)
    ma, mb, mc = _n_matrix(a["kaiju"]), _n_matrix(b["kaiju"]), _n_matrix(c["kaiju"])
    assert ma.equals(mb)
    assert not ma.equals(mc)
    profiles = {tuple(ma[col].tolist()) for col in ma.columns}
    assert len(profiles) > 1


@pytest.mark.optional
def test_generative_modes_differ_from_each_other_and_direct(toy_annotation_dir):
    data = read_annotation_dir(toy_annotation_dir)
    tables = {
        "direct": regenerate_preserve(data, rescale=False)["kaiju"],
        "bootstrap": regenerate_bootstrap(data, n_samples=3, seed=5, rescale=False)["kaiju"],
        "vae": regenerate_vae(data, n_samples=3, seed=5, rescale=False)["kaiju"],
        "glm": regenerate_glm_python(data, n_samples=3, seed=5, rescale=False)["kaiju"],
    }
    matrices = {k: _n_matrix(v) for k, v in tables.items()}
    keys = list(matrices)
    for i, a in enumerate(keys):
        for b in keys[i + 1 :]:
            assert not matrices[a].equals(matrices[b]), f"{a} == {b}"


def test_iss_readcounts_match_regenerated_glm_tables(
    toy_annotation_dir, tmp_path
):
    from unittest.mock import patch

    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    for taxid in ("562", "9606"):
        (genome_dir / f"{taxid}.fa").write_text(f">{taxid}\nATCGATCG\n")
    reads = tmp_path / "reads"
    captured = {}

    def fake(cmd, **kwargs):
        if isinstance(cmd, (list, tuple)) and "--readcount_file" in cmd:
            path = Path(cmd[cmd.index("--readcount_file") + 1])
            captured[cmd[cmd.index("--output") + 1]] = path.read_text()
        return _fake_iss(cmd, **kwargs)

    regen_cfg = {"regeneration_mode": "glm", "N": 2, "seed": 8, "rescale_abundance": False}
    with patch("samovar.table2iss.subprocess.run", side_effect=fake):
        process_annotation_tables(
            table_paths=[str(p) for p in sorted(toy_annotation_dir.glob("*.annotation.csv"))],
            genome_dir=str(genome_dir),
            output_dir=str(reads),
            annotation_dir=str(toy_annotation_dir),
            regeneration_config=regen_cfg,
            seed=8,
        )
    glm = pd.read_csv(reads / ".regenerated_abundance" / "kaiju.csv")
    n_cols = [c for c in glm.columns if str(c).startswith("N_")]
    expected_total = int(glm[n_cols].sum().sum())
    kaiju_key = next(k for k in captured if "kaiju" in k)
    iss_total = sum(int(line.split()[-1]) for line in captured[kaiju_key].splitlines() if line.strip())
    # Abundance rows count pairs; ISS's readcount file counts individual reads.
    assert iss_total == expected_total * 2
    assert expected_total > 0


def test_missing_custom_table_regenerator_errors(tmp_path, monkeypatch, toy_annotation_dir):
    from samovar.paths import write_config
    from samovar.table_regenerators import MissingTableRegeneratorError, require_known_regeneration_mode

    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    with pytest.raises(MissingTableRegeneratorError, match="not in the main install config"):
        require_known_regeneration_mode("no_such_boil")
    with pytest.raises(MissingTableRegeneratorError):
        regenerate_annotation_tables(
            toy_annotation_dir,
            tmp_path / "out",
            {"regeneration_mode": "no_such_boil"},
        )


@pytest.mark.parametrize("input_style", ["directory", "dataframe", "annotation"])
def test_custom_python_table_regenerator(tmp_path, monkeypatch, toy_annotation_dir, input_style):
    from samovar.parse_annotators import Annotation
    from samovar.paths import write_config
    from samovar.tools_import import import_tool

    source = toy_annotation_dir / "1.annotation.csv"
    frame = pd.read_csv(source)
    unclassified = pd.DataFrame({
        "seq": ["unclassified_read"], "taxID_kaiju_0": [0],
        "taxID_kraken2_0": [0], "true": [0],
    })
    pd.concat([frame, unclassified], ignore_index=True).to_csv(source, index=False)
    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    script = tmp_path / "myboil.py"
    script.write_text(
        "from samovar.regenerate import regenerate_preserve\n"
        "\n"
        "def regenerate(annotation, metadata, config):\n"
        "    assert metadata is None\n"
        "    assert not annotation.DataFrame.empty\n"
        "    assert len(annotation.true_annotation) == len(annotation.DataFrame)\n"
        "    assert '562' in {str(x) for x in annotation.annotation_list}\n"
        "    assert (annotation.DataFrame['taxID_kaiju'].astype(str) == '0').any()\n"
        "    assert all('0' not in set(t.taxid.astype(str)) for t in annotation.abundance_tables.values())\n"
        "    return regenerate_preserve(annotation.DataFrame)\n"
    )
    import_tool(
        name="myboil",
        tool_type="table",
        exec_path=str(script),
        also_repo_build=False,
    )
    data = read_annotation_dir(toy_annotation_dir)
    wrapped = Annotation.from_long_table(data)
    assert "sample" in wrapped.DataFrame.columns
    tables = regenerate_annotation_tables(
        toy_annotation_dir,
        tmp_path / "out",
        {"regeneration_mode": "myboil"},
        data={"directory": None, "dataframe": data, "annotation": wrapped}[input_style],
    )
    assert "kaiju" in tables
    assert "taxid" in tables["kaiju"].columns
    assert wrapped.abundance_tables is None
    pd.testing.assert_frame_equal(wrapped.DataFrame, data)
    assert set(tables) == {"kaiju", "kraken2"}
    for table in tables.values():
        assert set(table["taxid"].astype(str)) == {"562", "9606"}
        assert sum(table[c].sum() for c in table if c.startswith("N_")) == 5


def test_prepare_rejects_unimported_table_generator(tmp_path, monkeypatch):
    from samovar.config import PipelineConfig
    from samovar.paths import write_config
    from samovar.table_regenerators import MissingTableRegeneratorError

    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    (tmp_path / "reads").mkdir()
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "table_reads_generator": "ghost_boil",
        },
    )()
    with pytest.raises(MissingTableRegeneratorError, match="ghost_boil"):
        PipelineConfig.from_args(args)


@pytest.mark.parametrize(
    "mode,canonical",
    [
        ("direct", "direct"),
        ("preserve", "direct"),
        ("bootstrap", "bootstrap"),
        ("vae", "vae"),
        ("glm", "glm"),
        ("camisim-table", "camisim-table"),
        ("camisim", "camisim-table"),
        ("samovar", "samovar"),
        ("sparsedossa2-fit", "sparsedossa2-fit"),
        ("sparsedossa2-stool", "sparsedossa2-stool"),
        ("sd2", "sparsedossa2-fit"),
        ("concat", "concat"),
        ("concat_weighted", "concat_weighted"),
        ("concat-weighted", "concat_weighted"),
    ],
)
def test_prepare_parses_all_regeneration_modes(tmp_path, mode, canonical):
    from samovar.config import PipelineConfig

    (tmp_path / "reads").mkdir()
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "table_reads_generator": mode,
        },
    )()
    cfg = PipelineConfig.from_args(args)
    assert cfg.regeneration_mode == canonical


def test_prepare_flags_table_reads_generator(tmp_path):
    from samovar.config import PipelineConfig

    (tmp_path / "reads").mkdir()
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "table_reads_generator": "camisim-table",
            "tool_flags": [["table_reads_generator", "--log-mu 0.5 --log-sigma 1"]],
        },
    )()
    cfg = PipelineConfig.from_args(args)
    assert cfg.regeneration_mode == "camisim-table"
    assert "--log-mu 0.5" in (cfg.regeneration_extra_flags or "")
    yaml_path = Path(cfg.generate_configs(str(tmp_path / "out"))["annotation2iss"])
    text = yaml_path.read_text()
    assert "camisim-table" in text
    assert "table_reads_generator_flags" in text


@pytest.mark.optional
def test_camisim_table_toy_io_and_extra_flags(toy_annotation_dir, tmp_path):
    out = tmp_path / "cami"
    tables = regenerate_annotation_tables(
        toy_annotation_dir,
        out,
        {
            "regeneration_mode": "camisim-table",
            "N": 2,
            "N_reads": 100,
            "seed": 3,
            "table_reads_generator_flags": "--log-mu 1 --log-sigma 0.5 --distribution differential",
        },
    )
    assert tables
    for name, table in tables.items():
        assert "taxid" in table.columns
        n_cols = [c for c in table.columns if str(c).startswith("N_")]
        assert len(n_cols) == 2
        assert int(table[n_cols].sum().sum()) > 0
        assert table["taxid"].nunique() >= 1

    capped = regenerate_annotation_tables(
        toy_annotation_dir,
        tmp_path / "cami_cap",
        {
            "regeneration_mode": "camisim-table",
            "N": 2,
            "N_reads": 100,
            "seed": 3,
            "max_genomes": 1,
        },
    )
    for table in capped.values():
        assert len(table) <= 1
        table.to_csv  # written
        assert (out / f"{name}.csv").is_file()
    direct = regenerate_annotation_tables(
        toy_annotation_dir, tmp_path / "direct", {"regeneration_mode": "direct"}
    )
    # CAMISIM redraws abundances; should not clone observed counts.
    assert not _n_matrix(tables["kaiju"]).equals(_n_matrix(direct["kaiju"]))


def test_custom_cli_receives_import_and_prepare_flags(
    tmp_path, monkeypatch, toy_annotation_dir
):
    from samovar.paths import write_config
    from samovar.tools_import import import_tool

    cfg = tmp_path / "config.json"
    monkeypatch.setenv("SAMOVAR_CONFIG", str(cfg))
    write_config({"root": str(tmp_path), "tools": {}}, also_repo_build=False)
    script = tmp_path / "cli_boil.py"
    script.write_text(
        "import argparse\n"
        "import sys\n"
        "from pathlib import Path\n"
        "from samovar.parse_annotators import Annotation\n"
        "from samovar.regenerate import regenerate_preserve\n"
        "\n"
        "def main():\n"
        "    p = argparse.ArgumentParser()\n"
        "    p.add_argument('-i', required=True)\n"
        "    p.add_argument('-o', required=True)\n"
        "    p.add_argument('-m', default=None)\n"
        "    p.add_argument('--seed', default=None)\n"
        "    p.add_argument('--N', default=None)\n"
        "    p.add_argument('--N_reads', default=None)\n"
        "    p.add_argument('--marker', default='')\n"
        "    args, _rest = p.parse_known_args()\n"
        "    out = Path(args.o)\n"
        "    out.mkdir(parents=True, exist_ok=True)\n"
        "    (out / 'argv.txt').write_text(' '.join(sys.argv))\n"
        "    tables = regenerate_preserve(Annotation.from_annotation_dir(args.i).DataFrame)\n"
        "    for name, table in tables.items():\n"
        "        table.to_csv(out / f'{name}.csv', index=False)\n"
        "\n"
        "if __name__ == '__main__':\n"
        "    main()\n"
    )
    import_tool(
        name="cli_boil",
        tool_type="table",
        exec_path=str(script),
        flags="--marker imported",
        also_repo_build=False,
    )
    out = tmp_path / "out"
    regenerate_annotation_tables(
        toy_annotation_dir,
        out,
        {
            "regeneration_mode": "cli_boil",
            "table_reads_generator_flags": "--marker prepare",
        },
    )
    argv = (out / "argv.txt").read_text()
    assert "--marker" in argv
    assert "imported" in argv or "prepare" in argv
    assert list(out.glob("*.csv"))


def test_multiple_table_generators_do_not_select_an_identity_copy(toy_annotation_dir, tmp_path):
    import json

    out = tmp_path / "multi"
    tables = regenerate_annotation_tables(
        toy_annotation_dir,
        out,
        {
            "table_reads_generators": ["direct", "bootstrap", "glm"],
            "table_score": "shannon_ks",
            "N": 2,
            "N_reads": 50,
            "seed": 1,
        },
    )
    assert tables
    selection = json.loads((out / "table_selection.json").read_text())
    assert selection["winner"] != "direct"
    direct_row = next(row for row in selection["candidates"] if row["mode"] == "direct")
    assert direct_row["reason"] == "identity copy is not comparable with itself"
    modes = {row["mode"] for row in selection["candidates"]}
    assert modes >= {"direct", "bootstrap"}
    direct_row = next(r for r in selection["candidates"] if r["mode"] == "direct")
    assert direct_row["ks_statistic"] == 0.0
    for key in ("metric", "metric_name", "pvalue", "n_observed", "n_generated", "rank_value"):
        assert key in direct_row
    plots = out / "table_score_plots"
    assert (plots / "TableScore_quality_scores_mqc.json").is_file()
    assert list(plots.glob("TableScore_*_mqc.json"))
    assert (out / "kaiju.csv").is_file()


def test_prepare_parses_multiple_table_generators(tmp_path):
    from samovar.config import PipelineConfig

    (tmp_path / "reads").mkdir()
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "table_reads_generator": ["direct", "bootstrap", "glm"],
            "table_score": "shannon_ks",
        },
    )()
    cfg = PipelineConfig.from_args(args)
    assert cfg.regeneration_modes == ["direct", "bootstrap", "glm"]
    assert cfg.regeneration_mode == "direct"
    assert cfg.table_score == "shannon_ks"
    text = Path(cfg.generate_configs(str(tmp_path / "out"))["annotation2iss"]).read_text()
    assert "bootstrap" in text
    assert "shannon_ks" in text


def _concat_source_tables():
    from samovar.parse_annotators import Annotation

    kaiju = pd.DataFrame({"taxid": ["1", "2"], "N_s1": [10, 20], "N_s2": [4, 6]})
    kraken = pd.DataFrame({"taxid": ["2", "3"], "N_s1": [5, 7], "N_s2": [1, 2]})
    return Annotation.from_abundance_tables({"kaiju": kaiju, "kraken2": kraken})


def test_concat_equal_reads_union_one_table():
    tables = regenerate_concat(_concat_source_tables(), weighted=False, n_reads=30)
    assert list(tables) == ["concat"]
    frame = tables["concat"]
    assert set(frame["taxid"].astype(str)) == {"1", "2", "3"}
    assert list(frame.columns) == ["taxid", "N_community"]
    assert (frame["N_community"].astype(int) == 10).all()
    assert int(frame["N_community"].sum()) == 30


def test_concat_weighted_averages_relative_abundance_one_community():
    tables = regenerate_concat(_concat_source_tables(), weighted=True, n_reads=120)
    frame = tables["concat_weighted"]
    assert list(frame.columns) == ["taxid", "N_community"]
    frame = frame.set_index(frame["taxid"].astype(str))
    assert int(frame.loc["1", "N_community"]) == 22
    assert int(frame.loc["2", "N_community"]) == 61
    assert int(frame.loc["3", "N_community"]) == 37
    assert int(frame["N_community"].sum()) == 120


def test_concat_regenerator_contract():
    from samovar.table_regenerators import get_table_regenerator

    out = get_table_regenerator("concat").run(
        _concat_source_tables(), None, {"N_reads": 9}
    )
    assert list(out) == ["concat"]
    weighted = get_table_regenerator("concat_weighted").run(
        _concat_source_tables(), None, {}
    )
    assert list(weighted) == ["concat_weighted"]
    assert list(weighted["concat_weighted"].columns) == ["taxid", "N_community"]


def test_prepare_concat_mixed_with_choose_best_warns_and_drops(tmp_path):
    from samovar.config import PipelineConfig

    (tmp_path / "reads").mkdir()
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "table_reads_generator": ["direct", "bootstrap", "concat"],
            "table_score": "shannon_ks",
        },
    )()
    with pytest.warns(UserWarning, match="concat"):
        cfg = PipelineConfig.from_args(args)
    assert cfg.regeneration_modes == ["direct", "bootstrap"]
    assert "concat" not in cfg.regeneration_modes


def test_prepare_all_methods_skips_concat_silently(tmp_path):
    import warnings

    from samovar.config import PipelineConfig
    from samovar.table_regenerators import comparable_builtin_regeneration_modes

    (tmp_path / "reads").mkdir()
    modes = comparable_builtin_regeneration_modes() + ["concat", "concat_weighted"]
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "table_reads_generator": modes,
            "table_score": "shannon_ks",
        },
    )()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        cfg = PipelineConfig.from_args(args)
    assert not any("concat" in str(w.message).lower() for w in caught)
    assert "concat" not in cfg.regeneration_modes
    assert "concat_weighted" not in cfg.regeneration_modes
    assert set(comparable_builtin_regeneration_modes()) <= set(cfg.regeneration_modes)


def test_regenerate_tables_mixed_choose_best_ignores_concat(toy_annotation_dir, tmp_path):
    import json

    out = tmp_path / "multi_concat"
    with pytest.warns(UserWarning, match="concat"):
        tables = regenerate_annotation_tables(
            toy_annotation_dir,
            out,
            {
                "table_reads_generators": ["direct", "concat", "bootstrap"],
                "table_score": "shannon_ks",
                "N": 2,
                "N_reads": 50,
                "seed": 1,
            },
        )
    assert tables
    assert "concat.csv" not in {p.name for p in out.glob("*.csv")}
    selection = json.loads((out / "table_selection.json").read_text())
    modes = {row["mode"] for row in selection["candidates"]}
    assert "concat" not in modes
    assert modes >= {"direct", "bootstrap"}


def test_concat_rejects_extra_communities_and_honors_depth():
    from samovar.table_regenerators import get_table_regenerator

    with pytest.raises(ValueError, match="N=10"):
        get_table_regenerator("concat_weighted").run(
            _concat_source_tables(), None, {"N": 10, "N_reads": 12000}
        )
    kept = get_table_regenerator("concat_weighted").run(
        _concat_source_tables(), None, {"N": 1, "N_reads": 12000}
    )
    assert int(kept["concat_weighted"]["N_community"].sum()) == 12000


def test_prepare_rejects_concat_community_count(tmp_path):
    from samovar.config import PipelineConfig

    (tmp_path / "reads").mkdir()
    args = type(
        "Args",
        (),
        {
            "input_config": None,
            "input_dir": str(tmp_path / "reads"),
            "output_dir": str(tmp_path / "out"),
            "table_reads_generator": ["concat_weighted"],
            "regeneration_n": 10,
        },
    )()
    cfg = PipelineConfig.from_args(args)
    with pytest.raises(ValueError, match="N=10"):
        cfg.generate_configs(str(tmp_path / "out"))


def test_concat_only_keeps_single_table(toy_annotation_dir, tmp_path):
    out = tmp_path / "concat_only"
    tables = regenerate_annotation_tables(
        toy_annotation_dir,
        out,
        {"regeneration_mode": "concat", "N_reads": 40},
    )
    assert list(tables) == ["concat"]
    assert (out / "concat.csv").is_file()
    assert not (out / "kaiju.csv").is_file()


@pytest.mark.parametrize("unsupported", [False, True])
def test_failed_generator_is_recorded_in_table_selection(toy_annotation_dir, tmp_path, monkeypatch, unsupported):
    import json

    import samovar.regenerate as reg

    real = reg._regenerate_one_mode

    def wrapped(annotation_dir, output_dir, cfg, data):
        if cfg.get("table_reads_generator") == "bootstrap":
            from samovar.table_regenerators import UnsupportedTableRegeneratorError

            error = UnsupportedTableRegeneratorError if unsupported else RuntimeError
            raise error("bootstrap boom")
        return real(annotation_dir, output_dir, cfg, data)

    monkeypatch.setattr(reg, "_regenerate_one_mode", wrapped)
    out = tmp_path / "failed_gen"
    with pytest.raises(RuntimeError, match="identity copy"):
        regenerate_annotation_tables(
            toy_annotation_dir,
            out,
            {
                "table_reads_generators": ["direct", "bootstrap"],
                "table_score": "shannon_ks",
                "N": 2,
                "N_reads": 50,
                "seed": 1,
            },
        )
    selection = json.loads((out / "table_selection.json").read_text())
    assert selection["winner"] != "direct"
    if unsupported:
        assert selection["unsupported"] == {"bootstrap": "bootstrap boom"}
        assert "bootstrap" not in selection.get("generate_errors", {})
        assert "bootstrap" not in selection.get("failed", [])
    else:
        assert selection["failed"] == ["bootstrap"]
        assert "bootstrap boom" in selection["generate_errors"]["bootstrap"]





@pytest.mark.parametrize('length', [0, -1, 150.5, True, '100bp', None])
def test_invalid_library_read_length(length):
    from samovar.regenerate import library_templates
    lib = {'library_id': 'short', 'technology': 'illumina', 'layout': 'pe',
           'reads_generator': 'iss', 'read_length': length}
    with pytest.raises(ValueError, match='read_length'):
        library_templates({'regeneration': {'template': {'libraries': [lib]}}})


def _template_manifest(tmp_path, *, conflict=False):
    from samovar.config import write_reads_manifest
    rows = []
    for sample in ('a', 'b'):
        for library, technology, layout, generator, count in (
            ('short', 'illumina', 'pe', 'iss', 3), ('long', 'ont', 'se', 'nanosim', 1)
        ):
            for mate in ('R1', 'R2') if layout == 'pe' else ('',):
                path = tmp_path / f'{sample}_{library}_{mate}.fastq'
                path.write_text(''.join(f'@r{i}\nACGT\n+\nIIII\n' for i in range(count)))
                rows.append({'sample_id': sample, 'library_id': library, 'technology': technology,
                             'layout': layout, 'mate': mate, 'path': str(path), 'pool': 'p_' + sample,
                             'settings': f'reads_generator={generator};model=' + ('miseq' if conflict and sample == 'b' else 'hiseq')})
    return write_reads_manifest(str(tmp_path/'reads_manifest.tsv'), rows)


@pytest.mark.parametrize('mode,lineage', [('direct','direct'), ('concat','global'), ('concat_weighted','global'),
                                         ('bootstrap','synthetic'), ('vae','synthetic'), ('glm','synthetic'),
                                         ('camisim-table','synthetic'), ('samovar','synthetic'), ('custom_table','synthetic')])
def test_mode_aware_library_templates(tmp_path, mode, lineage):
    from samovar.regenerate import library_templates, community_libraries
    cfg = {'initial_reads_manifest': _template_manifest(tmp_path), 'run_dir': str(tmp_path), 'regeneration_mode': mode}
    templates = library_templates(cfg)
    libraries, origin = community_libraries(cfg, templates, 'a' if mode == 'direct' else 'community')
    assert origin['kind'] == lineage
    assert origin['source_samples'] == (['a'] if mode == 'direct' else ['a', 'b'])
    assert origin['source_pools'] == (['p_a'] if mode == 'direct' else ['p_a','p_b'])
    assert {lib['layout'] for lib in libraries} == {'pe','se'}
    assert {lib['reads_generator'] for lib in libraries} == {'iss','nanosim'}
    assert sum(lib['weight'] for lib in libraries) == (4 if mode == 'direct' else 8)
    assert {lib['pool'] for lib in libraries} == ({'p_a'} if mode == 'direct' else {'synthetic_community'})


def test_library_templates_follow_each_annotator_winner(tmp_path):
    from samovar.regenerate import library_templates, community_libraries
    cfg = {'initial_reads_manifest': _template_manifest(tmp_path), 'run_dir': str(tmp_path),
           'regeneration_mode': 'direct', '_selected_regeneration_modes': {'first': 'direct', 'second': 'bootstrap'}}
    templates = library_templates(cfg)
    assert community_libraries(cfg, templates, 'a', 'first')[1]['kind'] == 'direct'
    assert community_libraries(cfg, templates, 'a', 'second')[1]['kind'] == 'synthetic'
    with pytest.raises(ValueError, match='No selected regeneration mode'):
        community_libraries(cfg, templates, 'a', 'missing')


@pytest.mark.parametrize('profile_sample', ['1', '1_full'])
def test_library_template_uses_observed_initial_sample(tmp_path, profile_sample):
    from samovar.config import load_reads_manifest, write_reads_manifest
    from samovar.regenerate import library_templates, community_libraries

    reads = tmp_path / '1_full.fastq'
    reads.write_text('@r1\nACGT\n+\nIIII\n')
    manifest = write_reads_manifest(str(tmp_path / 'reads_manifest.tsv'), [{
        'sample_id': '1', 'library_id': 'illumina', 'technology': 'illumina',
        'layout': 'se', 'mate': '', 'path': str(reads),
    }])
    observed = tmp_path / 'initial_abundance'
    observed.mkdir()
    pd.DataFrame({'taxid': [562], 'N_' + profile_sample: [1]}).to_csv(observed / 'tool.csv', index=False)
    cfg = {'initial_reads_manifest': manifest, 'observed_abundance_dir': str(observed),
           'regeneration_mode': 'direct'}
    templates = library_templates(cfg)
    assert set(templates) == {profile_sample}
    libraries, lineage = community_libraries(cfg, templates, profile_sample)
    assert lineage['source_samples'] == [profile_sample]
    assert libraries[0]['weight'] == 1
    rows = load_reads_manifest(manifest)
    rows[0]['technology'] = 'hybrid'
    write_reads_manifest(manifest, rows)
    with pytest.raises(ValueError, match='Legacy mixed hybrid'):
        library_templates(cfg)
    cfg['regeneration'] = {'template': {'libraries': [{
        'library_id': 'short', 'technology': 'illumina', 'layout': 'se', 'reads_generator': 'iss'}]}}
    assert library_templates(cfg)['__explicit__'][0]['technology'] == 'illumina'
    cfg['regeneration']['template']['libraries'][0].update(technology='hybrid', reads_generator='hybrid')
    with pytest.raises(ValueError, match='not hybrid'):
        library_templates(cfg)


def test_incompatible_templates_need_explicit_selection(tmp_path):
    from samovar.regenerate import library_templates, community_libraries
    cfg = {'initial_reads_manifest': _template_manifest(tmp_path, conflict=True), 'run_dir': str(tmp_path), 'regeneration_mode': 'concat'}
    templates = library_templates(cfg)
    with pytest.raises(ValueError, match='incompatible initial library templates'):
        community_libraries(cfg, templates, 'community')
    cfg['regeneration'] = {'template': 'a', 'library_weights': {'short': .2, 'long': .8}}
    libraries, origin = community_libraries(cfg, library_templates(cfg), 'community')
    assert all(lib['model'] == 'hiseq' for lib in libraries)
    assert {lib['library_id']: lib['weight'] for lib in libraries} == {'short': .2,'long': .8}
    assert origin['source_samples'] == ['a','b']  # Template choice does not invent a biological parent.


def test_regeneration_resume_rejects_changed_plan_and_reference(tmp_path):
    import gzip
    import json
    import os
    from types import SimpleNamespace
    from samovar.regenerate import validate_regeneration_resume
    from samovar.genome_index import _file_sha256

    reference = tmp_path / '562.fna'
    reference.write_text('>ref\nACGT\n')
    config = SimpleNamespace(output_dir=str(tmp_path), regeneration=None,
                             regeneration_n_reads=100, regeneration_seed=42,
                             regeneration_mode='direct')
    validate_regeneration_resume(config)  # First prepare has no published plan.
    folder = tmp_path / 'regenerated'
    folder.mkdir()
    stat = reference.stat()
    plan = {'configuration': {'regeneration': {}, 'N_reads': 100, 'seed': 42, 'mode': 'direct'},
            'references': {'562': {'path': str(reference), 'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns,
                                   'fasta_sha256': _file_sha256(reference, decompress=True)}}}
    (folder / '.regeneration.json').write_text(json.dumps(plan))
    validate_regeneration_resume(config)
    selection_dir = folder / '.regenerated_abundance'
    selection_dir.mkdir()
    selection = selection_dir / 'table_selection.json'
    selection.write_text(json.dumps({'winner_by_annotator': {'kaiju': 'bootstrap'}}))
    plan['configuration']['selected_modes'] = {'kaiju': 'bootstrap'}
    (folder / '.regeneration.json').write_text(json.dumps(plan))
    validate_regeneration_resume(config)
    selection.write_text(json.dumps({'winner_by_annotator': {'kaiju': 'glm'}}))
    with pytest.raises(ValueError, match='configuration changed'):
        validate_regeneration_resume(config)
    selection.write_text(json.dumps({'winner_by_annotator': {'kaiju': 'bootstrap'}}))
    os.utime(reference, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1000000))
    validate_regeneration_resume(config)  # Republishing identical FASTA is safe.
    Path(str(reference) + '.gz').write_bytes(gzip.compress(reference.read_bytes(), mtime=1))
    reference.unlink()
    validate_regeneration_resume(config)  # Catalog harvesting can compress the original path.
    for field, value in [('regeneration_n_reads', 200), ('regeneration_seed', 7),
                         ('regeneration_mode', 'concat'), ('regeneration', {'template': 'a'})]:
        old = getattr(config, field)
        setattr(config, field, value)
        with pytest.raises(ValueError, match='configuration changed'):
            validate_regeneration_resume(config)
        setattr(config, field, old)
    reference.write_text('>ref\nACGTACGT\n')
    with pytest.raises(ValueError, match='reference changed'):
        validate_regeneration_resume(config)


def test_cat_bootstrap_draws_fragments_before_counting(tmp_path):
    frame = pd.DataFrame({
        "sample": ["A"] * 4 + ["B"] * 4,
        "seq": list("abcd") * 2,
        "taxID_a": [1, 2, 3, 4, 5, 6, 7, 8],
        "taxID_b": [10, 20, 30, 40, 50, 60, 70, 80],
        "true": [99] * 8,
    }, index=range(200, 208))
    before = frame.copy()

    def draw(data, seed, name):
        return regenerate_annotation_tables(
            tmp_path, tmp_path / name, {"regeneration_mode": "cat-bootstrap", "seed": seed, "N": 3},
            data=data,
        )

    result = draw(frame, 42, "first")
    assert set(result) == {"a", "b"}
    a = result["a"].set_index("taxid")
    b = result["b"].set_index("taxid")
    b.index = b.index.astype(int) // 10
    a.index = a.index.astype(int)
    pd.testing.assert_frame_equal(a, b)
    assert a.sum().to_dict() == {"N_A": 4, "N_B": 4, "N_A_r2": 4}
    assert a["N_A"].max() > 1
    assert a.loc[a.index > 4, ["N_A", "N_A_r2"]].sum().sum() == 0
    assert a.loc[a.index <= 4, "N_B"].sum() == 0
    repeat = draw(frame.assign(true=100), 42, "again")
    pd.testing.assert_frame_equal(result["a"], repeat["a"])
    assert not draw(frame, 99, "different")["a"].equals(result["a"])
    pd.testing.assert_frame_equal(frame, before)


def test_cat_bootstrap_stage_uses_initial_annotations(tmp_path, toy_annotation_dir):
    from samovar.regenerate import stage_regenerate_tables
    from samovar.table_regenerators import UnsupportedTableRegeneratorError

    toy_annotation_dir.rename(tmp_path / "initial_annotations")
    cfg = {"table_reads_generator": "cat-bootstrap", "seed": 42}
    actual = stage_regenerate_tables(tmp_path, cfg)
    expected = regenerate_annotation_tables(tmp_path / "initial_annotations", tmp_path / "check", cfg)
    assert set(actual) == set(expected) == {"kaiju", "kraken2"}
    for tool in actual:
        pd.testing.assert_frame_equal(actual[tool], expected[tool])
    with pytest.raises(UnsupportedTableRegeneratorError, match="per-fragment"):
        regenerate_annotation_tables(tmp_path / "initial_abundance", tmp_path / "unsupported", cfg)


def test_cat_bootstrap_replicate_uses_only_parent_libraries(tmp_path):
    from samovar.regenerate import library_templates, community_libraries
    cfg = {"initial_reads_manifest": _template_manifest(tmp_path, conflict=True),
           "run_dir": str(tmp_path), "regeneration_mode": "cat-bootstrap"}
    templates = library_templates(cfg)
    libraries, origin = community_libraries(cfg, templates, "a_r2")
    assert origin["source_samples"] == ["a"]
    assert origin["kind"] == "synthetic"
    assert all(item["pool"] == "synthetic_a_r2" for item in libraries)
    assert [item["weight"] for item in libraries] == [item["weight"] for item in templates["a"]]


def test_cat_bootstrap_multi_mode_keeps_direct_counts(tmp_path, toy_annotation_dir):
    from samovar.regenerate import stage_regenerate_tables

    toy_annotation_dir.rename(tmp_path / "initial_annotations")
    cfg = {"table_reads_generators": ["direct", "cat-bootstrap"], "seed": 42}
    stage_regenerate_tables(tmp_path, cfg)
    candidates = tmp_path / "regenerated" / ".regenerated_abundance" / ".table_candidates"
    direct = pd.read_csv(candidates / "direct" / "kaiju.csv")
    draw = pd.read_csv(candidates / "cat-bootstrap" / "kaiju.csv")
    assert direct.set_index("taxid").loc[562, "N_1"] == 2
    for table in (direct, draw):
        assert table[["N_1", "N_2"]].sum().tolist() == [3, 2]


def test_cat_bootstrap_rejects_replicate_name_collision(tmp_path):
    frame = pd.DataFrame({"sample": ["a", "a_r2"], "seq": ["x", "y"], "taxID_a": [1, 2]})
    with pytest.raises(ValueError, match="duplicate sample"):
        regenerate_annotation_tables(tmp_path, tmp_path / "out",
                                     {"regeneration_mode": "cat-bootstrap", "N": 3}, data=frame)


def test_cat_bootstrap_uses_complete_cat_after_partial_cleanup(tmp_path):
    from samovar.regenerate import stage_regenerate_tables
    initial = tmp_path / "initial_annotations"
    initial.mkdir()
    frame = pd.DataFrame({"sample": ["01", "02"], "seq": ["x", "y"], "taxID_a": [0, 2]})
    frame.to_csv(initial / "combined_annotation_table.csv", index=False)
    frame.iloc[:1].to_csv(initial / "01.annotation.csv", index=False)
    actual = stage_regenerate_tables(tmp_path, {"regeneration_mode": "cat-bootstrap"})
    observed = pd.read_csv(tmp_path / "initial_abundance" / "a.csv")
    for table in (observed, actual["a"]):
        assert table[["N_01", "N_02"]].sum().tolist() == [0, 1]


def test_cat_bootstrap_reserves_even_filtered_manifest_samples(tmp_path):
    from samovar.config import load_reads_manifest, write_reads_manifest
    path = _template_manifest(tmp_path)
    rows = load_reads_manifest(path)
    for row in rows:
        if row["sample_id"] == "b":
            row["sample_id"] = "a_r2"
    write_reads_manifest(path, rows)
    cfg = {"regeneration_mode": "cat-bootstrap", "N": 2, "initial_reads_manifest": path}
    frame = pd.DataFrame({"sample": ["a"], "seq": ["r"], "taxID_a": [1]})
    with pytest.raises(ValueError, match="conflicts with an initial"):
        regenerate_annotation_tables(tmp_path, tmp_path / "out", cfg, data=frame)


def test_cat_bootstrap_requires_one_row_per_fragment_within_library(tmp_path):
    frame = pd.DataFrame({"sample": ["a", "a"], "seq": ["@r/1", "r/2"], "taxID_a": [1, 2]})
    cfg = {"regeneration_mode": "cat-bootstrap"}
    with pytest.raises(ValueError, match="one row per fragment"):
        regenerate_annotation_tables(tmp_path, tmp_path / "out", cfg, data=frame)
    frame["library_id"] = ["L1", "L2"]
    result = regenerate_annotation_tables(tmp_path, tmp_path / "valid", cfg, data=frame)
    assert result["a"]["N_a"].sum() == 2


def test_cat_bootstrap_does_not_publish_stale_counts(tmp_path):
    out = tmp_path / "out"
    frame = pd.DataFrame({"sample": ["A", "A"], "seq": ["a", "b"], "taxID_a": [562, 562]})
    cfg = {"regeneration_mode": "cat-bootstrap", "seed": 2}
    regenerate_annotation_tables(tmp_path, out, cfg, data=frame)
    before = (out / "a.csv").read_bytes()
    with pytest.raises(ValueError, match="no classified"):
        regenerate_annotation_tables(tmp_path, out, cfg, data=frame.assign(taxID_a=0))
    with pytest.raises(ValueError, match="stale tables"):
        regenerate_annotation_tables(tmp_path, out, cfg, data=frame.rename(columns={"taxID_a": "taxID_b"}))
    assert (out / "a.csv").read_bytes() == before
    assert not (out / "b.csv").exists()


@pytest.mark.parametrize("source", ["aggregate", "profile", "header-only"])
def test_cat_bootstrap_unsupported_input_keeps_direct_candidate(tmp_path, source):
    import json
    from samovar.abundance import materialize_observed_abundance, regenerated_abundance_dir
    from samovar.regenerate import stage_regenerate_tables

    observed = tmp_path / "initial_abundance"
    observed.mkdir()
    pd.DataFrame({"taxid": [562], "N_A": [7]}).to_csv(observed / "a.csv", index=False)
    if source == "header-only":
        initial = tmp_path / "initial_annotations"
        initial.mkdir()
        (initial / "combined_annotation_table.csv").write_text("seq,sample,taxID_a\n")
        (initial / "A.annotation.csv").write_text("seq,sample,taxID_a\nr,A,1\n")
    if source == "profile":
        profiles = tmp_path / "initial_profiles"
        profiles.mkdir()
        (profiles / ".profiles.json").write_text('{"version": 1, "profiles": []}')
    materialize_observed_abundance(tmp_path, from_cat=True)
    with pytest.warns(UserWarning, match="cat-bootstrap.*unsupported"):
        result = stage_regenerate_tables(tmp_path, {"table_reads_generators": ["cat-bootstrap", "direct"]})
    assert result["a"]["N_A"].tolist() == [7]
    selection = regenerated_abundance_dir(tmp_path) / ".table_candidates" / "table_selection.json"
    report = json.loads(selection.read_text())
    assert report["winner"] == "direct"
    assert "cat-bootstrap" in report["unsupported"]
