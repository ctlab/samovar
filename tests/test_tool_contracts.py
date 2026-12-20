"""In→out contracts for each ``samovar tools import`` type.

Default run uses the built-in baseline for each group. Pass ``--tool PATH --tool-type GROUP``
(or env SAMOVAR_CONTRACT_TOOL / SAMOVAR_CONTRACT_TYPE) to check a custom dest.
"""

from __future__ import annotations

import os
import stat
from pathlib import Path

import pandas as pd
import pytest

from samovar.abundance import n_sample_columns, normalize_abundance_table
from samovar.main_config import normalize_tool_group
from samovar.tool_contracts import DEFAULT_TOOLS, _contract_repo_root, default_tool_path, load_python_module


def _wanted_type(request) -> str:
    raw = request.config.getoption("--tool-type") or ""
    if not raw:
        import os

        raw = os.environ.get("SAMOVAR_CONTRACT_TYPE") or ""
    return normalize_tool_group(raw) if str(raw).strip() else ""


def _tool_path(request, group: str) -> Path:
    raw = request.config.getoption("--tool")
    if not raw:
        import os

        raw = os.environ.get("SAMOVAR_CONTRACT_TOOL")
    if raw:
        return Path(raw).expanduser().resolve()
    try:
        return default_tool_path(group)
    except KeyError:
        rel = DEFAULT_TOOLS[group]
        return (_contract_repo_root() / rel).resolve()


def _skip_if_other_type(request, group: str) -> None:
    wanted = _wanted_type(request)
    if wanted and wanted != group:
        pytest.skip(f"contract type {wanted} != {group}")


def _tiny_abundance():
    return pd.DataFrame(
        {
            "taxid": ["562", "2886930", "9606"],
            "N_1": [10, 4, 2],
            "N_2": [8, 3, 1],
        }
    )


@pytest.fixture
def tiny_fastq(tmp_path):
    r1 = tmp_path / "s_R1.fastq"
    r2 = tmp_path / "s_R2.fastq"
    rec = "@r0\nACGT\n+\nIIII\n"
    r1.write_text(rec)
    r2.write_text(rec)
    return r1, r2


def _annotator_db(request) -> Path | None:
    """Real classifier database. An empty pytest tmp dir is not a database."""
    import os

    raw = request.config.getoption("--db-path") or ""
    if not str(raw).strip():
        raw = os.environ.get("SAMOVAR_CONTRACT_DB") or ""
    text = str(raw).strip()
    if not text:
        return None
    return Path(text).expanduser()


def test_python_plugin_loader_supports_dataclasses(tmp_path):
    from samovar.tool_contracts import load_python_module
    plugin = tmp_path / "plugin.py"
    plugin.write_text(
        "from __future__ import annotations\n"
        "from dataclasses import dataclass\n"
        "@dataclass\n"
        "class Result:\n"
        "    value: int\n"
        "def run(): return Result(7)\n"
    )
    module = load_python_module(plugin, "dataclass_probe")
    result = module.run()
    assert result.value == 7
    assert type(result).__module__ in __import__("sys").modules

    from samovar.reprofilers import _try_python_callable as load_reprofiler
    from samovar.table_regenerators import _try_python_callable as load_regenerator
    plugin.write_text(
        "from __future__ import annotations\n"
        "from dataclasses import dataclass\n"
        "@dataclass\n"
        "class Result:\n"
        "    value: int\n"
        "def reprofile(*args): return Result(7)\n"
        "def regenerate(*args): return {\"value\": Result(7)}\n"
    )
    repro = load_reprofiler(plugin, "dataclass_probe")
    regen = load_regenerator(plugin, "dataclass_probe")
    assert repro() .value == 7
    assert regen()["value"].value == 7

def test_annotator_contract(request, tmp_path, tiny_fastq):
    _skip_if_other_type(request, "annotator")
    path = _tool_path(request, "annotator")
    assert path.is_file(), f"annotator dest not found: {path}"
    r1, r2 = tiny_fastq
    import shlex
    flags = shlex.split(os.environ.get("SAMOVAR_CONTRACT_FLAGS", ""))
    out = tmp_path / "clf.out"
    if path.suffix.lower() == ".py":
        module = load_python_module(path, "contract_annotator")
        if path.name == "kmer_cluster.py":
            model = tmp_path / "cluster.joblib"
            module.train([(str(r1), str(r2))], model, k=2, max_clusters=2)
            db_argument = model
        else:
            db_argument = _annotator_db(request) or tmp_path
        main = getattr(module, "main", None)
        assert callable(main), f"{path} must define main(argv) for the annotator CLI contract"
        rc = main(["-i", str(r1), "-I", str(r2), "-d", str(db_argument), "-o", str(out), "-t", "1", *flags])
        assert rc in (None, 0)
        parse = getattr(module, "parse_output", None)
        if callable(parse):
            frame = parse(str(out))
        else:
            from samovar.parse_annotators import read_custom_raw
            frame = read_custom_raw(str(out))
    else:
        if not os.access(path, os.X_OK):
            pytest.fail(f"{path} must be executable; SAMOVAR will not change user file permissions")
        import subprocess
        db = _annotator_db(request)
        if db is None:
            pytest.skip("contract needs a DB (pass --db-path or SAMOVAR_CONTRACT_DB)")
        if path.name.lower() in {"kaiju", "kraken2"}:
            from samovar.annotators_wrapper import KaijuAnnotator, Kraken2Annotator
            for mate in (r1, r2):
                mate.write_text("@r0\n" + "ACGT" * 25 + "\n+\n" + "I" * 100 + "\n")
            kaiju = path.name.lower() == "kaiju"
            cls = KaijuAnnotator if kaiju else Kraken2Annotator
            native = cls(dict(run_name="clf", type=path.name.lower(), cmd=str(path), db_path=str(db),
                              threads=1, extra=shlex.join(flags)), {})
            outputs = [str(out)] if kaiju else [str(out) + ".report", str(out)]
            cmd = native.get_snakemake_shell_cmd(str(r1), str(r2), outputs)
            subprocess.run(["bash", "-e", "-c", cmd], check=True)
            frame = native.parse_output(str(out))
        else:
            if path.name.lower() == "kmcp":
                from samovar.annotators_wrapper import KMCPAnnotator
                native = KMCPAnnotator(dict(run_name="clf", type="kmcp", cmd=str(path), db_path=str(db), threads=1, extra=shlex.join(flags)), {})
                subprocess.run(["bash", "-e", "-c", native.get_snakemake_shell_cmd(str(r1), str(r2), [str(out)])], check=True)
            elif path.name.lower() == "centrifuge":
                from samovar.annotators_wrapper import CustomAnnotator
                for mate in (r1, r2):
                    mate.write_text("@r0\n" + "ACGT" * 25 + "\n+\n" + "I" * 100 + "\n")
                native = CustomAnnotator(dict(run_name="clf", type="centrifuge", cmd=str(path),
                                               db_path=str(db), threads=1, extra=shlex.join(flags)), {}, "centrifuge")
                subprocess.run(["bash", "-e", "-c", native.get_snakemake_shell_cmd(str(r1), str(r2), [str(out)])], check=True)
            else:
                mates = ["-I", str(r2)]
                if path.name.lower() == "kraken_bracken.sh":
                    lengths = [x.name[8:-len("mers.kmer_distrib")] for x in Path(db).glob("database*mers.kmer_distrib")]
                    length = min(int(n) for n in lengths if n.isdigit() and int(n) > 0)
                    r1.write_text("@r0\n" + "A" * length + "\n+\n" + "I" * length + "\n")
                    mates = []
                subprocess.check_call([str(path), "-i", str(r1), *mates, "-d", str(db), "-o", str(out), "-t", "1", *flags])
            from samovar.annotators_wrapper import CustomAnnotator
            inst = CustomAnnotator({"run_name": "clf", "type": "clf", "cmd": str(path), "db_path": str(db), "threads": 1}, {}, "clf")
            frame = inst.parse_output(str(out))
    assert "seq" in frame.columns
    from samovar.annotation_columns import confidence_columns
    import numpy as np

    for column in confidence_columns(frame.columns):
        present = frame[column].dropna()
        assert np.isfinite(pd.to_numeric(present, errors="coerce")).all(), f"Invalid native score in {column}"
    cols_l = {c.lower() for c in frame.columns}
    has_tax = "taxid" in cols_l or any(str(c).lower().startswith("taxid") for c in frame.columns)
    has_feat = any(str(c).lower().startswith("feat") or str(c) not in {"seq", "taxID", "taxid"}
                   for c in frame.columns if str(c).lower() not in {"seq", "taxid"})
    assert has_tax or has_feat, f"annotator/feature contract needs taxID and/or features: {list(frame.columns)}"
    assert not frame.empty


def test_profiler_contract(request, tmp_path, tiny_fastq):
    _skip_if_other_type(request, "profiler")
    from samovar.profiles import load_profile
    from samovar.annotators_wrapper import ProfileAnnotator
    import subprocess
    path = _tool_path(request, "profiler")
    r1, r2 = tiny_fastq
    out = tmp_path / "sample_contract.profile.csv"
    db = _annotator_db(request)
    native_type = "custom_profiler"
    if path.name.lower().startswith(("metaphlan", "sylph", "bracken", "motus", "run_phanta")):
        if db is None:
            pytest.skip("Native profiler contract needs a real --db-path")
        # Native MetaPhlAn rejects libraries containing only <70 bp reads.
        # A valid-length unmapped library still must yield a typed empty profile.
        for mate in (r1, r2):
            Path(mate).write_text("@contract\n" + "ACGT" * 25 + "\n+\n" + "I" * 100 + "\n")
        native_type = 'phanta' if path.name.lower().startswith('run_phanta') else next(
            name for name in ("sylph", "bracken", "metaphlan", "motus") if path.name.lower().startswith(name))
    tool = ProfileAnnotator(dict(run_name="contract", type=native_type, cmd=str(path),
                                 db_path=str(db or tmp_path), threads=1), {})
    command = tool.get_snakemake_shell_cmd(str(r1), str(r2), [str(out), str(out) + ".profile.json"])
    subprocess.run(["bash", "-e", "-c", command], check=True)
    assert Path(str(out) + ".profile.json").is_file()
    table, meta = load_profile(out)
    assert "seq" not in table and n_sample_columns(table)
    assert meta["kind"] in {"abundance", "presence"}
    from samovar.parse_annotators import Annotation
    from samovar.profiles import report_profiles, read_profiles
    report = tmp_path / "report_profiles"
    inventory = report_profiles(Annotation.from_abundance_tables({"contract": table}, {"contract": meta}),
                                report, "initial")
    saved, infos = read_profiles(report)
    pd.testing.assert_frame_equal(saved["contract"], table, check_dtype=False)
    assert infos["contract"]["stage"] == "initial"
    assert len(inventory) == len(n_sample_columns(table))


def test_table_regenerator_contract(request, tmp_path):
    _skip_if_other_type(request, "table_reads_generator")
    path = _tool_path(request, "table_reads_generator")
    assert path.suffix.lower() == ".py", "table regenerator contract expects a Python regenerate()"
    module = load_python_module(path, "contract_table")
    fn = getattr(module, "regenerate", None)
    assert callable(fn), f"{path} must define regenerate(data, metadata, config)"
    tables = fn(
        _tiny_abundance(),
        None,
        {"output_dir": str(tmp_path), "seed": 1, "max_genomes": float("inf")},
    )
    assert isinstance(tables, dict) and tables
    table = next(iter(tables.values()))
    assert "taxid" in table.columns
    assert n_sample_columns(normalize_abundance_table(table))
    capped = fn(
        _tiny_abundance(),
        None,
        {"output_dir": str(tmp_path), "seed": 1, "max_genomes": 1},
    )
    capped_table = next(iter(capped.values()))
    assert len(capped_table) <= 1


def test_table_scoring_contract(request):
    _skip_if_other_type(request, "table_scoring")
    path = _tool_path(request, "table_scoring")
    module = load_python_module(path, "contract_table_score")
    obs = _tiny_abundance()
    gen = _tiny_abundance().copy()
    gen["N_1"] = gen["N_1"] + 1
    score_ann = getattr(module, "score_annotator", None)
    score_one = getattr(module, "score_table", None)
    assert callable(score_ann) or callable(score_one), (
        f"{path} needs score_annotator(...) or score_table(observed, generated, config)"
    )
    if callable(score_ann):
        block = score_ann(
            obs,
            {"bootstrap": {"table": gen}},
            "table",
            ["bootstrap"],
            {},
        )
    else:
        block = score_one(obs, gen, {})
    assert isinstance(block, dict)
    if "rank_value" not in block and "candidates" in block:
        cands = block["candidates"]
        assert cands
        assert "rank_value" in cands[0] or "ks_statistic" in cands[0]
    else:
        assert "rank_value" in block or "ks_statistic" in block


def test_concordance_contract(request):
    _skip_if_other_type(request, "concordance")
    path = _tool_path(request, "concordance")
    module = load_python_module(path, "contract_concordance")
    fn = getattr(module, "score", None)
    assert callable(fn), f"{path} must define score(left, right, config)"
    ids = ["a", "b", "c"]
    values = [[0.0, 0.2, 0.4], [0.2, 0.0, 0.6], [0.4, 0.6, 0.0]]
    left = pd.DataFrame(values, index=ids, columns=ids)
    block = fn(left, left, {"permutations": 19, "seed": 1, "metric": "bray_curtis", "taxonomy": "ncbi",
                            "rank": "species", "basis": "reads", "normalization": "all", "stage": "initial",
                            "profile_a": {"identity": "left"}, "profile_b": {"identity": "right"}})
    assert isinstance(block, dict)
    assert {"method", "version", "statistic", "pvalue", "n_samples", "seed", "permutations", "status", "reason"} <= set(block)
    assert block.get("status") in {None, ""}
    import math
    assert math.isfinite(block["statistic"])
    assert block["n_samples"] == len(ids)
    assert block["pvalue"] is None or 0 <= block["pvalue"] <= 1


def test_sample_scoring_contract(request):
    _skip_if_other_type(request, "sample_scoring")
    path = _tool_path(request, "sample_scoring")
    module = load_python_module(path, "contract_sample_score")
    fn = getattr(module, "score_samples", None)
    assert callable(fn), f"{path} must define score_samples(generated, reference, config)"
    gen = _tiny_abundance().copy()
    ref = _tiny_abundance()
    payload = fn(gen, ref, {})
    if isinstance(payload, dict):
        assert payload, f"{path} score_samples() returned an empty dict"
        qualities = list(payload.values())
        if qualities and isinstance(qualities[0], dict) and "quality" in qualities[0]:
            qualities = [row["quality"] for row in qualities]
        elif "quality" in payload:
            qualities = list(payload["quality"]) if not isinstance(payload["quality"], (int, float)) else [payload["quality"]]
    else:
        assert hasattr(payload, "columns"), f"{path} score_samples() must return a DataFrame or dict"
        assert "quality" in payload.columns
        qualities = list(payload["quality"])
    assert qualities, f"{path} must return at least one quality score"
    for value in qualities:
        assert value == value, "quality must be numeric (NaN allowed only for invalid samples)"


def test_sample_filtering_contract(request):
    _skip_if_other_type(request, "sample_filtering")
    path = _tool_path(request, "sample_filtering")
    module = load_python_module(path, "contract_sample_filter")
    fn = getattr(module, "filter_samples", None)
    assert callable(fn), f"{path} must define filter_samples(table, scores, config)"
    table = _tiny_abundance()
    scores = pd.DataFrame({"sample": ["1", "2"], "quality": [0.9, 0.1]})
    out = fn(table, scores, {"n": 2})
    if isinstance(out, dict):
        out = out.get("table")
    assert isinstance(out, pd.DataFrame)
    assert "taxid" in out.columns
    kept = n_sample_columns(out)
    assert kept, f"{path} must keep at least one sample column"


def test_scoring_contract(request, tmp_path):
    _skip_if_other_type(request, "scoring")
    path = _tool_path(request, "scoring")
    module = load_python_module(path, "contract_scoring")
    fn = getattr(module, "score", None)
    assert callable(fn), f"{path} must define score(inputs, dest, config)"
    ann = tmp_path / "initial_annotations"
    ann.mkdir()
    (ann / "s.annotation.csv").write_text("seq,taxID_k_0\na,562\n")
    dest = tmp_path / "scores"
    fn([ann], dest, {"stage": "viz_initial"})
    written = [p for p in dest.rglob("*") if p.is_file()] if dest.exists() else []
    assert dest.exists() and written, f"{path} score() must write files under dest"


def test_reads_generator_contract(request, tmp_path):
    _skip_if_other_type(request, "reads_generator")
    path = _tool_path(request, "reads_generator")
    module = load_python_module(path, "contract_reads")
    fn = getattr(module, "generate", None)
    assert callable(fn), f"{path} must define generate(spec, metadata, config)"
    out = tmp_path / "reads"
    paths = fn(
        {
            "output_dir": str(out),
            "abundance_table": str(tmp_path / "t.csv"),
            "genome_dir": str(tmp_path),
            "n_samples": 1,
            "total_reads": 10,
        },
        None,
        {"max_genomes": float("inf")},
    )
    assert isinstance(paths, (list, tuple)) and paths
    assert any(str(p).endswith(".fastq") or str(p).endswith(".fastq.gz") for p in paths)
    assert Path(paths[0]).is_file()


def test_metagenome_generator_contract(request, tmp_path):
    _skip_if_other_type(request, "metagenome_generator")
    path = _tool_path(request, "metagenome_generator")
    module = load_python_module(path, "contract_meta")
    fn = getattr(module, "generate", None)
    assert callable(fn), f"{path} must define generate(spec, metadata, config) like --type reads"
    out = tmp_path / "meta"
    paths = fn(
        {"output_dir": str(out), "n_samples": 1, "total_reads": 10},
        None,
        {"max_genomes": float("inf")},
    )
    assert isinstance(paths, (list, tuple)) and paths
    assert Path(paths[0]).is_file()


def test_reprofiler_contract(request, tmp_path):
    _skip_if_other_type(request, "reprofiler")
    path = _tool_path(request, "reprofiler")
    module = load_python_module(path, "contract_ml")
    fn = getattr(module, "reprofile", None)
    assert callable(fn), f"{path} must define reprofile(regenerated, ground_truth, initial, config)"
    regenerated = pd.DataFrame(
        {
            "seq": [f"r{i}" for i in range(12)],
            "taxid_dummy": [9606, 9606, 562, 562, 9606, 562, 9606, 562, 9606, 562, 9606, 562],
            "length": [50] * 12,
            "true": [9606, 9606, 562, 562, 9606, 562, 9606, 562, 9606, 562, 9606, 562],
        }
    )
    initial = {
        "sample.annotation": pd.DataFrame(
            {"seq": ["a", "b", "c"], "taxid_dummy": [9606, 562, 0], "length": [50, 50, 50]}
        )
    }
    ground = {"dummy": pd.DataFrame({"taxid": [9606, 562], "N_1": [10, 8]})}
    raw = fn(regenerated, ground, initial, {"output_dir": str(tmp_path / "ml"), "seed": 0})
    tables = getattr(raw, "tables", None)
    if tables is None and isinstance(raw, dict):
        tables = raw.get("tables") or raw
    assert tables
    first = next(iter(tables.values())) if isinstance(tables, dict) else tables
    assert isinstance(first, pd.DataFrame)
    assert not first.empty


def test_annotation_converter_contract(request, tmp_path):
    _skip_if_other_type(request, "annotation_converter")
    path = _tool_path(request, "annotation_converter")
    module = load_python_module(path, "contract_annconv")
    dump = getattr(module, "dump", None)
    convert = getattr(module, "convert", None)
    assert callable(dump) or callable(convert), (
        f"{path} must define dump(annotation, dest, config) or convert(src, dest, config)"
    )
    from samovar.parse_annotators import Annotation

    ann = Annotation.from_long_table(
        pd.DataFrame(
            {
                "seq": ["a", "b", "c"],
                "taxID_kaiju_0": ["562", "562", "9606"],
                "sample": ["1", "1", "1"],
            }
        )
    )
    dest = tmp_path / "converted"
    if callable(dump):
        written = dump(ann, dest, {"from": "annotation", "to": "abundance"})
    else:
        written = convert(ann, dest, {"from": "annotation", "to": "abundance"})
    written = Path(written) if written else dest
    assert Path(written).exists() or dest.exists()
    load = getattr(module, "load", None)
    if callable(load):
        roundtrip = load(written if Path(written).exists() else dest, {})
        assert roundtrip is not None


def test_export_contract(request, tmp_path):
    _skip_if_other_type(request, "export")
    path = _tool_path(request, "export")
    module = load_python_module(path, "contract_export")
    fn = getattr(module, "export", None)
    assert callable(fn), f"{path} must define export(annotation, dest, config)"
    from samovar.parse_annotators import Annotation

    observed = Annotation.from_long_table(
        pd.DataFrame(
            {
                "seq": ["a", "b", "c", "d"],
                "taxID_dummy_0": ["562", "562", "9606", "9606"],
                "sample": ["1", "1", "1", "1"],
            }
        )
    )
    reference = Annotation.from_long_table(
        pd.DataFrame(
            {
                "seq": [f"r{i}" for i in range(10)],
                "taxID_dummy_0": ["562"] * 8 + ["9606"] * 2,
                "true": ["562"] * 8 + ["9606"] * 2,
                "sample": ["1"] * 10,
            }
        )
    )
    dest = tmp_path / "exported"
    written = fn(
        observed,
        dest,
        {"to": "abundance", "reference": reference, "output_dir": str(tmp_path)},
    )
    written = Path(written) if written else dest
    assert Path(written).exists() or dest.exists()
    from samovar.abundance import load_abundance_dir, load_table_input

    if dest.is_dir():
        tables = load_abundance_dir(dest)
        if not tables:
            loaded = load_table_input(dest)
            tables = loaded.abundance_tables or {}
            if not tables:
                from samovar.abundance import input_to_abundance_tables

                tables = input_to_abundance_tables(loaded)
    else:
        from samovar.abundance import input_to_abundance_tables

        tables = input_to_abundance_tables(load_table_input(written))
    assert tables
    first = next(iter(tables.values()))
    assert "taxid" in first.columns
    assert n_sample_columns(normalize_abundance_table(first))


def test_qc_contract(request, tmp_path, tiny_fastq):
    _skip_if_other_type(request, "qc")
    path = _tool_path(request, "qc")
    assert path.is_file(), f"QC dest not found: {path}"
    seq = "ACGT" * 20
    rec = f"@r0\n{seq}\n+\n{'I' * len(seq)}\n"
    r1 = tmp_path / "s_R1.fastq"
    r2 = tmp_path / "s_R2.fastq"
    r1.write_text(rec)
    r2.write_text(rec)
    dest_r1 = tmp_path / "out_R1.fastq"
    dest_r2 = tmp_path / "out_R2.fastq"
    if path.suffix.lower() == ".py":
        module = load_python_module(path, "contract_qc")
        fn = getattr(module, "trim", None)
        assert callable(fn), f"{path} must define trim(r1, r2, dest_r1, dest_r2, config)"
        paths = fn(
            str(r1),
            str(r2),
            str(dest_r1),
            str(dest_r2),
            {"min_gc": 0.0, "max_gc": 1.0, "extra_argv": ["--length_required", "1"]},
        )
    else:
        from samovar.qc import apply_qc_executable, qc_native_kind

        if not os.access(path, os.X_OK):
            pytest.fail(f"{path} must be executable; SAMOVAR will not change user file permissions")
        kind = qc_native_kind(path, path.name)
        if kind == "cutadapt":
            extra = ["-m", "1"]
        elif kind == "trimmomatic":
            extra = ["MINLEN:1"]
        elif kind in {"chopper", "nanofilt"}:
            extra = ["-q", "0", "-l", "1"]
        else:
            extra = ["--length_required", "1"]
        paths = apply_qc_executable(
            path,
            r1,
            r2,
            dest_r1,
            dest_r2,
            {
                "extra_argv": extra,
                "threads": 1,
            },
            name=path.name,
        )
    assert dest_r1.is_file()
    assert dest_r2.is_file()
    assert Path(paths[0]).is_file()
    text = dest_r1.read_text()
    assert "@" in text
    assert "ACGT" in text


def _run_py_main(path: Path, argv: list) -> None:
    if path.suffix.lower() == ".py":
        module = load_python_module(path, "contract_assembly_" + path.stem)
        rc = module.main(argv)
        assert rc in (None, 0)
        return
    if not os.access(path, os.X_OK):
        pytest.fail(f"{path} must be executable; SAMOVAR will not change user file permissions")
    import subprocess

    subprocess.check_call([str(path), *argv])


def test_assembler_contract(request, tmp_path, tiny_fastq):
    _skip_if_other_type(request, "assembler")
    path = _tool_path(request, "assembler")
    r1, r2 = tiny_fastq
    dest = tmp_path / "contigs.fa"
    _run_py_main(path, ["-i", str(r1), "-I", str(r2), "-o", str(dest), "-t", "1"])
    assert dest.is_file()
    text = dest.read_text()
    assert text == "" or text.lstrip().startswith(">")


def test_native_hybrid_dictionary_rejects_mixed_flye_and_two_shorts():
    from samovar.tool_contracts import (
        filter_hybrid_rows,
        parse_hybrid_dictionary,
        validate_native_hybrid,
    )

    rows = [
        {"hybrid": ""},
        {"hybrid": "NA"},
        {"hybrid": "illumina"},
    ]
    assert filter_hybrid_rows(rows) == [{"hybrid": "illumina"}]
    assert validate_native_hybrid("flye", [])["native"] is False
    assert validate_native_hybrid("flye", ["ont"])["slots"] == {"ont": "long:ont"}
    assert validate_native_hybrid("spades", ["1", "ont"])["slots"]["1"] == "short:pe"
    with pytest.raises(ValueError, match="one long-read type"):
        validate_native_hybrid("flye", ["ont", "pacbio"])
    with pytest.raises(ValueError, match="short library"):
        validate_native_hybrid("spades", ["illumina", "bgi"])
    with pytest.raises(ValueError, match="not a shell"):
        parse_hybrid_dictionary(["illumina=short:pe; rm -rf /"])
    spec = parse_hybrid_dictionary(["illumina=short:pe", "9=illumina"])
    assert spec["roles"]["9"] == "short:pe"


def test_gene_caller_contract(request, tmp_path):
    _skip_if_other_type(request, "gene_caller")
    path = _tool_path(request, "gene_caller")
    contigs = tmp_path / "contigs.fa"
    contigs.write_text(">contig1\nATGAAATTTAAATAA\n")
    dest = tmp_path / "genes"
    _run_py_main(path, ["-c", str(contigs), "-o", str(dest), "-t", "1"])
    faa = list(dest.glob("*.faa"))
    assert faa
    assert faa[0].read_text().startswith(">")
    assert (list(dest.glob("*.gff")) or faa)


def test_binner_contract(request, tmp_path, tiny_fastq):
    _skip_if_other_type(request, "binner")
    path = _tool_path(request, "binner")
    contigs = tmp_path / "contigs.fa"
    contigs.write_text(">contig1\nACGTACGT\n")
    r1, r2 = tiny_fastq
    dest = tmp_path / "mags"
    _run_py_main(
        path,
        ["-c", str(contigs), "-i", str(r1), "-I", str(r2), "-o", str(dest), "-t", "1"],
    )
    fasta = list(dest.glob("*.fa")) + list(dest.glob("*.fna"))
    assert fasta
    assert fasta[0].read_text().startswith(">")


def test_binner_qc_contract(request, tmp_path):
    _skip_if_other_type(request, "binner_qc")
    path = _tool_path(request, "binner_qc")
    mag_dir = tmp_path / "mags"
    mag_dir.mkdir()
    (mag_dir / "mag1.fa").write_text(">mag1\nACGT\n")
    dest = tmp_path / "qc.tsv"
    _run_py_main(path, ["-c", str(mag_dir), "-d", str(tmp_path), "-o", str(dest), "-t", "1"])
    frame = pd.read_csv(dest, sep="\t")
    assert "mag_id" in frame.columns
    assert "completeness" in frame.columns
    assert "contamination" in frame.columns
    assert not frame.empty


def test_binner_combine_contract(request, tmp_path):
    _skip_if_other_type(request, "binner_combine")
    path = _tool_path(request, "binner_combine")
    a = tmp_path / "bins_a"
    b = tmp_path / "bins_b"
    a.mkdir()
    b.mkdir()
    (a / "mag1.fa").write_text(">mag1\nACGT\n")
    (b / "mag2.fa").write_text(">mag2\nTGCA\n")
    dest = tmp_path / "selected"
    _run_py_main(path, ["-c", f"{a},{b}", "-o", str(dest), "-t", "1"])
    fasta = list(dest.glob("*.fa")) + list(dest.glob("*.fna"))
    assert fasta


def test_mag_taxonomy_contract(request, tmp_path):
    _skip_if_other_type(request, "mag_taxonomy")
    path = _tool_path(request, "mag_taxonomy")
    mag_dir = tmp_path / "mags"
    mag_dir.mkdir()
    (mag_dir / "mag1.fa").write_text(">mag1\nACGT\n")
    dest = tmp_path / "tax.tsv"
    _run_py_main(path, ["-c", str(mag_dir), "-d", str(tmp_path), "-o", str(dest), "-t", "1"])
    frame = pd.read_csv(dest, sep="\t")
    assert "mag_id" in frame.columns
    assert "taxid" in frame.columns
    assert "lineage" in frame.columns
    assert not frame.empty


def test_aligner_contract(request, tmp_path, tiny_fastq):
    _skip_if_other_type(request, "aligner")
    path = _tool_path(request, "aligner")
    r1, r2 = tiny_fastq
    mag = tmp_path / "mag1.fa"
    mag.write_text(">mag1\nACGT\n")
    dest = tmp_path / "map.bam"
    _run_py_main(
        path, ["-i", str(r1), "-I", str(r2), "-r", str(mag), "-o", str(dest), "-t", "1"]
    )
    assert dest.is_file() and dest.stat().st_size > 0


def test_mag_quantifier_contract(request, tmp_path):
    _skip_if_other_type(request, "mag_quantifier")
    path = _tool_path(request, "mag_quantifier")
    mag_dir = tmp_path / "mags"
    mag_dir.mkdir()
    (mag_dir / "mag1.fa").write_text(">mag1\nACGT\n")
    bam = tmp_path / "map.bam"
    bam.write_text("@HD\tVN:1.6\n")
    dest = tmp_path / "mag_abund.tsv"
    _run_py_main(path, ["-b", str(bam), "-r", str(mag_dir), "-o", str(dest)])
    frame = pd.read_csv(dest, sep="\t")
    assert "mag_id" in frame.columns
    assert any(c == "N" or str(c).startswith("N_") for c in frame.columns)
    assert not frame.empty


def test_taxon_quantifier_contract(request, tmp_path):
    _skip_if_other_type(request, "taxon_quantifier")
    path = _tool_path(request, "taxon_quantifier")
    abund = tmp_path / "mag.tsv"
    tax = tmp_path / "tax.tsv"
    abund.write_text("mag_id\tN\nmag1\t10\n")
    tax.write_text("mag_id\ttaxid\tlineage\nmag1\t562\td__Bacteria\n")
    dest = tmp_path / "taxon.tsv"
    _run_py_main(path, ["-a", str(abund), "-x", str(tax), "-o", str(dest)])
    frame = pd.read_csv(dest, sep="\t")
    assert "taxid" in frame.columns
    assert n_sample_columns(normalize_abundance_table(frame))
    assert not frame.empty


def test_read_assigner_contract(request, tmp_path):
    _skip_if_other_type(request, "read_assigner")
    path = _tool_path(request, "read_assigner")
    bam = tmp_path / "map.sam"
    tax = tmp_path / "tax.tsv"
    bam.write_text(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:mag1\tLN:4\n"
        "r0\t0\tmag1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
    )
    tax.write_text("mag_id\ttaxid\tlineage\nmag1\t562\td__Bacteria\n")
    dest = tmp_path / "reads.out"
    _run_py_main(path, ["-b", str(bam), "-x", str(tax), "-o", str(dest)])
    frame = pd.read_table(dest)
    assert "seq" in frame.columns
    assert "taxID" in frame.columns or "taxid" in {c.lower() for c in frame.columns}
    assert "MAG_ID" in frame.columns
    assert not frame.empty
    assert set(frame["MAG_ID"].astype(str)) == {"mag1"}
    assert set(frame["taxID"].astype(str) if "taxID" in frame.columns else frame["taxid"].astype(str)) == {
        "562"
    }


def test_mag_homology_contract(request, tmp_path):
    _skip_if_other_type(request, "mag_homology")
    path = _tool_path(request, "mag_homology")
    mag_dir = tmp_path / "mags"
    mag_dir.mkdir()
    same = "ACGT" * 400
    other = "GGGG" * 400
    (mag_dir / "bin_a.fa").write_text(f">bin_a\n{same}\n")
    (mag_dir / "bin_b.fa").write_text(f">bin_b\n{same}\n")
    (mag_dir / "bin_c.fa").write_text(f">bin_c\n{other}\n")
    dest = tmp_path / "assign.tsv"
    _run_py_main(path, ["-c", str(mag_dir), "-o", str(dest), "-t", "1"])
    frame = pd.read_csv(dest, sep="\t")
    assert list(frame.columns)[:2] == ["query", "mag_id"]
    ids = dict(zip(frame["query"].astype(str), frame["mag_id"].astype(str)))
    assert ids["bin_a"] == ids["bin_b"]
    assert ids["bin_c"] != ids["bin_a"]
    assert str(ids["bin_a"]).startswith("M")


def test_mag_mapping_contract(request, tmp_path, tiny_fastq):
    _skip_if_other_type(request, "mag_mapping")
    path = _tool_path(request, "mag_mapping")
    mag_dir = tmp_path / "mags"
    mag_dir.mkdir()
    (mag_dir / "M0001.fa").write_text(">M0001\n" + ("ACGT" * 40) + "\n")
    (mag_dir / "M0002.fa").write_text(">M0002\n" + ("GGGG" * 40) + "\n")
    r1, _r2 = tiny_fastq
    r1.write_text("@r0\n" + "ACGT" * 30 + "\n+\n" + "I" * 120 + "\n")
    tax = tmp_path / "tax.tsv"
    tax.write_text("mag_id\ttaxid\tlineage\nM0001\t562\td__Bacteria\nM0002\t4932\t\n")
    dest = tmp_path / "mapped.tsv"
    _run_py_main(
        path,
        ["-i", str(r1), "-I", str(_r2), "-r", str(mag_dir), "-x", str(tax), "-o", str(dest), "-t", "1"],
    )
    frame = pd.read_table(dest)
    assert "MAG_ID" in frame.columns
    hit = frame.loc[frame["seq"].astype(str) == "r0"].iloc[0]
    assert str(hit["MAG_ID"]) == "M0001"
    assert str(hit["taxID"]) == "562"


def test_feature_importance_contract(request, tmp_path):
    _skip_if_other_type(request, "feature_importance")
    path = _tool_path(request, "feature_importance")
    module = load_python_module(path, "contract_feature_importance")
    fn = getattr(module, "score_feature_importance", None)
    assert callable(fn), (
        f"{path} must define score_feature_importance(model, annotation, "
        "initial_abundance, regenerated_abundance, config)"
    )
    from sklearn.ensemble import RandomForestClassifier

    annotation = pd.DataFrame(
        {
            "seq": [f"r{i}" for i in range(12)],
            "taxid_dummy": [9606, 9606, 562, 562, 9606, 562, 9606, 562, 9606, 562, 9606, 562],
            "length": [50] * 12,
            "true": [9606, 9606, 562, 562, 9606, 562, 9606, 562, 9606, 562, 9606, 562],
        }
    )
    X = annotation[["taxid_dummy", "length"]]
    y = annotation["true"]
    model = RandomForestClassifier(n_estimators=8, random_state=0)
    model.fit(X, y)
    initial = {"obs": pd.DataFrame({"taxid": [9606, 562], "N_1": [4, 8]})}
    regenerated = {"obs": pd.DataFrame({"taxid": [9606, 562], "N_1": [6, 6]})}
    dest = tmp_path / "feature_importance_plots"
    payload = fn(
        model,
        annotation,
        initial,
        regenerated,
        {"output_dir": str(tmp_path / "reprofiled_annotations"), "plot_dir": str(dest), "seed": 0},
    )
    assert dest.exists()
    mqc = list(dest.glob("*_mqc.json"))
    assert mqc, f"{path} must write MultiQC JSON under dest"
    assert payload is None or isinstance(payload, dict)


def _db_stub(tmp_path: Path) -> tuple:
    stub = tmp_path / "dbstub.sh"
    stub.write_text(
        "#!/usr/bin/env bash\n"
        "set -eu\n"
        'I=""; D=""; O=""\n'
        'while [[ $# -gt 0 ]]; do\n'
        '  case "$1" in\n'
        '    -i) I=$2; shift 2;;\n'
        '    -d) D=$2; shift 2;;\n'
        '    -o) O=$2; shift 2;;\n'
        "    *) shift 2;;\n"
        "  esac\n"
        "done\n"
        '[[ -f "$D/db.marker" ]] || { echo "ERROR: database not found in -d \'$D\'" >&2; exit 2; }\n'
        "{ printf 'seq\\ttaxID\\n'; awk 'NR%4==1{sub(/^@/,\"\");print $1\"\\t562\"}' \"$I\"; } > \"$O\"\n"
    )
    stub.chmod(stub.stat().st_mode | stat.S_IEXEC)
    db = tmp_path / "stubdb"
    db.mkdir()
    (db / "db.marker").write_text("ok\n")
    return stub, db


@pytest.mark.optional
def test_annotator_shell_contract_needs_a_real_db(tmp_path):
    import os
    import subprocess
    import sys

    stub, db = _db_stub(tmp_path)
    node = str(Path(__file__).resolve()) + "::test_annotator_contract"
    env = os.environ.copy()
    env.pop("SAMOVAR_CONTRACT_DB", None)
    env.pop("SAMOVAR_CONTRACT_TOOL", None)
    base = [
        sys.executable,
        "-m",
        "pytest",
        node,
        "-q",
        "-rs",
        "--tb=line",
        "--tool",
        str(stub),
        "--tool-type",
        "annotator",
    ]
    skipped = subprocess.run(base, cwd=Path(__file__).resolve().parents[1], env=env, capture_output=True, text=True)
    skipped_text = skipped.stdout + skipped.stderr
    assert skipped.returncode == 0, skipped_text
    assert "skipped" in skipped_text.lower()
    assert "contract needs a DB" in skipped_text
    passed = subprocess.run(
        [*base, "--db-path", str(db)],
        cwd=Path(__file__).resolve().parents[1],
        env=env,
        capture_output=True,
        text=True,
    )
    passed_text = passed.stdout + passed.stderr
    assert passed.returncode == 0, passed_text
    assert "passed" in passed_text.lower()


def test_resampling_contract(request):
    _skip_if_other_type(request, "resampling")
    path = _tool_path(request, "resampling")
    module = load_python_module(path, "contract_resample")
    fn = getattr(module, "resample", None)
    assert callable(fn), f"{path} must define resample(initial, regenerated, groups, config)"
    initial = pd.DataFrame(
        {"sample": ["s1", "s2"], "taxid": [562, 9606], "feat": [1, 2], "true": [562, 9606]}
    )
    regenerated = initial.iloc[[0]].copy()
    groups = [
        {"name": "A", "samples": ["s1"], "dataset": "regen", "size": 2},
        {"name": "B", "samples": ["s2"], "dataset": "regen", "size": 1},
    ]
    block = fn(
        initial,
        {"regen": regenerated},
        groups,
        {"seed": 0, "columns": ["taxid", "feat"]},
    )
    assert block["native_profiler_resampled"] is False
    assert block["schema_version"] >= 1
    assert block["solver"] and block["seed"] == 0
    assert block["columns"] == ["taxid", "feat"]
    assert len(block["table"]) == 3
    assert block["table"]["draw_id"].is_unique
    assert set(block["table"]["source_row"]) == {"regen:0"}
    assert list(block["table"]["true"]) == [562, 562, 562]
    assert block["groups"][0]["support_gaps"] == []
    assert block["groups"][1]["support_gaps"]
def test_all_python_plugin_loaders_register_modules(tmp_path):
    root = Path(__file__).resolve().parents[1] / "src" / "samovar"
    names = (
        "abundance_correctors.py", "annotation_convert.py", "concordance.py",
        "feature_importance.py", "qc.py", "reads_generators.py", "reprofilers.py",
        "sample_filters.py", "sample_scorers.py", "scorers.py",
        "table_regenerators.py", "table_scorers.py", "tool_contracts.py",
    )
    for name in names:
        source = (root / name).read_text(encoding="utf-8")
        if "spec_from_file_location" not in source:
            continue
        assert "sys.modules[spec.name] = module" in source or "sys.modules[loaded.name] = module" in source, name
