import shlex
from pathlib import Path

import yaml

from samovar.config import load_reads_manifest, write_reads_manifest
from samovar.exec_control import CHECKPOINT_STEPS
from samovar.wizard import main


def test_plan_matches_manual_invocation(tmp_path, monkeypatch):
    folder, run = tmp_path / "plan", tmp_path / "a run's path"
    args = ["--reads", str(tmp_path), "--run", str(run), "--save", str(folder),
            "--annotator", "kraken2-test", "kraken2 toy", "--annotator", "kaiju-test", "kaiju toy -v",
            "--through", "combine_initial"]
    assert main(args) == 0
    script = (folder / "run.sh").read_text()
    prepare, execute = map(shlex.split, script.splitlines()[-2:])
    assert prepare == ["samovar", "prepare", "--output_dir", str(run), "--input_dir", str(tmp_path),
                       "--kraken2-test", "kraken2 toy", "--kaiju-test", "kaiju toy -v",
                       "--startpoint", "setup_reads", "--endpoint", "combine_initial"]
    assert execute == ["samovar", "exec", "--output_dir", str(run)]
    assert not run.exists()
    assert main(args) == 1
    assert (folder / "run.sh").read_text() == script
    answers = iter([str(run), str(tmp_path / "prompt"), "reads", str(tmp_path),
                    "kraken2-test", "kraken2 toy", "kaiju-test", "kaiju toy -v", "", "combine_initial"])
    monkeypatch.setattr("builtins.input", lambda _: next(answers))
    assert main(["--interactive"]) == 0
    assert (tmp_path / "prompt/run.sh").read_text() == script


def test_link_and_hybrid_use_standard_manifest(tmp_path):
    rows = []
    for sample in ["a", "b"]:
        for tech in ["ont", "illumina"]:
            file = tmp_path / f"{sample}_{tech}.fq"
            file.write_text("@r\nACGT\n+\nIIII\n")
            rows.append(dict(sample_id=sample, library_id=tech, technology=tech, layout="se", path=str(file)))
    path = write_reads_manifest(str(tmp_path / "source.tsv"), rows)
    before = Path(path).read_bytes()
    target = tmp_path / "plan"
    args = ["--manifest", path, "--save", str(target), "--run", str(tmp_path / "run"),
            "--annotator", "dummy", "dummy", "--through", "combine_initial"]
    assert main(args + ["--link", "pair=a"]) == 1
    assert main(args + ["--hybrid", "a", "bad", "ont"]) == 1
    assert main(args + ["--hybrid", "a", "ont", "invalid"]) == 1
    assert not target.exists()
    assert main(args + ["--link", "pair=a,b", "--hybrid", "a", "ont", "ont",
                        "--hybrid", "a", "illumina", "illumina"]) == 0
    cfg = yaml.safe_load((target / "inputs.yaml").read_text())
    assert cfg["pool_groups"] == {"pair": ["a", "b"]}
    assert cfg["routing"]["initial"]["annotator"] == {"pool": "pool"}
    saved = load_reads_manifest(str(target / cfg["reads_manifest"]))
    assert [r["hybrid"] for r in saved] == ["ont", "illumina", "", ""]
    assert Path(path).read_bytes() == before


def test_extend_and_browser_export(tmp_path):
    run = tmp_path / "run"
    plan = tmp_path / "plan"
    args = ["--run", str(run), "--save", str(plan), "--add-annotator", "--annotator", "kaiju-test", "kaiju toy"]
    assert main(args) == 1
    (run / ".log/configs").mkdir(parents=True)
    (run / ".log/samovar.sh").touch()
    assert main(args + ["--through", "combine_initial"]) == 1
    assert main(args + ["--annotator", "kaiju-test", "kaiju other"]) == 1
    assert main(args) == 0
    line = (plan / "run.sh").read_text().splitlines()[-2]
    assert shlex.split(line)[4:] == ["--add-annotator", "--kaiju-test", "kaiju toy"]
    page = tmp_path / "plan.html"
    assert main(["--web", str(page)]) == 0
    text = page.read_text()
    assert all(step in text for step in CHECKPOINT_STEPS)
    assert "@STEPS@" not in text and "build-plan.sh" in text
    assert main(["--web", str(page)]) == 1
