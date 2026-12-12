"""Bundled test_genomes are never an NCBI library. Index/reuse lives in test_reindex.py."""

from __future__ import annotations

from samovar.genome_cache import (
    is_bundled_test_genomes_path,
    run_genome_view,
    seed_run_genomes,
)
from samovar.paths import test_genomes_dir as bundled_test_genomes_dir


def test_refuses_bundled_test_genomes_as_library():
    tg = bundled_test_genomes_dir()
    assert is_bundled_test_genomes_path(tg)
    assert is_bundled_test_genomes_path(tg / "meta")
    assert is_bundled_test_genomes_path(tg / "host" / "9606.fna")
    assert not is_bundled_test_genomes_path(tg.parent)


def test_seed_creates_the_hidden_view_only_when_a_genome_is_linked(tmp_path):
    empty = tmp_path / "empty-run"
    stats = seed_run_genomes(empty / ".genomes", generate_output_dir=empty, reuse=False)
    assert stats["linked"] == 0 and stats["copied"] == 0
    assert not (empty / ".genomes").exists()
    assert not (empty / "genomes").exists()

    source = tmp_path / "library"
    source.mkdir()
    (source / "562.fna").write_text(">562\nACGT\n", encoding="utf-8")
    (source / "562.fna.sample").write_text("no\n", encoding="utf-8")
    generate = tmp_path / "generated"
    cfg = generate / ".generate" / "configs"
    cfg.mkdir(parents=True)
    (cfg / "iss_config.yaml").write_text(
        "genome_dir: {path}\n".format(path=source), encoding="utf-8"
    )
    dest = generate / ".genomes"
    stats = seed_run_genomes(dest, generate_output_dir=generate, reuse=False)
    linked = dest / "562.fna"
    assert stats["linked"] == 1 and stats["copied"] == 0
    assert linked.is_symlink()
    assert linked.resolve() == (source / "562.fna").resolve()


def test_run_genome_view_keeps_an_old_directory_and_does_not_create_one(tmp_path):
    fresh = tmp_path / "fresh"
    assert run_genome_view(fresh) == fresh / ".genomes"
    assert not (fresh / ".genomes").exists()
    assert not (fresh / "genomes").exists()

    old = tmp_path / "old"
    (old / "genomes").mkdir(parents=True)
    (old / "genomes" / "562.fna").write_text(">562\nAC\n", encoding="utf-8")
    assert run_genome_view(old) == old / "genomes"

    blank = tmp_path / "blank"
    (blank / "genomes").mkdir(parents=True)
    assert run_genome_view(blank) == blank / ".genomes"


def test_compressed_run_view_points_to_shared_genome(tmp_path):
    import gzip
    import pytest
    from samovar.genome_index import stage_into_dir

    source = tmp_path / 'shared' / '562.fa.gz'
    source.parent.mkdir()
    with gzip.open(source, 'wt') as stream:
        stream.write('>562\nACGT\n')
    result = stage_into_dir(source, tmp_path / 'run' / '.genomes')
    assert result.is_symlink()
    assert result.resolve() == source.resolve()
    with gzip.open(result, 'rt') as stream:
        assert stream.read() == '>562\nACGT\n'
    other = tmp_path / 'other' / source.name
    other.parent.mkdir()
    with gzip.open(other, 'wt') as stream:
        stream.write('>562\nTGCA\n')
    with pytest.raises(FileExistsError, match='different reference'):
        stage_into_dir(other, result.parent)


def test_genome_download_cli_links_selected_shared_reference(tmp_path, monkeypatch, capsys):
    import gzip
    from samovar.genome_fetcher import download_cli

    source = tmp_path / "shared" / "562.fa.gz"
    source.parent.mkdir()
    with gzip.open(source, "wt") as handle:
        handle.write(">562\nACGT\n")
    view = tmp_path / "view with spaces"
    calls = []
    def download(tokens, dest, *args, **kwargs):
        calls.append(dest)
        return [str(source)]
    monkeypatch.setattr("samovar.genome_fetcher.download_genomes", download)
    assert download_cli(["562", "--link", "--output-dir", str(view)]) == 0
    linked = view / "562.fa.gz"
    assert linked.is_symlink() and linked.resolve() == source.resolve()
    assert list(view.iterdir()) == [linked]
    assert calls[0] != str(view)
    assert str(linked) in capsys.readouterr().out
