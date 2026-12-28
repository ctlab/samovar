import gzip
import pytest

from samovar.seqio import (
    concat_fastq_files,
    fastq_pair_paths,
    find_fastq_mate,
    find_genome_file,
    gzip_file,
    gunzip_file,
    has_r1_reads,
    is_fasta_name,
    is_fastq_name,
    list_fasta_files,
    drop_r2_if_source_single_end,
    list_fastq_samples,
    validate_fastq_directory,
    open_text,
    processed_genome_path,
    sequence_stem,
    taxid_from_fasta_name,
)


def test_stems_and_taxids():
    assert sequence_stem("562.fna.gz") == "562"
    assert sequence_stem("562-processed.fasta.gz") == "562-processed"
    assert sequence_stem("GCF_000819615.1.fa.gz") == "GCF_000819615.1"
    assert taxid_from_fasta_name("562.fa") == "562"
    assert taxid_from_fasta_name("562.fa.gz") == "562"
    assert taxid_from_fasta_name("562-processed.fasta.gz") == "562"
    assert taxid_from_fasta_name("GCF_000819615.1.fa.gz") == "GCF_000819615.1"
    assert taxid_from_fasta_name("abc.fa") == "abc"


def test_name_detectors():
    assert is_fasta_name("1.fna.gz", nucleotide=True, protein=False)
    assert is_fasta_name("1.faa.gz", nucleotide=False, protein=True)
    assert not is_fasta_name("1.faa.gz", nucleotide=True, protein=False)
    assert is_fastq_name("s_R1.fastq.gz")
    assert is_fastq_name("s_R1.fq")
    assert not is_fastq_name("s.fasta.gz")


def test_open_text_roundtrip(tmp_path):
    plain = tmp_path / "a.fa"
    plain.write_text(">h\nACGT\n")
    gz = gzip_file(plain)
    assert gz.name.endswith(".gz")
    assert not plain.exists()
    with open_text(gz) as handle:
        assert "ACGT" in handle.read()
    restored = gunzip_file(gz, remove_source=True)
    assert restored.read_text().startswith(">h")


def test_find_genome_prefers_accession_fa_gz(tmp_path):
    (tmp_path / "GCF_000819615.1.fa").write_text(">raw\nA\n")
    gz = tmp_path / "GCF_000819615.1.fa.gz"
    with gzip.open(gz, "wt") as handle:
        handle.write(">p\nACGT\n")
    found = find_genome_file(tmp_path, "GCF_000819615.1")
    assert found.endswith("GCF_000819615.1.fa.gz")


def test_find_genome_prefers_processed_gzip(tmp_path):
    (tmp_path / "562.fa").write_text(">raw\nA\n")
    gz = tmp_path / "562-processed.fasta.gz"
    with gzip.open(gz, "wt") as handle:
        handle.write(">p\nACGT\n")
    found = find_genome_file(tmp_path, "562")
    assert found.endswith("562-processed.fasta.gz")


def test_fastq_discovery(tmp_path):
    r1 = tmp_path / "sample_k1_R1.fastq.gz"
    r2 = tmp_path / "sample_k1_R2.fastq.gz"
    with gzip.open(r1, "wt") as handle:
        handle.write("@a\nA\n+\nI\n")
    with gzip.open(r2, "wt") as handle:
        handle.write("@a\nT\n+\nI\n")
    (tmp_path / "other_R1.fq").write_text("@b\nA\n+\nI\n")
    (tmp_path / "other_R2.fq").write_text("@b\nT\n+\nI\n")
    (tmp_path / "bare.fastq").write_text("@c\nA\n+\nI\n")
    with gzip.open(tmp_path / "compressed.fq.gz", "wt") as handle:
        handle.write("@d\nT\n+\nI\n")
    (tmp_path / "orphan_R2.fastq").write_text("@e\nT\n+\nI\n")
    assert list_fastq_samples(tmp_path) == ["bare", "compressed", "other", "sample_k1"]
    assert find_fastq_mate(tmp_path, "bare", "R1") == tmp_path / "bare.fastq"
    assert find_fastq_mate(tmp_path, "bare", "R2") is None
    assert find_fastq_mate(tmp_path, "sample_k1", "R1") == r1
    assert has_r1_reads(tmp_path)
    dest = tmp_path / "cat.fastq"
    concat_fastq_files([r1, tmp_path / "other_R1.fq"], dest)
    assert dest.read_text().count("@") == 2


def test_has_r1_reads_rejects_empty_and_one_byte_stubs(tmp_path):
    from samovar.seqio import fastq_has_reads

    empty = tmp_path / "empty_R1.fastq"
    empty.write_text("")
    stub = tmp_path / "stub_R1.fastq"
    stub.write_bytes(b"x")
    gz = tmp_path / "compressed_empty_R1.fastq.gz"
    with gzip.open(gz, "wb") as handle:
        handle.write(b"")
    assert not fastq_has_reads(empty)
    assert not fastq_has_reads(stub)
    assert not fastq_has_reads(gz)
    assert not has_r1_reads(tmp_path)
    good = tmp_path / "ok_R1.fastq"
    good.write_text("@a\nA\n+\nI\n")
    assert fastq_has_reads(good)
    assert has_r1_reads(tmp_path)


def test_fastq_illumina_numeric_mates(tmp_path):
    r1 = tmp_path / "sample_0_1.fastq"
    r2 = tmp_path / "sample_0_2.fastq"
    r1.write_text("@a\nA\n+\nI\n")
    r2.write_text("@a\nT\n+\nI\n")
    gz1 = tmp_path / "run_1.fq.gz"
    gz2 = tmp_path / "run_2.fq.gz"
    with gzip.open(gz1, "wt") as handle:
        handle.write("@b\nA\n+\nI\n")
    with gzip.open(gz2, "wt") as handle:
        handle.write("@b\nT\n+\nI\n")
    samples = list_fastq_samples(tmp_path)
    assert "sample_0" in samples
    assert "run" in samples
    assert find_fastq_mate(tmp_path, "sample_0", "R1") == r1
    assert find_fastq_mate(tmp_path, "sample_0", "R2") == r2
    # ``_R1`` still wins over the ``_1`` suffix of the same filename.
    (tmp_path / "keep_R1.fastq").write_text("@c\nA\n+\nI\n")
    (tmp_path / "keep_R2.fastq").write_text("@c\nT\n+\nI\n")
    assert "keep" in list_fastq_samples(tmp_path)
    assert "keep_R" not in list_fastq_samples(tmp_path)


def test_fastq_ignores_camisim_tech_duplicates(tmp_path):
    (tmp_path / "1_full_R1.fastq").write_text("@a\nA\n+\nI\n")
    (tmp_path / "1_full_R2.fastq").write_text("@a\nT\n+\nI\n")
    (tmp_path / "1_wgsim_R1.fastq").write_text("@b\nA\n+\nI\n")
    (tmp_path / "1_wgsim_R2.fastq").write_text("@b\nT\n+\nI\n")
    (tmp_path / "2_full_R1.fastq").write_text("@c\nA\n+\nI\n")
    assert list_fastq_samples(tmp_path) == ["1_full", "2_full"]


def test_validate_fastq_directory_rejects_blank_and_truncated(tmp_path):
    path = tmp_path / "a_R1.fastq"
    path.write_text("@a\nAC\n+\nII\n\n")
    with pytest.raises(ValueError, match="Blank line in FASTQ"):
        validate_fastq_directory(tmp_path)
    path.write_text("@a\nAC\n")
    with pytest.raises(ValueError, match="Truncated FASTQ record"):
        validate_fastq_directory(tmp_path)
    path.write_text("@a\nAC\n+\nII\n")
    validate_fastq_directory(tmp_path)


@pytest.mark.parametrize("other", ["sample_R1.fq", "sample_R1.fastq.gz", "sample_1.fastq", "sample.fastq", "sample.fq.gz"])
def test_fastq_discovery_rejects_colliding_names(tmp_path, other):
    first = tmp_path / "sample_R1.fastq"
    second = tmp_path / other
    first.write_text("@a\nA\n+\nI\n")
    second.write_text("@b\nT\n+\nI\n")
    with pytest.raises(ValueError, match="Multiple R1 FASTQ files for sample 'sample'") as error:
        list_fastq_samples(tmp_path)
    assert str(first) in str(error.value) and str(second) in str(error.value)


def test_fastq_discovery_rejects_colliding_r2(tmp_path):
    (tmp_path / "s_R1.fastq").write_text("@a\nA\n+\nI\n")
    (tmp_path / "s_R2.fastq").write_text("@a\nA\n+\nI\n")
    (tmp_path / "s_2.fq").write_text("@b\nT\n+\nI\n")
    with pytest.raises(ValueError, match="Multiple R2 FASTQ files for sample 's'"):
        list_fastq_samples(tmp_path)


def test_link_reads_rejects_other_source_before_staging(tmp_path):
    from samovar.seqio import link_or_copy_reads

    first, second, out = (tmp_path / name for name in ("first", "second", "initial"))
    first.mkdir()
    second.mkdir()
    (first / "sample_R1.fastq").write_text("@a\nA\n+\nI\n")
    (second / "sample_R1.fastq").write_text("@b\nT\n+\nI\n")
    (second / "another_R1.fastq").write_text("@c\nT\n+\nI\n")
    assert link_or_copy_reads(first, out) == 1
    assert link_or_copy_reads(first, out) == 0
    with pytest.raises(ValueError, match="Sample name collision"):
        link_or_copy_reads(second, out)
    assert not (out / "another_R1.fastq").exists()
    assert (out / "sample_R1.fastq").resolve() == (first / "sample_R1.fastq").resolve()


def test_link_reads_resumes_copied_files(tmp_path, monkeypatch):
    from pathlib import Path
    from samovar.seqio import link_or_copy_reads

    source, out = tmp_path / "source", tmp_path / "out"
    source.mkdir()
    (source / "sample_R1.fastq").write_text("@a\nA\n+\nI\n")

    def no_symlinks(*args, **kwargs):
        raise OSError("Symlinks unavailable")

    monkeypatch.setattr(Path, "symlink_to", no_symlinks)
    assert link_or_copy_reads(source, out) == 1
    assert link_or_copy_reads(source, out) == 0
    (source / "sample_R1.fastq").write_text("@b\nT\n+\nI\n")
    with pytest.raises(ValueError, match="Sample name collision"):
        link_or_copy_reads(source, out)


def test_redo_accepts_only_an_exact_sorted_working_copy(tmp_path, monkeypatch):
    from samovar.seqio import link_or_copy_reads

    src, dst = tmp_path / "input", tmp_path / "initial"
    src.mkdir()
    dst.mkdir()
    a, b = "@a/1\nA\n+\nI\n", "@b/1\nT\n+\nI\n"
    original = src / "sample_R1.fastq"
    working = dst / original.name
    original.write_text(b + a)
    working.write_text(a + b)
    monkeypatch.delenv("SAMOVAR_REDO", raising=False)
    with pytest.raises(ValueError, match="Sample name collision"):
        link_or_copy_reads(src, dst)
    monkeypatch.setenv("SAMOVAR_REDO", "1")
    assert link_or_copy_reads(src, dst) == 0
    assert working.read_text() == a + b
    for changed in (a, a + b + b, a + b.replace("I", "J"), a + b.replace("T", "G")):
        working.write_text(changed)
        with pytest.raises(ValueError, match="Sample name collision"):
            link_or_copy_reads(src, dst)
    assert original.read_text() == b + a


def test_fastq_pair_paths():
    assert fastq_pair_paths("/tmp/s_k1") == ("/tmp/s_k1_R1.fastq", "/tmp/s_k1_R2.fastq")
    r1, r2 = fastq_pair_paths("/tmp/s_k1", gzip_reads=True)
    assert r1.endswith("_R1.fastq.gz")
    assert r2.endswith("_R2.fastq.gz")


def test_processed_genome_path():
    assert processed_genome_path("/g", "562").name == "562.fa.gz"
    assert processed_genome_path("/g", "GCF_000819615.1").name == "GCF_000819615.1.fa.gz"
    assert processed_genome_path("/g", "562", gzip_genomes=False).name == "562.fa"


def test_drop_r2_when_source_is_single_end(tmp_path):
    initial = tmp_path / "initial"
    regen = tmp_path / "regenerated"
    initial.mkdir()
    regen.mkdir()
    (initial / "sample_0.fq.gz").write_bytes(b"\x1f\x8b")
    (regen / "sample_0_concat_R1.fastq").write_text("@a\nA\n+\nI\n")
    (regen / "sample_0_concat_R2.fastq").write_text("@a\nT\n+\nI\n")
    (regen / "sample_0_metax_R2.fastq.gz").write_bytes(b"\x1f\x8b")
    removed = drop_r2_if_source_single_end(regen)
    assert (regen / "sample_0_concat.fastq").is_file()
    assert not (regen / "sample_0_concat_R1.fastq").exists()
    assert not (regen / "sample_0_concat_R2.fastq").exists()
    assert not (regen / "sample_0_metax_R2.fastq.gz").exists()
    assert {p.name for p in removed} == {
        "sample_0_concat_R2.fastq",
        "sample_0_metax_R2.fastq.gz",
    }
    paired = tmp_path / "paired"
    (paired / "initial").mkdir(parents=True)
    (paired / "regenerated").mkdir()
    (paired / "initial" / "s_R1.fastq").write_text("@a\nA\n+\nI\n")
    (paired / "initial" / "s_R2.fastq").write_text("@a\nT\n+\nI\n")
    kept = paired / "regenerated" / "s_iss_R2.fastq"
    kept.write_text("@a\nT\n+\nI\n")
    assert drop_r2_if_source_single_end(paired / "regenerated") == []
    assert kept.is_file()


def _record(name, base):
    return f"@{name}\n{base}\n+\n{'I' * len(base)}\n"


def test_deinterleave_one_group_keeps_the_other(tmp_path):
    from samovar.seqio import deinterleave_marked_groups

    illumina = tmp_path / "1_illumina.fastq"
    illumina.write_text(_record("a/1", "AA") + _record("a/2", "TT") + _record("b/1", "CC") + _record("b/2", "GG"))
    ont = tmp_path / "1_ont.fastq"
    ont.write_text(_record("ont", "NNNN"))
    source = tmp_path / "input"
    source.mkdir()
    illumina_src = source / illumina.name
    illumina_src.write_text(illumina.read_text())
    written = deinterleave_marked_groups(tmp_path, ["illumina"])
    assert [p.name for p in written] == ["1_illumina_R1.fastq", "1_illumina_R2.fastq"]
    assert (tmp_path / "1_illumina_R1.fastq").read_text() == _record("a/1", "AA") + _record("b/1", "CC")
    assert (tmp_path / "1_illumina_R2.fastq").read_text() == _record("a/2", "TT") + _record("b/2", "GG")
    parked = tmp_path / ".interleaved" / "1_illumina.fastq"
    assert parked.read_text() == illumina_src.read_text()
    assert not illumina.exists()
    assert ont.read_text() == _record("ont", "NNNN")
    assert deinterleave_marked_groups(tmp_path, ["illumina"]) == []


def test_deinterleave_rejects_odd_records(tmp_path):
    from samovar.seqio import deinterleave_marked_groups

    path = tmp_path / "1_illumina.fastq"
    path.write_text(_record("only", "A"))
    with pytest.raises(ValueError, match="even count"):
        deinterleave_marked_groups(tmp_path, ["illumina"])
    assert path.is_file()
    assert not (tmp_path / "1_illumina_R1.fastq").exists()


def test_list_fasta_includes_gzip(tmp_path):
    (tmp_path / "1.fna.gz").write_bytes(b"\x1f\x8b")
    (tmp_path / "notes.txt").write_text("nope")
    files = list_fasta_files(tmp_path, nucleotide=True, protein=False)
    assert [p.name for p in files] == ["1.fna.gz"]


def test_single_end_uniform_mate_suffix_is_stripped(tmp_path):
    from samovar.parse_annotators import extract_true_taxid
    from samovar.seqio import normalize_single_end_read_ids

    source = tmp_path / "origin.fastq"
    source.write_text("@taxid:2886930_0_1/1\nAC\n+\nII\n@r/10\nGG\n+\nII\n")
    staged = tmp_path / "initial"
    staged.mkdir()
    link = staged / "A.fastq"
    link.symlink_to(source)
    (staged / "pair_R1.fastq").write_text("@mate/1\nAA\n+\nI\n")
    (staged / "pair_R2.fastq").write_text("@mate/2\nTT\n+\nI\n")
    mixed = staged / "both.fastq"
    mixed.write_text("@a/1\nA\n+\nI\n@a/2\nT\n+\nI\n")
    clash = staged / "clash.fastq"
    clash.write_text("@same/1\nA\n+\nI\n@same\nT\n+\nI\n")

    written = normalize_single_end_read_ids(staged)
    assert [path.name for path in written] == ["A.fastq"]
    assert link.read_text().splitlines()[0] == "@taxid:2886930_0_1"
    assert "r/10" in link.read_text()
    assert not link.is_symlink()
    assert source.read_text().splitlines()[0] == "@taxid:2886930_0_1/1"
    assert extract_true_taxid(link.read_text().splitlines()[0]) == "2886930"
    assert (staged / "pair_R1.fastq").read_text().startswith("@mate/1")
    assert (staged / "pair_R2.fastq").read_text().startswith("@mate/2")
    assert mixed.read_text().splitlines()[0] == "@a/1"
    assert clash.read_text().splitlines()[0] == "@same/1"
    assert normalize_single_end_read_ids(staged) == []


def test_interleaved_groups_cli_lists_and_csv_are_equivalent():
    from samovar.seqio import normalize_interleaved_groups
    assert normalize_interleaved_groups(['illumina,bgi', 'BGI']) == ['illumina', 'bgi']
    assert normalize_interleaved_groups('illumina,bgi') == ['illumina', 'bgi']


@pytest.mark.parametrize('headers', [
    ('a/1', 'b/2'), ('a/2', 'a/1'), ('a/1', 'a/1'),
    ('a 2:N:0:1', 'a 1:N:0:1'),
])
def test_interleaved_rejects_wrong_pair_without_publishing(tmp_path, headers):
    from samovar.seqio import deinterleave_marked_groups
    path = tmp_path / 's_illumina.fastq'
    data = ''.join(_record(h, 'AC') for h in headers)
    path.write_text(data)
    with pytest.raises(ValueError, match='not mates'):
        deinterleave_marked_groups(tmp_path, ['illumina'])
    assert path.read_text() == data
    assert not (tmp_path / 's_illumina_R1.fastq').exists()
    assert not (tmp_path / 's_illumina_R2.fastq').exists()


def test_interleaved_rejects_unmatched_group_and_preserves_source(tmp_path):
    from samovar.seqio import deinterleave_marked_groups
    path = tmp_path / 'sample.fastq'
    data = _record('a/1', 'AA') + _record('a/2', 'TT')
    path.write_text(data)
    with pytest.raises(ValueError, match='No FASTQ sample matched'):
        deinterleave_marked_groups(tmp_path, ['illumina'])
    assert path.read_text() == data


def test_interleaved_casava_and_symlink_source(tmp_path):
    from samovar.seqio import deinterleave_marked_groups
    source = tmp_path / 'source.fastq'
    data = _record('read 1:N:0:1', 'AA') + _record('read 2:N:0:1', 'TT')
    source.write_text(data)
    work = tmp_path / 'work'
    work.mkdir()
    (work / 'sample_illumina.fastq').symlink_to(source)
    assert len(deinterleave_marked_groups(work, ['illumina', 'bgi'])) == 2
    assert source.read_text() == data
    assert deinterleave_marked_groups(work, ['illumina']) == []


def test_unmarked_interleaved_fastq_becomes_a_pair(tmp_path):
    from samovar.seqio import deinterleave_unmarked

    paired = tmp_path / "A_illumina.fastq"
    paired.write_text(_record("a/1", "AA") + _record("a/2", "TT"))
    plain = tmp_path / "reads.fastq"
    plain.write_text(_record("r1", "AC") + _record("r2", "GT"))
    same = tmp_path / "dup.fastq"
    same.write_text(_record("a", "AA") + _record("a", "TT"))
    mates = tmp_path / "mates.fastq"
    mates.write_text(_record("a/1", "AA") + _record("a/2", "TT"))
    named = tmp_path / "1_bgi.fastq"
    named.write_text(_record("a", "AA") + _record("a", "TT"))
    uniform = tmp_path / "se.fastq"
    uniform.write_text(_record("a/1", "AA") + _record("b/1", "TT"))

    written = deinterleave_unmarked(tmp_path)
    assert [path.name for path in written] == [
        "1_bgi_R1.fastq", "1_bgi_R2.fastq", "A_illumina_R1.fastq", "A_illumina_R2.fastq",
        "mates_R1.fastq", "mates_R2.fastq",
    ]
    assert (tmp_path / "A_illumina_R1.fastq").read_text() == _record("a/1", "AA")
    assert (tmp_path / "A_illumina_R2.fastq").read_text() == _record("a/2", "TT")
    assert plain.read_text().startswith("@r1")
    assert same.read_text().startswith("@a")
    assert uniform.read_text().startswith("@a/1")
    assert not (tmp_path / "A_illumina.fastq").exists()
    broken = tmp_path / "bad.fastq"
    broken.write_text(_record("a/2", "AA") + _record("a/1", "TT"))
    data = broken.read_text()
    with pytest.raises(ValueError, match="not mates"):
        deinterleave_unmarked(tmp_path)
    assert broken.read_text() == data
    assert not (tmp_path / "bad_R1.fastq").exists()


def test_interleaved_gzip_matches_paired_reads(tmp_path):
    import gzip
    from samovar.seqio import deinterleave_marked_groups, open_text
    left = _record('a/1', 'AC') + _record('b/1', 'TG')
    right = _record('a/2', 'GT') + _record('b/2', 'CA')
    path = tmp_path / 's_bgi.fastq.gz'
    with gzip.open(path, 'wt') as out:
        out.write(_record('a/1', 'AC') + _record('a/2', 'GT') + _record('b/1', 'TG') + _record('b/2', 'CA'))
    deinterleave_marked_groups(tmp_path, ['bgi'])
    with open_text(tmp_path / 's_bgi_R1.fastq.gz') as handle:
        assert handle.read() == left
    with open_text(tmp_path / 's_bgi_R2.fastq.gz') as handle:
        assert handle.read() == right


def test_manifest_working_reads_resolve_generated_and_scoped_names(tmp_path):
    from samovar.seqio import manifest_working_read

    reads = tmp_path / 'trimmed'
    reads.mkdir()
    row = {'sample_id': '1', 'library_id': 'illumina', 'path': str(tmp_path / '1_full_R1.fastq')}
    r1 = reads / '1_full_R1.fastq'
    r2 = reads / '1_full_R2.fastq'
    r1.touch()
    r2.touch()
    assert manifest_working_read(reads, row, 'R1') == r1
    row['path'] = str(tmp_path / '1_full_R2.fastq')
    assert manifest_working_read(reads, row, 'R2') == r2
    scoped = reads / '1__illumina_R2.fastq'
    scoped.touch()
    assert manifest_working_read(reads, row, 'R2') == scoped
    r2.unlink()
    scoped.unlink()
    assert manifest_working_read(reads, row, 'R2') is None
    single = reads / 'single.fastq'
    single.touch()
    row.update(sample_id='sample', path=str(tmp_path / 'single.fastq'))
    assert manifest_working_read(reads, row, 'R1') == single


def test_sorted_single_end_can_be_prepared_again_and_restaged(tmp_path, monkeypatch):
    from samovar.seqio import link_or_copy_reads, normalize_single_end_read_ids, stage_manifest_rows

    src, dst = tmp_path / 'src', tmp_path / 'run/initial'
    src.mkdir()
    original = src / 'sample_R1.fastq'
    original.write_text('@b/1\nT\n+\nI\n@a/1\nA\n+\nI\n')
    link_or_copy_reads(src, dst)
    working, = normalize_single_end_read_ids(dst)
    assert link_or_copy_reads(src, dst, validate_only=True) == 0
    assert link_or_copy_reads(src, dst) == 0
    working.write_text('@a\nA\n+\nI\n@b\nT\n+\nI\n')
    (dst.parent / '.log').mkdir()
    (dst.parent / '.log/samovar.sh').touch()
    assert link_or_copy_reads(src, dst, validate_only=True) == 0
    monkeypatch.setenv('SAMOVAR_REDO', '1')
    assert link_or_copy_reads(src, dst) == 0
    rows = [dict(sample_id='s', library_id='lib', path=original, layout='se')]
    manifest = tmp_path / 'manifest'
    copy, = stage_manifest_rows(rows, manifest)
    copy.unlink()
    copy.write_text(working.read_text())
    assert stage_manifest_rows(rows, manifest) == [copy]
    assert original.read_text().startswith('@b/1')


def test_sorted_manifest_pair_rechecks_both_mates(tmp_path, monkeypatch):
    from samovar.seqio import stage_manifest_rows

    monkeypatch.setenv('SAMOVAR_REDO', '1')
    rows = []
    for mate in ('1', '2'):
        path = tmp_path / f'in{mate}.fastq'
        path.write_text(f'@b/{mate}\nT\n+\nI\n@a/{mate}\nA\n+\nI\n')
        rows.append(dict(sample_id='s', library_id='lib', path=path, layout='pe', mate='R' + mate))
    dst = tmp_path / 'initial'
    copies = stage_manifest_rows(rows, dst)
    for mate, copy in enumerate(copies, 1):
        copy.unlink()
        copy.write_text(f'@a/{mate}\nA\n+\nI\n@b/{mate}\nT\n+\nI\n')
    assert stage_manifest_rows(rows, dst) == copies
    copies[1].write_text(copies[1].read_text().replace('/2', ''))
    with pytest.raises(ValueError, match='refusing to replace'):
        stage_manifest_rows(rows, dst)
