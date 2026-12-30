import bz2
import gzip
import re
from argparse import Namespace
from io import StringIO
from pathlib import Path

import pytest

import batch_launcher


def read_fragments(directory, base="fragment", suffix=".in"):
    fragment_paths = sorted(directory.glob(f"{base}*{suffix}"))
    return [path.read_text() for path in fragment_paths]


@pytest.mark.parametrize("suffix", [".gz", ".bz2"])
def test_guess_compressed_table_type(suffix):
    assert batch_launcher.getTypeFromFileName("data.tsv" + suffix) is batch_launcher.TABLE


@pytest.mark.parametrize("suffix, opener", [("", open), (".gz", gzip.open), (".bz2", bz2.open)])
def test_fragment_table_as_text(tmp_path, suffix, opener):
    path = str(tmp_path / ("data.tsv" + suffix))
    with opener(path, "wt") as stream:
        stream.write("id\tvalue\na\t1\nb\t2\n")

    chunk = batch_launcher.getSizePerChunk(path, 2, batch_launcher.TABLE)
    count = batch_launcher.fragmentInputBySize(
        path, str(tmp_path), chunk, batch_launcher.TABLE, "fragment", splitOnSize=False,
    )
    assert count == 2
    assert read_fragments(tmp_path) == ["id\tvalue\na\t1\n", "b\t2\n"]


def test_keep_single_compressed_fragment_as_plain_text(tmp_path):
    for suffix, opener in [(".gz", gzip.open), (".bz2", bz2.open)]:
        path = str(tmp_path / ("data.tsv" + suffix))
        content = "format\tvalue\n" + suffix + "\t1\n"
        with opener(path, "wt") as stream:
            stream.write(content)

        options = batch_launcher.set_up_cmd_parser().parse_args(["-K", "-N", "1"])
        assert batch_launcher.fragmentInput(path, options, "chunk") == 1
        assert options.fragSuff == ".tsv"
        assert read_fragments(Path(options.frag_dir), "chunk", ".tsv") == [content]


@pytest.mark.parametrize("suffix, opener", [(".gz", gzip.open), (".bz2", bz2.open)])
@pytest.mark.parametrize("plain_first", [False, True])
def test_retained_fragments_do_not_cross_inputs(tmp_path, suffix, opener, plain_first):
    compressed = tmp_path / ("data.tsv" + suffix)
    plain = tmp_path / (compressed.name + ".tsv")
    with opener(compressed, "wt") as stream:
        stream.write("compressed\t1\n")
    plain.write_text("plain\t2\n")

    inputs = [(compressed, "compressed\t1\n"), (plain, "plain\t2\n")]
    if plain_first:
        inputs.reverse()
    # Revisit both inputs after the caches have been populated.
    for path, expected in inputs * 2:
        options = batch_launcher.set_up_cmd_parser().parse_args(["-K", "-C", "1"])
        assert batch_launcher.fragmentInput(str(path), options, "chunk") == 1
        assert read_fragments(Path(options.frag_dir), "chunk", ".tsv") == [expected]


def test_ignore_ambiguous_legacy_cache(tmp_path):
    path = tmp_path / "data.tsv.gz"
    with gzip.open(path, "wt") as stream:
        stream.write("compressed\t1\n")
    # The old cache key also belonged to the plain file data.tsv.gz.tsv.
    legacy = tmp_path / ".batch_launcher" / path.name / "chunk_1"
    legacy.mkdir(parents=True)
    (legacy / "chunk00001.tsv").write_text("plain\t2\n")

    options = batch_launcher.set_up_cmd_parser().parse_args(["-K", "-C", "1"])
    assert batch_launcher.fragmentInput(str(path), options, "chunk") == 1
    assert read_fragments(Path(options.frag_dir), "chunk", ".tsv") == ["compressed\t1\n"]


def test_fasta_record_sizer_counts_sequence_bases_only():
    record = [">read-1\n", " AC \n", "GT\n"]

    assert batch_launcher.fastaRecordSizer(record) == 4


def test_fastq_record_sizer_counts_sequence_not_quality():
    record = ["@read-1\n", "ACGT\n", "+read-1\n", "!!!!\n"]

    assert batch_launcher.fastqRecordSizer(record) == 4


def test_fragmenting_fasta_preserves_records_and_content(tmp_path):
    fasta = (
        ">read-1\nAAA\n"
        ">read-2\nCCCC\n"
        ">read-3\nGGGGG\n"
    )
    file_type = batch_launcher.FragmentableFileType(
        "fasta",
        sepRE=re.compile(r"^>"),
        sizer=batch_launcher.fastaRecordSizer,
    )

    fragment_count = batch_launcher.fragmentInputStreamBySize(
        StringIO(fasta), str(tmp_path), chunk=4, fileType=file_type,
        frag_base="fragment",
    )
    fragments = read_fragments(tmp_path)

    assert fragment_count == 3
    assert fragments == [
        ">read-1\nAAA\n",
        ">read-2\nCCCC\n",
        ">read-3\nGGGGG\n",
    ]
    assert "".join(fragments) == fasta


def test_fragmenting_by_record_count_keeps_records_whole(tmp_path):
    fasta = ">read-1\nA\n>read-2\nC\n>read-3\nG\n>read-4\nT\n>read-5\nN\n"
    file_type = batch_launcher.FragmentableFileType(
        "fasta", sepRE=re.compile(r"^>")
    )

    fragment_count = batch_launcher.fragmentInputStreamBySize(
        StringIO(fasta), str(tmp_path), chunk=2, fileType=file_type,
        frag_base="fragment", splitOnSize=False,
    )
    fragments = read_fragments(tmp_path)

    assert fragment_count == 3
    assert [fragment.count(">") for fragment in fragments] == [2, 2, 1]
    assert "".join(fragments) == fasta


def test_fragmenting_single_record_writes_one_fragment(tmp_path):
    fasta = ">only-read\nACGT\n"
    file_type = batch_launcher.FASTA

    fragment_count = batch_launcher.fragmentInputStreamBySize(
        StringIO(fasta), str(tmp_path), chunk=100, fileType=file_type,
        frag_base="fragment",
    )

    assert fragment_count == 1
    assert read_fragments(tmp_path) == [fasta]


def test_get_file_type_rejects_conflicting_split_options():
    options = Namespace(
        pattern=r"^>",
        numLines=4,
        infileType=None,
    )

    with pytest.raises(Exception, match="Conflicting options"):
        batch_launcher.getFileType(options, "reads.fasta")


def test_option_hashes_map_positional_and_flagged_arguments():
    options = Namespace(
        inputFlag="2",
        outputFlags=["-o", "4"],
        threadsFlag="-t",
        prefixFlag=None,
        rel_paths=["-d"],
    )

    positional_args, flagged_args = batch_launcher.getOptionHashes(options)

    assert positional_args == {2: "in", 4: "out"}
    assert flagged_args == {
        "-o": "out",
        "-t": "threads",
        "-d": "rel",
    }


def test_local_execution_is_the_default():
    options = batch_launcher.set_up_cmd_parser().parse_args([])

    assert options.queue == batch_launcher.LOCAL
