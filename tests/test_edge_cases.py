"""Regression tests for single-cell, long-read and writer edge cases.

The fixture ``tests/data/fixture.bam`` was produced with htslib (pysam) by
``tests/data/make_edge_cases_fixture.py``. Expected values are htslib's own
answers for the same file, so these tests pin bamnostic to the reference
implementation without needing pysam at test time.
"""

import io
import os
import shutil
import tempfile
import warnings

import pytest

import bamnostic as bs

pytestmark = pytest.mark.advanced

FIXTURE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), 'data', 'fixture.bam'
)


@pytest.fixture
def bam():
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        handle = bs.AlignmentFile(FIXTURE, 'rb')
    yield handle
    handle.close()


def read_by_name(handle, read_name):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        fresh_handle = bs.AlignmentFile(FIXTURE, 'rb')
    for read in fresh_handle:
        if read.read_name == read_name:
            return read
    raise AssertionError('read {} not found'.format(read_name))


def names_in(handle, *arguments, **keywords):
    return sorted(
        read.read_name for read in handle.fetch(*arguments, **keywords)
    )


def test_header_comment_without_colon_and_colon_values(bam):
    assert bam.header['CO'][0] == 'free text comment without any colon'
    assert bam.header['PG'][0]['CL'] == 'minimap2 -ax splice:hq ref.fa x:y.fq'
    sequences = bam.header['SQ']
    assert sequences[0] == {
        'SN': '1',
        'LN': 300000,
        'UR': 'file:///refs/GRCh38.fa',
    }
    assert sequences[2]['SN'] == 'HLA-A*01:01:01:01'


def test_iteration_survives_single_aligned_base(bam):
    names = [read.read_name for read in bam]
    assert 'one_aligned_base' in names
    assert len(names) == 16


@pytest.mark.parametrize(
    'read_name, reference_end',
    [
        ('spliced_sc', 11100),
        ('softclip', 20070),
        ('secondary_noseq', 30100),
        ('one_aligned_base', 40001),
        ('long_read_cg', 120000),
        ('unmapped_placed', None),
    ],
)
def test_reference_end_from_cigar(bam, read_name, reference_end):
    assert read_by_name(bam, read_name).reference_end == reference_end


@pytest.mark.parametrize(
    'read_name, start, end',
    [
        ('softclip', 30, 100),
        ('spliced_sc', 0, 100),
        ('one_aligned_base', 99, 100),
        ('secondary_noseq', 0, 100),
        ('long_read_cg', 0, 35000),
        ('unplaced_0', 0, 30),
    ],
)
def test_query_alignment_bounds(bam, read_name, start, end):
    read = read_by_name(bam, read_name)
    assert (read.query_alignment_start, read.query_alignment_end) == (
        start,
        end,
    )


def test_long_cigar_from_cg_tag(bam):
    read = read_by_name(bam, 'long_read_cg')
    assert len(read.cigartuples) == 70000
    assert 'CG' not in read.tags


def test_missing_qualities_and_sequence(bam):
    assert read_by_name(bam, 'qual_star').query_qualities is None
    secondary = read_by_name(bam, 'secondary_noseq')
    assert secondary.query_qualities is None
    assert secondary.query_length == 0


def test_unplaced_reads_have_no_reference(bam):
    assert read_by_name(bam, 'unplaced_0').reference_name == '*'


def test_sam_text_for_typed_tags_and_mate(bam):
    fields = str(read_by_name(bam, 'typed_tags')).split('\t')
    assert 'XH:H:1AE301' in fields
    assert 'Xc:B:c,-1,2,-3' in fields
    assert 'XI:B:I,4000000000' in fields
    mate_fields = str(read_by_name(bam, 'mate_on_chr2')).split('\t')
    assert mate_fields[6] == 'chr2'


@pytest.mark.parametrize(
    'arguments, expected',
    [
        (('1', 5000, 6000), ['spliced_sc']),
        (('1', 20075, 20090), []),
        (('1', 30050, 30060), ['secondary_noseq']),
        (('1', 100000, 100010), ['long_read_cg']),
        (('1', 230000, 230001), ['mate_on_chr2', 'unmapped_placed']),
        (('chr2',), ['mate_on_chr2']),
        (('HLA-A*01:01:01:01', 0, 4000), ['hla_read']),
        (('*',), ['unplaced_0', 'unplaced_1', 'unplaced_2']),
    ],
)
def test_fetch_overlap_matches_htslib(bam, arguments, expected):
    assert names_in(bam, *arguments) == expected


def test_region_strings_with_special_contigs_and_commas(bam):
    assert names_in(bam, region='{HLA-A*01:01:01:01}:0-4000') == ['hla_read']
    assert names_in(bam, region='1:229,990-230,010') == [
        'ends_at_query_start',
        'mate_on_chr2',
        'unmapped_placed',
    ]


def test_index_statistics_match_htslib(bam):
    assert (bam.mapped, bam.unmapped, bam.nocoordinate) == (12, 4, 3)


def test_count_coverage_tolerates_n_bases(bam):
    counts = bam.count_coverage(
        '1', 200000, 201000, quality_threshold=0, read_callback='nofilter'
    )
    assert [sum(base_counts) for base_counts in counts] == [199, 216, 189, 196]


def test_mate_lookup(bam):
    for read in bam.fetch('1', 230000, 230001):
        if read.read_name == 'mate_on_chr2':
            assert bam.mate(read).reference_name == 'chr2'


def test_write_filtered_reads_roundtrip():
    work_dir = tempfile.mkdtemp()
    try:
        target = os.path.join(work_dir, 'filtered.bam')
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            source = bs.AlignmentFile(FIXTURE, 'rb')
            output = bs.AlignmentFile(target, 'wb', copy_header=source)
            for read in bs.AlignmentFile(FIXTURE, 'rb'):
                output.write(read)
            output.close()
            copied = bs.AlignmentFile(target, 'rb')
            assert copied.header == source.header
            assert [str(read) for read in copied] == [
                str(read) for read in bs.AlignmentFile(FIXTURE, 'rb')
            ]
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


def test_writer_header_from_reference_lists_and_file_object():
    buffer = io.BytesIO()
    writer = bs.bam.BamWriter(
        buffer,
        mode='wb',
        header=b'@HD\tVN:1.6\n',
        reference_names=['chrA'],
        reference_lengths=[1000],
    )
    writer.flush()
    assert len(buffer.getvalue()) > 28


def test_writer_without_header(work_dir):
    """Issue #42: a writer opened without a header used to write no header at all."""
    from bamnostic.bam import BamWriter
    from bamnostic.records import encode_record

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        reads = list(bs.AlignmentFile(bs.example_bam, 'rb').head(3))
    placed = os.path.join(work_dir, 'placed.bam')
    writer = BamWriter(placed)
    with pytest.raises(ValueError, match='header defines 0 reference'):
        writer.write(reads[0])
    writer.close()

    unplaced = os.path.join(work_dir, 'unplaced.bam')
    writer = BamWriter(unplaced)
    for number in range(3):
        writer.write(
            encode_record(
                b'raw' + str(number).encode('ascii'),
                4,
                -1,
                -1,
                0,
                [],
                -1,
                -1,
                0,
                'ACGT',
            )
        )
    writer.close()
    assert [
        read.read_name
        for read in bs.AlignmentFile(unplaced, 'rb', check_sq=False)
    ] == ['raw0', 'raw1', 'raw2']

    late = os.path.join(work_dir, 'late.bam')
    writer = BamWriter(late)
    writer.write_header(copy_header=bs.example_bam)
    for read in reads:
        writer.write(read)
    writer.close()
    assert [str(read) for read in bs.AlignmentFile(late, 'rb')] == [
        str(read) for read in reads
    ]

    empty = os.path.join(work_dir, 'empty.bam')
    BamWriter(empty).close()
    assert list(bs.AlignmentFile(empty, 'rb', check_sq=False)) == []


class _NotPlainInt(int):
    """Stands in for Python 2's `long`: an integer whose type is not `int`.

    Windows Python 2 (32- or 64-bit) has a 32-bit C long, so every 64-bit virtual offset
    it unpacks is a `long`. Code that tests `type(x) == int` then misbehaves there only.
    """


def test_index_values_that_are_not_plain_ints(monkeypatch):
    """Regression: a one-window linear index failed on Windows Python 2 (AppVeyor)."""
    from bamnostic import bai

    original = bai.unpack

    def as_windows_python2(value):
        if isinstance(value, int) and not isinstance(value, bool):
            return _NotPlainInt(value)
        return value

    def unpack_like_windows_python2(fmt, _io, is_array=False):
        out = original(fmt, _io, is_array)
        if isinstance(out, tuple):
            return tuple(as_windows_python2(value) for value in out)
        return as_windows_python2(out)

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        expected = [
            read.read_name
            for read in bs.AlignmentFile(bs.example_bam, 'rb').fetch(
                'chr1', 100, 200
            )
        ]
        monkeypatch.setattr(bai, 'unpack', unpack_like_windows_python2)
        handle = bs.AlignmentFile(
            bs.example_bam, 'rb', index_filename=bs.example_bam + '.bai'
        )
        assert [
            read.read_name for read in handle.fetch('chr1', 100, 200)
        ] == expected
        assert handle.count('chr2', 0, 1000) > 0
