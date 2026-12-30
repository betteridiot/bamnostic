"""Intermediate tests: region queries, counting, coverage, tags and writing BAM files."""

import io
import os
import warnings

import pytest

import bamnostic
from tests import helpers

pytestmark = pytest.mark.intermediate

WINDOWS = [
    ('chr1', 0, 1575),
    ('chr1', 84, 126),
    ('chr1', 500, 501),
    ('chr1', 1000, 1100),
    ('chr2', 0, 50),
    ('chr2', 700, 900),
    ('chr2', 1583, 1584),
]


@pytest.fixture(scope='module')
def example_records():
    return helpers.parse_bam(helpers.read_bytes(bamnostic.example_bam))[2]


@pytest.mark.parametrize('contig, start, stop', WINDOWS)
def test_fetch_matches_brute_force_overlap(
    open_bam, example_bam, example_records, contig, start, stop
):
    bam = open_bam(example_bam)
    found = sorted(
        (r.read_name, r.pos, r.flag) for r in bam.fetch(contig, start, stop)
    )
    expected = helpers.overlapping_names(
        example_records, bam.get_tid(contig), start, stop
    )
    mapped_expected = [item for item in expected if not item[2] & 4]
    mapped_found = [item for item in found if not item[2] & 4]
    assert mapped_found == mapped_expected


@pytest.mark.parametrize('contig, start, stop', WINDOWS)
def test_count_equals_fetch_length(open_bam, example_bam, contig, start, stop):
    bam = open_bam(example_bam)
    assert bam.count(contig, start, stop) == sum(
        1 for _ in bam.fetch(contig, start, stop)
    )


def test_count_with_flag_filter(open_bam, example_bam):
    bam = open_bam(example_bam)
    every_read = bam.count('chr1', 0, 1575)
    filtered = bam.count('chr1', 0, 1575, read_callback='all')
    custom = bam.count(
        'chr1', 0, 1575, read_callback=lambda read: read.mapq >= 60
    )
    assert every_read > filtered > 0 and 0 < custom < every_read
    with pytest.raises(RuntimeError):
        bam.count('chr1', 0, 10, read_callback='unknown')


def test_fetch_argument_forms_agree(open_bam, example_bam):
    bam = open_bam(example_bam)

    def names(*args, **kwargs):
        return [read.read_name for read in bam.fetch(*args, **kwargs)]

    expected = names('chr1', 100, 200)
    assert names(contig='chr1', start=100, stop=200) == expected
    assert names(reference='chr1', start=100, end=200) == expected
    assert names(tid=0, start=100, stop=200) == expected
    assert names('chr1:100-200') == expected
    assert names(region='chr1:100-200') == expected
    assert names(region='chr1\t100\t200') == expected
    assert names('chr1:1,00-2,00') == expected


def test_fetch_whole_contig_without_coordinates(open_bam, example_bam):
    bam = open_bam(example_bam)
    assert bam.count('chr2') == bam.count('chr2', 0, 1584)


def test_fetch_errors(open_bam, example_bam):
    bam = open_bam(example_bam)
    with pytest.raises(KeyError):
        next(bam.fetch('chr10', 1, 10))
    with pytest.raises(ValueError):
        next(bam.fetch('chr1', 1700, 1701))
    assert list(bam.fetch('chr1', 100, 100)) == []


@pytest.mark.parametrize(
    'arguments', [('chr1', 100, 10), ('chr1', -5, 10), ('chr1:100-10',)]
)
def test_malformed_regions_raise_value_error(open_bam, example_bam, arguments):
    bam = open_bam(example_bam)
    with pytest.raises(ValueError):
        next(bam.fetch(*arguments))
    with pytest.raises(ValueError):
        bam.count(*arguments)


@pytest.mark.parametrize(
    'bin_function',
    [
        bamnostic.bai.reg2bin,
        bamnostic.bai.reg2bins,
        bamnostic.csi.reg2bin_csi,
        bamnostic.csi.reg2bins_csi,
    ],
)
def test_index_bin_functions_reject_bad_ranges(bin_function):
    with pytest.raises(ValueError):
        result = bin_function(10, 5)
        list(result) if hasattr(result, '__iter__') else result


def test_one_based_region_strings(open_bam, example_bam):
    bam = open_bam(example_bam)
    assert (
        bam.count('chr1:100-100', one_based=True)
        == bam.count('chr1', 99, 100)
        > 0
    )
    assert bam.count('chr1:100-100') == 0
    assert bam.count('chr1:100-200') == bam.count('chr1', 100, 200)
    assert bam.count('chr1:101-200', one_based=True) == bam.count(
        'chr1', 100, 200
    )
    assert bam.count(region='chr1\t100\t200', one_based=True) == bam.count(
        'chr1', 100, 200
    )
    assert bam.count('chr1', 100, 200, one_based=True) == bam.count(
        'chr1', 100, 200
    )
    one_based = bam.count_coverage(region='chr1:101-150', one_based=True)
    zero_based = bam.count_coverage('chr1', 100, 150)
    assert [list(a) for a in one_based] == [list(a) for a in zero_based]


def test_parse_region_one_based():
    query = bamnostic.utils.parse_region(region='chr1:101-200', one_based=True)
    assert (query.contig, query.start, query.stop) == ('chr1', 100, 200)
    unchanged = bamnostic.utils.parse_region(
        region='chr1\t100\t200', one_based=True
    )
    assert (unchanged.start, unchanged.stop) == (100, 200)
    default = bamnostic.utils.parse_region(region='chr1:101-200')
    assert (default.start, default.stop) == (101, 200)


def test_multiple_iterators_are_independent(open_bam, example_bam):
    bam = open_bam(example_bam)
    expected_chr1 = [
        r.read_name for r in open_bam(example_bam).fetch('chr1', 100, 300)
    ]
    expected_chr2 = [
        r.read_name for r in open_bam(example_bam).fetch('chr2', 100, 300)
    ]
    first = bam.fetch('chr1', 100, 300, multiple_iterators=True)
    second = bam.fetch('chr2', 100, 300, multiple_iterators=True)
    interleaved_chr1, interleaved_chr2 = [], []
    for read_one, read_two in zip(first, second):
        interleaved_chr1.append(read_one.read_name)
        interleaved_chr2.append(read_two.read_name)
    interleaved_chr1.extend(read.read_name for read in first)
    interleaved_chr2.extend(read.read_name for read in second)
    assert (
        interleaved_chr1 == expected_chr1 and interleaved_chr2 == expected_chr2
    )


def test_multiple_iterators_leave_main_cursor_alone(open_bam, example_bam):
    bam = open_bam(example_bam)
    expected = [read.read_name for read in open_bam(example_bam)][:4]
    observed = [next(bam).read_name, next(bam).read_name]
    sum(1 for _ in bam.fetch('chr2', 0, 1584, multiple_iterators=True))
    observed.extend([next(bam).read_name, next(bam).read_name])
    assert observed == expected


def test_multiple_iterators_need_a_path(example_bam):
    with open(example_bam, 'rb') as raw_handle:
        data = raw_handle.read()
    bam = bamnostic.AlignmentFile(example_bam, 'rb')
    bam._handle = io.BytesIO(data)
    with pytest.raises(ValueError):
        next(bam.fetch('chr1', 100, 200, multiple_iterators=True))


def test_index_counts_require_index(open_bam, example_bam):
    bam = open_bam(example_bam, index_filename='not_a_file.bai')
    for attribute in ('mapped', 'unmapped', 'nocoordinate'):
        with pytest.raises(ValueError):
            getattr(bam, attribute)


def test_head_with_multiple_iterators_without_index(open_bam, example_bam):
    bam = open_bam(example_bam, index_filename='not_a_file.bai')
    assert len(bam.head(3, multiple_iterators=True)) == 3


def test_fetch_requires_index(open_bam, example_bam):
    bam = open_bam(example_bam, index_filename='not_a_file.bai')
    assert not bam.has_index()
    with pytest.raises(ValueError):
        next(bam.fetch('chr1', 1, 10))


def test_index_statistics(open_bam, example_bam):
    bam = open_bam(example_bam)
    assert bam.get_index_stats() == [(1446, 18, 1464), (1789, 17, 1806)]
    assert bam.mapped == 1446 + 1789
    assert bam.unmapped == 18 + 17 + (bam.nocoordinate or 0)


def test_count_coverage_shapes_and_totals(open_bam, example_bam):
    bam = open_bam(example_bam)
    adenine, cytosine, guanine, thymine = bam.count_coverage('chr1', 100, 150)
    assert len(adenine) == len(thymine) == 50
    whole = bam.count_coverage(
        'chr1', 0, 1575, quality_threshold=0, read_callback='nofilter'
    )
    assert sum(sum(bases) for bases in whole) > 0
    assert [list(a) for a in bam.count_coverage(region='chr1:100-150')] == [
        list(a) for a in (adenine, cytosine, guanine, thymine)
    ]


def test_tags_round_trip_types(open_bam, example_bam):
    for read in open_bam(example_bam):
        for tag, value, value_type in read.get_tags(with_value_type=True):
            assert read.get_tag(tag) == value
            assert read.get_tag(tag, with_value_type=True) == (
                value,
                value_type,
            )
    with pytest.raises(KeyError):
        read.get_tag('ZZ')


def test_cigar_views_agree(open_bam, example_bam):
    for read in open_bam(example_bam):
        if read.cigartuples is None:
            continue
        rebuilt = ''.join(
            '{}{}'.format(length, 'MIDNSHP=X'[op])
            for op, length in read.cigartuples
        )
        assert rebuilt == read.cigarstring
        span = sum(
            length for op, length in read.cigartuples if op in (0, 2, 3, 7, 8)
        )
        assert (
            read.reference_end - read.reference_start
            == span
            == read.reference_length
        )


def test_mate_lookup(open_bam, example_bam):
    bam = open_bam(example_bam)
    read = next(
        r
        for r in bam.fetch('chr1', 100, 200)
        if r.is_paired and not r.mate_is_unmapped and r.next_refID == r.refID
    )
    mate = bam.mate(read)
    assert mate.read_name == read.read_name and mate.pos == read.next_pos
    assert mate.is_read1 != read.is_read1


def test_roundtrip_through_bamwriter(open_bam, example_bam, work_dir):
    target = os.path.join(work_dir, 'copy.bam')
    source = open_bam(example_bam)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        writer = bamnostic.AlignmentFile(target, 'wb', copy_header=source)
        for read in open_bam(example_bam):
            writer.write(read)
        writer.close()
    original = helpers.parse_bam(helpers.read_bytes(example_bam))
    copied = helpers.parse_bam(helpers.read_bytes(target))
    assert copied[1:] == original[1:]
    assert copied[0].rstrip(b'\x00') == original[0].rstrip(b'\x00')
    assert helpers.read_bytes(target).endswith(helpers.BGZF_EOF)


def test_filtered_write_like_issue_42(open_bam, example_bam, work_dir):
    target = os.path.join(work_dir, 'filtered.bam')
    source = open_bam(example_bam)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        output = bamnostic.bam.BamWriter(target, mode='wb', copy_header=source)
        kept = 0
        for read in open_bam(example_bam):
            if (
                read.query_qualities is not None
                and min(read.query_qualities) >= 10
            ):
                read.to_bam(output)
                kept += 1
        output.close()
    assert len(helpers.parse_bam(helpers.read_bytes(target))[2]) == kept > 0


def test_writer_header_from_reference_lists(work_dir):
    target = os.path.join(work_dir, 'refs.bam')
    writer = bamnostic.bam.BamWriter(
        target,
        mode='wb',
        header=b'@HD\tVN:1.6\n',
        reference_names=['chrA', 'chrB'],
        reference_lengths=[1000, 2000],
    )
    writer.close()
    text, references, records = helpers.parse_bam(helpers.read_bytes(target))
    assert references == [('chrA', 1000), ('chrB', 2000)]
    assert b'@SQ\tSN:chrA\tLN:1000' in text and records == []


def test_writer_rejects_mismatched_reference_lists(work_dir):
    with pytest.raises(IOError):
        bamnostic.bam.BamWriter(
            os.path.join(work_dir, 'x.bam'),
            mode='wb',
            reference_names=['chrA'],
            reference_lengths=[1, 2],
        )


def test_exclusive_mode_refuses_existing_file(work_dir):
    target = os.path.join(work_dir, 'exists.bam')
    helpers.write_bytes(target, b'')
    with pytest.raises(OSError):
        bamnostic.bam.BamWriter(target, mode='xb')


def test_append_mode_keeps_valid_file(open_bam, example_bam, work_dir):
    target = os.path.join(work_dir, 'append.bam')
    source = open_bam(example_bam)
    first = next(open_bam(example_bam))
    writer = bamnostic.AlignmentFile(target, 'wb', copy_header=source)
    writer.write(first)
    writer.close()
    appender = bamnostic.bam.BamWriter(target, mode='ab')
    appender.write(first)
    appender.close()
    raw = helpers.read_bytes(target)
    assert raw.endswith(helpers.BGZF_EOF) and raw.count(helpers.BGZF_EOF) == 1
    assert len(helpers.parse_bam(raw)[2]) == 2


def test_writer_to_file_object():
    buffer = io.BytesIO()
    writer = bamnostic.bam.BamWriter(
        buffer,
        mode='wb',
        header=b'@HD\tVN:1.6\n',
        reference_names=['chrA'],
        reference_lengths=[10],
    )
    writer.flush()
    assert helpers.decompress_bgzf(buffer.getvalue()).startswith(b'BAM\x01')
