"""Tests for CRAM reading: records decoded by bamnostic must equal htslib's.

``tests/data/cram`` holds CRAM files written by htslib (via pysam) from simulated read
pairs and edge cases (see ``make_cram_corpus.py``), the reference they were written
against, and ``expected_reads.json.gz``: every read as pysam decodes it, in SAM text.
"""

import gzip
import io
import json
import os
import warnings

import pytest

import bamnostic

from bamnostic import cram, cram_encodings, fasta
from tests import helpers

pytestmark = pytest.mark.advanced

CRAM_DIR = os.path.join(helpers.DATA_DIR, 'cram')
REFERENCE = os.path.join(CRAM_DIR, 'ref.fa')


def expected_reads():
    with gzip.open(
        os.path.join(CRAM_DIR, 'expected_reads.json.gz'), 'rb'
    ) as handle:
        return json.loads(handle.read().decode('utf-8'))


EXPECTED = expected_reads()


def same_read(observed, expected):
    observed_fields, expected_fields = observed.split('\t'), expected.split(
        '\t'
    )
    return observed_fields[:11] == expected_fields[:11] and sorted(
        observed_fields[11:]
    ) == sorted(expected_fields[11:])


@pytest.mark.parametrize('filename', sorted(EXPECTED))
def test_cram_reads_match_htslib(filename):
    reader = cram.CramReader(
        os.path.join(CRAM_DIR, filename), reference_filename=REFERENCE
    )
    observed = [str(read) for read in reader]
    assert len(observed) == len(EXPECTED[filename])
    mismatches = [
        index
        for index, (got, want) in enumerate(zip(observed, EXPECTED[filename]))
        if not same_read(got, want)
    ]
    assert mismatches == []


def test_cram_header_and_references():
    reader = cram.CramReader(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'), reference_filename=REFERENCE
    )
    assert reader.references == ('chr1', 'chr2', 'HLA-A*01:01:01:01')
    assert reader.lengths == (40000, 30000, 3000)
    assert [entry['ID'] for entry in reader.header['RG']] == ['g1', 'g2']
    assert (
        reader.get_tid('chr2') == 1
        and reader.get_reference_name(2) == 'HLA-A*01:01:01:01'
    )
    assert reader.has_eof()
    with pytest.raises(KeyError):
        reader.get_tid('chrZ')


def test_cram_reads_are_aligned_segments():
    reader = cram.CramReader(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'), reference_filename=REFERENCE
    )
    paired = [
        read
        for read in reader
        if read.is_paired
        and not read.is_unmapped
        and not read.mate_is_unmapped
        and read.next_refID == read.refID
    ]
    assert paired and all(read.reference_end > read.pos for read in paired)
    assert any(read.tlen > 0 for read in paired) and any(
        read.tlen < 0 for read in paired
    )
    assert all(read.get_tag('RG') in ('g1', 'g2') for read in paired)


def test_long_cigar_read():
    reader = cram.CramReader(
        os.path.join(CRAM_DIR, 'long_cigar_v30.cram'),
        reference_filename=REFERENCE,
    )
    long_read = next(read for read in reader if read.read_name == 'long_cigar')
    assert (
        len(long_read.cigartuples) == 70000
        and long_read.reference_end == 100 + 35000
    )


def test_reference_free_cram_needs_no_reference():
    reader = cram.CramReader(os.path.join(CRAM_DIR, 'no_ref.cram'))
    assert len(list(reader)) == len(EXPECTED['no_ref.cram'])


def test_reference_required_when_missing():
    reader = cram.CramReader(os.path.join(CRAM_DIR, 'pairs_v30.cram'))
    for entry in reader.header['SQ']:
        entry['UR'] = 'file:///nonexistent/reference.fa'
    with pytest.raises(ValueError):
        list(reader)


def test_reference_found_through_sq_ur(work_dir):
    reader = cram.CramReader(os.path.join(CRAM_DIR, 'pairs_v30.cram'))
    for entry in reader.header['SQ']:
        entry['UR'] = 'file://' + REFERENCE
    assert len(list(reader)) == len(EXPECTED['pairs_v30.cram'])


def test_wrong_reference_fails_md5(work_dir):
    wrong = os.path.join(work_dir, 'wrong.fa')
    with open(REFERENCE) as source, open(wrong, 'w') as target:
        target.write(source.read().replace('ACGT', 'TTTT', 50))
    reader = cram.CramReader(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'), reference_filename=wrong
    )
    with pytest.raises(ValueError):
        list(reader)
    lenient = cram.CramReader(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'),
        reference_filename=wrong,
        ignore_md5=True,
    )
    assert len(list(lenient)) == len(EXPECTED['pairs_v30.cram'])


def test_decode_md_option():
    plain = cram.CramReader(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'),
        reference_filename=REFERENCE,
        decode_md=False,
    )
    assert not any('MD:Z:' in str(read) for read in plain)


def test_not_a_cram_file():
    with pytest.raises(ValueError):
        cram.CramReader(io.BytesIO(b'BAM\x01' + b'\x00' * 40))


def test_fasta_matches_samtools_faidx(work_dir):
    expected = json.load(open(os.path.join(CRAM_DIR, 'fasta_expected.json')))
    with fasta.FastaFile(REFERENCE) as indexed:
        for contig, start, end, bases in expected['regions']:
            assert indexed.fetch(contig, start, end) == bases
        assert indexed.fetch(region='chr1:1-10') == indexed.fetch(
            'chr1', 0, 10
        )
        assert indexed.references == ('chr1', 'chr2', 'HLA-A*01:01:01:01')
        assert len(indexed.md5('chr2')) == 32
    unindexed = os.path.join(work_dir, 'copy.fa')
    with open(REFERENCE) as source, open(unindexed, 'w') as target:
        target.write(source.read())
    with fasta.FastaFile(unindexed) as built:
        assert [
            built.fetch(c, s, e) for c, s, e, _ in expected['regions']
        ] == [bases for _, _, _, bases in expected['regions']]
    with pytest.raises(KeyError):
        fasta.FastaFile(REFERENCE).fetch('chrZ')


@pytest.mark.parametrize(
    'raw, expected',
    [
        (b'\x03\x04\x01\x05\x01\x00', 5),
        (b'\x06\x02\x00\x03', None),
    ],
)
def test_encoding_parsing(raw, expected):
    encoding, end = cram_encodings.parse_encoding(raw, 0)
    assert end == len(raw)
    if expected is not None:
        assert (
            encoding.read_int(cram_encodings.DecodingContext(b'', {}))
            == expected
        )
    else:
        assert (
            encoding.read_int(cram_encodings.DecodingContext(b'\xa0', {})) == 5
        )


def test_huffman_canonical_codes():
    encoding = cram_encodings.HuffmanEncoding(
        [ord('A'), ord('B'), ord('C'), ord('D'), ord('E'), ord('F')],
        [1, 3, 3, 3, 4, 4],
    )
    bits = '0' + '100' + '101' + '1110' + '1111'
    padded = bits + '0' * (-len(bits) % 8)
    data = bytes(
        bytearray(
            int(padded[index : index + 8], 2)
            for index in range(0, len(padded), 8)
        )
    )
    context = cram_encodings.DecodingContext(data, {})
    assert [chr(encoding.read_int(context)) for _ in range(5)] == [
        'A',
        'B',
        'C',
        'E',
        'F',
    ]


def test_subexponential_and_gamma_codes():
    subexp = cram_encodings.SubexponentialEncoding(0, 1)
    context = cram_encodings.DecodingContext(
        bytes(bytearray([0b00110000])), {}
    )
    assert [subexp.read_int(context) for _ in range(2)] == [0, 4]
    gamma = cram_encodings.GammaEncoding(0)
    context = cram_encodings.DecodingContext(
        bytes(bytearray([0b10100110, 0b00000000])), {}
    )
    assert [gamma.read_int(context) for _ in range(3)] == [1, 2, 3]


def test_unsupported_encodings():
    with pytest.raises(ValueError):
        cram_encodings.parse_encoding(b'\x02\x02\x00\x01', 0)
    with pytest.raises(ValueError):
        cram_encodings.parse_encoding(b'\x2a\x00', 0)


FETCH_EXPECTED = json.load(open(os.path.join(CRAM_DIR, 'expected_fetch.json')))


def open_indexed(filename):
    return cram.CramReader(
        os.path.join(CRAM_DIR, filename), reference_filename=REFERENCE
    )


@pytest.mark.parametrize('filename', sorted(FETCH_EXPECTED))
def test_indexed_fetch_matches_htslib(filename):
    reader = open_indexed(filename)
    assert reader.has_index() and reader.seekable()
    for contig, start, stop, expected in FETCH_EXPECTED[filename]['windows']:
        observed = [
            '{}/{}/{}'.format(read.read_name, read.flag, read.pos)
            for read in reader.fetch(contig, start, stop)
        ]
        assert observed == expected, (contig, start, stop)
    assert [read.read_name for read in reader.fetch('*')] == FETCH_EXPECTED[
        filename
    ]['unplaced']


def test_inherited_query_methods():
    reader = open_indexed('pairs_v30.cram')
    assert reader.count('chr1', 0, 40000) == len(list(reader.fetch('chr1')))
    assert reader.count('chr1:1001-2000', one_based=True) == reader.count(
        'chr1', 1000, 2000
    )
    coverage = reader.count_coverage(
        'chr2', 1000, 1200, quality_threshold=0, read_callback='nofilter'
    )
    assert len(coverage) == 4 and all(len(bases) == 200 for bases in coverage)
    embedded = open_indexed('embed_ref.cram').count_coverage(
        'chr2', 1000, 1200, quality_threshold=0, read_callback='nofilter'
    )
    assert [list(bases) for bases in coverage] == [
        list(bases) for bases in embedded
    ]
    first = reader.fetch('chr1', 0, 20000, multiple_iterators=True)
    second = reader.fetch('chr2', 0, 20000, multiple_iterators=True)
    assert (next(first).reference_name, next(second).reference_name) == (
        'chr1',
        'chr2',
    )
    mate_source = next(
        read
        for read in reader.fetch('chr1')
        if read.is_paired
        and not read.mate_is_unmapped
        and read.next_refID == read.refID
    )
    mate = reader.mate(mate_source)
    assert (
        mate.read_name == mate_source.read_name
        and mate.pos == mate_source.next_pos
    )
    assert [read.read_name for read in reader.head(3)] == [
        read.read_name for read in open_indexed('pairs_v30.cram')
    ][:3]


def test_index_statistics_and_missing_index():
    reader = open_indexed('pairs_v30.cram')
    for attribute in ('mapped', 'unmapped', 'nocoordinate'):
        with pytest.raises(ValueError):
            getattr(reader, attribute)
    with pytest.raises(ValueError):
        reader.get_index_stats()
    unindexed = cram.CramReader(
        os.path.join(CRAM_DIR, 'unsorted_multiref.cram'),
        reference_filename=REFERENCE,
    )
    assert not unindexed.has_index()
    with pytest.raises(ValueError):
        next(unindexed.fetch('chr1', 0, 100))
    with pytest.raises(IOError):
        cram.CramReader(
            os.path.join(CRAM_DIR, 'unsorted_multiref.cram'),
            require_index=True,
        )


def test_malformed_regions():
    reader = open_indexed('pairs_v30.cram')
    with pytest.raises(ValueError):
        next(reader.fetch('chr1', 500, 100))
    with pytest.raises(KeyError):
        next(reader.fetch('chrZ', 0, 10))


def test_truncated_cram(work_dir):
    truncated = os.path.join(work_dir, 'truncated.cram')
    helpers.write_bytes(
        truncated,
        helpers.read_bytes(os.path.join(CRAM_DIR, 'pairs_v30.cram'))[:-38],
    )
    with pytest.raises(Exception):
        cram.CramReader(truncated, reference_filename=REFERENCE)
    lenient = cram.CramReader(
        truncated, reference_filename=REFERENCE, ignore_truncation=True
    )
    assert lenient.references[0] == 'chr1'


def test_crai_parsing():
    from bamnostic import crai

    index = crai.CraiIndex.from_file(
        os.path.join(CRAM_DIR, 'pairs_small_slices.cram.crai')
    )
    assert len(index.entries) > 2
    assert (
        index.query(0, 0, 40000)
        and index.query(2, 0, 3000)
        and not index.query(2, 0, 10)
    )
    assert index.query(7, 0, 10) == []
    assert index.unplaced_slices()
    with pytest.raises(ValueError):
        crai.CraiIndex.from_bytes(helpers.gzip_bytes(b'0\t1\t2\n'))


def test_crai_entry_overlap_boundaries():
    """A slice at 1-based 101-200 covers zero-based positions 100 to 199."""
    from bamnostic.crai import CraiEntry

    entry = CraiEntry(0, 101, 100, 0, 0, 0)
    assert not entry.overlaps(0, 100)
    assert entry.overlaps(0, 101)
    assert entry.overlaps(199, 300)
    assert not entry.overlaps(200, 300)
    assert entry.overlaps(150, 151)


def test_crai_query_returns_exactly_the_overlapping_run():
    from bamnostic.crai import CraiEntry, CraiIndex

    entries = [
        CraiEntry(0, 1, 100, 1000, 10, 50),
        CraiEntry(0, 101, 100, 2000, 10, 50),
        CraiEntry(0, 201, 100, 3000, 10, 50),
        CraiEntry(0, 301, 100, 4000, 10, 50),
    ]
    index = CraiIndex(entries)
    assert [entry.container_offset for entry in index.query(0, 150, 250)] == [
        2000,
        3000,
    ]
    assert [entry.container_offset for entry in index.query(0, 0, 1)] == [1000]
    assert index.query(0, 500, 600) == []


def test_crai_query_decodes_each_slice_once():
    """In a multi-reference slice a reference can appear in several runs: one decode only."""
    from bamnostic.crai import CraiEntry, CraiIndex

    shared = dict(container_offset=1000, slice_offset=10, size=500)
    entries = [
        CraiEntry(0, 1, 50, **shared),
        CraiEntry(1, 1, 50, **shared),
        CraiEntry(0, 60, 40, **shared),
        CraiEntry(-1, 0, 1, 7000, 10, 20),
        CraiEntry(-1, 0, 1, 8000, 10, 20),
    ]
    index = CraiIndex(entries)
    assert [entry.slice_key for entry in index.query(0, 0, 100)] == [
        (1000, 10)
    ]
    assert [entry.container_offset for entry in index.unplaced_slices()] == [
        7000,
        8000,
    ]


def test_crai_parsing_details():
    from bamnostic import crai

    text = b'0\t1\t100\t1000\t10\t55\n\n1\t5\t20\t2000\t12\t66\n'
    index = crai.CraiIndex.from_bytes(helpers.gzip_bytes(text))
    assert [
        (
            entry.reference_id,
            entry.start,
            entry.span,
            entry.container_offset,
            entry.slice_offset,
            entry.size,
        )
        for entry in index.entries
    ] == [(0, 1, 100, 1000, 10, 55), (1, 5, 20, 2000, 12, 66)]
    with pytest.raises(ValueError, match='has 3 columns'):
        crai.CraiIndex.from_bytes(helpers.gzip_bytes(b'0\t1\t2\n'))


def test_cram_version_2_1():
    """htslib can still write CRAM 2.1; bamnostic reads it like the BAM it came from."""
    cram21 = cram.CramReader(
        os.path.join(CRAM_DIR, 'example_v21.cram'),
        reference_filename=bamnostic.example_fasta,
    )
    assert (cram21.major_version, cram21.minor_version) == (2, 1)

    def without_generated_tags(line):
        fields = line.split('\t')
        return fields[:11], sorted(
            f for f in fields[11:] if not f.startswith(('MD:Z:', 'NM:i:'))
        )

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        bam = [
            str(read)
            for read in bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
        ]
    assert [without_generated_tags(str(read)) for read in cram21] == [
        without_generated_tags(line) for line in bam
    ]
