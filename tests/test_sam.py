"""Tests for SAM reading and writing, and for TBI, CSI and BAI indexes of bgzipped SAM.

``bamnostic.example_sam_gz`` (``bamnostic/data/example.sam.gz``) is ``example.bam`` converted
with ``samtools view`` and compressed with ``bgzip``. Its packaged indexes were written by
``tabix -p sam`` (``.tbi``), ``samtools index`` (``.bai``) and ``samtools index -c``
(``.csi``); ``tests/data/sam/example.sam.gz.tabix.csi`` was written by ``tabix --csi -p sam``.
``tests/data/sam/example_fetch_truth.json`` holds htslib's answers to region queries on the
same reads. ``tests/data/make_example_data.py`` regenerates all of them.
"""

import io
import json
import os
import shutil
import tempfile
import warnings

import pytest

import bamnostic
from bamnostic.records import (
    encode_sam_record,
    encode_tag,
    parse_cigar_string,
    reg2bin,
)
from bamnostic.sam import SamReader, SamWriter
from bamnostic.tbi import TabixIndex
from tests import helpers

pytestmark = pytest.mark.intermediate

SAM_DIR = os.path.join(helpers.DATA_DIR, 'sam')
BGZIPPED_SAM = bamnostic.example_sam_gz
INDEX_FILES = {
    'tbi': BGZIPPED_SAM + '.tbi',
    'csi': os.path.join(SAM_DIR, 'example.sam.gz.tabix.csi'),
    'bai': BGZIPPED_SAM + '.bai',
    'samtools-csi': BGZIPPED_SAM + '.csi',
}
INDEX_KINDS = sorted(INDEX_FILES)


@pytest.fixture(scope='module')
def bam_reads():
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return [
            str(read)
            for read in bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
        ]


@pytest.fixture(scope='module')
def plain_sam():
    directory = tempfile.mkdtemp(prefix='bamnostic_sam_')
    path = os.path.join(directory, 'example.sam')
    helpers.write_bytes(
        path, helpers.decompress_bgzf(helpers.read_bytes(BGZIPPED_SAM))
    )
    yield path
    shutil.rmtree(directory, ignore_errors=True)


def open_sam(path, **keywords):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return SamReader(path, **keywords)


def test_plain_sam_reads_match_bam(plain_sam, bam_reads):
    reader = open_sam(plain_sam)
    assert not reader.compressed and not reader.has_index()
    assert [str(read) for read in reader] == bam_reads


def test_plain_sam_has_no_random_access(plain_sam):
    reader = open_sam(plain_sam)
    with pytest.raises(ValueError):
        next(reader.fetch('chr1', 0, 100))
    with pytest.raises(IOError):
        open_sam(plain_sam, require_index=True)


@pytest.mark.parametrize('kind', INDEX_KINDS)
def test_bgzipped_sam_reads_match_bam(kind, bam_reads):
    reader = open_sam(BGZIPPED_SAM, index_filename=INDEX_FILES[kind])
    assert reader.compressed and reader.has_index()
    assert reader.references == ('chr1', 'chr2') and reader.lengths == (
        1575,
        1584,
    )
    assert [str(read) for read in reader] == bam_reads


@pytest.mark.parametrize('kind', INDEX_KINDS)
def test_fetch_matches_htslib(kind):
    reader = open_sam(BGZIPPED_SAM, index_filename=INDEX_FILES[kind])
    truth = json.load(open(os.path.join(SAM_DIR, 'example_fetch_truth.json')))
    for contig, start, stop, expected in truth['windows']:
        found = sorted(
            [read.read_name, read.pos, read.flag]
            for read in reader.fetch(contig, start, stop)
        )
        mapped_found = [item for item in found if not item[2] & 4]
        mapped_expected = [item for item in expected if not item[2] & 4]
        assert mapped_found == mapped_expected, (contig, start, stop)


@pytest.mark.parametrize('kind', INDEX_KINDS)
def test_sam_and_bam_queries_agree(kind, open_bam, example_bam):
    reader = open_sam(BGZIPPED_SAM, index_filename=INDEX_FILES[kind])
    bam = open_bam(example_bam)
    for arguments in [
        ('chr1', 100, 400),
        ('chr2', 0, 1584),
        ('chr1:500-900',),
    ]:
        assert [str(r) for r in reader.fetch(*arguments)] == [
            str(r) for r in bam.fetch(*arguments)
        ]
        assert reader.count(*arguments) == bam.count(*arguments)
    assert [list(a) for a in reader.count_coverage('chr2', 200, 300)] == [
        list(a) for a in bam.count_coverage('chr2', 200, 300)
    ]


def test_index_statistics_by_kind():
    bai_reader = open_sam(BGZIPPED_SAM, index_filename=BGZIPPED_SAM + '.bai')
    assert (bai_reader.mapped, bai_reader.unmapped) == (3235, 35)
    tabix_reader = open_sam(BGZIPPED_SAM, index_filename=BGZIPPED_SAM + '.tbi')
    assert tabix_reader.mapped == 3270


def test_index_discovery_prefers_tbi():
    reader = open_sam(BGZIPPED_SAM)
    assert reader._index_ext == 'tbi'


def test_head_mate_and_independent_iterators(bam_reads):
    reader = open_sam(BGZIPPED_SAM)
    assert [str(read) for read in reader.head(3)] == bam_reads[:3]
    assert [
        str(read) for read in reader.head(3, multiple_iterators=True)
    ] == bam_reads[:3]
    first = reader.fetch('chr1', 100, 300, multiple_iterators=True)
    second = reader.fetch('chr2', 100, 300, multiple_iterators=True)
    assert (next(first).reference_name, next(second).reference_name) == (
        'chr1',
        'chr2',
    )
    read = next(
        r
        for r in reader.fetch('chr1', 100, 200)
        if r.is_paired and not r.mate_is_unmapped and r.next_refID == r.refID
    )
    mate = reader.mate(read)
    assert mate.read_name == read.read_name and mate.pos == read.next_pos


@pytest.mark.parametrize('kind', INDEX_KINDS)
def test_tabix_index_parsing(kind):
    index = TabixIndex.from_file(INDEX_FILES[kind])
    assert index.kind == kind.split('-')[-1]
    assert len(index.references) == 2
    if kind in ('tbi', 'csi'):
        assert (
            index.names == ['chr1', 'chr2']
            and index.file_format == 1
            and index.meta_char == '@'
        )
    assert index.query(0, 100, 200) is not None
    assert index.query(5, 0, 10) is None
    with pytest.raises(ValueError):
        index.query(0, 20, 10)


def test_tabix_index_rejects_other_files():
    with pytest.raises(ValueError):
        TabixIndex.from_bytes(helpers.gzip_bytes(b'NOPE' + b'\x00' * 16))


def test_writer_round_trip_plain_and_bgzipped(work_dir, bam_reads):
    source = open_sam(BGZIPPED_SAM)
    for bgzip in (False, True):
        target = os.path.join(
            work_dir, 'copy{}.sam'.format('.gz' if bgzip else '')
        )
        with SamWriter(target, copy_header=source, bgzip=bgzip) as writer:
            for read in open_sam(BGZIPPED_SAM):
                writer.write(read)
        if bgzip:
            assert helpers.read_bytes(target).endswith(helpers.BGZF_EOF)
        copied = open_sam(target)
        assert copied.compressed is bgzip
        assert [str(read) for read in copied] == bam_reads


def test_writer_from_bam_header(work_dir, open_bam, example_bam):
    target = os.path.join(work_dir, 'from_bam.sam')
    with SamWriter(target, copy_header=open_bam(example_bam)) as writer:
        writer.write(next(open_bam(example_bam)))
    reader = open_sam(target)
    assert reader.references == ('chr1', 'chr2')
    assert next(reader).read_name == 'EAS56_57:6:190:289:82'


def test_writer_modes_and_validation(work_dir):
    target = os.path.join(work_dir, 'modes.sam')
    with SamWriter(
        target, reference_names=['chrA'], reference_lengths=[50]
    ) as writer:
        writer.write('r1\t0\tchrA\t1\t60\t4M\t*\t0\t0\tACGT\tIIII')
        with pytest.raises(ValueError):
            writer.write('too\tfew\tfields')
    with pytest.raises(OSError):
        SamWriter(target, mode='x')
    with pytest.raises(ValueError):
        SamWriter(target, mode='r')
    with SamWriter(target, mode='a') as writer:
        writer.write('r2\t16\tchrA\t5\t60\t4M\t*\t0\t0\tTTTT\t*')
    reads = list(open_sam(target))
    assert [read.read_name for read in reads] == ['r1', 'r2']
    assert reads[1].query_qualities is None and reads[1].is_reverse


def test_writer_to_file_object():
    buffer = io.BytesIO()
    writer = SamWriter(buffer, header='@SQ\tSN:chrA\tLN:10\n')
    writer.write('r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII')
    assert buffer.getvalue().startswith(b'@SQ\tSN:chrA\tLN:10\nr1\t4')


def test_record_encoder_matches_samtools_bytes(example_bam):
    header_text, references, records = helpers.parse_bam(
        helpers.read_bytes(example_bam)
    )
    reference_ids = dict(
        (name, index) for index, (name, _) in enumerate(references)
    )
    sam_lines = (
        helpers.decompress_bgzf(helpers.read_bytes(BGZIPPED_SAM))
        .decode('latin_1')
        .splitlines()
    )
    alignment_lines = [line for line in sam_lines if not line.startswith('@')]
    assert [
        encode_sam_record(line, reference_ids) for line in alignment_lines
    ] == records


def test_record_encoder_helpers():
    assert reg2bin(0, 1) == 4681 and reg2bin(-1, 0) == 4680
    assert parse_cigar_string('10M2I') == [(0, 10), (1, 2)]
    with pytest.raises(ValueError):
        parse_cigar_string('10Q')
    assert encode_tag('XS', 'i', '-300') == b'XSs\xd4\xfe'
    assert encode_tag('XI', 'i', '70000') == b'XII\x70\x11\x01\x00'
    assert encode_tag('XF', 'f', '1.5') == b'XFf\x00\x00\xc0\x3f'
    with pytest.raises(ValueError):
        encode_tag('XQ', 'Q', '1')
    with pytest.raises(ValueError):
        encode_sam_record('too\tshort', {})


def test_long_cigar_moves_to_cg_tag():
    cigar = '1M1D' * 40000
    line = 'long\t0\tchrA\t1\t60\t{}\t*\t0\t0\t{}\t*'.format(
        cigar, 'A' * 40000
    )
    record = encode_sam_record(line, {'chrA': 0})
    read = bamnostic.AlignedSegment(_FakeSource(record))
    assert len(read.cigartuples) == 80000 and read.reference_end == 80000


class _FakeSource(object):
    def __init__(self, record):
        self._stream = io.BytesIO(record)
        self._header = type('Header', (), {'refs': {0: ('chrA', 100000)}})()

    def read(self, size):
        return self._stream.read(size)
