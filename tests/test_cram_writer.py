"""Tests for CramWriter: files must read back identically, here and (if installed) in htslib."""

import gzip
import json
import os
import warnings

import pytest

import bamnostic
from bamnostic.cram import CramReader
from bamnostic.cram_writer import CramWriter
from tests import helpers

pytestmark = pytest.mark.advanced

CRAM_DIR = os.path.join(helpers.DATA_DIR, 'cram')
REFERENCE = os.path.join(CRAM_DIR, 'ref.fa')


def same_reads(observed, expected):
    def key(line):
        fields = line.split('\t')
        return fields[:11], sorted(fields[11:])

    return len(observed) == len(expected) and all(
        key(a) == key(b) for a, b in zip(observed, expected)
    )


def bam_reads(path):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return [str(read) for read in bamnostic.AlignmentFile(path, 'rb')]


def write_cram(target, reads, **options):
    with CramWriter(target, **options) as writer:
        for read in reads:
            writer.write(read)


@pytest.mark.parametrize(
    'options',
    [dict(no_ref=True), dict(no_ref=True, version='3.1', records_per_slice=7)],
)
def test_bam_round_trip_without_reference(work_dir, options):
    for source in (bamnostic.example_bam, helpers.EDGE_CASE_BAM):
        target = os.path.join(work_dir, 'out.cram')
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            write_cram(
                target,
                bamnostic.AlignmentFile(source, 'rb'),
                copy_header=source,
                **options
            )
        assert same_reads(
            [str(read) for read in CramReader(target)], bam_reads(source)
        )


@pytest.mark.parametrize(
    'options',
    [dict(), dict(version='3.1', records_per_slice=11), dict(no_ref=True)],
)
def test_cram_round_trip_with_reference(work_dir, options):
    with gzip.open(
        os.path.join(CRAM_DIR, 'expected_reads.json.gz'), 'rb'
    ) as handle:
        expected = json.loads(handle.read().decode('utf-8'))
    for name in (
        'pairs_v30.cram',
        'unsorted_multiref.cram',
        'long_cigar_v30.cram',
    ):
        source = CramReader(
            os.path.join(CRAM_DIR, name), reference_filename=REFERENCE
        )
        target = os.path.join(work_dir, 'rewritten.cram')
        if 'no_ref' not in options:
            options = dict(options, reference_filename=REFERENCE)
        write_cram(
            target,
            source,
            copy_header=os.path.join(CRAM_DIR, name),
            index=True,
            **options
        )
        rewritten = CramReader(target, reference_filename=REFERENCE)
        assert same_reads([str(read) for read in rewritten], expected[name])
        assert rewritten.has_eof()


def test_index_written_by_writer_supports_fetch(work_dir):
    source = CramReader(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'), reference_filename=REFERENCE
    )
    target = os.path.join(work_dir, 'indexed.cram')
    write_cram(
        target,
        source,
        copy_header=source,
        reference_filename=REFERENCE,
        index=True,
        records_per_slice=20,
    )
    original = CramReader(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'), reference_filename=REFERENCE
    )
    written = CramReader(target, reference_filename=REFERENCE)
    assert written.has_index()
    for contig, length in zip(original.references, original.lengths):
        for start in range(0, length, max(1, length // 8)):
            stop = start + max(1, length // 8)
            assert [
                read.read_name for read in written.fetch(contig, start, stop)
            ] == [
                read.read_name for read in original.fetch(contig, start, stop)
            ]


def test_writer_options_and_errors(work_dir):
    with pytest.raises(ValueError):
        CramWriter(
            os.path.join(work_dir, 'a.cram'), copy_header=helpers.EDGE_CASE_BAM
        )
    with pytest.raises(ValueError):
        CramWriter(
            os.path.join(work_dir, 'a.cram'),
            no_ref=True,
            version='4.0',
            copy_header=helpers.EDGE_CASE_BAM,
        )
    existing = os.path.join(work_dir, 'exists.cram')
    helpers.write_bytes(existing, b'')
    with pytest.raises(OSError):
        CramWriter(
            existing, mode='xc', no_ref=True, copy_header=helpers.EDGE_CASE_BAM
        )
    writer = CramWriter(
        os.path.join(work_dir, 'names.cram'),
        no_ref=True,
        reference_names=['c1'],
        reference_lengths=[100],
    )
    writer.close()
    assert CramReader(os.path.join(work_dir, 'names.cram')).references == (
        'c1',
    )
    with pytest.raises(ValueError):
        writer.write(b'')


def test_htslib_reads_bamnostic_cram(work_dir):
    pysam = pytest.importorskip('pysam')
    target = os.path.join(work_dir, 'for_htslib.cram')
    source = CramReader(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'), reference_filename=REFERENCE
    )
    write_cram(
        target,
        source,
        copy_header=source,
        reference_filename=REFERENCE,
        index=True,
    )
    assert pysam.quickcheck(target) == ''
    with gzip.open(
        os.path.join(CRAM_DIR, 'expected_reads.json.gz'), 'rb'
    ) as handle:
        expected = json.loads(handle.read().decode('utf-8'))['pairs_v30.cram']
    decoded = [
        read.to_string()
        for read in pysam.AlignmentFile(
            target, 'rc', reference_filename=REFERENCE
        )
    ]
    assert same_reads(decoded, expected)
