"""Basic tests: importing bamnostic, opening BAM files, and reading headers and reads."""

import os
import re

import pytest

import bamnostic
from tests import helpers

pytestmark = pytest.mark.basic


def test_package_exposes_public_names():
    assert bamnostic.AlignmentFile is bamnostic.core.AlignmentFile
    assert bamnostic.AlignedSegment is bamnostic.core.AlignedSegment
    assert os.path.isfile(bamnostic.example_bam)


def test_version_is_semantic():
    assert re.match(r'^\d+\.\d+\.\d+([.-]?\w+)?$', bamnostic.__version__)


def test_open_and_close(open_bam, example_bam):
    bam = open_bam(example_bam, 'rb')
    assert bam.has_index()
    bam.close()


def test_context_manager(example_bam):
    with bamnostic.AlignmentFile(example_bam, 'rb') as bam:
        assert next(bam).read_name == 'EAS56_57:6:190:289:82'


def test_read_mode_detects_bam(open_bam, example_bam):
    bam = open_bam(example_bam, 'r')
    assert isinstance(bam, bamnostic.AlignmentFile)
    assert bam.references == ('chr1', 'chr2')


def test_unknown_mode_rejected(example_bam):
    with pytest.raises(AssertionError):
        bamnostic.AlignmentFile(example_bam, 'q')


def test_references_and_lengths(open_bam, example_bam):
    bam = open_bam(example_bam)
    assert bam.references == ('chr1', 'chr2')
    assert bam.lengths == (1575, 1584)
    assert bam.nreferences == 2
    assert bam.header() == {0: ('chr1', 1575), 1: ('chr2', 1584)}


def test_reference_and_tid_lookup(open_bam, example_bam):
    bam = open_bam(example_bam)
    assert bam.get_tid('chr2') == 1
    assert bam.get_reference_name(0) == 'chr1'
    assert bam.is_valid_tid(1) and not bam.is_valid_tid(5)
    with pytest.raises(KeyError):
        bam.get_tid('chr10')


def test_iterates_every_record(open_bam, example_bam):
    expected = len(helpers.parse_bam(helpers.read_bytes(example_bam))[2])
    assert sum(1 for _ in open_bam(example_bam)) == expected == 3270


def test_record_fields_match_raw_bytes(open_bam, example_bam):
    raw_records = helpers.parse_bam(helpers.read_bytes(example_bam))[2]
    for read, raw in zip(open_bam(example_bam), raw_records):
        summary = helpers.record_summary(raw)
        assert (read.read_name, read.refID, read.pos, read.flag) == (
            summary['name'],
            summary['ref_id'],
            summary['pos'],
            summary['flag'],
        )
        assert read.query_length == summary['l_seq']


def test_first_read_attributes(open_bam, example_bam):
    read = next(open_bam(example_bam))
    assert read.reference_name == 'chr1'
    assert read.is_unmapped and read.is_paired
    assert read.cigarstring is None and read.reference_end is None
    assert read.seq == 'CTCAAGGTTGTTGCAAGGGGGTCTATGTGAACAAA'
    assert read.get_tag('MF') == 192


def test_sam_text_is_tab_delimited(open_bam, example_bam):
    fields = str(next(open_bam(example_bam))).split('\t')
    assert len(fields) == 12
    assert fields[-1] == 'MF:i:192'


def test_head_does_not_move_cursor(open_bam, example_bam):
    bam = open_bam(example_bam)
    first = next(bam)
    position = bam.tell()
    assert [read.read_name for read in bam.head(2)][0] == first.read_name
    assert bam.tell() == position


def test_flag_decode():
    assert bamnostic.utils.flag_decode(99) == [
        (1, 'read paired'),
        (2, 'read mapped in proper pair'),
        (32, 'mate reverse strand'),
        (64, 'first in pair'),
    ]
