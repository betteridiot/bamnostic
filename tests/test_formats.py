"""Opening SAM, BAM and CRAM files through AlignmentFile with pysam's mode letters."""

import os
import warnings

import pytest

import bamnostic
from bamnostic.cram import CramReader
from bamnostic.sam import SamReader, SamWriter
from tests import helpers

pytestmark = pytest.mark.intermediate

CRAM_DIR = os.path.join(helpers.DATA_DIR, 'cram')
BGZIPPED_SAM = bamnostic.example_sam_gz


def open_quietly(*args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return bamnostic.AlignmentFile(*args, **kwargs)


def test_detect_format(work_dir):
    assert bamnostic.core.detect_format(bamnostic.example_bam) == 'BAM'
    assert bamnostic.core.detect_format(BGZIPPED_SAM) == 'SAM'
    assert (
        bamnostic.core.detect_format(os.path.join(CRAM_DIR, 'pairs_v30.cram'))
        == 'CRAM'
    )
    plain = os.path.join(work_dir, 'plain.sam')
    helpers.write_bytes(plain, b'@SQ\tSN:c\tLN:5\n')
    assert bamnostic.core.detect_format(plain) == 'SAM'


def test_read_mode_dispatch():
    assert isinstance(open_quietly(BGZIPPED_SAM, 'r'), SamReader)
    cram = open_quietly(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'),
        'rc',
        reference_filename=os.path.join(CRAM_DIR, 'ref.fa'),
    )
    assert isinstance(cram, CramReader) and cram.count('chr1') > 0
    detected = open_quietly(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'),
        'r',
        reference_filename=os.path.join(CRAM_DIR, 'ref.fa'),
    )
    assert isinstance(detected, CramReader)
    assert isinstance(
        open_quietly(
            bamnostic.example_bam, 'rb', reference_filename='ignored.fa'
        ),
        bamnostic.AlignmentFile,
    )


def test_sam_and_bam_agree_through_alignmentfile():
    sam = [str(read) for read in open_quietly(BGZIPPED_SAM, 'r')]
    bam = [str(read) for read in open_quietly(bamnostic.example_bam, 'r')]
    assert sam == bam


def test_write_mode_dispatch(work_dir):
    source = open_quietly(bamnostic.example_bam)
    for mode, compressed in (('w', False), ('wz', True)):
        target = os.path.join(work_dir, 'out_{}.sam'.format(mode))
        writer = open_quietly(target, mode, copy_header=source)
        assert isinstance(writer, SamWriter)
        for read in open_quietly(bamnostic.example_bam).head(10):
            writer.write(read)
        writer.close()
        reread = open_quietly(target, 'r')
        assert reread.compressed is compressed
        assert len(list(reread)) == 10
    cram_path = os.path.join(work_dir, 'out.cram')
    writer = open_quietly(
        cram_path, 'wc', copy_header=source, format_options=[b'no_ref=1']
    )
    for read in open_quietly(bamnostic.example_bam).head(10):
        writer.write(read)
    writer.close()
    assert [str(read) for read in open_quietly(cram_path, 'r')] == [
        str(read) for read in open_quietly(bamnostic.example_bam).head(10)
    ]
    with pytest.raises(ValueError):
        open_quietly(
            os.path.join(work_dir, 'needs_ref.cram'), 'wc', copy_header=source
        )
    with pytest.raises(ValueError):
        open_quietly(
            os.path.join(work_dir, 'bad.cram'),
            'wc',
            copy_header=source,
            format_options=['no_ref=1', 'lossy_names=1'],
        )


def test_positional_arguments_still_work(example_bam):
    bam = open_quietly(example_bam, 'rb', 64)
    assert bam.references == ('chr1', 'chr2')


def test_default_mode_detects_the_format():
    """As in pysam, AlignmentFile(path) with no mode reads SAM, BAM or CRAM."""
    assert isinstance(
        open_quietly(bamnostic.example_bam), bamnostic.AlignmentFile
    )
    assert isinstance(open_quietly(BGZIPPED_SAM), SamReader)
    assert isinstance(open_quietly(bamnostic.example_sam), SamReader)
    cram = open_quietly(
        os.path.join(CRAM_DIR, 'pairs_v30.cram'),
        reference_filename=os.path.join(CRAM_DIR, 'ref.fa'),
    )
    assert isinstance(cram, CramReader)
