"""The packaged example files: present, consistent with each other, and readable.

Every example file holds the same 3,270 reads (see ``bamnostic/data/README.md``), so the
SAM and CRAM versions must give back exactly the reads of ``example.bam``.
"""

import os
import warnings

import pytest

import bamnostic
from bamnostic.cram import CramReader
from bamnostic.fasta import FastaFile
from bamnostic.sam import SamReader

pytestmark = pytest.mark.basic

PACKAGED = [
    'example.bam',
    'example.bam.bai',
    'example.bam.csi',
    'example.sam',
    'example.sam.gz',
    'example.sam.gz.bai',
    'example.sam.gz.csi',
    'example.sam.gz.tbi',
    'example.cram',
    'example.cram.crai',
    'example_v3.1.cram',
    'example_v3.1.cram.crai',
    'example.fa',
    'example.fa.fai',
    'README.md',
]
CRAMS = [(bamnostic.example_cram, 0), (bamnostic.example_cram_v31, 1)]


def reads(path, **options):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return [
            str(read) for read in bamnostic.AlignmentFile(path, 'r', **options)
        ]


def without_generated_tags(line):
    fields = line.split('\t')
    return fields[:11], sorted(
        field
        for field in fields[11:]
        if not field.startswith(('MD:Z:', 'NM:i:'))
    )


@pytest.mark.parametrize('name', PACKAGED)
def test_example_files_are_packaged(name):
    assert os.path.isfile(
        os.path.join(os.path.dirname(bamnostic.example_bam), name)
    )


def test_example_paths():
    names = [
        os.path.basename(path)
        for path in (
            bamnostic.example_bam,
            bamnostic.example_sam,
            bamnostic.example_sam_gz,
            bamnostic.example_cram,
            bamnostic.example_cram_v31,
            bamnostic.example_fasta,
        )
    ]
    assert names == [
        'example.bam',
        'example.sam',
        'example.sam.gz',
        'example.cram',
        'example_v3.1.cram',
        'example.fa',
    ]


def test_sam_files_hold_the_bam_reads():
    bam = reads(bamnostic.example_bam)
    assert len(bam) == 3270
    assert reads(bamnostic.example_sam) == bam
    assert reads(bamnostic.example_sam_gz) == bam


def test_plain_sam_is_not_indexed():
    plain = SamReader(bamnostic.example_sam)
    assert not plain.compressed and not plain.has_index()
    with pytest.raises(ValueError):
        next(plain.fetch('chr1', 0, 100))


@pytest.mark.parametrize('path, minor_version', CRAMS)
def test_cram_files_hold_the_bam_reads(path, minor_version):
    cram = CramReader(path, reference_filename=bamnostic.example_fasta)
    assert (cram.major_version, cram.minor_version) == (3, minor_version)
    assert cram.has_index()
    observed = [without_generated_tags(str(read)) for read in cram]
    assert observed == [
        without_generated_tags(line) for line in reads(bamnostic.example_bam)
    ]


@pytest.mark.parametrize('path, minor_version', CRAMS)
def test_cram_queries_match_bam(path, minor_version):
    cram = CramReader(path, reference_filename=bamnostic.example_fasta)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
        for contig in ('chr1', 'chr2'):
            assert cram.count(contig, 100, 900) == bam.count(contig, 100, 900)
    with pytest.raises(ValueError):
        list(CramReader(path))


def test_example_reference():
    with FastaFile(bamnostic.example_fasta) as reference:
        assert reference.references == ('chr1', 'chr2')
        assert reference.lengths == (1575, 1584)
        assert reference.md5('chr1') == '426e31835a6dfdcbf6c534671edf02f7'
