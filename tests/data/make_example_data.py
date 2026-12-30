"""Regenerate the example files packaged in ``bamnostic/data``, and the test-only tabix CSI.

Every file is written by htslib (through pysam), never by bamnostic, so the files are
independent references for bamnostic's readers and index builders. Run from the
repository root with pysam installed:

    python tests/data/make_example_data.py /path/to/ex1.fa

``ex1.fa`` is the reference ``example.bam`` was aligned to (samtools' ``ex1`` example,
MIT license, Genome Research Ltd), available in pysam's ``tests/pysam_data``.
The last run used pysam 0.24.1 (htslib and samtools 1.24).
"""

import os
import shutil
import sys

import pysam

DATA = os.path.join('bamnostic', 'data')
TEST_DATA = os.path.join('tests', 'data', 'sam')


def main(reference):
    os.chdir(
        os.path.dirname(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        )
    )
    bam = os.path.join(DATA, 'example.bam')
    fasta = os.path.join(DATA, 'example.fa')
    shutil.copy(reference, fasta)
    pysam.faidx(fasta)
    pysam.index(bam)
    pysam.index('-c', bam)

    plain = os.path.join(DATA, 'example.sam')
    with open(plain, 'w') as handle:
        handle.write(pysam.view('-h', '--no-PG', bam))
    sam_gz = plain + '.gz'
    pysam.tabix_compress(plain, sam_gz, force=True)
    pysam.index(sam_gz)
    pysam.index('-c', sam_gz)
    pysam.tabix_index(sam_gz, preset='sam', force=True, keep_original=True)
    copy = os.path.join(TEST_DATA, 'tabix_copy.sam.gz')
    shutil.copy(sam_gz, copy)
    pysam.tabix_index(
        copy, preset='sam', force=True, csi=True, keep_original=True
    )
    os.rename(
        copy + '.csi', os.path.join(TEST_DATA, 'example.sam.gz.tabix.csi')
    )
    os.remove(copy)

    write_cram(bam, fasta, os.path.join(DATA, 'example.cram'), '3.0')
    write_cram(bam, fasta, os.path.join(DATA, 'example_v3.1.cram'), '3.1')


def write_cram(bam, fasta, cram, version):
    """Write a CRAM file against `fasta`, drop the UR (path) header fields, and index it."""
    pysam.view(
        '-C',
        '--output-fmt-option',
        'version=' + version,
        '-T',
        fasta,
        '-o',
        cram,
        bam,
        catch_stdout=False,
    )
    header = pysam.view('-H', '--no-PG', cram)
    without_paths = (
        '\n'.join(
            '\t'.join(
                field
                for field in line.split('\t')
                if not field.startswith('UR:')
            )
            for line in header.rstrip('\n').split('\n')
        )
        + '\n'
    )
    header_path = cram + '.header.sam'
    with open(header_path, 'w') as handle:
        handle.write(without_paths)
    pysam.samtools.reheader('-P', '-i', header_path, cram, catch_stdout=False)
    os.remove(header_path)
    pysam.index(cram)


if __name__ == '__main__':
    main(sys.argv[1])
