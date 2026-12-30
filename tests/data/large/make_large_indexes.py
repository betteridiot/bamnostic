"""Index the large test BAM (built by ``tests.helpers.build_large_bam``) with samtools.

Run from the repository root with pysam installed: ``python tests/data/large/make_large_indexes.py``.
Only the indexes are kept; the tests rebuild the identical BAM bytes themselves.
"""

import os
import shutil
import sys
import tempfile

import pysam

sys.path.insert(0, os.getcwd())
from tests import helpers  # noqa: E402

folder = tempfile.mkdtemp()
target = os.path.join('tests', 'data', 'large')
for stem, first_only in (('large', False), ('large_first_reference', True)):
    bam = os.path.join(folder, stem + '.bam')
    with open(bam, 'wb') as handle:
        handle.write(helpers.build_large_bam(first_reference_only=first_only))
    assert pysam.quickcheck(bam) == ''
    pysam.index(bam, bam + '.bai')
    pysam.index('-c', bam, bam + '.csi')
    pysam.index('-c', '-m', '12', bam, bam + '.m12.csi')
    for suffix in ('.bai', '.csi', '.m12.csi'):
        shutil.copy(bam + suffix, os.path.join(target, stem + '.bam' + suffix))
    print(stem, sum(1 for _ in pysam.AlignmentFile(bam)), 'reads indexed')
for stem, build in (
    ('header_only', helpers.build_header_only_bam),
    ('unaligned', helpers.build_unaligned_bam),
):
    bam = os.path.join(folder, stem + '.bam')
    with open(bam, 'wb') as handle:
        handle.write(build())
    pysam.index(
        bam, bam + '.bai'
    )  # quickcheck flags a file with no references, but samtools indexes it
    pysam.index('-c', bam, bam + '.csi')
    for suffix in ('.bai', '.csi'):
        shutil.copy(bam + suffix, os.path.join(target, stem + '.bam' + suffix))
    print(stem, 'indexed')
unaligned_sam = os.path.join(folder, 'unaligned.sam.gz')
with open(unaligned_sam, 'wb') as handle:
    handle.write(helpers.build_unaligned_sam())
pysam.index(unaligned_sam, unaligned_sam + '.bai')
pysam.index('-c', unaligned_sam, unaligned_sam + '.csi')
for suffix in ('.bai', '.csi'):
    shutil.copy(
        unaligned_sam + suffix,
        os.path.join(target, 'unaligned.sam.gz' + suffix),
    )
for stem, header_only in (('large_sam', False), ('header_only_sam', True)):
    sam = os.path.join(folder, stem + '.sam.gz')
    with open(sam, 'wb') as handle:
        handle.write(helpers.build_large_sam(header_only=header_only))
    pysam.index(sam, sam + '.bai')
    pysam.index('-c', sam, sam + '.csi')
    for suffix in ('.bai', '.csi'):
        shutil.copy(
            sam + suffix, os.path.join(target, stem + '.sam.gz' + suffix)
        )
    if not header_only:
        copy = os.path.join(folder, 'tabix_' + stem + '.sam.gz')
        shutil.copy(sam, copy)
        pysam.tabix_index(copy, preset='sam', force=True, keep_original=True)
        pysam.tabix_index(
            copy, preset='sam', force=True, keep_original=True, csi=True
        )
        shutil.copy(copy + '.tbi', os.path.join(target, stem + '.sam.gz.tbi'))
        shutil.copy(
            copy + '.csi', os.path.join(target, stem + '.sam.gz.tabix.csi')
        )
        print(stem, 'indexed by samtools and tabix')
