# -*- coding: utf-8 -*-

"""

`bamnostic` is an OS-agnostic, Pure Python `BAM`_
file parser.

The purpose of `bamnostic` is to open up BAM query capabilities to all current
OS environments. Special care was taken to allow `bamnostic` to run in all versions
of Python 2.7 onward. Furthermore, `bamnostic` does not require any packages
outside of the standard library. Therefore, `bamnostic` will run on all stable
versions of `PyPy`_.

Note:
    SAM and CRAM support is not yet implemented

The three main classes of `bamnostic` are:

#. ``bamnostic.AlignmentFile``: the BAM file handler
#. ``bamnostic.AlignedSegment``: an aligned read object interface
#. ``bamnostic.bai.Bai``: if the BAM file has an associated index file (preferred), \
    this is the file handler for it.

Note:
    Within the scope of personal research, reading BAM files is the only fully
    supported IO. The skeleton for writing BAM files is present, just not connected.

.. _BAM:
    https://samtools.github.io/hts-specs/SAMv1.pdf
.. _PyPy:
    https://pypy.org/

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from bamnostic.core import AlignmentFile, AlignedSegment
from bamnostic.indexing import build_index

import os


def _get_package_data():
    here = os.path.abspath(os.path.dirname(__file__))
    version_path = os.path.join(here, 'version')
    with open(version_path) as version_file:
        return version_file.read().strip(), os.path.join(here, 'data')


__version__, _data_dir = _get_package_data()
del _get_package_data

# Example files, installed with the package (see bamnostic/data/README.md). Every file
# holds the same 3,270 reads (samtools' ``ex1`` example, on ``chr1`` and ``chr2``) and was
# written by htslib, so they can be used to try bamnostic and to compare formats.

#: Path to the example BAM file. Its ``.bai`` and ``.csi`` indexes sit next to it.
example_bam = os.path.join(_data_dir, 'example.bam')
#: The same reads as plain (uncompressed) SAM text. Plain SAM cannot be indexed, so this
#: file supports iteration but not region queries; use :py:data:`example_sam_gz` for those.
example_sam = os.path.join(_data_dir, 'example.sam')
#: The same reads as bgzipped SAM, indexed three ways: ``.bai`` and ``.csi`` (samtools)
#: and ``.tbi`` (tabix).
example_sam_gz = os.path.join(_data_dir, 'example.sam.gz')
#: The same reads as CRAM 3.0, stored against :py:data:`example_fasta`, with a ``.crai``
#: index. Pass ``reference_filename=bamnostic.example_fasta`` when opening it.
example_cram = os.path.join(_data_dir, 'example.cram')
#: The same reads as CRAM 3.1 (htslib's default "normal" profile), with a ``.crai`` index.
example_cram_v31 = os.path.join(_data_dir, 'example_v3.1.cram')
#: The reference the example reads were aligned to (samtools' ``ex1.fa``), with a ``.fai`` index.
example_fasta = os.path.join(_data_dir, 'example.fa')
