.. This file is generated from README.md for the PyPI project page; edit README.md instead.
   Regenerate with:
   sed -e 's#](bamnostic/data/README.md)#](https://github.com/betteridiot/bamnostic/blob/master/bamnostic/data/README.md)#' \
       -e 's#](tests/README.md)#](https://github.com/betteridiot/bamnostic/blob/master/tests/README.md)#' README.md \
     | pandoc -f gfm -t rst --wrap=preserve -o README.rst
   then add this comment back at the top.

|Documentation Status|
|PyPI version|
|Python versions|
|Conda Version|
|JOSS|
|DOI|
|License|

================== ===================
Platform           Build status
================== ===================
Windows (AppVeyor) |Build status|
conda-forge        |conda-forge build|
================== ===================

+-------------+-------------------------------------------------------+
| Host        | Downloads                                             |
+=============+=======================================================+
| PyPI        | |Total downloads| |Monthly downloads| |PyPI downloads |
|             | per month|                                            |
+-------------+-------------------------------------------------------+
| conda-forge | |Conda downloads|                                     |
+-------------+-------------------------------------------------------+
| All sources | |Total downloads, PyPI and conda|                     |
+-------------+-------------------------------------------------------+

bamnostic
=========

A *pure Python*, **OS-agnostic** toolkit for reading and writing SAM, BAM and CRAM files
and their indexes.

-  **Formats**: SAM (plain and bgzip-compressed), BAM, and CRAM 3.0 and 3.1 (reading and
   writing), with BAI, CSI, TBI and CRAI indexes (reading and building).
-  **No dependencies**: only the Python standard library. No compiler, no htslib.
-  **Portable**: CPython 2.7 and 3.6 or later, and PyPy. Being pure Python, it is written
   to run on any operating system with a Python interpreter, including Windows, macOS,
   Linux, and Android and iOS terminal environments; the test suite runs on Linux and, through
   AppVeyor, on Windows.
-  **pysam-style API**: ``AlignmentFile``, ``fetch()``, ``count()``, ``count_coverage()``,
   ``mate()``, ``head()`` and the rest, with answers checked against htslib.

The documentation is at https://bamnostic.readthedocs.io.

--------------

Installation
------------

bamnostic is pure Python, so any of these works on any platform.

.. code:: bash

   # from conda-forge
   conda install -c conda-forge bamnostic

   # from PyPI
   pip install bamnostic            # add --user if you do not have administrator rights

   # the development version, straight from GitHub
   pip install git+https://github.com/betteridiot/bamnostic.git

   # from a clone, to work on bamnostic itself
   git clone https://github.com/betteridiot/bamnostic.git
   cd bamnostic
   pip install -e .

--------------

Quickstart
----------

bamnostic follows `pysam <https://github.com/pysam-developers/pysam>`__'s API, so code
written for pysam's SAM/BAM/CRAM support usually runs unchanged. (``pileup()`` is not
supported.) These examples use the example files installed with bamnostic; they are run
as part of the test suite, so their output is exact.

Opening a file
~~~~~~~~~~~~~~

.. code:: python

   >>> import bamnostic as bs
   >>> bam = bs.AlignmentFile(bs.example_bam, 'rb')
   >>> bam.references, bam.lengths
   (('chr1', 'chr2'), (1575, 1584))

The mode letters follow pysam: ``'rb'`` for BAM, ``'rc'`` for CRAM, and ``'r'`` to detect the
format. CRAM files need the reference sequence they were written against.

.. code:: python

   >>> sam = bs.AlignmentFile(bs.example_sam_gz, 'r')
   >>> cram = bs.AlignmentFile(bs.example_cram, 'rc', reference_filename=bs.example_fasta)
   >>> type(sam).__name__, type(cram).__name__
   ('SamReader', 'CramReader')

Reading reads
~~~~~~~~~~~~~

Printed reads are valid SAM lines (1-based positions, optional fields in alphabetical
order). ``head()`` looks at the first reads without moving the file position.

.. code:: python

   >>> for read in bam.head(n=2):
   ...     print(read)
   EAS56_57:6:190:289:82   69  chr1    100 0   *   =   100 0   CTCAAGGTTGTTGCAAGGGGGTCTATGTGAACAAA <<<7<<<;<<<<<<<<8;;<7;4<;<;;;;;94<; MF:i:192
   EAS56_57:6:190:289:82   137 chr1    100 73  35M =   100 0   AGGGGTGCAGAGCCGAGTCACGGGGTTGCCAGCAC <<<<<<;<<<<<<<<<<;<<;<<<<;8<6;9;;2; Aq:i:0  H0:i:1  H1:i:0  MF:i:64 NM:i:0  UQ:i:0

Attributes use Python's 0-based positions, as pysam does:

.. code:: python

   >>> first_read = next(bam)
   >>> print(first_read.read_name)
   EAS56_57:6:190:289:82
   >>> first_read.pos, first_read.flag
   (99, 69)
   >>> bs.utils.flag_decode(first_read.flag)
   [(1, 'read paired'), (4, 'read unmapped'), (64, 'first in pair')]
   >>> print(first_read.seq)
   CTCAAGGTTGTTGCAAGGGGGTCTATGTGAACAAA

Random access
~~~~~~~~~~~~~

With an index, ``fetch()`` returns the reads overlapping a region (0-based, half-open), and
``count()`` counts them. Every format answers the same way:

.. code:: python

   >>> for read in list(bam.fetch('chr2', 1, 100))[:3]:
   ...     print('%s %d %s' % (read.read_name, read.pos, read.cigarstring))
   B7_591:8:4:841:340 0 36M
   EAS54_67:4:142:943:582 0 35M
   EAS54_67:6:43:859:229 0 35M
   >>> bam.count('chr2', 1000, 1100), sam.count('chr2', 1000, 1100), cram.count('chr2', 1000, 1100)
   (178, 178, 178)

Region strings are 0-based by default, for compatibility with earlier bamnostic releases;
pass ``one_based=True`` to read them as samtools does:

.. code:: python

   >>> bam.count('chr2:1-100', one_based=True)
   83

Writing and indexing
~~~~~~~~~~~~~~~~~~~~

.. code:: python

   >>> import os, tempfile
   >>> path = os.path.join(tempfile.mkdtemp(), 'subset.bam')
   >>> out = bs.AlignmentFile(path, 'wb', copy_header=bs.example_bam)
   >>> for read in bs.AlignmentFile(bs.example_bam, 'rb').fetch('chr2', 0, 100):
   ...     out.write(read)
   >>> out.close()
   >>> print(os.path.basename(bs.build_index(path)))
   subset.bam.bai
   >>> bs.AlignmentFile(path, 'rb').count('chr2')
   83

``'w'`` writes SAM and ``'wc'`` writes CRAM (with ``reference_filename``, or
``format_options=['no_ref=1']`` for reference-free CRAM). ``build_index()`` writes the same
indexes as ``samtools index`` and ``tabix``: BAI or CSI for BAM, BAI, CSI or TBI for bgzipped
SAM, and CRAI for CRAM.

More examples are in the `Getting Started <https://bamnostic.readthedocs.io/en/latest/quickstart.html>`__
guide.

--------------

Example data
------------

bamnostic installs the same 3,270 reads (the ``ex1`` example from samtools) in every format
it supports, each with its indexes, plus the reference they were aligned to. All were
written by htslib, not by bamnostic.

+----------------------+----------------------+----------------------+
| Attribute            | File                 | Indexes              |
+======================+======================+======================+
| ``bam                | ``example.bam``      | ``.bai``, ``.csi``   |
| nostic.example_bam`` |                      |                      |
+----------------------+----------------------+----------------------+
| ``bam                | ``example.sam``      | none (plain SAM      |
| nostic.example_sam`` | (plain text, read    | cannot be indexed)   |
|                      | start to end)        |                      |
+----------------------+----------------------+----------------------+
| ``bamnos             | ``example.sam.gz``   | ``.bai``, ``.csi``,  |
| tic.example_sam_gz`` | (bgzipped)           | ``.tbi``             |
+----------------------+----------------------+----------------------+
| ``bamn               | ``example.cram``     | ``.crai``            |
| ostic.example_cram`` | (CRAM 3.0)           |                      |
+----------------------+----------------------+----------------------+
| ``bamnosti           | `                    | ``.crai``            |
| c.example_cram_v31`` | `example_v3.1.cram`` |                      |
|                      | (CRAM 3.1)           |                      |
+----------------------+----------------------+----------------------+
| ``bamno              | ``example.fa`` (the  | ``.fai``             |
| stic.example_fasta`` | reference)           |                      |
+----------------------+----------------------+----------------------+

See `Example data <https://bamnostic.readthedocs.io/en/latest/example_data.html>`__ and
```bamnostic/data/README.md`` <https://github.com/betteridiot/bamnostic/blob/master/bamnostic/data/README.md>`__ for details and provenance.

--------------

Running the tests
-----------------

The test suite uses `pytest <https://docs.pytest.org/>`__ and nothing else: no compiled code,
no network access, no other bioinformatics tools. It runs on CPython 2.7 (with pytest 4.6)
and 3.6 or later, and on PyPy.

.. code:: bash

   pip install -e . pytest

   # everything, including the examples in the docstrings
   pytest --doctest-modules -o doctest_optionflags="NORMALIZE_WHITESPACE ALLOW_UNICODE ELLIPSIS ALLOW_BYTES" tests bamnostic

   # one level at a time
   pytest -m basic          # imports, opening each format, headers, reads, example files
   pytest -m intermediate   # region queries, counting, coverage, tags, writing, index building
   pytest -m advanced       # htslib-pinned edge cases, broken files, CRAM, compression codecs

   # include the long parameter sweeps (skipped by default)
   pytest --run-exhaustive  # or: BAMNOSTIC_EXHAUSTIVE=1 pytest

bamnostic aims to give the same answers as htslib (and so pysam and samtools). The tests
check this against files and answers produced by htslib and stored in the repository, so
htslib is not needed to run them:

-  the packaged example files, which must give identical reads in every format, and whose
   htslib-written indexes bamnostic's index builder must reproduce;
-  an edge-case BAM file with htslib's answers recorded in the tests;
-  a CRAM corpus written by htslib with different versions and options, with the reads and
   region-query results pysam returns for it;
-  the official `htscodecs <https://github.com/samtools/htscodecs>`__ test vectors for the CRAM
   compression codecs;
-  deliberately damaged copies of the example BAM file, which must raise clean errors;
-  the ``>>>`` examples in this README and in the user guide.

If pysam is installed, a few extra tests also have htslib read files bamnostic wrote.
See `Running the tests <https://bamnostic.readthedocs.io/en/latest/testing.html>`__ and
```tests/README.md`` <https://github.com/betteridiot/bamnostic/blob/master/tests/README.md>`__ for the full guide, including how to regenerate the
reference files.

--------------

Background
----------

SAM, BAM and CRAM
~~~~~~~~~~~~~~~~~

Sequencing instruments produce millions of short reads, usually stored as
`FASTQ <https://en.wikipedia.org/wiki/FASTQ_format>`__. Aligning the reads to a reference
genome adds, for each read, the reference sequence and position it maps to, a CIGAR string
describing the alignment, and other attributes. The result is stored in the Sequence
Alignment Map (`SAM <https://samtools.github.io/hts-specs/SAMv1.pdf>`__) format:

.. code:: text

   @HD VN:1.5 SO:coordinate
   @SQ SN:ref LN:45
   r001   99 ref  7 30 8M2I4M1D3M = 37  39 TTAGATAAAGGATACTG *
   r002    0 ref  9 30 3S6M1P1I4M *  0   0 AAAAGATAAGGATA    *
   r003    0 ref  9 30 5S6M       *  0   0 GCCTAAGCTAA       * SA:Z:ref,29,-,6H5M,17,0;
   r004    0 ref 16 30 6M14N5M    *  0   0 ATAGCTTCAGC       *
   r003 2064 ref 29 17 6H5M       *  0   0 TAGGC             * SA:Z:ref,9,+,5S6M,30,1;
   r001  147 ref 37 30 9M         =  7 -39 CAGCGGCAT         * NM:i:1

SAM is readable text with one read per line. The Binary Alignment Map (BAM) stores the same
records in binary form, compressed into independent GZIP blocks of up to 64 KiB (the
`BGZF <https://samtools.github.io/hts-specs/SAMv1.pdf>`__ format). Because each block can be
decompressed on its own, an index can point straight at the reads in a region.
`CRAM <https://samtools.github.io/hts-specs/CRAMv3.pdf>`__ goes further: it stores bases as
differences from the reference and compresses each kind of data separately, which makes
files considerably smaller.

Indexes
~~~~~~~

An index lets a reader jump to the reads in a region instead of reading the whole file.
BAI and CSI indexes divide each reference into a hierarchy of bins; every read is assigned
to the smallest bin that contains it, and each bin lists the stretches of the file
("chunks") that hold its reads. A linear index records, for each 16 kbp window, where the
first read overlapping it starts. Positions in BGZF files are *virtual offsets*: the byte
offset of a compressed block (``coffset``) and the offset within its uncompressed data
(``uoffset``):

.. code:: text

   virtual_offset = coffset << 16 | uoffset
   coffset = virtual_offset >> 16
   uoffset = virtual_offset & 0xFFFF

`TBI <https://samtools.github.io/hts-specs/tabix.pdf>`__ indexes apply the same scheme to
bgzipped text such as SAM, `CSI <https://samtools.github.io/hts-specs/CSIv1.pdf>`__ allows
longer references than BAI, and CRAI indexes CRAM files slice by slice.

--------------

Motivation
----------

The usual tools for alignment files are `samtools <https://www.htslib.org/>`__ and, from
Python, `pysam <https://github.com/pysam-developers/pysam>`__. Both are built on the C
library `htslib <https://github.com/samtools/htslib>`__, which does not build natively on
Windows, so neither does pysam.

bamnostic began as the back end of a genome visualisation tool that had to run on any
operating system, including Windows, the most common one among end users. It is written
entirely in Python using only the standard library, runs on CPython 2.7 or later and on
PyPy, and is light enough to embed in a web server or a desktop application. It is slower
than its C counterparts, but it opens the analysis of sequencing data to a much wider
range of users and platforms.

--------------

Citation
--------

If you use bamnostic in your work, please cite the JOSS article:

   Sherman MD and Mills RE (2018). BAMnostic: an OS-agnostic toolkit for genomic sequence
   analysis. *Journal of Open Source Software*, 3(28), 826. https://doi.org/10.21105/joss.00826

Please also consider citing the SAM/BAM format paper,
`Li et al. (2009) <https://pubmed.ncbi.nlm.nih.gov/19505943/>`__.

--------------

Community guidelines
--------------------

Pull requests with improvements, optimizations or features are welcome. For questions or
problems, open an issue on the `issue tracker <https://github.com/betteridiot/bamnostic/issues>`__
(templates for bug reports and feature requests are provided), and see
`CONTRIBUTING <https://github.com/betteridiot/bamnostic/blob/master/CONTRIBUTING.md>`__ and
the `Code of Conduct <https://github.com/betteridiot/bamnostic/blob/master/CODE_OF_CONDUCT.md>`__.

Community contributors
~~~~~~~~~~~~~~~~~~~~~~

With thanks to everyone who has helped bamnostic:

1. `@GeekLogan <https://github.com/GeekLogan>`__
2. `@giesselmann <https://github.com/giesselmann>`__
3. `@olgabot <https://github.com/olgabot>`__
4. `@OliverVoogd <https://github.com/OliverVoogd>`__
5. `@gmat <https://github.com/gmat>`__
6. `@JMencius <https://github.com/JMencius>`__

--------------

Acknowledgements and attribution
--------------------------------

bamnostic builds on the work of several projects:

-  `Biopython <https://biopython.org>`__ **and Peter Cock.** bamnostic's BGZF reader and writer
   (``bamnostic/bgzf.py``) began as a modified copy of Biopython's ``Bio.bgzf`` module by Peter
   Cock, and parts of the BAM reader and ``BamWriter`` are adapted from his BAM code. That code
   is copyright (c) 2010-2015 Peter Cock and distributed under the 3-clause BSD license,
   the same license as bamnostic.
-  `htslib <https://github.com/samtools/htslib>`__ **and** `samtools <https://github.com/samtools/samtools>`__
   (Genome Research Ltd. and contributors, MIT/Expat license). bamnostic follows htslib's
   behavior wherever the specifications leave room: its CRAM decoding, index building and
   region queries are written to match htslib's ``cram_decode.c``, ``cram_index.c``, ``hts.c`` and
   ``tbx.c``. The example reads and reference (``ex1``) come from samtools.
-  `pysam <https://github.com/pysam-developers/pysam>`__ (MIT license). bamnostic's API is
   modelled on pysam's, the example reference is taken from pysam's test data, and pysam
   produced the reference answers the test suite checks against.
-  `htscodecs <https://github.com/samtools/htscodecs>`__ (BSD license). The CRAM 3.1
   codecs follow its reference implementation, and its official test vectors are included
   in ``tests/data/codecs/htscodecs``.
-  `hts-specs <https://github.com/samtools/hts-specs>`__, the SAM, BAM, CRAM, BGZF, BAI,
   CSI and tabix specifications that bamnostic implements.

.. |Documentation Status| image:: https://readthedocs.org/projects/bamnostic/badge/?version=latest
   :target: https://bamnostic.readthedocs.io/en/latest/?badge=latest
.. |PyPI version| image:: https://img.shields.io/pypi/v/bamnostic.svg
   :target: https://pypi.org/project/bamnostic/
.. |Python versions| image:: https://img.shields.io/pypi/pyversions/bamnostic.svg
   :target: https://pypi.org/project/bamnostic/
.. |Conda Version| image:: https://img.shields.io/conda/vn/conda-forge/bamnostic.svg
   :target: https://anaconda.org/conda-forge/bamnostic
.. |JOSS| image:: https://joss.theoj.org/papers/10.21105/joss.00826/status.svg
   :target: https://doi.org/10.21105/joss.00826
.. |DOI| image:: https://zenodo.org/badge/121782433.svg
   :target: https://zenodo.org/badge/latestdoi/121782433
.. |License| image:: https://img.shields.io/badge/License-BSD%203--Clause-blue.svg
   :target: https://github.com/betteridiot/bamnostic/blob/master/LICENSE
.. |Build status| image:: https://ci.appveyor.com/api/projects/status/y95q02gkv3lgmlf4/branch/master?svg=true
   :target: https://ci.appveyor.com/project/betteridiot/bamnostic/branch/master
.. |conda-forge build| image:: https://dev.azure.com/conda-forge/feedstock-builds/_apis/build/status/bamnostic-feedstock?branchName=main
   :target: https://dev.azure.com/conda-forge/feedstock-builds/_build/latest?definitionId=3668&branchName=main
.. |Total downloads| image:: https://static.pepy.tech/personalized-badge/bamnostic?period=total&units=international_system&left_color=grey&right_color=blue&left_text=total
   :target: https://pepy.tech/projects/bamnostic
.. |Monthly downloads| image:: https://static.pepy.tech/personalized-badge/bamnostic?period=month&units=international_system&left_color=grey&right_color=blue&left_text=per%20month
   :target: https://pepy.tech/projects/bamnostic
.. |PyPI downloads per month| image:: https://img.shields.io/pypi/dm/bamnostic.svg
   :target: https://pypistats.org/packages/bamnostic
.. |Conda downloads| image:: https://img.shields.io/conda/dn/conda-forge/bamnostic.svg
   :target: https://anaconda.org/conda-forge/bamnostic
.. |Total downloads, PyPI and conda| image:: https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/betteridiot/bamnostic/badges/downloads.json
   :target: https://github.com/betteridiot/bamnostic/blob/badges/downloads_detail.json
