Example data
------------

bamnostic installs a small set of example files: the same 3,270 reads (the ``ex1``
example from samtools, aligned to two short contigs, ``chr1`` and ``chr2``) in every
format bamnostic reads, each with its index, plus the reference the reads were aligned
to. They are useful for trying the API, for comparing formats, and as test fixtures.

Every file was written by htslib and samtools 1.24 (through pysam), not by bamnostic, so
they are independent references. The paths are available as module attributes:

.. list-table::
   :header-rows: 1
   :widths: 28 32 40

   * - Attribute
     - File (and indexes)
     - Contents
   * - ``bamnostic.example_bam``
     - ``example.bam`` (``.bai``, ``.csi``)
     - the reads as BAM
   * - ``bamnostic.example_sam``
     - ``example.sam``
     - the reads as plain SAM text; plain SAM cannot be indexed, so it supports
       iteration but not region queries
   * - ``bamnostic.example_sam_gz``
     - ``example.sam.gz`` (``.bai``, ``.csi``, ``.tbi``)
     - the reads as bgzip-compressed SAM, indexed by samtools (``.bai``, ``.csi``) and
       tabix (``.tbi``)
   * - ``bamnostic.example_cram``
     - ``example.cram`` (``.crai``)
     - the reads as CRAM 3.0, stored against ``example.fa``
   * - ``bamnostic.example_cram_v31``
     - ``example_v3.1.cram`` (``.crai``)
     - the reads as CRAM 3.1, using htslib's default 3.1 codecs
   * - ``bamnostic.example_fasta``
     - ``example.fa`` (``.fai``)
     - the reference sequences (samtools' ``ex1.fa``)

Opening each format
~~~~~~~~~~~~~~~~~~~

:py:class:`bamnostic.AlignmentFile` chooses the reader from the mode letters, as pysam
does: ``'rb'`` for BAM, ``'rc'`` for CRAM, and ``'r'`` to detect the format from the file.

.. code-block:: pycon

    >>> import bamnostic as bs
    >>> bam = bs.AlignmentFile(bs.example_bam, 'rb')
    >>> sam = bs.AlignmentFile(bs.example_sam_gz, 'r')
    >>> cram = bs.AlignmentFile(bs.example_cram, 'rc', reference_filename=bs.example_fasta)
    >>> type(bam).__name__, type(sam).__name__, type(cram).__name__
    ('AlignmentFile', 'SamReader', 'CramReader')

The three files answer region queries identically:

.. code-block:: pycon

    >>> bam.count('chr2', 1000, 1100), sam.count('chr2', 1000, 1100), cram.count('chr2', 1000, 1100)
    (178, 178, 178)

CRAM files store bases as differences from the reference, so they need it to be read.
Pass ``reference_filename``; bamnostic checks the reference against the checksums in the
file and raises :py:exc:`ValueError` if it does not match.

.. code-block:: pycon

    >>> cram31 = bs.AlignmentFile(bs.example_cram_v31, 'r', reference_filename=bs.example_fasta)
    >>> cram31.major_version, cram31.minor_version
    (3, 1)

When htslib decodes CRAM it adds ``MD`` and ``NM`` tags computed from the reference;
bamnostic does the same by default, so CRAM reads carry those two tags where the BAM reads
do not. Pass ``decode_md=False`` to leave them out.

.. code-block:: pycon

    >>> print(next(cram.fetch('chr1', 100, 200)).get_tag('MD'))
    35

The plain SAM file is read from start to end:

.. code-block:: pycon

    >>> plain = bs.AlignmentFile(bs.example_sam, 'r')
    >>> print(next(plain).read_name)
    EAS56_57:6:190:289:82
    >>> plain.has_index()
    False

Choosing an index
~~~~~~~~~~~~~~~~~

When a file has several indexes, bamnostic (like htslib) uses ``.csi`` first, then
``.bai``, then ``.tbi``. Pass ``index_filename`` to choose one:

.. code-block:: pycon

    >>> tabix = bs.AlignmentFile(bs.example_sam_gz, 'r', index_filename=bs.example_sam_gz + '.tbi')
    >>> tabix.count('chr1', 100, 200)
    50

The reference
~~~~~~~~~~~~~

:py:class:`bamnostic.fasta.FastaFile` gives random access to ``example.fa``, with the same
interface as :py:class:`pysam.FastaFile`:

.. code-block:: pycon

    >>> from bamnostic.fasta import FastaFile
    >>> reference = FastaFile(bs.example_fasta)
    >>> reference.references, reference.lengths
    (('chr1', 'chr2'), (1575, 1584))
    >>> print(reference.fetch('chr1', 0, 20))
    CACTAGTGGCTCATTGTAAA

Writing and indexing your own copies
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The example files can be converted between formats and re-indexed. Work on copies: the
packaged files may be read-only, and their indexes are references in the test suite.

.. code-block:: pycon

    >>> import os, shutil, tempfile
    >>> folder = tempfile.mkdtemp()
    >>> target = os.path.join(folder, 'copy.cram')
    >>> writer = bs.AlignmentFile(target, 'wc', copy_header=bs.example_bam,
    ...                           reference_filename=bs.example_fasta)
    >>> for read in bs.AlignmentFile(bs.example_bam, 'rb'):
    ...     writer.write(read)
    >>> writer.close()
    >>> print(os.path.basename(bs.build_index(target)))
    copy.cram.crai
    >>> bs.AlignmentFile(target, 'rc', reference_filename=bs.example_fasta).count('chr2')
    1806

Provenance and license
~~~~~~~~~~~~~~~~~~~~~~

``example.bam`` and ``ex1.fa`` come from the samtools examples (as distributed with pysam),
copyright 2008-2009 Genome Research Ltd., under the MIT license; the full notice is in
``bamnostic/data/README.md``. To regenerate every example file, run
``tests/data/make_example_data.py`` from a source checkout with pysam installed.
