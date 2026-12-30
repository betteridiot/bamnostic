Quickstart
----------

bamnostic is meant to be a drop-in replacement for the SAM, BAM and CRAM parts of
`pysam <https://github.com/pysam-developers/pysam>`__, so the API follows pysam's. The
examples below use the files that come with bamnostic (see :doc:`example_data`).

.. note:: ``pileup()`` is not supported.

Importing bamnostic
~~~~~~~~~~~~~~~~~~~

.. code-block:: pycon

    >>> import bamnostic as bs

Opening a file
~~~~~~~~~~~~~~

``bamnostic.example_bam`` is the path to a small BAM file installed with the package. It
has two references and an index, so random access works.

.. code-block:: pycon

    >>> bam = bs.AlignmentFile(bs.example_bam, 'rb')
    >>> bam.references, bam.lengths
    (('chr1', 'chr2'), (1575, 1584))

SAM and CRAM files open the same way: ``'r'`` detects the format, and ``'rc'`` opens CRAM.
CRAM files need the reference they were written against.

.. code-block:: pycon

    >>> sam = bs.AlignmentFile(bs.example_sam_gz, 'r')
    >>> cram = bs.AlignmentFile(bs.example_cram, 'rc', reference_filename=bs.example_fasta)

The header
~~~~~~~~~~

The example BAM file's header only lists its references, so ``header`` gives a dictionary
of reference ID to name and length. Files with a full SAM header give the parsed header.

.. code-block:: pycon

    >>> bam.header
    {0: ('chr1', 1575), 1: ('chr2', 1584)}

Looking at the first reads with ``head()``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``head()`` returns the first reads without moving the file position. Printed reads are
valid SAM lines, with optional fields in alphabetical order.

.. code-block:: pycon

    >>> for read in bam.head(n=2):
    ...     print(read)
    EAS56_57:6:190:289:82	69	chr1	100	0	*	=	100	0	CTCAAGGTTGTTGCAAGGGGGTCTATGTGAACAAA	<<<7<<<;<<<<<<<<8;;<7;4<;<;;;;;94<;	MF:i:192
    EAS56_57:6:190:289:82	137	chr1	100	73	35M	=	100	0	AGGGGTGCAGAGCCGAGTCACGGGGTTGCCAGCAC	<<<<<<;<<<<<<<<<<;<<;<<<<;8<6;9;;2;	Aq:i:0	H0:i:1	H1:i:0	MF:i:64	NM:i:0	UQ:i:0

Reading reads one at a time
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: pycon

    >>> first_read = next(bam)
    >>> print(first_read.read_name)
    EAS56_57:6:190:289:82
    >>> first_read.flag
    69
    >>> bs.utils.flag_decode(first_read.flag)
    [(1, 'read paired'), (4, 'read unmapped'), (64, 'first in pair')]

Exploring a read
~~~~~~~~~~~~~~~~

This read has a 5-base insertion in its CIGAR string:

.. code-block:: pycon

    >>> complex_read = next(read for read in bs.AlignmentFile(bs.example_bam, 'rb')
    ...                     if read.read_name == 'EAS218_4:1:48:9:409')
    >>> print(complex_read)
    EAS218_4:1:48:9:409	99	chr1	271	75	18M5I12M	=	464	228	GTTTAGTGCCTTTGTTCACATAGACCCCCTTGCAA	<<<<<<<<<<<<<:<<<<<<<<<<<<<<<<<<<<<	Aq:i:75	H0:i:0	H1:i:0	MF:i:130	NM:i:0	UQ:i:0

Printed reads use SAM's 1-based positions, but attributes are 0-based, as in Python and
pysam. ``reference_start`` and ``reference_end`` give the aligned span on the reference;
``query_alignment_start`` is a position in the read, after any soft clipping (this read has
none).

.. code-block:: pycon

    >>> complex_read.pos, complex_read.reference_start, complex_read.reference_end
    (270, 270, 300)
    >>> complex_read.query_alignment_start
    0
    >>> print(complex_read.cigarstring)
    18M5I12M
    >>> complex_read.cigartuples
    [(0, 18), (1, 5), (0, 12)]

Because of the insertion, the read is 5 bases longer than its span on the reference:

.. code-block:: pycon

    >>> complex_read.query_length, complex_read.query_alignment_length, complex_read.reference_length
    (35, 35, 30)
    >>> print(complex_read.query_sequence)
    GTTTAGTGCCTTTGTTCACATAGACCCCCTTGCAA

Quality scores are available as the SAM text string and as Phred values:

.. code-block:: pycon

    >>> print(complex_read.qual)
    <<<<<<<<<<<<<:<<<<<<<<<<<<<<<<<<<<<
    >>> list(complex_read.query_qualities)[:15]
    [27, 27, 27, 27, 27, 27, 27, 27, 27, 27, 27, 27, 27, 25, 27]

Random access
~~~~~~~~~~~~~

With an index, ``fetch()`` returns the reads that overlap a region. Coordinates are
0-based and half-open, as in pysam.

.. code-block:: pycon

    >>> for read in list(bam.fetch('chr2', 1, 100))[:3]:
    ...     print('%s %d %s' % (read.read_name, read.pos, read.cigarstring))
    B7_591:8:4:841:340 0 36M
    EAS54_67:4:142:943:582 0 35M
    EAS54_67:6:43:859:229 0 35M

Region strings work too. They are 0-based by default, for compatibility with earlier
versions of bamnostic; pass ``one_based=True`` to read them as samtools does.

.. code-block:: pycon

    >>> bam.count('chr2', 0, 100)
    83
    >>> bam.count('chr2:1-100', one_based=True)
    83

``count_coverage()`` counts the A, C, G and T bases at each position, and ``mapped`` and
``unmapped`` give the totals from the index:

.. code-block:: pycon

    >>> coverage = bam.count_coverage('chr1', 100, 105)
    >>> [list(bases) for bases in coverage]
    [[0, 0, 0, 0, 0], [0, 0, 0, 0, 0], [1, 1, 2, 2, 0], [0, 0, 0, 0, 2]]
    >>> bam.mapped, bam.unmapped
    (3235, 35)

Writing files
~~~~~~~~~~~~~

The write modes follow pysam as well: ``'wb'`` for BAM, ``'w'`` for SAM, ``'wc'`` for CRAM.
``bamnostic.build_index()`` indexes the result.

.. code-block:: pycon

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
