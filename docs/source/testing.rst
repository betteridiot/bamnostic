Running the tests
-----------------

bamnostic's tests use `pytest <https://docs.pytest.org/>`__ and need nothing else: no
compiled code, no network access and no other bioinformatics tools. The same suite runs on
CPython 2.7 and 3.6 or later, and on PyPy.

Setting up
~~~~~~~~~~

From a source checkout:

.. code-block:: bash

    pip install -e .
    pip install pytest

Python 2.7 needs pytest 4.6, the last release that supports it.

Running the suite
~~~~~~~~~~~~~~~~~

.. code-block:: bash

    # every test, plus the examples in the docstrings
    pytest --doctest-modules tests bamnostic

    # stop at the first failure and show print output
    pytest -x -s tests

The docstring examples compare printed reads, which contain tabs, so give pytest the same
options the project uses:

.. code-block:: bash

    pytest --doctest-modules -o doctest_optionflags="NORMALIZE_WHITESPACE ALLOW_UNICODE ELLIPSIS ALLOW_BYTES" tests bamnostic

Test levels
~~~~~~~~~~~

Every test carries one of four markers, so you can run the part you need:

.. list-table::
   :header-rows: 1
   :widths: 18 52 30

   * - Level
     - What it covers
     - Command
   * - ``basic``
     - imports, opening each format, headers, reading reads, the packaged example files
     - ``pytest -m basic``
   * - ``intermediate``
     - region queries, counting, coverage, tags, writing SAM and BAM, index building,
       opening files through ``AlignmentFile`` mode letters
     - ``pytest -m intermediate``
   * - ``advanced``
     - edge cases pinned to htslib's answers, deliberately broken files, CRAM reading and
       writing, the compression codecs
     - ``pytest -m advanced``
   * - ``exhaustive``
     - long sweeps, about 7 minutes on CPython 3.12: region queries in every format
       against a brute-force answer, write-and-read-back round trips through every writer
       option, indexes built on random subsets, codec round trips; skipped unless asked for
     - ``pytest --run-exhaustive`` or ``BAMNOSTIC_EXHAUSTIVE=1 pytest``

Combine levels with pytest's marker expressions, for example ``pytest -m "basic or
intermediate"``.

What the answers are checked against
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

bamnostic aims to give the same answers as htslib (and so pysam and samtools). The tests
check that with files and answers produced by htslib, stored in the repository, so htslib
itself is not needed to run them:

* **Example files** (``bamnostic/data``): the same reads as BAM, SAM, bgzipped SAM and
  CRAM 3.0 and 3.1, with htslib-written indexes. Readers must return identical reads from
  each format, and bamnostic's index builder must reproduce htslib's indexes.
* **Edge cases** (``tests/data/fixture.bam``): reads chosen to break naive parsers (long
  CIGARs, missing sequences and qualities, unusual tags), with htslib's answers recorded
  in the tests.
* **CRAM corpus** (``tests/data/cram``): CRAM files written by htslib with different
  versions and options, the reads pysam decodes from them, and the reads pysam's
  ``fetch`` returns for many regions.
* **Codec vectors** (``tests/data/codecs/htscodecs``): official test vectors from the
  htscodecs project for the CRAM compression codecs.
* **Broken files**: the ``mutant_dir`` fixture builds twelve damaged or unusual copies of
  ``example.bam`` (truncated, corrupted, missing end-of-file marker, no reads, uncompressed
  blocks); ``tests/helpers.py`` records what htslib does with each, and bamnostic must read
  what htslib reads and raise a clear error where htslib fails.
* **FASTA files** (``tests/data/fasta``): awkward layouts (Windows line endings, empty
  sequences, descriptions) with the indexes ``samtools faidx`` writes for them.

If pysam happens to be installed, a few extra tests also ask htslib to read files that
bamnostic wrote. They are skipped otherwise.

Mutation testing
~~~~~~~~~~~~~~~~

Passing tests show that the code does what the tests check; mutation testing shows how
much the tests check. `mutmut <https://mutmut.readthedocs.io>`__ makes many small changes
to the code (a ``<`` becomes ``<=``, a constant changes) and runs the tests against each;
a change that no test notices points at untested behavior. The configuration is in
``pyproject.toml``:

.. code-block:: bash

    pip install mutmut pytest
    mutmut run          # resumes where it stopped if interrupted
    mutmut results      # list the changes no test noticed
    mutmut show NAME    # show one of them

Some surviving changes cannot be detected by any test (for example ``'ascii'`` becoming
``'ASCII'``, which names the same codec) or only reword an error message; the rest are
worth a test. ``mutants/``, mutmut's working folder, is listed in ``.gitignore``.

After adding tests, delete ``mutants/`` (or the results stored in its ``*.meta`` files)
before re-running: mutmut reuses stored results for mutants it has already run, so
``mutmut run NAME`` alone does not re-test a mutant that survived earlier.

Checking the documentation
~~~~~~~~~~~~~~~~~~~~~~~~~~

``tests/test_documentation.py`` runs the ``>>>`` examples in ``README.md`` and in these
pages (the quickstart and the example data page), so the documentation cannot drift from
what the code does.

Regenerating test data
~~~~~~~~~~~~~~~~~~~~~~

The reference files are regenerated with pysam, never with bamnostic:

* ``tests/data/make_example_data.py``: the packaged example files and their indexes
* ``tests/data/make_edge_cases_fixture.py``: the edge-case BAM and its index
* ``tests/data/cram/make_cram_corpus.py``: the CRAM corpus
* ``tests/data/fasta/make_fasta_cases.py``: awkward FASTA files with ``samtools faidx`` indexes

Each ``tests/data`` folder has a ``README.md`` describing its files and where they came
from.
