# Changelog

All notable changes to bamnostic are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses
[semantic versioning](https://semver.org/).

## [2.0.2] - 2026-12-30

### Fixed

- On Windows with Python 2, queries on a reference whose BAI linear index has a single
  entry failed with `TypeError: object of type 'long' has no len()`. Windows Python 2
  returns 64-bit index values as `long`, which a type check for `int` missed.

## [2.0.1] - 2026-12-30

### Fixed

- A `BamWriter` (or `AlignmentFile(..., 'wb')`) opened without a header wrote no header
  at all, leaving a file nothing could read (issue #42). It now writes an empty header,
  and refuses a read whose reference is not in the header with a `ValueError` that says
  how to pass one (`copy_header=` the input file, for example).

## [2.0.0] - 2026-12-30

bamnostic now reads and writes SAM, BAM and CRAM, builds their indexes, and gives the
same answers as htslib (and so pysam and samtools) wherever it is checked. It still needs
only the Python standard library and runs on CPython 2.7 and 3.6 or later and on PyPy.

### Added

- **SAM**: reading and writing plain and bgzipped SAM (`bamnostic.sam`), with random
  access through TBI, CSI or BAI indexes of bgzipped files.
- **CRAM reading** (`bamnostic.cram`): CRAM 2.1, 3.0 and 3.1, every block compression
  method (gzip, bzip2, lzma, rANS 4x8 and Nx16, the adaptive arithmetic coder, FQZComp
  qualities and the read-name tokenizer), reads rebuilt against the reference with
  `MD`/`NM` generated as htslib does, and indexed `fetch`, `count`, `count_coverage` and
  `mate` through CRAI files. A pure-Python xz decoder covers Python 2.7, which has no
  `lzma` module.
- **CRAM writing** (`bamnostic.cram_writer.CramWriter`, or `AlignmentFile(path, 'wc')`):
  CRAM 3.0 or 3.1, against a reference or reference-free, with an optional CRAI index.
- **Index building** (`bamnostic.build_index`): BAI and CSI for BAM; BAI and CSI
  (samtools style) or TBI and CSI (tabix style) for bgzipped SAM; CRAI for CRAM. The
  indexes hold the same content as samtools' and tabix's.
- **Reference access** (`bamnostic.fasta.FastaFile`), with pysam's interface.
- **pysam's mode letters** in `AlignmentFile`: `'r'` detects SAM, BAM or CRAM; `'rb'`,
  `'rc'`; `'w'`, `'wz'`, `'wb'`, `'wc'`; pysam's `format_options` for CRAM output.
- `one_based=True` for 1-based region strings, as in samtools (the default stays
  0-based for compatibility); `multiple_iterators=True`.
- **Example files** for every format, each with its indexes, and the reference they were
  aligned to: `bamnostic.example_sam`, `example_sam_gz`, `example_cram`,
  `example_cram_v31` and `example_fasta`, alongside `example_bam`.
- **Type stubs** (PEP 561) for the new modules.
- **Test suite**: four levels (`basic`, `intermediate`, `advanced`, `exhaustive`),
  reference files and answers from htslib, damaged-file tests, large generated files
  for index building, tests that run the examples in the README and user guide, and a
  mutmut configuration for mutation testing.
- **Continuous integration** on GitHub Actions (Linux, Windows and macOS, Python 2.7 to
  3.14 and PyPy) with a single "all tests passed" check for branch protection, and a
  weekly job that adds up PyPI and conda downloads for a README badge.

### Changed

- `fetch` and `count` choose index chunks the way htslib does, so they return the same
  reads as pysam. Docstring examples were updated to htslib's answers.
- `fetch` and `count` on BAM files decode only the reads that overlap the region, checking
  the others from their fixed fields; queries are about four times faster on the example
  data, with the same results.
- `AlignmentFile(path)` with no mode now detects the format (as pysam does) instead of
  assuming BAM. BAM files behave as before.
- `mapped`, `unmapped` and `nocoordinate` raise `ValueError` when there is no index (or
  the index, such as CRAI, records no read counts); before, they failed with
  `AttributeError`.
- Malformed regions raise `ValueError` everywhere (some raised `AssertionError`).
- Printed reads are valid SAM: integer tags print as `i` (`MF:i:192`, not the BAM type
  code `MF:C:192`) and `B` arrays as `B:type,values`.
- bamnostic no longer replaces `warnings.formatwarning` when imported.
- The packaged `example.bam.bai` was regenerated with current samtools, and a `.csi`
  index was added beside it.
- `has_index()` returns `False` rather than `None` when there is no index.
- The installed package no longer includes a top-level `tests` package; the tests and
  their data ship in the source distribution.

### Fixed

- Headers: values containing colons, `@CO` text, and `LN`/`PI` as integers.
- Reads: reference spans and `query_alignment_*` values from the CIGAR (soft clips),
  missing qualities as `None`, `Z`/`H` tag parsing, and contig names containing `:`,
  `-` or `*` (such as HLA alleles).
- Region queries: the overlap test, `{contig}:start-end` strings, and unplaced reads
  through `fetch('*')`.
- `count_coverage`, `mate()`, and `head()` (which moved the file position).
- `BamWriter`: header from `copy_header` or from text and reference lists, `x` mode on
  Python 2, file objects, `pathlib` paths, append mode, and exact block lengths.
- BGZF: blocks over the size limit, empty blocks in the middle of a file (reading
  stopped there without error), `readline()`, and clear errors for truncated blocks.
- BAM files with a header but no reads, or uncompressed blocks, were rejected.
- An invalid CIGAR operation raises `ValueError` instead of `IndexError`; a block whose
  stored size is wrong but whose checksum is right is read, as htslib does.
- CSI indexes at depths other than 5 reported zero read counts.

### Removed

- Classifiers for Python versions that are not supported or tested (3.0 to 3.5).

[2.0.2]: https://github.com/betteridiot/bamnostic/compare/v2.0.1...v2.0.2
[2.0.1]: https://github.com/betteridiot/bamnostic/compare/v2.0.0...v2.0.1
[2.0.0]: https://github.com/betteridiot/bamnostic/compare/v1.3.0...v2.0.0
