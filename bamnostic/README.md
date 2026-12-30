# `bamnostic/` — the package

Pure-Python, standard-library-only code. Each module has a docstring describing what it
does and which specification it follows.

| Module | Purpose |
|---|---|
| `__init__.py` | public names: `AlignmentFile`, `AlignedSegment`, `build_index`, the `example_*` paths |
| `core.py` | `AlignmentFile` (pysam-style entry point, picks the reader or writer from the mode), `AlignedSegment` |
| `bam.py` | `BamReader`, `BamWriter`: BAM reading, region queries, writing |
| `bgzf.py` | BGZF block reading and writing (derived from Biopython's `Bio.bgzf` by Peter Cock) |
| `bai.py`, `csi.py` | BAI and CSI index readers for BAM files |
| `sam.py` | `SamReader`, `SamWriter`: plain and bgzipped SAM |
| `tbi.py` | TBI, CSI and BAI index reader for bgzipped text |
| `records.py` | SAM text and fields to binary BAM records, and back |
| `cram.py` | `CramReader`: CRAM 2.x/3.x containers, slices and records |
| `cram_encodings.py` | CRAM data series encodings and the compression header |
| `cram_writer.py` | `CramWriter`: CRAM 3.0/3.1 output |
| `crai.py` | CRAI index reader |
| `rans.py`, `arith.py`, `fqzcomp.py`, `tokenizer.py`, `xz.py` | CRAM block codecs (rANS, adaptive arithmetic, FQZComp qualities, read-name tokenizer, LZMA) |
| `fasta.py` | `FastaFile`: indexed FASTA access (pysam-style) |
| `indexing.py` | `build_index`: BAI, CSI, TBI and CRAI writing, following htslib |
| `utils.py` | shared helpers (region parsing, flag decoding, caching) |
| `*.pyi`, `py.typed` | type stubs (PEP 561), so type checkers see full annotations while the code stays Python 2.7 compatible |
| `data/` | example files installed with the package; see `data/README.md` |
| `version` | the package version |
