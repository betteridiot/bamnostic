# `tests/data/cram/` — CRAM corpus

CRAM files written by htslib 1.24 (through pysam 0.24.1) from simulated read pairs and
edge cases, by `make_cram_corpus.py` (run with `N_PAIRS=60`; `NO_LONG_READ=1` for all but
`long_cigar_v30.cram`).

| File | What it exercises |
|---|---|
| `pairs_v30.cram` | CRAM 3.0, mates in the same slice, template lengths |
| `pairs_small_slices.cram` | many small slices and containers; mates split across slices |
| `pairs_v31_archive.cram` | CRAM 3.1 `archive` profile codecs |
| `embed_ref.cram` | reference embedded in the file |
| `no_ref.cram` | reference-free CRAM |
| `unsorted_multiref.cram` | multi-reference slices (no index: unsorted) |
| `long_cigar_v30.cram` | a 70,000-operation CIGAR |
| `example_v21.cram` | the packaged example reads as CRAM 2.1 (`samtools view -C --output-fmt-option version=2.1 -T example.fa`), read against `bamnostic/data/example.fa` |
| `*.crai` | htslib's indexes, the reference for bamnostic's CRAI builder |
| `ref.fa`, `ref.fa.fai` | the simulated reference |
| `expected_reads.json.gz` | every read as pysam decodes it, in SAM text |
| `expected_fetch.json` | pysam's `fetch` answers for windows across each indexed file |
| `fasta_expected.json` | `pysam.FastaFile` answers, to check `bamnostic.fasta` |
