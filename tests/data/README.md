# `tests/data/` — reference files for the tests

Every file here was written by htslib (through pysam) or comes from an upstream project;
none was written by bamnostic. pytest does not collect anything in this folder.

| Path | Contents |
|---|---|
| `fixture.bam`, `fixture.bam.bai` | edge-case reads (long CIGARs, missing SEQ/QUAL, typed and array tags, unusual contig names) |
| `make_edge_cases_fixture.py` | regenerates the fixture with pysam |
| `make_example_data.py` | regenerates the example files in `bamnostic/data` and `sam/example.sam.gz.tabix.csi` |
| `sam/` | test-only SAM reference files; see `sam/README.md` |
| `cram/` | CRAM corpus and expected answers; see `cram/README.md` |
| `codecs/` | CRAM codec test vectors; see `codecs/README.md` |
| `large/` | samtools indexes of a large BAM that the tests generate; see `large/README.md` |
| `fasta/` | awkward FASTA files with `samtools faidx` indexes; see `fasta/README.md` |
