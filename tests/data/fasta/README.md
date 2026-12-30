# `tests/data/fasta/` — awkward FASTA files

Written by `make_fasta_cases.py` (pysam 0.24.1, htslib 1.24). Each `*.fa` has the `.fai`
that `samtools faidx` writes for it, and `expected.json` records `pysam.FastaFile`'s
references, lengths and answers for a set of regions.

| File | What it exercises |
|---|---|
| `described.fa` | descriptions after the name; a short last line in each sequence |
| `crlf.fa` | Windows (CRLF) line endings |
| `empty_middle.fa` | a sequence with no bases, which samtools leaves out of the index |
| `mixed_case.fa` | lower case and IUPAC codes, returned as written |
| `short_names.fa` | one-character names (`1`, `X`), as in human assemblies |
| `one_per_line.fa` | one base per line |
| `no_sequences.fa` | an empty file |
| `ragged.fa` | inconsistent line lengths, which samtools refuses (no `.fai`) |
