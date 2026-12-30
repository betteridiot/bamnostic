# `tests/data/large/` — indexes of a large generated BAM file

`tests.helpers.build_large_bam()` builds the same 5.7 MB BAM file (29,086 reads on two
references of 2 Mb and 300 kb) on every platform and Python version: the reads come from
a small fixed random-number generator and the BGZF blocks are stored uncompressed, so the
bytes do not depend on the zlib in use. The file is big enough for htslib's index
compression (merging chunks closer than 64 KB) to make real decisions, and it is laid out
to reach every branch of it: a sparse stretch whose parent bins do not exist, a gap with
no reads (empty linear-index windows), and long reads in higher bins.
`build_large_bam(first_reference_only=True)` writes only the first reference's reads, so
the last chunk in the file belongs to reference 0.

| Files | Made with |
|---|---|
| `large.bam.bai`, `large_first_reference.bam.bai` | `samtools index` |
| `large.bam.csi`, `large_first_reference.bam.csi` | `samtools index -c` (14-bit bins, depth 3) |
| `large.bam.m12.csi`, `large_first_reference.bam.m12.csi` | `samtools index -c -m 12` (12-bit bins) |

`tests.helpers.build_header_only_bam()` writes a BAM file with references but no reads;
`header_only.bam.bai` and `header_only.bam.csi` are samtools' indexes of it.
`build_unaligned_bam()` and `build_unaligned_sam()` write files with no references at all
(only unplaced reads); `unaligned.bam.*` and `unaligned.sam.gz.*` are samtools' indexes of
them. (`samtools quickcheck` flags such files, but samtools indexes them.)

`tests.helpers.build_large_sam()` does the same for bgzipped SAM text (10,540 records):
references declared out of alphabetical order, `@SQ` lines with `LN` before `SN` and extra
fields containing colons, every CIGAR operation, placed unmapped and unplaced (`*`)
reads. `build_large_sam(header_only=True)` writes only the header.

| Files | Made with |
|---|---|
| `large_sam.sam.gz.bai`, `header_only_sam.sam.gz.bai` | `samtools index` |
| `large_sam.sam.gz.csi`, `header_only_sam.sam.gz.csi` | `samtools index -c` |
| `large_sam.sam.gz.tbi` | `tabix -p sam` |
| `large_sam.sam.gz.tabix.csi` | `tabix --csi -p sam` |

Regenerate with `python tests/data/large/make_large_indexes.py` (needs pysam).
