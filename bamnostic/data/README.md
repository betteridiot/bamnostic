# Example data

`example.bam` is the `ex1` example from samtools (3,270 reads on `chr1` and `chr2`).
The other files are the same reads and reference in the forms bamnostic reads and
writes. All of them were written by htslib and samtools 1.24 (through pysam 0.24.1),
not by bamnostic, so they serve as independent references in the tests.

| File | Attribute | Contents | Made with |
|---|---|---|---|
| `example.bam` | `bamnostic.example_bam` | the reads, as BAM | samtools (original example) |
| `example.bam.bai`, `example.bam.csi` | | BAM indexes | `samtools index`, `samtools index -c` |
| `example.sam` | `bamnostic.example_sam` | the reads as plain SAM text (not indexable) | `samtools view -h --no-PG` |
| `example.sam.gz` | `bamnostic.example_sam_gz` | the reads as bgzipped SAM | `bgzip` of `example.sam` |
| `example.sam.gz.bai`, `example.sam.gz.csi` | | indexes by header reference ID | `samtools index`, `samtools index -c` |
| `example.sam.gz.tbi` | | tabix index | `tabix -p sam` |
| `example.cram`, `example.cram.crai` | `bamnostic.example_cram` | the reads as CRAM 3.0, stored against `example.fa` | `samtools view -C --output-fmt-option version=3.0`, `samtools index` |
| `example_v3.1.cram`, `example_v3.1.cram.crai` | `bamnostic.example_cram_v31` | the reads as CRAM 3.1 (htslib's default codecs) | `samtools view -C --output-fmt-option version=3.1`, `samtools index` |
| `example.fa`, `example.fa.fai` | `bamnostic.example_fasta` | the reference the reads were aligned to | samtools `ex1.fa`, `samtools faidx` |

When a file has several indexes, bamnostic (like htslib) uses the `.csi` first, then the
`.bai`, then the `.tbi`; pass `index_filename` to choose one.

The `UR` (file path) fields that samtools adds to CRAM headers were removed with
`samtools reheader`; the `M5` checksums were kept. Pass `bamnostic.example_fasta` as
`reference_filename` to read the CRAM files. When htslib decodes a CRAM file it adds `MD`
and `NM` tags computed from the reference, so CRAM reads carry those two tags where the
BAM reads do not; bamnostic does the same by default (`decode_md=False` turns it off).

To regenerate these files, run `tests/data/make_example_data.py` from the repository root.

`ex1.fa` and the example reads come from samtools and pysam, distributed under the MIT
license:

    Copyright (c) 2008-2009 Genome Research Ltd.

    Permission is hereby granted, free of charge, to any person obtaining a copy of this
    software and associated documentation files (the "Software"), to deal in the Software
    without restriction, including without limitation the rights to use, copy, modify,
    merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
    permit persons to whom the Software is furnished to do so, subject to the following
    conditions:

    The above copyright notice and this permission notice shall be included in all copies
    or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
    INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
    PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
    HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF
    CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE
    OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
