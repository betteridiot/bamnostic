# `tests/` — the test suite

pytest only; no compiled code, network access or other tools needed. See
`docs/source/testing.rst` (published as "Running the tests") for the full guide.

```bash
pip install -e . pytest
pytest --doctest-modules -o doctest_optionflags="NORMALIZE_WHITESPACE ALLOW_UNICODE ELLIPSIS ALLOW_BYTES" tests bamnostic
pytest -m basic                 # or intermediate, advanced
pytest --run-exhaustive         # include the long sweeps
mutmut run && mutmut results    # mutation testing (pip install mutmut); see testing.rst
```

| File | Covers |
|---|---|
| `conftest.py` | test levels (markers), `--run-exhaustive`, shared fixtures |
| `helpers.py` | standard-library oracles and builders (BGZF, index parsing, broken-file mutants) |
| `test_basic.py`, `test_intermediate.py` | BAM reading, queries, counting, coverage, writing |
| `test_edge_cases.py` | reads pinned to htslib's answers (`data/fixture.bam`) |
| `test_sam.py` | SAM reading/writing, TBI/CSI/BAI on bgzipped SAM |
| `test_cram.py`, `test_cram_writer.py` | CRAM reading, indexed access, writing |
| `test_codecs.py` | CRAM codecs against official htscodecs vectors |
| `test_indexing.py` | index building against samtools, tabix and htslib output |
| `test_formats.py` | `AlignmentFile` mode letters and format detection |
| `test_example_data.py` | the example files installed with the package |
| `test_damaged_files.py` | damaged BAM files: read what htslib reads, clear errors otherwise |
| `test_cram_encodings.py` | CRAM bit-level codes, byte streams, compression header |
| `test_records.py` | SAM text and fields to BAM records and back, byte for byte; htslib's integer tag types |
| `test_fasta.py` | `bamnostic.fasta` against `samtools faidx` and `pysam.FastaFile` answers |
| `test_exhaustive.py` | the long sweeps (`--run-exhaustive`, about 7 minutes) |
| `test_download_counts.py` | the README's download-badge script (`.github/scripts`) |
| `test_documentation.py` | runs the examples in `README.md` and the user guide |
| `test_build.py` | packaging metadata |
| `data/` | reference files; see `data/README.md` |
