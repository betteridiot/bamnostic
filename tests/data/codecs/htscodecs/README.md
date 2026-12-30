# htscodecs test vectors

Reference data from [htscodecs](https://github.com/samtools/htscodecs) (`tests/dat`),
the C implementation of the CRAM 3.1 codecs used by htslib. Distributed under the
BSD license in `LICENSE.md` (copyright Genome Research Limited).

- `q4.firstcolumn.gz`, `qvar.firstcolumn.gz`: the first tab-separated column of
  htscodecs' `q4` and `qvar` files with newlines removed, exactly as htscodecs'
  own test scripts prepare them (`cut -f 1 | tr -d '\n'`), then gzipped.
- `u32.gz`: htscodecs' `u32` file, gzipped.
- `r4x16/NAME.FLAGS`: `NAME` compressed by `rans4x16pr -r -oFLAGS`.
- `arith/NAME.FLAGS`: `NAME` compressed by `arith_dynamic -r -oFLAGS`.

- `09.names.gz`, `05.names.gz`, `nv.names.gz`: htscodecs' `names/*.names` read name
  lists (one name per line), gzipped.
- `tok3/NAME.names.LEVEL`: `NAME.names` compressed by `tokenise_name3 -r -LEVEL`
  (levels 1-9 use rANS Nx16, 11-19 the arithmetic coder).
- `q4.lines.gz`, `qvar.lines.gz`: the first column of `q4` and `qvar`, one quality
  string per line (ASCII, Phred+33), gzipped.
- `fqzcomp/NAME.STRATEGY`: `NAME` compressed by `fqzcomp_qual -r -s STRATEGY`. The tool
  stores raw Phred values (each character minus 33), as CRAM does.

`FLAGS` is the format byte (order, 32 states, stripe, cat, run-length, pack, ext).
