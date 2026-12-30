# `tests/data/sam/`

Test-only companions to the packaged `bamnostic/data/example.sam.gz`:

| File | Contents |
|---|---|
| `example.sam.gz.tabix.csi` | CSI index written by `tabix --csi -p sam` (tabix style: depth 6, sequence names stored in the index), for comparison with bamnostic's `build_index(..., index_format='csi', tabix=True)` |
| `example_fetch_truth.json` | htslib's answers to region queries on the example reads, used to check `SamReader.fetch` with every index kind |

Regenerate the CSI with `tests/data/make_example_data.py`.
