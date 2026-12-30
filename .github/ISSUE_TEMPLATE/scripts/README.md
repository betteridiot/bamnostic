# `.github/scripts/` — repository automation

| File | Purpose |
|---|---|
| `download_counts.py` | adds up all-time downloads from PyPI (pepy.tech) and conda (anaconda.org: conda-forge, anaconda, bioconda) and writes the JSON behind the README's "total downloads" badge; run weekly by `../workflows/download-badge.yml` |

The script needs the repository secret `PEPY_API_KEY`, a free key from
https://pepy.tech (account page, "API keys"). Its tests are in
`tests/test_download_counts.py`.

The counts come from different services and measure slightly different things: pepy
includes downloads from PyPI's known mirrors, and anaconda.org counts every download of
every build. Treat the total as an indication of reach, not an exact number of users.
