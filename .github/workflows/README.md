# `.github/workflows/` — GitHub Actions

GitHub Actions only reads the `.yml` files here; this README is for people.

| Workflow | When | What it does |
|---|---|---|
| `download-badge.yml` | weekly (Mondays) and on demand | runs `../scripts/download_counts.py` and commits `downloads.json` and `downloads_detail.json` to the `badges` branch, which the README's "total downloads" badge reads |

`download-badge.yml` needs the repository secret `PEPY_API_KEY` (Settings → Secrets and
variables → Actions). Until it has run once, the badge shows an error.
