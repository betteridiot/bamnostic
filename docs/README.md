# `docs/` — documentation

| Path | Contents |
|---|---|
| `source/` | the Sphinx sources (reStructuredText) for https://bamnostic.readthedocs.io |
| `build/` | a previously built copy of the HTML docs; Read the Docs builds its own |
| `paper/` | the 2018 Journal of Open Source Software paper |
| `requirements.txt`, `environment.yaml` | what Read the Docs installs to build the docs |
| `Makefile`, `make.bat` | Sphinx build shortcuts |

To build the docs locally:

```bash
pip install -r docs/requirements.txt
cd docs
make html        # or: python -m sphinx -b html source build/html
```
