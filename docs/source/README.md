# `docs/source/` — Sphinx sources

Sphinx reads only the `.rst` files here (`conf.py` sets `source_suffix = '.rst'`), so this
README is not part of the built documentation.

| File | Page |
|---|---|
| `index.rst` | front page and table of contents |
| `install.rst` | installation |
| `quickstart.rst` | getting started |
| `example_data.rst` | the example files installed with bamnostic |
| `testing.rst` | running the test suite |
| `bamnostic.rst` | API reference (autodoc from the docstrings) |
| `support.rst` | citation and support |
| `conf.py` | Sphinx configuration (autodoc, Napoleon for Google-style docstrings) |

The `>>>` examples in `quickstart.rst` and `example_data.rst` are run by
`tests/test_documentation.py`, so keep their output exact.
