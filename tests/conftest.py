"""Shared pytest configuration and fixtures for the bamnostic test suite.

The suite is split into four levels, selected with pytest markers:

* ``basic``: imports, opening files and reading headers and reads
* ``intermediate``: region queries, counting, tags and writing
* ``advanced``: edge cases pinned to htslib's answers and deliberately broken files
* ``exhaustive``: long parameter sweeps; skipped unless ``--run-exhaustive`` is
  given or ``BAMNOSTIC_EXHAUSTIVE=1`` is set

Example:
    Run one level, or everything including the exhaustive sweeps::

        pytest -m basic
        pytest --run-exhaustive
"""

import os
import shutil
import tempfile
import warnings

import pytest

import bamnostic
from tests import helpers

collect_ignore = ['data']

LEVELS = (
    ('basic', 'imports, opening files, headers and reads'),
    ('intermediate', 'region queries, counting, tags and writing'),
    ('advanced', 'edge cases pinned to htslib and deliberately broken files'),
    ('exhaustive', 'long parameter sweeps (opt-in)'),
)


def pytest_addoption(parser):
    parser.addoption(
        '--run-exhaustive',
        action='store_true',
        default=False,
        help='run tests marked exhaustive',
    )


def pytest_configure(config):
    for name, description in LEVELS:
        config.addinivalue_line('markers', '{}: {}'.format(name, description))


def pytest_collection_modifyitems(config, items):
    run_exhaustive = (
        config.getoption('--run-exhaustive')
        or os.environ.get('BAMNOSTIC_EXHAUSTIVE') == '1'
    )
    marker_expression = config.getoption('-m', default='') or ''
    if run_exhaustive or 'exhaustive' in marker_expression:
        return
    skip_exhaustive = pytest.mark.skip(
        reason='exhaustive test: use --run-exhaustive'
    )
    for item in items:
        if 'exhaustive' in item.keywords:
            item.add_marker(skip_exhaustive)


@pytest.fixture(scope='session')
def example_bam():
    """Path to the BAM file bundled with bamnostic."""
    return bamnostic.example_bam


@pytest.fixture(scope='session')
def edge_case_bam():
    """Path to the htslib-generated edge-case fixture (see ``tests/data``)."""
    return helpers.EDGE_CASE_BAM


@pytest.fixture(scope='session')
def mutant_dir():
    """Directory holding every deliberately broken variant of ``example.bam``."""
    directory = tempfile.mkdtemp(prefix='bamnostic_mutants_')
    helpers.build_mutants(directory)
    yield directory
    shutil.rmtree(directory, ignore_errors=True)


@pytest.fixture
def work_dir():
    """A fresh temporary directory, removed after the test."""
    directory = tempfile.mkdtemp(prefix='bamnostic_test_')
    yield directory
    shutil.rmtree(directory, ignore_errors=True)


@pytest.fixture
def open_bam():
    """Factory that opens BAM files quietly and closes them after the test."""
    opened = []

    def opener(path, *args, **kwargs):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            handle = bamnostic.AlignmentFile(path, *args, **kwargs)
        opened.append(handle)
        return handle

    yield opener
    for handle in opened:
        try:
            handle.close()
        except Exception:
            pass
