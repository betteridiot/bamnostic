"""Damaged and unusual BAM files: read what htslib reads, raise clean errors where it fails.

``helpers.build_mutants`` writes variants of ``example.bam`` with one fault each, and
``helpers.MUTANTS`` records what bamnostic must do with each (and what htslib does).
Silently returning wrong or missing reads is the outcome these tests exist to prevent.
"""

import os
import warnings

import pytest

import bamnostic
from tests import helpers

pytestmark = pytest.mark.advanced


def read_all(path, **options):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return [
            str(read)
            for read in bamnostic.AlignmentFile(
                path, 'rb', check_sq=False, **options
            )
        ]


def example_reads():
    return read_all(bamnostic.example_bam)


def test_every_mutant_has_an_expectation(mutant_dir):
    assert sorted(os.listdir(mutant_dir)) == sorted(helpers.MUTANTS)


@pytest.mark.parametrize('name', sorted(helpers.MUTANTS))
def test_mutant(mutant_dir, name):
    path = os.path.join(mutant_dir, name)
    expected = helpers.MUTANTS[name]
    if isinstance(expected, int):
        reads = read_all(path)
        assert len(reads) == expected
        if expected == 3270:
            assert reads == example_reads()
    else:
        with pytest.raises(expected):
            read_all(path)


def test_missing_eof_marker_can_be_ignored(mutant_dir):
    assert (
        read_all(
            os.path.join(mutant_dir, 'truncated_eof.bam'),
            ignore_truncation=True,
        )
        == example_reads()
    )


def test_file_cut_inside_a_block_raises_oserror(mutant_dir):
    with pytest.raises((IOError, OSError)):
        read_all(
            os.path.join(mutant_dir, 'truncated_mid_block.bam'),
            ignore_truncation=True,
        )


def test_empty_blocks_inside_the_file_are_skipped(work_dir):
    original = helpers.read_bytes(bamnostic.example_bam)
    blocks = helpers.split_bgzf_blocks(original)
    with_empty_blocks = (
        blocks[0] + helpers.BGZF_EOF + helpers.BGZF_EOF + b''.join(blocks[1:])
    )
    path = os.path.join(work_dir, 'empty_blocks.bam')
    helpers.write_bytes(path, with_empty_blocks)
    assert read_all(path) == example_reads()
