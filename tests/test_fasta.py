"""bamnostic.fasta against what samtools faidx and pysam.FastaFile do with awkward files."""

import io
import json
import os
import shutil

import pytest

import bamnostic
from bamnostic import fasta
from tests import helpers

pytestmark = pytest.mark.intermediate

CASES_DIR = os.path.join(helpers.DATA_DIR, 'fasta')
EXPECTED = json.load(open(os.path.join(CASES_DIR, 'expected.json')))
VALID = sorted(
    name for name, answers in EXPECTED.items() if 'error' not in answers
)


def samtools_fai(name):
    with open(os.path.join(CASES_DIR, name + '.fai')) as handle:
        return [
            tuple([fields[0]] + [int(value) for value in fields[1:5]])
            for fields in (line.rstrip('\n').split('\t') for line in handle)
        ]


@pytest.mark.parametrize('name', VALID)
def test_built_index_matches_samtools_faidx(name):
    built = [
        (
            entry.name,
            entry.length,
            entry.offset,
            entry.line_bases,
            entry.line_width,
        )
        for entry in fasta.build_fai_entries(os.path.join(CASES_DIR, name))
    ]
    assert built == samtools_fai(name)


@pytest.mark.parametrize('name', VALID)
@pytest.mark.parametrize('with_index', [True, False])
def test_fetch_matches_pysam(work_dir, name, with_index):
    path = os.path.join(CASES_DIR, name)
    if not with_index:
        shutil.copy(path, work_dir)
        path = os.path.join(work_dir, name)
    answers = EXPECTED[name]
    with fasta.FastaFile(path) as reference:
        assert list(reference.references) == answers['references']
        assert list(reference.lengths) == answers['lengths']
        assert reference.nreferences == len(answers['references'])
        for name_, start, end, bases in answers['fetch']:
            assert reference.fetch(name_, start, end) == bases, (
                name_,
                start,
                end,
            )


@pytest.mark.parametrize(
    'name, message',
    [('ragged.fa', 'differing lengths'), ('no_sequences.fa', 'no sequences')],
)
def test_files_samtools_refuses_are_refused(name, message):
    assert EXPECTED[name]['error'] is not None
    with pytest.raises(ValueError, match=message):
        fasta.build_fai_entries(os.path.join(CASES_DIR, name))


def test_region_strings():
    with fasta.FastaFile(os.path.join(CASES_DIR, 'described.fa')) as reference:
        assert reference.fetch(region='alpha:11-20') == reference.fetch(
            'alpha', 10, 20
        )
        assert reference.fetch(region='alpha:1,1-2,0') == reference.fetch(
            'alpha', 10, 20
        )
        assert reference.fetch(region='alpha:21') == reference.fetch(
            'alpha', 20
        )
        assert reference.fetch(region='beta') == reference.fetch('beta')
        with pytest.raises(KeyError):
            reference.fetch(region='gamma:1-5')
        with pytest.raises(KeyError):
            reference.fetch('gamma')


def test_empty_and_reversed_ranges():
    with fasta.FastaFile(os.path.join(CASES_DIR, 'described.fa')) as reference:
        assert reference.fetch('alpha', 5, 5) == ''
        assert reference.fetch('alpha', 100, 200) == ''
        with pytest.raises(ValueError, match='start should be <= end'):
            reference.fetch('alpha', 8, 3)


def test_existing_index_is_used(work_dir):
    path = os.path.join(work_dir, 'renamed.fa')
    shutil.copy(os.path.join(CASES_DIR, 'described.fa'), path)
    with open(os.path.join(CASES_DIR, 'described.fa.fai')) as source, open(
        path + '.fai', 'w'
    ) as target:
        target.write(source.read().replace('alpha', 'renamed_alpha'))
    with fasta.FastaFile(path) as reference:
        assert reference.references == ('renamed_alpha', 'beta')
        assert reference.filename == path


def test_windows_line_endings_in_fai(work_dir):
    path = os.path.join(work_dir, 'windows.fa')
    shutil.copy(os.path.join(CASES_DIR, 'described.fa'), path)
    with open(os.path.join(CASES_DIR, 'described.fa.fai')) as source:
        text = source.read()
    with io.open(path + '.fai', 'wb') as target:
        target.write(text.replace('\n', '\r\n').encode('ascii'))
    with fasta.FastaFile(path) as reference:
        assert reference.references == ('alpha', 'beta')
        assert reference.fetch('alpha', 0, 12) == 'ACGTACGTACGT'


def test_path_objects_and_missing_files(work_dir):
    pathlib = pytest.importorskip('pathlib')
    with fasta.FastaFile(pathlib.Path(bamnostic.example_fasta)) as reference:
        assert reference.get_reference_length('chr2') == 1584
        assert 'chr1' in reference and len(reference) == 2
    with pytest.raises(IOError):
        fasta.FastaFile(os.path.join(work_dir, 'missing.fa'))


def test_empty_header_name(work_dir):
    path = os.path.join(work_dir, 'unnamed.fa')
    helpers.write_bytes(path, b'>\nACGT\n')
    with fasta.FastaFile(path) as reference:
        assert reference.references == ('',)
        assert reference.fetch('') == 'ACGT'
