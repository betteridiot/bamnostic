"""Long parameter sweeps, run only with ``--run-exhaustive`` or ``BAMNOSTIC_EXHAUSTIVE=1``.

Each sweep compares bamnostic against an independent answer: a brute-force region query
over records decoded by ``tests/helpers.py`` (not by bamnostic), the original reads, or
the original bytes. They take a few minutes in total.
"""

import os
import random
import warnings

import pytest

import bamnostic
from bamnostic import cram, rans
from bamnostic.cram import CramReader
from bamnostic.cram_writer import CramWriter
from bamnostic.sam import SamWriter
from tests import helpers

pytestmark = pytest.mark.exhaustive

_RECORDS = []
_SUMMARIES = {}


def example_records():
    if not _RECORDS:
        _RECORDS.extend(
            helpers.parse_bam(helpers.read_bytes(bamnostic.example_bam))[2]
        )
    return _RECORDS


def brute_force(records, ref_id, start, stop):
    """``helpers.overlapping_names``, with each record decoded once per session."""
    key = id(records)
    if key not in _SUMMARIES:
        summaries = []
        for record in records:
            read = helpers.record_summary(record)
            end = read['pos'] + (read['span'] if read['span'] else 1)
            summaries.append(
                (read['ref_id'], read['pos'], end, read['name'], read['flag'])
            )
        _SUMMARIES[key] = (records, summaries)
    return sorted(
        (name, pos, flag)
        for read_ref, pos, end, name, flag in _SUMMARIES[key][1]
        if read_ref == ref_id and pos < stop and end > start
    )


def opened(path, mode='r', **options):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return bamnostic.AlignmentFile(path, mode, **options)


def as_keys(reads):
    return sorted((read.read_name, read.pos, read.flag) for read in reads)


# (label, opener, step between query starts). The steps keep each sweep to tens of
# seconds: samtools writes a depth-0 CSI for this small file (one bin per contig), so a
# CSI query reads the whole contig, and a CRAM query decodes whole slices.
FORMATS = [
    ('bam+csi', lambda: opened(bamnostic.example_bam, 'rb'), 4),
    (
        'bam+bai',
        lambda: opened(
            bamnostic.example_bam,
            'rb',
            index_filename=bamnostic.example_bam + '.bai',
        ),
        4,
    ),
    (
        'sam.gz+bai',
        lambda: opened(
            bamnostic.example_sam_gz,
            index_filename=bamnostic.example_sam_gz + '.bai',
        ),
        13,
    ),
    (
        'sam.gz+csi',
        lambda: opened(
            bamnostic.example_sam_gz,
            index_filename=bamnostic.example_sam_gz + '.csi',
        ),
        13,
    ),
    (
        'cram3.0',
        lambda: CramReader(
            bamnostic.example_cram, reference_filename=bamnostic.example_fasta
        ),
        23,
    ),
    (
        'cram3.1',
        lambda: CramReader(
            bamnostic.example_cram_v31,
            reference_filename=bamnostic.example_fasta,
        ),
        23,
    ),
]


@pytest.mark.parametrize(
    'label, open_file, step', FORMATS, ids=[item[0] for item in FORMATS]
)
@pytest.mark.parametrize('width', [1, 150, 1700])
def test_region_queries_match_brute_force(label, open_file, step, width):
    reader = open_file()
    records = example_records()
    for ref_id, (contig, length) in enumerate(
        zip(reader.references, reader.lengths)
    ):
        for query_number, start in enumerate(range(0, length, step)):
            stop = start + width
            expected = brute_force(records, ref_id, start, stop)
            assert as_keys(reader.fetch(contig, start, stop)) == expected, (
                label,
                contig,
                start,
                stop,
            )
            if query_number % 10 == 0:
                assert reader.count(contig, start, stop) == len(expected)


def round_trip_sources():
    return [bamnostic.example_bam, helpers.EDGE_CASE_BAM]


@pytest.mark.parametrize(
    'source', round_trip_sources(), ids=['example', 'edge_cases']
)
@pytest.mark.parametrize('target', ['bam', 'sam', 'sam.gz'])
def test_bam_and_sam_round_trips(work_dir, source, target):
    original = [str(read) for read in opened(source, 'rb')]
    path = os.path.join(work_dir, 'copy.' + target)
    if target == 'bam':
        writer = opened(path, 'wb', copy_header=source)
    else:
        writer = SamWriter(
            path, copy_header=source, bgzip=target.endswith('.gz')
        )
    for read in opened(source, 'rb'):
        writer.write(read)
    writer.close()
    assert [str(read) for read in opened(path)] == original


@pytest.mark.parametrize('version', ['3.0', '3.1'])
@pytest.mark.parametrize('records_per_slice', [1, 7, 100, 10000])
@pytest.mark.parametrize('with_reference', [True, False])
def test_cram_round_trips(
    work_dir, version, records_per_slice, with_reference
):
    original = [str(read) for read in opened(bamnostic.example_bam, 'rb')]
    path = os.path.join(work_dir, 'copy.cram')
    options = (
        dict(reference_filename=bamnostic.example_fasta)
        if with_reference
        else dict(no_ref=True)
    )
    with CramWriter(
        path,
        copy_header=bamnostic.example_bam,
        version=version,
        index=True,
        records_per_slice=records_per_slice,
        **options
    ) as writer:
        for read in opened(bamnostic.example_bam, 'rb'):
            writer.write(read)
    reread = CramReader(path, reference_filename=bamnostic.example_fasta)
    assert [str(read) for read in reread] == original
    assert reread.count('chr2', 1000, 1100) == len(
        brute_force(example_records(), 1, 1000, 1100)
    )


@pytest.mark.parametrize('seed', range(12))
@pytest.mark.parametrize(
    'index_format, min_shift',
    [('bai', 14), ('csi', 12), ('csi', 14), ('csi', 16)],
)
def test_built_indexes_on_random_subsets(
    work_dir, seed, index_format, min_shift
):
    rng = random.Random(seed)
    records = [record for record in example_records() if rng.random() < 0.3]
    header_text, references, _ = helpers.parse_bam(
        helpers.read_bytes(bamnostic.example_bam)
    )
    path = os.path.join(work_dir, 'subset.bam')
    helpers.write_bytes(
        path, helpers.build_bam(header_text, references, records)
    )
    index_path = bamnostic.build_index(
        path, index_format=index_format, min_shift=min_shift
    )
    reader = opened(path, 'rb', index_filename=index_path)
    for ref_id, (contig, length) in enumerate(
        zip(reader.references, reader.lengths)
    ):
        for _ in range(60):
            start = rng.randrange(0, length)
            stop = start + rng.choice([1, 20, 300, 2000])
            assert as_keys(reader.fetch(contig, start, stop)) == brute_force(
                records, ref_id, start, stop
            ), (seed, contig, start, stop)


@pytest.mark.parametrize('order', [0, 1])
def test_rans4x8_round_trips(order):
    rng = random.Random(order)
    sizes = [0, 1, 2, 3, 4, 5, 15, 16, 17, 255, 256, 257, 4095, 65536, 200001]
    alphabets = [b'A', b'AC', b'ACGT', bytes(bytearray(range(256)))]
    for size in sizes:
        for alphabet in alphabets:
            data = bytes(
                bytearray(rng.choice(bytearray(alphabet)) for _ in range(size))
            )
            assert (
                rans.rans4x8_decode(rans.rans4x8_encode(data, order=order))
                == data
            ), (size, len(alphabet))


def test_itf8_and_ltf8_boundaries():
    values = set()
    for bits in range(0, 64):
        for delta in (-1, 0, 1):
            values.add((1 << bits) + delta)
    for value in sorted(values):
        if -(2**31) <= value < 2**31:
            assert cram.read_itf8(cram.write_itf8(value))[0] == value
            assert cram.read_itf8(cram.write_itf8(-value))[0] == -value
        if -(2**63) <= value < 2**63:
            assert cram.read_ltf8(cram.write_ltf8(value))[0] == value
