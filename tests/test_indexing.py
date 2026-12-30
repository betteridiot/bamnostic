"""Index building must reproduce what samtools and tabix write."""

import gzip
import os
import random
import shutil
import warnings

import pytest

import bamnostic
from bamnostic import indexing
from bamnostic.records import reg2bin
from tests import helpers

pytestmark = pytest.mark.intermediate

SAM_GZ = bamnostic.example_sam_gz
CRAM_DIR = os.path.join(helpers.DATA_DIR, 'cram')
SAM_REFERENCES = {
    ('bai', False): SAM_GZ + '.bai',
    ('csi', False): SAM_GZ + '.csi',
    ('tbi', True): SAM_GZ + '.tbi',
    ('csi', True): os.path.join(
        helpers.DATA_DIR, 'sam', 'example.sam.gz.tabix.csi'
    ),
}


@pytest.mark.parametrize('index_format, tabix', sorted(SAM_REFERENCES))
def test_bgzipped_sam_indexes_match_htslib(work_dir, index_format, tabix):
    target = os.path.join(work_dir, 'built.' + index_format)
    assert (
        bamnostic.build_index(
            SAM_GZ,
            index_filename=target,
            index_format=index_format,
            tabix=tabix,
        )
        == target
    )
    assert helpers.read_index(target) == helpers.read_index(
        SAM_REFERENCES[(index_format, tabix)]
    )


@pytest.mark.parametrize('index_format', ['bai', 'csi'])
def test_bam_indexes_match_samtools(work_dir, index_format):
    copy = os.path.join(work_dir, 'example.bam')
    shutil.copy(bamnostic.example_bam, copy)
    built = bamnostic.build_index(copy, index_format=index_format)
    assert built == copy + '.' + index_format
    assert helpers.read_index(built) == helpers.read_index(
        bamnostic.example_bam + '.' + index_format
    )


def test_built_index_serves_fetch(work_dir):
    copy = os.path.join(work_dir, 'example.bam')
    shutil.copy(bamnostic.example_bam, copy)
    bamnostic.build_index(copy)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        built = bamnostic.AlignmentFile(copy, 'rb')
        reference = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
    for contig, length in zip(reference.references, reference.lengths):
        for start in range(0, length, 97):
            assert [
                read.read_name
                for read in built.fetch(contig, start, start + 97)
            ] == [
                read.read_name
                for read in reference.fetch(contig, start, start + 97)
            ]


@pytest.mark.parametrize(
    'filename',
    [
        'pairs_v30.cram',
        'pairs_small_slices.cram',
        'long_cigar_v30.cram',
        'embed_ref.cram',
        'no_ref.cram',
        'pairs_v31_archive.cram',
    ],
)
def test_crai_matches_htslib(work_dir, filename):
    target = os.path.join(work_dir, filename + '.crai')
    bamnostic.build_index(
        os.path.join(CRAM_DIR, filename),
        index_filename=target,
        reference_filename=os.path.join(CRAM_DIR, 'ref.fa'),
    )
    with gzip.open(target, 'rb') as ours, gzip.open(
        os.path.join(CRAM_DIR, filename + '.crai'), 'rb'
    ) as theirs:
        assert ours.read() == theirs.read()


@pytest.mark.parametrize(
    'cram', [bamnostic.example_cram, bamnostic.example_cram_v31]
)
def test_crai_matches_packaged_examples(work_dir, cram):
    target = os.path.join(work_dir, 'example.crai')
    bamnostic.build_index(cram, index_filename=target)
    with gzip.open(target, 'rb') as ours, gzip.open(
        cram + '.crai', 'rb'
    ) as theirs:
        assert ours.read() == theirs.read()


def test_region_to_bin_agrees_with_bam_binning():
    rng = random.Random(7)
    for _ in range(5000):
        start = rng.randrange(0, 1 << 29)
        end = min(1 << 29, start + rng.choice([1, 50, 20000, 400000, 9000000]))
        assert indexing.region_to_bin(start, end, 14, 5) == reg2bin(start, end)


def test_adjust_csi_settings():
    assert indexing.adjust_csi_settings(1575, 14, 0) == (14, 0)
    assert indexing.adjust_csi_settings(250000000, 14, 0) == (14, 5)
    assert indexing.adjust_csi_settings(10**12, 14, 0)[1] == 9


def test_index_errors(work_dir):
    plain = os.path.join(work_dir, 'plain.sam')
    with gzip.open(SAM_GZ, 'rb') as handle:
        helpers.write_bytes(plain, handle.read())
    with pytest.raises(ValueError):
        bamnostic.build_index(plain)
    with pytest.raises(ValueError):
        bamnostic.build_index(
            bamnostic.example_bam,
            index_filename=os.path.join(work_dir, 'x.tbi'),
            tabix=True,
        )
    with pytest.raises(ValueError):
        bamnostic.build_index(bamnostic.example_bam, index_format='tbi')
    with pytest.raises(ValueError):
        bamnostic.build_index(
            os.path.join(CRAM_DIR, 'pairs_v30.cram'), index_format='bai'
        )
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        reads = list(
            bamnostic.AlignmentFile(bamnostic.example_bam, 'rb').head(50)
        )
        unsorted = os.path.join(work_dir, 'unsorted.bam')
        writer = bamnostic.AlignmentFile(
            unsorted, 'wb', copy_header=bamnostic.example_bam
        )
        for read in reversed(reads):
            writer.write(read)
        writer.close()
    with pytest.raises(ValueError):
        bamnostic.build_index(unsorted)


LARGE_DIR = os.path.join(helpers.DATA_DIR, 'large')


@pytest.fixture(scope='module')
def large_bams(tmp_path_factory):
    folder = tmp_path_factory.mktemp('large')
    paths = {}
    for stem, first_only in (
        ('large', False),
        ('large_first_reference', True),
    ):
        paths[stem] = str(folder.joinpath(stem + '.bam'))
        helpers.write_bytes(
            paths[stem],
            helpers.build_large_bam(first_reference_only=first_only),
        )
    return paths


@pytest.fixture(scope='module')
def large_bam(large_bams):
    return large_bams['large']


@pytest.mark.parametrize('stem', ['large', 'large_first_reference'])
@pytest.mark.parametrize(
    'index_format, min_shift, suffix',
    [('bai', 14, '.bai'), ('csi', 14, '.csi'), ('csi', 12, '.m12.csi')],
)
def test_large_file_indexes_match_samtools(
    large_bams, stem, index_format, min_shift, suffix
):
    """Chunk merging, missing parent bins, empty linear windows and the last reference's
    final chunk, on files big enough for them to matter."""
    target = large_bams[stem] + '.built' + suffix
    bamnostic.build_index(
        large_bams[stem],
        index_filename=target,
        index_format=index_format,
        min_shift=min_shift,
    )
    assert helpers.read_index(target) == helpers.read_index(
        os.path.join(LARGE_DIR, stem + '.bam' + suffix)
    )


def test_large_file_queries_match_brute_force(large_bam):
    expected = helpers.BruteForceIndex(
        helpers.parse_bam(helpers.read_bytes(large_bam))[2]
    )
    rng = helpers.PortableRandom(7)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        reader = bamnostic.AlignmentFile(
            large_bam,
            'rb',
            index_filename=os.path.join(LARGE_DIR, 'large.bam.bai'),
        )
    for _ in range(80):
        reference_id = rng.below(2)
        contig, length = helpers.LARGE_REFERENCES[reference_id]
        start = rng.below(length)
        stop = start + 1 + rng.below(40000)
        observed = sorted(
            (read.read_name, read.pos, read.flag)
            for read in reader.fetch(contig.decode('ascii'), start, stop)
        )
        assert observed == expected.overlapping(reference_id, start, stop), (
            contig,
            start,
            stop,
        )


def test_positions_beyond_the_binning_scheme_are_refused():
    """htslib's limit: positions up to 2**29 fit a BAI-style index, anything beyond does not."""
    index = indexing.BinningIndex(14, 5, 0, 1)
    index.push(0, 0, 1 << 29, 100, True)
    with pytest.raises(ValueError):
        indexing.BinningIndex(14, 5, 0, 1).push(0, 0, (1 << 29) + 1, 100, True)
    with pytest.raises(ValueError):
        indexing.BinningIndex(14, 5, 0, 1).push(
            0, (1 << 29) + 1, (1 << 29) + 2, 100, True
        )


def test_finish_is_idempotent():
    index = indexing.BinningIndex(14, 5, 0, 1)
    for number in range(20):
        index.push(
            0, number * 1000, number * 1000 + 100, (number + 1) * 200, True
        )
    index.finish(5000)
    once = index.bai_bytes()
    index.finish(5000)
    assert index.bai_bytes() == once


@pytest.fixture(scope='module')
def large_sams(tmp_path_factory):
    folder = tmp_path_factory.mktemp('large_sam')
    paths = {}
    for stem, header_only in (('large_sam', False), ('header_only_sam', True)):
        paths[stem] = str(folder.joinpath(stem + '.sam.gz'))
        helpers.write_bytes(
            paths[stem], helpers.build_large_sam(header_only=header_only)
        )
    return paths


@pytest.mark.parametrize(
    'stem, index_format, tabix, suffix',
    [
        ('large_sam', 'bai', False, '.bai'),
        ('large_sam', 'csi', False, '.csi'),
        ('large_sam', 'tbi', True, '.tbi'),
        ('large_sam', 'csi', True, '.tabix.csi'),
        ('header_only_sam', 'bai', False, '.bai'),
        ('header_only_sam', 'csi', False, '.csi'),
    ],
)
def test_large_sam_indexes_match_samtools_and_tabix(
    large_sams, stem, index_format, tabix, suffix
):
    """Every CIGAR operation, unplaced reads, out-of-order references, unusual @SQ lines,
    and a file with no reads (whose CSI depth still follows the @SQ lengths).
    """
    target = large_sams[stem] + '.built' + suffix
    bamnostic.build_index(
        large_sams[stem],
        index_filename=target,
        index_format=index_format,
        tabix=tabix,
    )
    assert helpers.read_index(target) == helpers.read_index(
        os.path.join(LARGE_DIR, stem + '.sam.gz' + suffix)
    )


@pytest.mark.parametrize(
    'max_length, min_shift, depth, expected',
    [
        # htslib's hts_adjust_csi_settings: add 256, then grow the depth until 2**(min_shift + 3 * depth)
        # covers it; beyond nine levels, grow min_shift instead.
        (16384 - 256, 14, 0, (14, 0)),  # exactly fits a depth-0 index
        (16384 - 255, 14, 0, (14, 1)),  # one base too long
        (2**17 - 256, 14, 0, (14, 1)),
        (2**17 - 255, 14, 0, (14, 2)),
        (2**29 - 256, 14, 0, (14, 5)),  # the BAI-sized scheme
        (2**29 - 255, 14, 0, (14, 6)),
        (1000, 14, 6, (14, 6)),  # an already deeper index is kept
        (2**41 - 256, 14, 0, (14, 9)),  # the deepest index htslib builds
        (2**41 - 255, 14, 0, (15, 9)),  # then the bins grow instead
        (
            2**42 - 256,
            14,
            0,
            (15, 9),
        ),  # exactly fits once the bins have doubled
        (2**43, 14, 0, (17, 9)),
        (5000, 12, 0, (12, 1)),
    ],
)
def test_csi_settings_follow_htslib(max_length, min_shift, depth, expected):
    assert (
        indexing.adjust_csi_settings(max_length, min_shift, depth) == expected
    )


@pytest.mark.parametrize('index_format', ['bai', 'csi'])
def test_bam_without_reads_matches_samtools(work_dir, index_format):
    path = os.path.join(work_dir, 'header_only.bam')
    helpers.write_bytes(path, helpers.build_header_only_bam())
    built = bamnostic.build_index(path, index_format=index_format)
    assert helpers.read_index(built) == helpers.read_index(
        os.path.join(LARGE_DIR, 'header_only.bam.' + index_format)
    )


@pytest.mark.parametrize(
    'name, build',
    [
        ('unaligned.bam', helpers.build_unaligned_bam),
        ('unaligned.sam.gz', helpers.build_unaligned_sam),
    ],
)
@pytest.mark.parametrize('index_format', ['bai', 'csi'])
def test_files_without_references_match_samtools(
    work_dir, name, build, index_format
):
    path = os.path.join(work_dir, name)
    helpers.write_bytes(path, build())
    built = bamnostic.build_index(path, index_format=index_format)
    assert helpers.read_index(built) == helpers.read_index(
        os.path.join(LARGE_DIR, name + '.' + index_format)
    )


def test_crai_needs_no_reference(work_dir, monkeypatch):
    """Like htslib, CRAI building only reads positions, even from multi-reference slices."""
    import bamnostic.fasta

    def refuse(*args, **kwargs):
        raise AssertionError('the reference was opened')

    monkeypatch.setattr(bamnostic.fasta, 'FastaFile', refuse)
    source = os.path.join(CRAM_DIR, 'pairs_v30.cram')
    built = bamnostic.build_index(
        source, index_filename=os.path.join(work_dir, 'x.crai')
    )
    with gzip.open(built, 'rb') as ours, gzip.open(
        source + '.crai', 'rb'
    ) as theirs:
        assert ours.read() == theirs.read()


def test_build_index_defaults_and_path_objects(work_dir):
    pathlib = pytest.importorskip('pathlib')
    cram = os.path.join(work_dir, 'copy.cram')
    shutil.copy(os.path.join(CRAM_DIR, 'pairs_v30.cram'), cram)
    assert bamnostic.build_index(pathlib.Path(cram)) == cram + '.crai'
    assert bamnostic.build_index(cram, index_format='crai') == cram + '.crai'
    sam = os.path.join(work_dir, 'copy.sam.gz')
    shutil.copy(SAM_GZ, sam)
    assert bamnostic.build_index(sam, tabix=True) == sam + '.tbi'
    assert bamnostic.build_index(sam) == sam + '.bai'
