"""Build an edge-case BAM with htslib (pysam) for differential testing of bamnostic."""

import array
import os
import random

import pysam

OUT_DIR = os.environ.get(
    'FIXTURE_OUT', os.path.dirname(os.path.abspath(__file__))
)
UNSORTED = os.path.join(OUT_DIR, 'fixture.unsorted.bam')
SORTED = os.path.join(OUT_DIR, 'fixture.bam')
SORTED_BAI_ONLY = os.path.join(OUT_DIR, 'fixture_bai_only.bam')

HEADER = {
    'HD': {'VN': '1.6', 'SO': 'coordinate'},
    'SQ': [
        {'SN': '1', 'LN': 300000, 'UR': 'file:///refs/GRCh38.fa'},
        {'SN': 'chr2', 'LN': 300000},
        {'SN': 'HLA-A*01:01:01:01', 'LN': 4000},
    ],
    'RG': [{'ID': '1', 'SM': 'sample-1', 'PL': 'ONT'}],
    'PG': [
        {
            'ID': 'aligner',
            'PN': 'minimap2',
            'CL': 'minimap2 -ax splice:hq ref.fa x:y.fq',
        }
    ],
    'CO': (
        ['free text comment without any colon']
        if not os.environ.get('FIXTURE_CLEAN')
        else []
    )
    + ['user command line: cellranger count --id=x'],
}

rng = random.Random(7)


def random_sequence(length, with_n=False):
    bases = 'ACGTN' if with_n else 'ACGT'
    return ''.join(rng.choice(bases) for _ in range(length))


def make_read(
    header,
    name,
    ref_id,
    pos,
    cigar,
    seq,
    flag=0,
    qual=True,
    tags=None,
    mate_ref=-1,
    mate_pos=-1,
    mapq=60,
):
    read = pysam.AlignedSegment(header)
    read.query_name = name
    read.flag = flag
    read.reference_id = ref_id
    read.reference_start = pos
    read.mapping_quality = mapq
    read.cigarstring = cigar
    read.query_sequence = seq
    if qual and seq is not None:
        read.query_qualities = array.array(
            'B', [rng.randint(5, 40) for _ in seq]
        )
    read.next_reference_id = mate_ref
    read.next_reference_start = mate_pos
    for tag, value, value_type in tags or []:
        read.set_tag(tag, value, value_type)
    return read


def build():
    header = pysam.AlignmentHeader.from_dict(HEADER)
    reads = []
    single_cell_tags = [
        ('CB', 'AAACCTGAGAAACCAT-1', 'Z'),
        ('CR', 'AAACCTGAGAAACCAT', 'Z'),
        ('CY', 'FFFFFFFFFFFFFFFF', 'Z'),
        ('UB', 'TTGGCCAAGTCA', 'Z'),
        ('UR', 'TTGGCCAAGTCA', 'Z'),
        ('UY', 'FFFFFFFFFFFF', 'Z'),
        ('xf', 25, 'i'),
        ('RE', 'E', 'A'),
        ('RG', '1', 'Z'),
    ]
    reads.append(
        make_read(
            header,
            'spliced_sc',
            0,
            1000,
            '50M10000N50M',
            random_sequence(100),
            tags=single_cell_tags,
        )
    )
    reads.append(
        make_read(header, 'softclip', 0, 20000, '30S70M', random_sequence(100))
    )
    reads.append(
        make_read(
            header,
            'secondary_noseq',
            0,
            30000,
            '100M',
            None,
            flag=256,
            qual=False,
        )
    )
    if not os.environ.get('FIXTURE_NO_SINGLE'):
        reads.append(
            make_read(
                header,
                'one_aligned_base',
                0,
                40000,
                '99S1M',
                random_sequence(100),
            )
        )
    long_cigar = '1M1D' * 35000
    reads.append(
        make_read(
            header,
            'long_read_cg',
            0,
            50000,
            long_cigar,
            random_sequence(35000),
        )
    )
    modified_sequence = random_sequence(1000, with_n=True)
    c_count = modified_sequence.count('C')
    mm_value = 'C+m?,' + ','.join(['0'] * c_count) + ';'
    reads.append(
        make_read(
            header,
            'ont_mm_ml',
            0,
            200000,
            '1000M',
            modified_sequence,
            tags=[
                ('MM', mm_value, 'Z'),
                (
                    'ML',
                    array.array(
                        'B', [rng.randint(0, 255) for _ in range(c_count)]
                    ),
                    None,
                ),
            ],
        )
    )
    reads.append(
        make_read(
            header,
            'typed_tags',
            0,
            210000,
            '50M',
            random_sequence(50),
            tags=[
                ('XH', '1AE301', 'H'),
                ('Xc', array.array('b', [-1, 2, -3]), None),
                ('Xs', array.array('h', [-300, 400]), None),
                ('Xi', array.array('i', [-70000, 70000]), None),
                ('XI', array.array('I', [4000000000]), None),
                ('Xf', array.array('f', [1.5, -2.25]), None),
                ('XF', 3.5, 'f'),
            ],
        )
    )
    reads.append(
        make_read(
            header,
            'qual_star',
            0,
            220000,
            '40M',
            random_sequence(40),
            qual=False,
        )
    )
    reads.append(
        make_read(
            header,
            'ends_at_query_start',
            0,
            229950,
            '50M',
            random_sequence(50),
        )
    )
    reads.append(
        make_read(
            header,
            'mate_on_chr2',
            0,
            230000,
            '50M',
            random_sequence(50),
            flag=1 | 64,
            mate_ref=1,
            mate_pos=5000,
        )
    )
    reads.append(
        make_read(
            header,
            'unmapped_placed',
            0,
            230000,
            None,
            random_sequence(50),
            flag=1 | 4 | 128,
            mate_ref=0,
            mate_pos=230000,
            mapq=0,
        )
    )
    reads.append(
        make_read(
            header,
            'mate_on_chr2',
            1,
            5000,
            '50M',
            random_sequence(50),
            flag=1 | 128,
            mate_ref=0,
            mate_pos=230000,
        )
    )
    reads.append(
        make_read(header, 'hla_read', 2, 100, '60M', random_sequence(60))
    )
    for index in range(3):
        reads.append(
            make_read(
                header,
                'unplaced_%d' % index,
                -1,
                -1,
                None,
                random_sequence(30),
                flag=4,
                mapq=0,
                tags=[('CB', 'TTTGTCAAGTGACATA-1', 'Z')],
            )
        )
    with pysam.AlignmentFile(UNSORTED, 'wb', header=header) as handle:
        for read in reads:
            handle.write(read)
    pysam.sort('-o', SORTED, UNSORTED)
    pysam.index(SORTED)
    pysam.sort('-o', SORTED_BAI_ONLY, UNSORTED)
    pysam.index(SORTED_BAI_ONLY)
    os.remove(UNSORTED)


if __name__ == '__main__':
    build()
    print(SORTED)
