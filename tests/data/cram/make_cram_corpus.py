"""Second CRAM corpus: read pairs, unmapped reads, multi-reference slices, embedded and absent references."""

import array, random, pysam, os

rng = random.Random(23)
contigs = {'chr1': 40000, 'chr2': 30000, 'HLA-A*01:01:01:01': 3000}
reference = {
    name: ''.join(rng.choice('ACGT') for _ in range(length))
    for name, length in contigs.items()
}
with open('ref.fa', 'w') as handle:
    for name, sequence in reference.items():
        handle.write('>%s\n' % name)
        for start in range(0, len(sequence), 70):
            handle.write(sequence[start : start + 70] + '\n')
pysam.faidx('ref.fa')
names = list(contigs)
header = pysam.AlignmentHeader.from_dict(
    {
        'HD': {'VN': '1.6', 'SO': 'coordinate'},
        'SQ': [{'SN': n, 'LN': l} for n, l in contigs.items()],
        'RG': [{'ID': 'g1'}, {'ID': 'g2'}],
    }
)


def mutate(bases):
    bases = list(bases)
    for _ in range(rng.randint(0, 4)):
        bases[rng.randrange(len(bases))] = rng.choice('ACGTN')
    return ''.join(bases)


def make(
    name,
    ref_id,
    pos,
    cigar,
    seq,
    flag,
    mate_ref=-1,
    mate_pos=-1,
    tlen=0,
    qual=True,
    tags=(),
):
    read = pysam.AlignedSegment(header)
    read.query_name, read.flag, read.reference_id, read.reference_start = (
        name,
        flag,
        ref_id,
        pos,
    )
    read.mapping_quality = 0 if flag & 4 else rng.randint(1, 60)
    read.cigarstring = cigar
    read.query_sequence = seq
    if qual and seq:
        read.query_qualities = array.array(
            'B', [rng.randint(2, 41) for _ in seq]
        )
    read.next_reference_id, read.next_reference_start, read.template_length = (
        mate_ref,
        mate_pos,
        tlen,
    )
    for tag, value, kind in tags:
        read.set_tag(tag, value, kind)
    return read


reads = []
for pair in range(int(os.environ.get('N_PAIRS', '700'))):
    ref_id = pair % 2
    seq = reference[names[ref_id]]
    left = rng.randint(0, len(seq) - 700)
    right = left + rng.randint(0, 500)
    length = 100
    kind = pair % 10
    r1_flag, r2_flag = 1 | 2 | 32 | 64, 1 | 2 | 16 | 128
    tlen = right + length - left
    rg = ('RG', 'g%d' % (1 + pair % 2), 'Z')
    if kind == 7:
        other = 1 - ref_id
        other_pos = rng.randint(0, len(reference[names[other]]) - 200)
        reads.append(
            make(
                'pair%04d' % pair,
                ref_id,
                left,
                '100M',
                mutate(seq[left : left + 100]),
                1 | 32 | 64,
                other,
                other_pos,
                0,
                tags=[rg],
            )
        )
        reads.append(
            make(
                'pair%04d' % pair,
                other,
                other_pos,
                '100M',
                mutate(reference[names[other]][other_pos : other_pos + 100]),
                1 | 16 | 128,
                ref_id,
                left,
                0,
                tags=[rg],
            )
        )
        continue
    if kind == 8:
        reads.append(
            make(
                'pair%04d' % pair,
                ref_id,
                left,
                '100M',
                mutate(seq[left : left + 100]),
                1 | 8 | 64,
                ref_id,
                left,
                0,
                tags=[rg],
            )
        )
        reads.append(
            make(
                'pair%04d' % pair,
                ref_id,
                left,
                None,
                mutate(seq[left : left + 100]),
                1 | 4 | 128,
                ref_id,
                left,
                0,
                tags=[rg],
            )
        )
        continue
    cigar1 = (
        '100M'
        if kind < 4
        else (
            '5S95M' if kind == 4 else ('60M2D40M' if kind == 5 else '40M3I57M')
        )
    )
    q1 = (
        seq[left : left + 100]
        if cigar1 == '100M'
        else (
            ('A' * 5 + seq[left : left + 95])
            if kind == 4
            else (
                seq[left : left + 60] + seq[left + 62 : left + 102]
                if kind == 5
                else seq[left : left + 40] + 'GGG' + seq[left + 40 : left + 97]
            )
        )
    )
    end1 = left + (
        95 if kind == 4 else (102 if kind == 5 else 100 if kind != 6 else 97)
    )
    end2 = right + 100
    tlen = max(end1, end2) - left
    reads.append(
        make(
            'pair%04d' % pair,
            ref_id,
            left,
            cigar1,
            mutate(q1),
            r1_flag,
            ref_id,
            right,
            tlen,
            tags=[rg],
        )
    )
    reads.append(
        make(
            'pair%04d' % pair,
            ref_id,
            right,
            '100M',
            mutate(seq[right : right + 100]),
            r2_flag,
            ref_id,
            left,
            -tlen,
            tags=[rg],
        )
    )
reads.append(
    make('hla_read', 2, 50, '80M', mutate(reference[names[2]][50:130]), 0)
)
reads.append(make('secondary_noseq', 0, 1000, '100M', None, 256, qual=False))
if not os.environ.get('NO_LONG_READ'):
    long_query = ''.join(
        base + rng.choice('ACGT') for base in reference['chr1'][100:35100]
    )
    reads.append(make('long_cigar', 0, 100, '1M1I' * 35000, long_query, 0))
reads.append(
    make(
        'typed_tags',
        1,
        500,
        '50M',
        mutate(reference['chr2'][500:550]),
        0,
        tags=[
            ('XH', '1AE301', 'H'),
            ('Xc', array.array('b', [-1, 2, -3]), None),
            ('Xi', array.array('i', [-70000, 70000]), None),
            ('Xf', array.array('f', [1.5, -2.25]), None),
            ('XF', 3.5, 'f'),
            ('XA', 'Z', 'A'),
            ('XS', -300, 's'),
        ],
    )
)
reads.append(
    make(
        'qual_star',
        1,
        600,
        '40M',
        mutate(reference['chr2'][600:640]),
        0,
        qual=False,
    )
)
for index in range(5):
    reads.append(
        make(
            'unplaced_%d' % index,
            -1,
            -1,
            None,
            ''.join(rng.choice('ACGT') for _ in range(60)),
            4,
        )
    )
with pysam.AlignmentFile('unsorted.bam', 'wb', header=header) as out:
    shuffled = list(reads)
    rng.shuffle(shuffled)
    for read in shuffled:
        out.write(read)
pysam.sort('-o', 'truth.bam', 'unsorted.bam')
pysam.index('truth.bam')
variants = {
    'pairs_v30.cram': ('truth.bam', 'cram,version=3.0'),
    'pairs_small_slices.cram': (
        'truth.bam',
        'cram,version=3.0,seqs_per_slice=40,slices_per_container=3',
    ),
    'pairs_v31_archive.cram': ('truth.bam', 'cram,version=3.1,archive'),
    'embed_ref.cram': ('truth.bam', 'cram,version=3.0,embed_ref=1'),
    'no_ref.cram': ('truth.bam', 'cram,version=3.0,no_ref=1'),
    'unsorted_multiref.cram': (
        'unsorted.bam',
        'cram,version=3.0,seqs_per_slice=300',
    ),
}
for filename, (source, options) in variants.items():
    pysam.view(
        '-O',
        options,
        '-T',
        'ref.fa',
        '-o',
        filename,
        source,
        catch_stdout=False,
    )
    print(filename, os.path.getsize(filename))
