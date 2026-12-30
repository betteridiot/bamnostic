"""Test helpers that deliberately avoid bamnostic's own code paths.

Everything here uses only the standard library (``gzip``, ``struct`` and
``zlib``) so that the tests compare bamnostic against an independent
implementation rather than against itself.
"""

import gzip
import io
import os
import struct
import zlib

import bamnostic

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
EDGE_CASE_BAM = os.path.join(DATA_DIR, 'fixture.bam')

BGZF_EOF = (
    b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00'
    b'\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
)
REFERENCE_CONSUMING_OPS = (0, 2, 3, 7, 8)


def read_bytes(path):
    with open(path, 'rb') as handle:
        return handle.read()


def write_bytes(path, data):
    with open(path, 'wb') as handle:
        handle.write(data)


def decompress_bgzf(raw):
    """Decompress a whole BGZF file with the standard gzip module."""
    return gzip.GzipFile(fileobj=io.BytesIO(raw)).read()


def split_bgzf_blocks(raw):
    """Return the raw bytes of every BGZF block, in file order."""
    blocks, offset = [], 0
    while offset < len(raw):
        block_size = struct.unpack('<H', raw[offset + 16 : offset + 18])[0] + 1
        blocks.append(raw[offset : offset + block_size])
        offset += block_size
    return blocks


def encode_bgzf_block(payload, level=6):
    """Encode one BGZF block exactly as the SAM specification describes it."""
    compressor = zlib.compressobj(level, zlib.DEFLATED, -15)
    deflated = compressor.compress(payload) + compressor.flush()
    header = b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00'
    return (
        header
        + struct.pack('<H', len(deflated) + 25)
        + deflated
        + struct.pack('<II', zlib.crc32(payload) & 0xFFFFFFFF, len(payload))
    )


def encode_bgzf(payload, block_size=0xFF00, eof=True):
    """Encode a payload as consecutive BGZF blocks, optionally with the EOF marker."""
    chunks = [
        payload[start : start + block_size]
        for start in range(0, len(payload), block_size)
    ] or [b'']
    return b''.join(encode_bgzf_block(chunk) for chunk in chunks) + (
        BGZF_EOF if eof else b''
    )


def parse_bam(raw):
    """Split a BAM file into header text, references and raw records.

    Returns:
        tuple: ``(header_text, references, records)`` where ``references`` is a
        list of ``(name, length)`` and each record keeps its 4-byte length prefix
    """
    stream = decompress_bgzf(raw)
    text_length = struct.unpack('<i', stream[4:8])[0]
    header_text = stream[8 : 8 + text_length]
    position = 8 + text_length
    reference_count = struct.unpack('<i', stream[position : position + 4])[0]
    position += 4
    references = []
    for _ in range(reference_count):
        name_length = struct.unpack('<i', stream[position : position + 4])[0]
        name = stream[position + 4 : position + 4 + name_length - 1].decode(
            'ascii'
        )
        length = struct.unpack(
            '<i',
            stream[position + 4 + name_length : position + 8 + name_length],
        )[0]
        references.append((name, length))
        position += 8 + name_length
    records = []
    while position < len(stream):
        record_length = (
            struct.unpack('<i', stream[position : position + 4])[0] + 4
        )
        records.append(stream[position : position + record_length])
        position += record_length
    return header_text, references, records


def build_bam(header_text, references, records, eof=True):
    """Assemble BAM bytes from parts, with the header in its own BGZF block."""
    header = [
        b'BAM\x01',
        struct.pack('<i', len(header_text)),
        header_text,
        struct.pack('<i', len(references)),
    ]
    for name, length in references:
        encoded = name.encode('ascii') + b'\x00'
        header.extend(
            [
                struct.pack('<i', len(encoded)),
                encoded,
                struct.pack('<i', length),
            ]
        )
    return encode_bgzf(b''.join(header), eof=False) + encode_bgzf(
        b''.join(records), eof=eof
    )


def record_summary(record):
    """Decode the fields the tests check from one raw BAM record."""
    ref_id, position, bin_mq_nl, flag_nc, l_seq = struct.unpack(
        '<iiIIi', record[4:24]
    )
    name_length = bin_mq_nl & 0xFF
    cigar_count = flag_nc & 0xFFFF
    name_start = 36
    name = record[name_start : name_start + name_length - 1].decode('ascii')
    cigar_start = name_start + name_length
    cigar = struct.unpack(
        '<{}I'.format(cigar_count),
        record[cigar_start : cigar_start + 4 * cigar_count],
    )
    span = sum(
        op >> 4 for op in cigar if (op & 0xF) in REFERENCE_CONSUMING_OPS
    )
    return {
        'name': name,
        'ref_id': ref_id,
        'pos': position,
        'flag': flag_nc >> 16,
        'span': span,
        'l_seq': l_seq,
    }


class BruteForceIndex(object):
    """:py:func:`overlapping_names` for many queries: each record is decoded once."""

    def __init__(self, records):
        self.reads = []
        for record in records:
            read = record_summary(record)
            end = read['pos'] + (read['span'] if read['span'] else 1)
            self.reads.append(
                (read['ref_id'], read['pos'], end, read['name'], read['flag'])
            )

    def overlapping(self, ref_id, start, stop):
        return sorted(
            (name, pos, flag)
            for read_ref, pos, end, name, flag in self.reads
            if read_ref == ref_id and pos < stop and end > start
        )


def overlapping_names(records, ref_id, start, stop):
    """Brute-force region query: reads whose span overlaps ``[start, stop)``."""
    names = []
    for record in records:
        read = record_summary(record)
        if read['ref_id'] != ref_id:
            continue
        end = read['pos'] + (read['span'] if read['span'] else 1)
        if read['pos'] < stop and end > start:
            names.append((read['name'], read['pos'], read['flag']))
    return sorted(names)


#: Every file written by :py:func:`build_mutants`, with what bamnostic must do with it:
#: read a number of reads (an integer) or raise an exception (a type). The comment gives
#: htslib's behavior (pysam 0.24.1, htslib 1.24), which bamnostic follows unless noted.
MUTANTS = {
    'truncated_eof.bam': Exception,  # htslib: error (no EOF marker); 3270 reads if ignored
    'truncated_mid_block.bam': Exception,  # htslib: error; with ignore_truncation an OSError
    'bad_crc.bam': ValueError,  # htslib: error
    'bad_isize.bam': 3270,  # htslib: reads it (the CRC proves the data intact)
    'bad_bgzf_subfield.bam': ValueError,  # htslib reads it; bamnostic is deliberately strict:
    # without the BC subfield the block size is unknown
    'plain_gzip.bam': ValueError,  # htslib: error (not BGZF)
    'bad_magic.bam': ValueError,  # htslib: error
    'comment_without_colon.bam': 3270,  # htslib: reads it
    'header_only.bam': 0,  # htslib: reads it (no reads)
    'unaligned_no_sq.bam': 0,  # htslib: reads it (no references, no reads)
    'invalid_cigar_op.bam': ValueError,  # htslib: error
    'level0_blocks.bam': 3270,  # htslib: reads it (uncompressed blocks, plus an
    # empty block after the header)
}


def build_mutants(directory):
    """Write deliberately broken or unusual variants of ``example.bam``.

    Each file exercises one failure mode. The names are the keys of
    :py:data:`MUTANTS`.
    """
    original = read_bytes(bamnostic.example_bam)
    header_text, references, records = parse_bam(original)
    blocks = split_bgzf_blocks(original)

    def corrupt_block(index, offset_from_end, replacement):
        mutated = bytearray(blocks[index])
        mutated[
            len(mutated)
            - offset_from_end : len(mutated)
            - offset_from_end
            + len(replacement)
        ] = replacement
        return (
            b''.join(blocks[:index])
            + bytes(mutated)
            + b''.join(blocks[index + 1 :])
        )

    second_block = bytearray(blocks[1])
    second_block[12] = ord('X')
    first_payload = decompress_bgzf(blocks[0])
    bad_magic = b'BAX\x01' + first_payload[4:]
    comment_header = (
        header_text.rstrip(b'\x00') + b'@CO\tfree text without a colon\n'
    )
    no_sq_header = b'@HD\tVN:1.6\tSO:unsorted\n'
    flagged = list(records)
    cigar_record = bytearray(records[1])
    name_length = struct.unpack('<I', bytes(cigar_record[12:16]))[0] & 0xFF
    cigar_offset = 36 + name_length
    cigar_record[cigar_offset : cigar_offset + 4] = struct.pack(
        '<I',
        (
            struct.unpack(
                '<I', bytes(cigar_record[cigar_offset : cigar_offset + 4])
            )[0]
            & ~0xF
        )
        | 9,
    )
    flagged[1] = bytes(cigar_record)

    mutants = {
        'truncated_eof.bam': original[:-28],
        'truncated_mid_block.bam': original[
            : len(blocks[0]) + len(blocks[1]) // 2
        ],
        'bad_crc.bam': corrupt_block(1, 8, b'\x00\x00\x00\x00'),
        'bad_isize.bam': corrupt_block(1, 4, b'\xff\xff\x00\x00'),
        'bad_bgzf_subfield.bam': blocks[0]
        + bytes(second_block)
        + b''.join(blocks[2:]),
        'plain_gzip.bam': gzip_bytes(decompress_bgzf(original)),
        'bad_magic.bam': encode_bgzf(bad_magic, eof=False)
        + b''.join(blocks[1:]),
        'comment_without_colon.bam': build_bam(
            comment_header, references, records
        ),
        'header_only.bam': build_bam(header_text, references, []),
        'unaligned_no_sq.bam': build_bam(no_sq_header, [], []),
        'invalid_cigar_op.bam': build_bam(header_text, references, flagged),
        'level0_blocks.bam': rebuild_uncompressed(
            header_text, references, records
        ),
    }
    for name, data in mutants.items():
        write_bytes(os.path.join(directory, name), data)
    return sorted(mutants)


def gzip_bytes(payload):
    buffer = io.BytesIO()
    with gzip.GzipFile(fileobj=buffer, mode='wb') as handle:
        handle.write(payload)
    return buffer.getvalue()


def rebuild_uncompressed(header_text, references, records):
    """Same content as example.bam, but every block stored at compression level 0."""
    header = build_bam(header_text, references, [], eof=False)
    body = b''.join(records)
    chunks = [
        body[start : start + 0xFF00] for start in range(0, len(body), 0xFF00)
    ]
    return (
        header
        + b''.join(encode_bgzf_block(chunk, level=0) for chunk in chunks)
        + BGZF_EOF
    )


def read_index(path):
    """Parse a BAI, CSI or TBI index into comparable Python values.

    Bins are returned as dictionaries, so two indexes that list the same bins in a
    different order (htslib writes them in hash-table order) compare equal.
    """
    data = read_bytes(path)
    if data[:2] == b'\x1f\x8b':
        data = gzip.GzipFile(fileobj=io.BytesIO(data)).read()
    magic, position = data[:4], 4
    header = {'magic': magic}
    if magic == b'CSI\x01':
        header['min_shift'], header['depth'], aux_length = struct.unpack(
            '<iiI', data[4:16]
        )
        header['aux'] = data[16 : 16 + aux_length]
        position = 16 + aux_length
    reference_count = struct.unpack('<i', data[position : position + 4])[0]
    position += 4
    if magic == b'TBI\x01':
        names_length = struct.unpack(
            '<i', data[position + 24 : position + 28]
        )[0]
        header['aux'] = data[position : position + 28 + names_length]
        position += 28 + names_length
    references = []
    for _ in range(reference_count):
        bin_count = struct.unpack('<i', data[position : position + 4])[0]
        position += 4
        bins = {}
        for _ in range(bin_count):
            bin_number = struct.unpack('<I', data[position : position + 4])[0]
            position += 4
            bin_offset = None
            if magic == b'CSI\x01':
                bin_offset = struct.unpack(
                    '<Q', data[position : position + 8]
                )[0]
                position += 8
            chunk_count = struct.unpack('<i', data[position : position + 4])[0]
            position += 4
            chunks = [
                struct.unpack(
                    '<QQ', data[position + 16 * i : position + 16 * i + 16]
                )
                for i in range(chunk_count)
            ]
            position += 16 * chunk_count
            bins[bin_number] = (bin_offset, chunks)
        linear = None
        if magic != b'CSI\x01':
            window_count = struct.unpack('<i', data[position : position + 4])[
                0
            ]
            position += 4
            linear = list(
                struct.unpack(
                    '<{}Q'.format(window_count),
                    data[position : position + 8 * window_count],
                )
            )
            position += 8 * window_count
        references.append((bins, linear))
    unplaced = (
        struct.unpack('<Q', data[position : position + 8])[0]
        if position + 8 <= len(data)
        else None
    )
    return header, references, unplaced


def stored_bgzf_block(payload):
    """One BGZF block holding `payload` uncompressed (a deflate "stored" block).

    Built by hand rather than with zlib, so the bytes are identical with every zlib
    implementation; indexes of files made from such blocks are then the same everywhere.
    """
    if len(payload) > 0xFF00:
        raise ValueError('A BGZF block holds at most 65280 bytes')
    deflate = (
        b'\x01'
        + struct.pack('<HH', len(payload), len(payload) ^ 0xFFFF)
        + payload
    )
    block_size = 18 + len(deflate) + 8
    header = struct.pack(
        '<4BI2BH2BHH', 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, block_size - 1
    )
    return (
        header
        + deflate
        + struct.pack('<II', zlib.crc32(payload) & 0xFFFFFFFF, len(payload))
    )


class PortableRandom(object):
    """A small linear congruential generator that gives the same numbers on every Python."""

    def __init__(self, seed):
        self.state = seed & 0xFFFFFFFF

    def below(self, limit):
        self.state = (self.state * 1103515245 + 12345) & 0x7FFFFFFF
        return (self.state >> 8) % limit


LARGE_REFERENCES = [(b'big1', 2000000), (b'big2', 300000)]


def build_large_bam(first_reference_only=False):
    """A deterministic, uncompressed BAM file large enough to exercise index compression.

    About 30,000 coordinate-sorted reads over two references, laid out to reach every
    branch of htslib's index building: on ``big1``, a sparse stretch of short reads that
    never cross a 16 kb window (so their parent bins do not exist), a 200 kb gap with no
    reads except for a few placed at window edges (see ``_large_bam_edge_records``; empty
    linear-index windows around them), then a dense stretch with varied lengths,
    insertions, deletions, long skips (``N``) that put reads in higher bins, and placed
    unmapped reads; then ``big2``; then unplaced reads. With `first_reference_only`, only
    the ``big1`` reads are written, so the last chunk belongs to the first reference.
    ``tests/data/large`` holds samtools' indexes of both variants.
    """
    from bamnostic.records import encode_record

    rng = PortableRandom(20261228)
    header_text = b'@HD\tVN:1.6\tSO:coordinate\n' + b''.join(
        b'@SQ\tSN:' + name + b'\tLN:' + str(length).encode('ascii') + b'\n'
        for name, length in LARGE_REFERENCES
    )
    records = []
    for reference_id, (_, length) in enumerate(LARGE_REFERENCES):
        if first_reference_only and reference_id > 0:
            break
        sparse = []
        if reference_id == 0:
            for window in range(12):
                for _ in range(3):
                    sparse.append(window * 16384 + rng.below(16384 - 200))
        dense_start = 400000 if reference_id == 0 else 50000
        positions = sorted(sparse) + sorted(
            dense_start + rng.below(length - 200000 - dense_start)
            for _ in range(25000 if reference_id == 0 else 4000)
        )
        for number, position in enumerate(positions):
            if reference_id == 0 and number == len(sparse):
                records.extend(_large_bam_edge_records())
            kind = 4 if number < len(sparse) else rng.below(20)
            if kind == 0:
                cigar, flag = [], 4
            elif kind == 1:
                cigar, flag = [
                    (0, 30),
                    (3, 10000 + rng.below(150000)),
                    (0, 30),
                ], 0
            elif kind == 2:
                cigar, flag = [(4, 5), (0, 40), (2, 3), (0, 50)], 16
            elif kind == 3:
                cigar, flag = [(0, 45), (1, 4), (0, 41)], 0
            else:
                cigar, flag = [(0, 60 + rng.below(90))], 0
            sequence_length = (
                sum(size for op, size in cigar if op in (0, 1, 4)) or 50
            )
            name = 'r{}_{}'.format(reference_id, number).encode('ascii')
            records.append(
                encode_record(
                    name,
                    flag,
                    reference_id,
                    position,
                    0 if flag & 4 else 60,
                    cigar,
                    -1,
                    -1,
                    0,
                    'A' * sequence_length,
                    None,
                    b'',
                )
            )
    for number in range(0 if first_reference_only else 50):
        records.append(
            encode_record(
                'u{}'.format(number).encode('ascii'),
                4,
                -1,
                -1,
                0,
                [],
                -1,
                -1,
                0,
                'C' * 50,
            )
        )
    references = [
        (name.decode('ascii'), length) for name, length in LARGE_REFERENCES
    ]
    return stored_bam(header_text, references, records)


def _large_bam_edge_records():
    """Reads in the empty 200-400 kb stretch of ``big1``, each the first to touch a 16 kb window.

    Each crosses into (or stops just short of) an otherwise empty window only if its span
    is computed correctly: ``=``/``X`` operations, a deletion, a mapped pair, and an
    unmapped read whose end is its start plus one.
    """
    from bamnostic.records import encode_record

    window = 16384
    edges = [
        (
            'edge_eqx',
            14 * window - 20,
            [(7, 20), (8, 1)],
            0,
        ),  # crosses only with X
        (
            'edge_del',
            16 * window - 40,
            [(0, 20), (2, 15), (0, 10)],
            0,
        ),  # crosses only with D
        (
            'edge_pair',
            18 * window - 20,
            [(0, 50)],
            99,
        ),  # a mapped pair crosses
        ('edge_placed', 20 * window - 1, [], 4),  # ends exactly at the edge
    ]
    records = []
    for name, position, cigar, flag in edges:
        query_length = (
            sum(size for op, size in cigar if op in (0, 1, 4, 7, 8)) or 50
        )
        mate = (0, position + 10, 60) if flag & 1 else (-1, -1, 0)
        records.append(
            encode_record(
                name.encode('ascii'),
                flag,
                0,
                position,
                0 if flag & 4 else 60,
                cigar,
                mate[0],
                mate[1],
                mate[2],
                'G' * query_length,
                None,
                b'',
            )
        )
    return records


def stored_bam(header_text, references, records):
    """A BAM file of uncompressed BGZF blocks: the same bytes on every platform.

    Args:
        header_text (bytes): SAM header text
        references (list): ``(name, length)`` pairs
        records (list of bytes): binary BAM records, each with its ``block_size``
    """
    head = (
        b'BAM\x01'
        + struct.pack('<i', len(header_text))
        + header_text
        + struct.pack('<i', len(references))
    )
    for name, length in references:
        encoded = name.encode('ascii') + b'\x00'
        head += (
            struct.pack('<i', len(encoded))
            + encoded
            + struct.pack('<i', length)
        )
    blocks = [stored_bgzf_block(head)]
    body = b''.join(records)
    blocks.extend(
        stored_bgzf_block(body[start : start + 0xFF00])
        for start in range(0, len(body), 0xFF00)
    )
    return b''.join(blocks) + BGZF_EOF


def build_header_only_bam():
    """A BAM file with references but no reads."""
    return stored_bam(
        b'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:big1\tLN:2000000\n@SQ\tSN:big2\tLN:300000\n',
        [('big1', 2000000), ('big2', 300000)],
        [],
    )


def build_unaligned_sam():
    """Bgzipped SAM text with no ``@SQ`` lines, holding only unplaced reads."""
    text = b'@HD\tVN:1.6\n' + b''.join(
        'raw{}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\t*\n'.format(number).encode(
            'ascii'
        )
        for number in range(30)
    )
    return stored_bgzf_block(text) + BGZF_EOF


def build_unaligned_bam():
    """A BAM file with no references, holding only unplaced reads (as for raw sequencer output)."""
    from bamnostic.records import encode_record

    records = [
        encode_record(
            'raw{}'.format(number).encode('ascii'),
            4,
            -1,
            -1,
            0,
            [],
            -1,
            -1,
            0,
            'ACGT' * 10,
        )
        for number in range(30)
    ]
    return stored_bam(b'@HD\tVN:1.6\tSO:unsorted\n', [], records)


LARGE_SAM_REFERENCES = [('chrB', 1500000), ('chrA', 400000)]


def build_large_sam(header_only=False):
    """Deterministic bgzipped SAM text (uncompressed BGZF blocks) for index-building tests.

    References are declared out of alphabetical order (``chrB`` before ``chrA``), so tabix's
    order of first appearance differs from sorted order; ``@SQ`` lines put ``LN`` before
    ``SN`` and carry ``M5`` and a ``UR`` containing colons. Reads use every CIGAR operation
    (``=``, ``X``, ``D``, ``N``, ``I``, ``S``, ``H``, ``P``), some are unmapped but placed,
    and unplaced reads (``RNAME *``) come last. In the first 66 kb of ``chrB``, each read is
    the first to touch some 16 kb window: one from the first base ending exactly at the first
    window edge, reads around the 16 kb and 32 kb edges, a mapped pair across the 48 kb edge,
    and an unmapped read on the last base before the 64 kb edge. An off-by-one error or a
    misread flag therefore changes the linear index. ``tests/data/large`` holds
    samtools' and tabix's indexes of it.
    """
    rng = PortableRandom(1228)
    lines = ['@HD\tVN:1.6\tSO:coordinate']
    for name, length in LARGE_SAM_REFERENCES:
        lines.append(
            '@SQ\tLN:{}\tSN:{}\tM5:{}\tUR:file:///refs/genome.fa'.format(
                length, name, '0' * 32
            )
        )
    lines.append('@CO\tgenerated by tests.helpers.build_large_sam')
    if not header_only:
        cigars = [
            '50M',
            '20=1X29=',
            '30M5D20M',
            '25M20000N25M',
            '10S40M',
            '5H50M',
            '20M2I28M',
            '20M1P30M',
            '50M',
            '45M5S',
        ]
        # Reads around the first 16 kb window edge, alone in an otherwise empty stretch, so
        # an off-by-one error in a start or end moves them into another window or bin.
        boundary_starts = [
            16334,
            16335,
            16383,
            16384,
            32718,
            32719,
            32767,
            32768,
        ]
        for name, length in LARGE_SAM_REFERENCES:
            positions = sorted(
                30000 + rng.below(length - 60000)
                for _ in range(8000 if name == 'chrB' else 2500)
            )
            if name == 'chrB':
                # Each read below is the first to touch some 16 kb window, so an off-by-one
                # error or a misread flag changes the linear index.
                lines.append(
                    '{}first\t0\t{}\t1\t60\t16384M\t*\t0\t0\t{}\t*'.format(
                        name, name, 'T' * 16384
                    )
                )
                for number, start in enumerate(boundary_starts):
                    lines.append(
                        '{}edge{}\t0\t{}\t{}\t60\t50M\t*\t0\t0\t{}\t*'.format(
                            name, number, name, start + 1, 'T' * 50
                        )
                    )
                lines.append(
                    '{}pair\t99\t{}\t49141\t60\t50M\t=\t49150\t59\t{}\t*'.format(
                        name, name, 'T' * 50
                    )
                )
                lines.append(
                    '{}pair\t147\t{}\t49150\t60\t50M\t=\t49141\t-59\t{}\t*'.format(
                        name, name, 'T' * 50
                    )
                )
                lines.append(
                    '{}placed\t4\t{}\t65536\t0\t*\t*\t0\t0\t{}\t*'.format(
                        name, name, 'T' * 50
                    )
                )
                positions = [
                    position for position in positions if position > 66000
                ]
            for number, position in enumerate(positions):
                kind = rng.below(len(cigars) + 1)
                if kind == len(cigars):
                    lines.append(
                        '{}u{}\t4\t{}\t{}\t0\t*\t*\t0\t0\t{}\t*'.format(
                            name, number, name, position, 'A' * 50
                        )
                    )
                else:
                    lines.append(
                        '{}r{}\t0\t{}\t{}\t60\t{}\t*\t0\t0\t{}\t*'.format(
                            name,
                            number,
                            name,
                            position,
                            cigars[kind],
                            'C' * 50,
                        )
                    )
        for number in range(40):
            lines.append(
                'unplaced{}\t4\t*\t0\t0\t*\t*\t0\t0\t{}\t*'.format(
                    number, 'G' * 50
                )
            )
    text = ('\n'.join(lines) + '\n').encode('ascii')
    return (
        b''.join(
            stored_bgzf_block(text[start : start + 0xFF00])
            for start in range(0, len(text), 0xFF00)
        )
        + BGZF_EOF
    )
