"""bamnostic.records: SAM text and fields to binary BAM records, and back, byte for byte."""

import struct

import pytest

import bamnostic
from bamnostic import records
from tests import helpers

pytestmark = pytest.mark.intermediate

# What htslib (samtools view -b, htslib 1.24) stores for SAM integer tags: the smallest
# signed type for negative values, the smallest unsigned type otherwise.
HTSLIB_INTEGER_TYPES = [
    (-2147483648, 'i'),
    (-2147483647, 'i'),
    (-32769, 'i'),
    (-32768, 's'),
    (-32767, 's'),
    (-129, 's'),
    (-128, 'c'),
    (-127, 'c'),
    (-1, 'c'),
    (0, 'C'),
    (1, 'C'),
    (127, 'C'),
    (128, 'C'),
    (255, 'C'),
    (256, 'S'),
    (32767, 'S'),
    (32768, 'S'),
    (65535, 'S'),
    (65536, 'I'),
    (2147483647, 'I'),
    (2147483648, 'I'),
    (4294967295, 'I'),
]
_SIZES = {'c': '<b', 'C': '<B', 's': '<h', 'S': '<H', 'i': '<i', 'I': '<I'}


@pytest.mark.parametrize('value, value_type', HTSLIB_INTEGER_TYPES)
def test_integer_tags_use_htslib_types(value, value_type):
    encoded = records.encode_tag('XI', 'i', str(value))
    assert encoded[:3] == b'XI' + value_type.encode('ascii')
    assert struct.unpack(_SIZES[value_type], encoded[3:])[0] == value


def test_out_of_range_integer_tag():
    with pytest.raises(ValueError):
        records.encode_tag('XI', 'i', str(2**32))
    with pytest.raises(ValueError):
        records.encode_tag('XI', 'i', str(-(2**31) - 1))


@pytest.mark.parametrize(
    'tag, value_type, text, expected',
    [
        ('XA', 'A', 'q', b'XAAq'),
        ('XF', 'f', '1.5', b'XFf' + struct.pack('<f', 1.5)),
        ('XZ', 'Z', 'hello world', b'XZZhello world\x00'),
        ('XH', 'H', '1AE3', b'XHH1AE3\x00'),
        (
            'XB',
            'B',
            'c,-1,2',
            b'XBBc' + struct.pack('<i', 2) + struct.pack('<2b', -1, 2),
        ),
        (
            'XS',
            'B',
            'S,65535,0',
            b'XSBS' + struct.pack('<i', 2) + struct.pack('<2H', 65535, 0),
        ),
        ('XE', 'B', 'f', b'XEBf' + struct.pack('<i', 0)),
    ],
)
def test_tag_types(tag, value_type, text, expected):
    encoded = records.encode_tag(tag, value_type, text)
    assert encoded == expected
    assert records.split_tags(encoded) == [(expected[:3], expected[3:])]


@pytest.mark.parametrize(
    'bad',
    [
        b'XIq\x01',  # unknown type
        b'XZZunterminated',  # Z without its NUL
        b'XBBq\x01\x00\x00\x00\x00',  # unknown array subtype
        b'XBBi\x02\x00\x00\x00\x01\x00',  # array shorter than its count
        b'XI',  # cut inside the key
        b'XIi\x01\x00',  # cut inside the value
    ],
)
def test_split_tags_rejects_malformed_fields(bad):
    with pytest.raises(ValueError):
        records.split_tags(bad)


def raw_records(path):
    return helpers.parse_bam(helpers.read_bytes(path))[2]


@pytest.mark.parametrize(
    'path',
    [bamnostic.example_bam, helpers.EDGE_CASE_BAM],
    ids=['example', 'edge_cases'],
)
def test_decode_then_encode_is_byte_identical(path):
    for raw in raw_records(path):
        fields = records.decode_record(raw)
        rebuilt = records.encode_record(
            fields.read_name,
            fields.flag,
            fields.reference_id,
            fields.position,
            fields.mapping_quality,
            fields.cigar,
            fields.mate_reference_id,
            fields.mate_position,
            fields.template_length,
            fields.sequence,
            fields.qualities,
            b''.join(key + value for key, value in fields.tags),
        )
        assert rebuilt == raw, fields.read_name


def test_decoded_fields_match_independent_decoder():
    for raw in raw_records(bamnostic.example_bam):
        fields = records.decode_record(raw)
        summary = helpers.record_summary(raw)
        assert fields.read_name.decode('ascii') == summary['name']
        assert (fields.reference_id, fields.position, fields.flag) == (
            summary['ref_id'],
            summary['pos'],
            summary['flag'],
        )
        assert len(fields.sequence) == summary['l_seq']
        assert (
            sum(
                length
                for op, length in fields.cigar
                if op in helpers.REFERENCE_CONSUMING_OPS
            )
            == summary['span']
        )


def test_long_cigar_round_trip():
    references = {'chr1': 0}
    cigar = '1M1I' * 40000
    sequence = 'AC' * 40000
    line = 'long\t0\tchr1\t10\t60\t{}\t*\t0\t0\t{}\t*'.format(cigar, sequence)
    raw = records.encode_sam_record(line, references)
    fields = records.decode_record(raw)
    assert len(fields.cigar) == 80000 and fields.cigar[:2] == [(0, 1), (1, 1)]
    assert fields.tags == [] and fields.qualities is None
    n_cigar = struct.unpack('<H', raw[16:18])[0]
    assert (
        n_cigar == 2
    )  # stored as a placeholder CIGAR plus a CG tag, as htslib does


def test_missing_sequence_and_qualities():
    raw = records.encode_sam_record('noseq\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*', {})
    fields = records.decode_record(raw)
    assert (fields.sequence, fields.qualities, fields.cigar) == ('', None, [])
    assert (fields.reference_id, fields.position) == (-1, -1)


def test_encode_record_checks_its_inputs():
    with pytest.raises(ValueError):
        records.encode_record(
            b'r', 0, 0, 0, 60, [(0, 4)], -1, -1, 0, 'ACGT', b'II'
        )
    with pytest.raises(ValueError):
        records.encode_record(
            b'r' * 255, 0, 0, 0, 60, [(0, 4)], -1, -1, 0, 'ACGT'
        )


def test_decode_record_rejects_truncation():
    raw = raw_records(bamnostic.example_bam)[0]
    with pytest.raises(ValueError):
        records.decode_record(raw[:20])
    with pytest.raises(ValueError):
        records.decode_record(raw[:-5])


def test_reg2bin_and_cigar_parsing():
    assert records.reg2bin(0, 1) == 4681
    assert records.reg2bin(16189, 16489) == 585
    assert records.reg2bin(0, 1 << 29) == 0
    assert records.parse_cigar_string('5S10M2I3D1N4=1X2H1P') == [
        (4, 5),
        (0, 10),
        (1, 2),
        (2, 3),
        (3, 1),
        (7, 4),
        (8, 1),
        (5, 2),
        (6, 1),
    ]
    assert records.parse_cigar_string('*') == []
    with pytest.raises(ValueError):
        records.parse_cigar_string('10Q')


def spec_reg2bin(start, end):
    """reg2bin exactly as printed in the SAM specification (section 5.3)."""
    end -= 1
    if start >> 14 == end >> 14:
        return ((1 << 15) - 1) // 7 + (start >> 14)
    if start >> 17 == end >> 17:
        return ((1 << 12) - 1) // 7 + (start >> 17)
    if start >> 20 == end >> 20:
        return ((1 << 9) - 1) // 7 + (start >> 20)
    if start >> 23 == end >> 23:
        return ((1 << 6) - 1) // 7 + (start >> 23)
    if start >> 26 == end >> 26:
        return ((1 << 3) - 1) // 7 + (start >> 26)
    return 0


@pytest.mark.parametrize(
    'width', [1, 1 << 14, 1 << 17, 1 << 20, 1 << 23, 1 << 26]
)
def test_reg2bin_matches_the_specification_at_every_level(width):
    for start in list(range(0, 1 << 29, (1 << 29) // 257)) + [
        (1 << 14) - 1,
        (1 << 17) - 1,
        (1 << 20) - 1,
    ]:
        for end in (start + 1, start + width, start + width + 1):
            end = min(end, 1 << 29)
            if end > start:
                assert records.reg2bin(start, end) == spec_reg2bin(
                    start, end
                ), (start, end)


def test_sam_fields_with_colons_and_spaces():
    references = {'chr1': 0, 'chr2': 1}
    line = (
        'r1\t97\tchr1\t100\t60\t4M\tchr2\t500\t0\tACGT\tIIII\t'
        'XZ:Z:a:b:c\tXS:Z:text with spaces \tXF:B:f,1.5,-2.25'
    )
    fields = records.decode_record(records.encode_sam_record(line, references))
    assert (fields.mate_reference_id, fields.mate_position) == (1, 499)
    tags = dict(fields.tags)
    assert tags[b'XZZ'] == b'a:b:c\x00'
    assert tags[b'XSZ'] == b'text with spaces \x00'
    assert tags[b'XFB'] == b'f' + struct.pack('<i', 2) + struct.pack(
        '<2f', 1.5, -2.25
    )


def test_encode_record_boundaries():
    inline = records.encode_record(
        b'r', 0, 0, 0, 60, [(0, 1)] * 65535, -1, -1, 0, 'A' * 65535
    )
    assert (
        struct.unpack('<H', inline[16:18])[0] == 65535
        and b'CGB' not in inline[-40:]
    )
    moved = records.encode_record(
        b'r', 0, 0, 0, 60, [(0, 1)] * 65536, -1, -1, 0, 'A' * 65536
    )
    assert struct.unpack('<H', moved[16:18])[0] == 2
    longest_name = b'n' * 254
    assert (
        records.decode_record(
            records.encode_record(
                longest_name, 4, -1, -1, 0, [], -1, -1, 0, ''
            )
        ).read_name
        == longest_name
    )


def test_encode_record_defaults_and_bytes_sequences():
    from_bytes = records.encode_record(
        b'r', 0, 0, 10, 60, [(0, 4)], -1, -1, 0, b'ACGT'
    )
    from_text = records.encode_record(
        b'r', 0, 0, 10, 60, [(0, 4)], -1, -1, 0, 'ACGT', None, b''
    )
    assert from_bytes == from_text
    assert records.decode_record(from_bytes).tags == []


def test_bins_of_reads_without_reference_span():
    """A placed but unmapped read is binned as if it covered one base, as htslib does."""
    raw = records.encode_sam_record(
        'u\t4\tchr1\t16384\t0\t*\t*\t0\t0\tACGT\tIIII', {'chr1': 0}
    )
    assert (
        struct.unpack('<H', raw[14:16])[0]
        == spec_reg2bin(16383, 16384)
        == 4681
    )


def test_unknown_sequence_characters_become_n():
    raw = records.encode_sam_record(
        'dots\t4\t*\t0\t0\t*\t*\t0\t0\tAC.Gt\t*', {}
    )
    assert records.decode_record(raw).sequence == 'ACNGT'


def test_line_endings_only_are_stripped():
    """Only the line ending is removed: trailing spaces and letters in the last field stay."""
    references = {'chr1': 0}
    for last_field, stored in (
        ('XS:Z:ends with space ', b'ends with space \x00'),
        ('XS:Z:endsX', b'endsX\x00'),
    ):
        for ending in ('\n', '\r\n', ''):
            line = (
                'r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\t'
                + last_field
                + ending
            )
            assert (
                dict(
                    records.decode_record(
                        records.encode_sam_record(line, references)
                    ).tags
                )[b'XSZ']
                == stored
            )


def test_malformed_sam_lines():
    with pytest.raises(
        ValueError, match='SAM records need 11 mandatory fields, found 3'
    ):
        records.encode_sam_record('r\t0\tchr1', {'chr1': 0})
    with pytest.raises(
        ValueError, match='SEQ and QUAL lengths differ for read r'
    ):
        records.encode_sam_record(
            'r\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIII', {'chr1': 0}
        )
