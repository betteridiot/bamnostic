"""bamnostic.cram_encodings: the bit-level codes, byte streams and the compression header."""

import pytest

from bamnostic import cram_encodings as enc
from bamnostic.cram import write_itf8

pytestmark = pytest.mark.advanced


def bits_to_bytes(bits):
    padded = bits + '0' * (-len(bits) % 8)
    return bytes(
        bytearray(
            int(padded[index : index + 8], 2)
            for index in range(0, len(padded), 8)
        )
    )


def context(bits='', external=None):
    return enc.DecodingContext(bits_to_bytes(bits), external or {})


def encoding_bytes(codec_id, parameters):
    return write_itf8(codec_id) + write_itf8(len(parameters)) + parameters


def test_beta_gamma_subexponential_offsets():
    assert enc.BetaEncoding(5, 4).read_int(context('1010')) == 10 - 5
    assert enc.BetaEncoding(-3, 3).read_int(context('010')) == 2 + 3
    assert enc.GammaEncoding(1).read_int(context('1')) == 0
    assert enc.GammaEncoding(-10).read_int(context('00101')) == 5 + 10
    assert enc.SubexponentialEncoding(2, 0).read_int(context('0')) == -2
    assert (
        enc.SubexponentialEncoding(-1, 2).read_int(context('110011')) == 11 + 1
    )


def test_gamma_values():
    reader = context('1' + '010' + '011' + '00100' + '0001111')
    assert [enc.GammaEncoding(0).read_int(reader) for _ in range(5)] == [
        1,
        2,
        3,
        4,
        15,
    ]


@pytest.mark.parametrize(
    'parameters, bits, expected',
    [
        (
            write_itf8(0) + write_itf8(2),
            '1100110',
            11,
        ),  # SUBEXP: offset 0, k 2 (k bits after a unary prefix)
        (
            write_itf8(3) + write_itf8(1),
            '0' + '1',
            -2,
        ),  # SUBEXP: offset 3, k 1
    ],
)
def test_subexponential_parsed_from_the_header(parameters, bits, expected):
    encoding, end = enc.parse_encoding(
        encoding_bytes(enc.ENCODING_SUBEXP, parameters), 0
    )
    assert isinstance(encoding, enc.SubexponentialEncoding)
    assert end == 2 + len(parameters)
    assert encoding.read_int(context(bits)) == expected


def test_gamma_parsed_from_the_header():
    encoding, end = enc.parse_encoding(
        encoding_bytes(enc.ENCODING_GAMMA, write_itf8(4)), 0
    )
    assert (
        isinstance(encoding, enc.GammaEncoding)
        and encoding.offset == 4
        and end == 3
    )
    assert encoding.read_int(context('00101')) == 1


def test_streams_stop_exactly_at_their_end():
    reader = enc.BitReader(b'\xff')
    assert reader.read_bits(8) == 255
    with pytest.raises(ValueError):
        reader.read_bit()
    stream = enc.ByteStream(b'ab')
    assert stream.read_byte() == ord('a') and stream.read_byte() == ord('b')
    with pytest.raises(ValueError):
        stream.read_byte()
    stream = enc.ByteStream(b'abc')
    assert stream.read_bytes(3) == b'abc'
    with pytest.raises(ValueError):
        enc.ByteStream(b'abc').read_bytes(4)


def test_read_until():
    stream = enc.ByteStream(b'a\tbc\t')
    assert stream.read_until(ord('\t')) == b'a'
    assert stream.read_until(ord('\t')) == b'bc'
    assert enc.ByteStream(b'\tx').read_until(ord('\t')) == b''
    with pytest.raises(ValueError):
        enc.ByteStream(b'no stop byte').read_until(0)


def test_missing_external_block_reads_as_empty():
    reader = context(external={7: b'\x05'})
    assert enc.ExternalEncoding(7).read_int(reader) == 5
    with pytest.raises(ValueError):
        enc.ExternalEncoding(8).read_byte(reader)
    assert reader.external(8).data == bytearray()


def test_base_encoding_errors_and_null_encoding():
    base = enc.Encoding()
    with pytest.raises(ValueError):
        base.read_int(context())
    with pytest.raises(ValueError):
        base.read_array(context())
    with pytest.raises(ValueError):
        base.read_bytes(context(), 2)
    null = enc.NullEncoding()
    assert null.read_int(context()) == 0 and null.read_array(context()) == b''
    assert (
        null.read_byte(context()) == 0
        and null.read_bytes(context(), 3) == b'\x00\x00\x00'
    )


def test_huffman_canonical_codes_with_several_lengths():
    # lengths 1, 2, 3, 3: codes 0, 10, 110, 111 in (length, symbol) order
    huffman = enc.HuffmanEncoding([30, 10, 20, -5], [3, 1, 2, 3])
    reader = context('0' + '10' + '111' + '110')
    assert [huffman.read_int(reader) for _ in range(4)] == [10, 20, 30, -5]
    with pytest.raises(ValueError):
        enc.HuffmanEncoding([1, 2], [1])
    with pytest.raises(ValueError):
        enc.HuffmanEncoding([], [])


def build_header(preservation=None, series=None, tags=None):
    def a_map(entries):
        body = write_itf8(len(entries)) + b''.join(entries)
        return write_itf8(len(body)) + body

    return a_map(preservation or []) + a_map(series or []) + a_map(tags or [])


MATRIX = b'SM' + b'\x1b' * 5


def test_preservation_map_defaults_are_true():
    header = enc.CompressionHeader(build_header([MATRIX]))
    assert (
        header.read_names_included,
        header.ap_delta,
        header.reference_required,
        header.qualities_in_sequence_order,
    ) == (True, True, True, True)
    assert (
        header.tag_dictionary == []
        and header.data_series == {}
        and header.tag_encodings == {}
    )


def test_preservation_map_flags():
    flags = [b'RN\x00', b'AP\x00', b'RR\x00', b'QO\x00', MATRIX]
    header = enc.CompressionHeader(build_header(flags))
    assert (
        header.read_names_included,
        header.ap_delta,
        header.reference_required,
        header.qualities_in_sequence_order,
    ) == (False, False, False, False)
    with pytest.raises(ValueError):
        enc.CompressionHeader(build_header([b'ZZ\x01', MATRIX]))
    with pytest.raises(ValueError):
        enc.CompressionHeader(build_header([b'RN\x01']))


def test_tag_dictionary_and_maps():
    dictionary = b'NMcMDZ\x00' + b'\x00' + b'RGZ\x00'
    header = enc.CompressionHeader(
        build_header(
            [MATRIX, b'TD' + write_itf8(len(dictionary)) + dictionary],
            [b'BF' + encoding_bytes(enc.ENCODING_EXTERNAL, write_itf8(1))],
            [
                write_itf8((ord('N') << 16) | (ord('M') << 8) | ord('c'))
                + encoding_bytes(enc.ENCODING_NULL, b'')
            ],
        )
    )
    assert header.tag_dictionary == [[b'NMc', b'MDZ'], [], [b'RGZ']]
    assert (
        isinstance(header.data_series['BF'], enc.ExternalEncoding)
        and header.data_series['BF'].content_id == 1
    )
    assert list(header.tag_encodings) == [b'NMc']


def test_substitution_matrix():
    header = enc.CompressionHeader(build_header([MATRIX]))
    # 0x1b codes each row's alternatives in ACGTN order: code 0 is the first one
    assert [header.substitute('A', code) for code in range(4)] == [
        'C',
        'G',
        'T',
        'N',
    ]
    assert [header.substitute('T', code) for code in range(4)] == [
        'A',
        'C',
        'G',
        'N',
    ]
    assert [header.substitute('N', code) for code in range(4)] == [
        'A',
        'C',
        'G',
        'T',
    ]
    assert (
        header.substitute('R', 0) == 'A'
    )  # unknown reference bases use the N row
    assert header.substitute('c', 1) == 'G'  # lower case is folded


def test_two_line_tag_dictionary():
    dictionary = b'NMc\x00MDZ\x00'
    header = enc.CompressionHeader(
        build_header(
            [MATRIX, b'TD' + write_itf8(len(dictionary)) + dictionary]
        )
    )
    assert header.tag_dictionary == [[b'NMc'], [b'MDZ']]


def test_byte_reads_through_a_bit_level_code():
    huffman = enc.HuffmanEncoding([65, 67], [1, 1])  # A = 0, C = 1
    assert huffman.read_byte(context('1')) == 67
    assert huffman.read_bytes(context('0110'), 4) == b'ACCA'


def test_parse_null_and_unknown_codecs():
    encoding, end = enc.parse_encoding(
        encoding_bytes(enc.ENCODING_NULL, b''), 0
    )
    assert isinstance(encoding, enc.NullEncoding) and end == 2
    with pytest.raises(ValueError, match='Unknown CRAM encoding'):
        enc.parse_encoding(encoding_bytes(42, b''), 0)
    with pytest.raises(ValueError, match='deprecated'):
        enc.parse_encoding(
            encoding_bytes(enc.ENCODING_GOLOMB, write_itf8(0) + write_itf8(1)),
            0,
        )
