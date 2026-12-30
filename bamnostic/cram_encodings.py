# -*- coding: utf-8 -*-
"""CRAM data series encodings and the container compression header.

Every CRAM record field (flags, positions, bases, tags...) belongs to a *data
series*, and the container's compression header says how each series is
encoded: verbatim in an external block, or with a bit-level code (Huffman,
beta, subexponential, gamma) in the slice's core block, or as a byte array
built from other encodings. This module implements those encodings as
described in the "Encodings" section of the `CRAM specification`_, and parses
the compression header that maps data series and tags to them.

Example:
    A constant value: a Huffman code with a one-symbol alphabet reads no bits.

    >>> encoding = parse_encoding(b'\\x03\\x04\\x01\\x05\\x01\\x00', 0)[0]
    >>> encoding.read_int(DecodingContext(b'', {}))
    5

.. _CRAM specification: https://samtools.github.io/hts-specs/CRAMv3.pdf

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import

from bamnostic.cram import read_itf8

ENCODING_NULL = 0
ENCODING_EXTERNAL = 1
ENCODING_GOLOMB = 2
ENCODING_HUFFMAN = 3
ENCODING_BYTE_ARRAY_LEN = 4
ENCODING_BYTE_ARRAY_STOP = 5
ENCODING_BETA = 6
ENCODING_SUBEXP = 7
ENCODING_GOLOMB_RICE = 8
ENCODING_GAMMA = 9


class BitReader(object):
    """Reads bits, most significant first, from a CRAM core data block."""

    __slots__ = ['data', 'byte_position', 'bit_position']

    def __init__(self, data):
        self.data = bytearray(data)
        self.byte_position = 0
        self.bit_position = 7

    def read_bit(self):
        if self.byte_position >= len(self.data):
            raise ValueError('CRAM core data block is exhausted')
        bit = (self.data[self.byte_position] >> self.bit_position) & 1
        if self.bit_position == 0:
            self.bit_position = 7
            self.byte_position += 1
        else:
            self.bit_position -= 1
        return bit

    def read_bits(self, count):
        value = 0
        for _ in range(count):
            value = (value << 1) | self.read_bit()
        return value


class ByteStream(object):
    """Sequential reader over the decompressed data of an external block."""

    __slots__ = ['data', 'position']

    def __init__(self, data):
        self.data = bytearray(data)
        self.position = 0

    def read_byte(self):
        if self.position >= len(self.data):
            raise ValueError('CRAM external block is exhausted')
        byte = self.data[self.position]
        self.position += 1
        return byte

    def read_bytes(self, count):
        if self.position + count > len(self.data):
            raise ValueError('CRAM external block is exhausted')
        chunk = bytes(self.data[self.position : self.position + count])
        self.position += count
        return chunk

    def read_itf8(self):
        value, self.position = read_itf8(self.data, self.position)
        return value

    def read_until(self, stop_byte):
        end = self.data.find(bytearray([stop_byte]), self.position)
        if end == -1:
            raise ValueError('CRAM external block ends before the stop byte')
        chunk = bytes(self.data[self.position : end])
        self.position = end + 1
        return chunk


class DecodingContext(object):
    """The core bit stream and external byte streams of one slice.

    Args:
        core_data (bytes): decompressed core data block
        external_data (dict): content ID to decompressed external block data
    """

    def __init__(self, core_data, external_data):
        self.core = BitReader(core_data)
        self._external = dict(
            (content_id, ByteStream(data))
            for content_id, data in external_data.items()
        )

    def external(self, content_id):
        stream = self._external.get(content_id)
        if stream is None:
            stream = self._external[content_id] = ByteStream(b'')
        return stream


class Encoding(object):
    """Base class: an encoding reads values of one data series."""

    codec_id = None

    def read_int(self, context):
        raise ValueError(
            '{} cannot decode integers'.format(type(self).__name__)
        )

    def read_byte(self, context):
        return self.read_int(context) & 0xFF

    def read_bytes(self, context, count):
        """Read `count` byte-typed values (such as the bases or qualities of a read)."""
        return bytes(bytearray(self.read_byte(context) for _ in range(count)))

    def read_array(self, context):
        """Read one byte array value (such as a read name or a tag value)."""
        raise ValueError(
            '{} cannot decode byte arrays'.format(type(self).__name__)
        )


class NullEncoding(Encoding):
    """Codec 0: the data series has no values."""

    codec_id = ENCODING_NULL

    def read_int(self, context):
        return 0

    def read_array(self, context):
        return b''


class ExternalEncoding(Encoding):
    """Codec 1: values stored verbatim in an external block (integers as ITF8)."""

    codec_id = ENCODING_EXTERNAL

    def __init__(self, content_id):
        self.content_id = content_id

    def read_int(self, context):
        return context.external(self.content_id).read_itf8()

    def read_byte(self, context):
        return context.external(self.content_id).read_byte()

    def read_bytes(self, context, count):
        return context.external(self.content_id).read_bytes(count)


class HuffmanEncoding(Encoding):
    """Codec 3: canonical Huffman codes read from the core block.

    Args:
        alphabet (list of int): the symbols
        bit_lengths (list of int): code length of each symbol
    """

    codec_id = ENCODING_HUFFMAN

    def __init__(self, alphabet, bit_lengths):
        if len(alphabet) != len(bit_lengths):
            raise ValueError(
                'Huffman alphabet and code lengths differ in size'
            )
        if not alphabet:
            raise ValueError('Huffman encoding has an empty alphabet')
        self.constant = alphabet[0] if len(alphabet) == 1 else None
        self.codes = {}
        code = 0
        previous_length = None
        for length, symbol in sorted(zip(bit_lengths, alphabet)):
            if previous_length is not None:
                code = (code + 1) << (length - previous_length)
            self.codes[(length, code)] = symbol
            previous_length = length
        self.max_length = max(bit_lengths)

    def read_int(self, context):
        if self.constant is not None:
            return self.constant
        code = 0
        length = 0
        while length < self.max_length:
            code = (code << 1) | context.core.read_bit()
            length += 1
            symbol = self.codes.get((length, code))
            if symbol is not None:
                return symbol
        raise ValueError('Invalid Huffman code in CRAM core block')


class ByteArrayLengthEncoding(Encoding):
    """Codec 4: a byte array as a length (one encoding) followed by its bytes (another)."""

    codec_id = ENCODING_BYTE_ARRAY_LEN

    def __init__(self, length_encoding, value_encoding):
        self.length_encoding = length_encoding
        self.value_encoding = value_encoding

    def read_array(self, context):
        return self.value_encoding.read_bytes(
            context, self.length_encoding.read_int(context)
        )


class ByteArrayStopEncoding(Encoding):
    """Codec 5: a byte array read from an external block up to a stop byte."""

    codec_id = ENCODING_BYTE_ARRAY_STOP

    def __init__(self, stop_byte, content_id):
        self.stop_byte = stop_byte
        self.content_id = content_id

    def read_array(self, context):
        return context.external(self.content_id).read_until(self.stop_byte)


class BetaEncoding(Encoding):
    """Codec 6: a fixed number of bits minus an offset."""

    codec_id = ENCODING_BETA

    def __init__(self, offset, bit_count):
        self.offset = offset
        self.bit_count = bit_count

    def read_int(self, context):
        return context.core.read_bits(self.bit_count) - self.offset


class SubexponentialEncoding(Encoding):
    """Codec 7: subexponential code of order ``k``, minus an offset."""

    codec_id = ENCODING_SUBEXP

    def __init__(self, offset, k):
        self.offset = offset
        self.k = k

    def read_int(self, context):
        prefix = 0
        while context.core.read_bit():
            prefix += 1
        if prefix == 0:
            value = context.core.read_bits(self.k)
        else:
            bits = prefix + self.k - 1
            value = (1 << bits) + context.core.read_bits(bits)
        return value - self.offset


class GammaEncoding(Encoding):
    """Codec 9: Elias gamma code, minus an offset."""

    codec_id = ENCODING_GAMMA

    def __init__(self, offset):
        self.offset = offset

    def read_int(self, context):
        zero_count = 0
        while not context.core.read_bit():
            zero_count += 1
        value = (1 << zero_count) | context.core.read_bits(zero_count)
        return value - self.offset


def _read_itf8_array(data, position):
    count, position = read_itf8(data, position)
    values = []
    for _ in range(count):
        value, position = read_itf8(data, position)
        values.append(value)
    return values, position


def parse_encoding(data, position):
    """Parse one encoding description (codec ID, parameter size, parameters).

    Args:
        data (bytes | bytearray): compression header data
        position (int): offset of the codec ID

    Returns:
        tuple: ``(encoding, next_position)``

    Raises:
        ValueError: for an unknown or unsupported codec
    """
    codec_id, position = read_itf8(data, position)
    parameter_length, position = read_itf8(data, position)
    parameters_end = position + parameter_length
    if codec_id == ENCODING_NULL:
        encoding = NullEncoding()
    elif codec_id == ENCODING_EXTERNAL:
        encoding = ExternalEncoding(read_itf8(data, position)[0])
    elif codec_id == ENCODING_HUFFMAN:
        alphabet, cursor = _read_itf8_array(data, position)
        bit_lengths, _ = _read_itf8_array(data, cursor)
        encoding = HuffmanEncoding(alphabet, bit_lengths)
    elif codec_id == ENCODING_BYTE_ARRAY_LEN:
        length_encoding, cursor = parse_encoding(data, position)
        value_encoding, _ = parse_encoding(data, cursor)
        encoding = ByteArrayLengthEncoding(length_encoding, value_encoding)
    elif codec_id == ENCODING_BYTE_ARRAY_STOP:
        stop_byte = bytearray(data[position : position + 1])[0]
        encoding = ByteArrayStopEncoding(
            stop_byte, read_itf8(data, position + 1)[0]
        )
    elif codec_id == ENCODING_BETA:
        offset, cursor = read_itf8(data, position)
        encoding = BetaEncoding(offset, read_itf8(data, cursor)[0])
    elif codec_id == ENCODING_SUBEXP:
        offset, cursor = read_itf8(data, position)
        encoding = SubexponentialEncoding(offset, read_itf8(data, cursor)[0])
    elif codec_id == ENCODING_GAMMA:
        encoding = GammaEncoding(read_itf8(data, position)[0])
    elif codec_id in (ENCODING_GOLOMB, ENCODING_GOLOMB_RICE):
        raise ValueError(
            'The deprecated CRAM Golomb encodings are not supported'
        )
    else:
        raise ValueError(
            'Unknown CRAM encoding (codec ID {})'.format(codec_id)
        )
    return encoding, parameters_end


class CompressionHeader(object):
    """The compression header of a CRAM container.

    Attributes:
        read_names_included (bool): ``RN``: read names are stored
        ap_delta (bool): ``AP``: alignment positions are delta-encoded
        reference_required (bool): ``RR``: bases are stored against a reference
        qualities_in_sequence_order (bool): ``QO``: qualities follow the stored sequence
        substitution_matrix (list): for each reference base (A, C, G, T, N), the
            read base for each substitution code 0 to 3
        tag_dictionary (list of list): tag lists, each a list of 3-byte ``bytes``
            (two-character name plus BAM type)
        data_series (dict): two-character series name to :py:class:`Encoding`
        tag_encodings (dict): 3-byte tag key to :py:class:`Encoding`
    """

    _BASES = 'ACGTN'

    def __init__(self, data):
        data = bytearray(data)
        self.read_names_included = True
        self.ap_delta = True
        self.reference_required = True
        self.qualities_in_sequence_order = True
        self.substitution_matrix = None
        self.tag_dictionary = []
        position = self._parse_preservation_map(data, 0)
        position = self._parse_data_series(data, position)
        self._parse_tag_encodings(data, position)
        if self.substitution_matrix is None:
            raise ValueError(
                'CRAM compression header has no substitution matrix'
            )

    def _parse_preservation_map(self, data, position):
        _, position = read_itf8(data, position)
        count, position = read_itf8(data, position)
        for _ in range(count):
            key = bytes(data[position : position + 2])
            position += 2
            if key in (b'RN', b'AP', b'RR', b'QO'):
                value = bool(data[position])
                position += 1
                if key == b'RN':
                    self.read_names_included = value
                elif key == b'AP':
                    self.ap_delta = value
                elif key == b'RR':
                    self.reference_required = value
                else:
                    self.qualities_in_sequence_order = value
            elif key == b'SM':
                self.substitution_matrix = self._decode_substitution_matrix(
                    data[position : position + 5]
                )
                position += 5
            elif key == b'TD':
                length, position = read_itf8(data, position)
                self.tag_dictionary = self._decode_tag_dictionary(
                    bytes(data[position : position + length])
                )
                position += length
            else:
                raise ValueError(
                    'Unknown CRAM preservation map key {!r}'.format(key)
                )
        return position

    def _decode_substitution_matrix(self, packed):
        matrix = []
        for reference_index, reference_base in enumerate(self._BASES):
            row = [None] * 4
            alternatives = [
                base for base in self._BASES if base != reference_base
            ]
            byte = packed[reference_index]
            for alternative_index, alternative in enumerate(alternatives):
                code = (byte >> (6 - 2 * alternative_index)) & 3
                row[code] = alternative
            matrix.append(row)
        return matrix

    @staticmethod
    def _decode_tag_dictionary(raw):
        entries = raw.split(b'\x00')
        if entries and entries[-1] == b'':
            entries.pop()
        return [
            [entry[index : index + 3] for index in range(0, len(entry), 3)]
            for entry in entries
        ]

    def _parse_data_series(self, data, position):
        _, position = read_itf8(data, position)
        count, position = read_itf8(data, position)
        self.data_series = {}
        for _ in range(count):
            key = bytes(data[position : position + 2]).decode('ascii')
            encoding, position = parse_encoding(data, position + 2)
            self.data_series[key] = encoding
        return position

    def _parse_tag_encodings(self, data, position):
        _, position = read_itf8(data, position)
        count, position = read_itf8(data, position)
        self.tag_encodings = {}
        for _ in range(count):
            key_value, position = read_itf8(data, position)
            key = bytes(
                bytearray(
                    [
                        (key_value >> 16) & 0xFF,
                        (key_value >> 8) & 0xFF,
                        key_value & 0xFF,
                    ]
                )
            )
            encoding, position = parse_encoding(data, position)
            self.tag_encodings[key] = encoding
        return position

    def substitute(self, reference_base, code):
        """Return the read base for a substitution code against a reference base."""
        index = self._BASES.find(reference_base.upper())
        return self.substitution_matrix[4 if index < 0 else index][code]
