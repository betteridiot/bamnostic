# -*- coding: utf-8 -*-
"""The CRAM 3.1 read name tokenizer (``tok3``).

CRAM block compression method 8 stores read names by splitting each name
into tokens (strings, single characters, numbers with or without leading
zeros) and describing every token relative to the same token of an earlier
name: an exact match, a small numeric increase, or a new value. Each token
position and type gets its own byte stream, compressed with rANS Nx16 or the
adaptive arithmetic coder. The format is described in the "Name tokenisation
codec" section of the `CRAM codecs`_ specification.

Where the specification leaves details open, this module follows the
reference implementation in `htscodecs`_: a token position whose type stream
is exhausted ends the name, and decoding stops when the name-type stream of
position 0 is exhausted.

Example:
    Decoding a method 8 block from a CRAM 3.1 file gives NUL-terminated names:

    .. code-block:: python

        from bamnostic import tokenizer
        names = tokenizer.tok3_decode_names(compressed_block_payload)

.. _CRAM codecs: https://samtools.github.io/hts-specs/CRAMcodecs.pdf
.. _htscodecs: https://github.com/samtools/htscodecs

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import

import struct

from bamnostic import arith, rans

TOKEN_TYPE = 0
TOKEN_STRING = 1
TOKEN_CHAR = 2
TOKEN_DIGITS0 = 3
TOKEN_DZLEN = 4
TOKEN_DUP = 5
TOKEN_DIFF = 6
TOKEN_DIGITS = 7
TOKEN_DELTA = 8
TOKEN_DELTA0 = 9
TOKEN_MATCH = 10
TOKEN_NOP = 11
TOKEN_END = 12

_NEW_POSITION_FLAG = 0x80
_DUPLICATE_FLAG = 0x40
_MAX_TOKENS = 128


class _TokenStream(object):
    """One decoded token byte stream with a read cursor."""

    __slots__ = ['data', 'position']

    def __init__(self, data):
        self.data = bytearray(data)
        self.position = 0

    def exhausted(self):
        return self.position >= len(self.data)

    def read_byte(self):
        if self.position >= len(self.data):
            raise ValueError('Name tokenizer stream is exhausted')
        byte = self.data[self.position]
        self.position += 1
        return byte

    def read_uint32(self):
        if self.position + 4 > len(self.data):
            raise ValueError('Name tokenizer stream is exhausted')
        value = struct.unpack(
            '<I', bytes(self.data[self.position : self.position + 4])
        )[0]
        self.position += 4
        return value

    def read_string(self):
        end = self.data.find(b'\x00', self.position)
        if end == -1:
            end = len(self.data)
        value = bytes(self.data[self.position : end])
        self.position = end + 1
        return value


def _decode_sub_stream(data, position, use_arith):
    """Decode one length-prefixed, entropy-coded token stream.

    Returns:
        tuple: ``(decoded_bytes, next_position)``
    """
    reader = rans._ByteReader(data, position)
    compressed_length = rans._read_uint7(reader)
    payload = rans._ByteReader(rans._read_bytes(reader, compressed_length))
    if use_arith:
        decoded = arith._decode_stream(payload)
    else:
        decoded = rans._decode_nx16(payload)
    return decoded, reader.position


def _read_token_streams(data, read_count, use_arith):
    """Deserialise and decompress every token byte stream.

    Returns:
        dict: ``(position << 4) | type`` to :py:class:`_TokenStream`
    """
    streams = {}
    position = 9
    token_position = -1
    while position < len(data):
        token_byte = data[position]
        position += 1
        token_type = token_byte & 0x0F
        if token_byte & _NEW_POSITION_FLAG:
            token_position += 1
            if token_position >= _MAX_TOKENS:
                raise ValueError(
                    'Name tokenizer data has more than {} token positions'.format(
                        _MAX_TOKENS
                    )
                )
            if token_type != TOKEN_TYPE:
                implicit_types = bytearray([token_type]) + bytearray(
                    [TOKEN_MATCH]
                ) * max(read_count - 1, 0)
                streams[token_position << 4] = _TokenStream(implicit_types)
        if token_position < 0:
            raise ValueError(
                'Name tokenizer stream does not start a token position'
            )
        key = (token_position << 4) | token_type
        if token_byte & _DUPLICATE_FLAG:
            if position + 2 > len(data):
                raise ValueError('Truncated name tokenizer duplicate entry')
            source_key = (data[position] << 4) | data[position + 1]
            position += 2
            if source_key >= key or source_key not in streams:
                raise ValueError(
                    'Name tokenizer duplicate refers to an unknown stream'
                )
            streams[key] = _TokenStream(streams[source_key].data)
            continue
        decoded, position = _decode_sub_stream(data, position, use_arith)
        streams[key] = _TokenStream(decoded)
    return streams


def _format_number(value, width=0):
    text = str(value)
    return '0' * (width - len(text)) + text if width > len(text) else text


# One branch per token type, mirroring htscodecs' decode_name so the two can be compared.
def _decode_name(name_index, streams, names, tokens):  # noqa: C901
    """Decode one name. Returns its bytes, or None when position 0 is exhausted."""
    position_zero = streams.get(TOKEN_TYPE)
    if position_zero is None or position_zero.exhausted():
        return None
    name_type = position_zero.read_byte()
    distance_stream = streams.get(name_type)
    if distance_stream is None:
        raise ValueError(
            'Name tokenizer has no stream for name type {}'.format(name_type)
        )
    distance = distance_stream.read_uint32()
    if distance > name_index:
        raise ValueError(
            'Name tokenizer refers to a name before the first one'
        )
    previous_index = name_index - distance
    if name_type == TOKEN_DUP:
        if previous_index == name_index:
            raise ValueError('Name tokenizer duplicate refers to itself')
        tokens.append(tokens[previous_index])
        return names[previous_index]

    previous_tokens = (
        tokens[previous_index] if previous_index < name_index else {}
    )
    current_tokens = {}
    pieces = []
    for token_position in range(1, _MAX_TOKENS):
        type_stream = streams.get(token_position << 4)
        if type_stream is None or type_stream.exhausted():
            break
        token = type_stream.read_byte()

        def value_stream(value_type):
            stream = streams.get((token_position << 4) | value_type)
            if stream is None:
                raise ValueError(
                    'Name tokenizer is missing stream {} at position {}'.format(
                        value_type, token_position
                    )
                )
            return stream

        def previous(expected_kinds):
            entry = previous_tokens.get(token_position)
            if entry is None or entry[0] not in expected_kinds:
                raise ValueError(
                    'Name tokenizer token {} has no usable previous token'.format(
                        token_position
                    )
                )
            return entry

        if token == TOKEN_CHAR:
            character = value_stream(TOKEN_CHAR).read_byte()
            entry = (TOKEN_CHAR, bytes(bytearray([character])))
        elif token == TOKEN_STRING:
            entry = (TOKEN_STRING, value_stream(TOKEN_STRING).read_string())
        elif token == TOKEN_DIGITS0:
            width = value_stream(TOKEN_DZLEN).read_byte()
            entry = (
                TOKEN_DIGITS0,
                value_stream(TOKEN_DIGITS0).read_uint32(),
                width,
            )
        elif token == TOKEN_DELTA0:
            _, base, width = previous((TOKEN_DIGITS0,))
            entry = (
                TOKEN_DIGITS0,
                base + value_stream(TOKEN_DELTA0).read_byte(),
                width,
            )
        elif token == TOKEN_DIGITS:
            entry = (TOKEN_DIGITS, value_stream(TOKEN_DIGITS).read_uint32())
        elif token == TOKEN_DELTA:
            _, base = previous((TOKEN_DIGITS,))
            entry = (
                TOKEN_DIGITS,
                base + value_stream(TOKEN_DELTA).read_byte(),
            )
        elif token == TOKEN_MATCH:
            entry = previous(
                (TOKEN_CHAR, TOKEN_STRING, TOKEN_DIGITS, TOKEN_DIGITS0)
            )
        elif token == TOKEN_NOP:
            entry = (TOKEN_NOP,)
        else:
            break
        current_tokens[token_position] = entry
        if entry[0] in (TOKEN_CHAR, TOKEN_STRING):
            pieces.append(entry[1])
        elif entry[0] == TOKEN_DIGITS:
            pieces.append(str(entry[1]).encode('ascii'))
        elif entry[0] == TOKEN_DIGITS0:
            pieces.append(_format_number(entry[1], entry[2]).encode('ascii'))
    tokens.append(current_tokens)
    return b''.join(pieces) + b'\x00'


def tok3_decode(data):
    """Decode a CRAM 3.1 name tokenizer block (compression method 8).

    Args:
        data (bytes): the compressed block payload

    Returns:
        bytes: every read name followed by a NUL byte, in order

    Raises:
        ValueError: if the data is malformed or truncated
    """
    buffer = bytearray(data)
    if len(buffer) < 9:
        raise ValueError('Name tokenizer data is too short')
    uncompressed_length, read_count = struct.unpack('<II', bytes(buffer[:8]))
    use_arith = buffer[8]
    streams = _read_token_streams(buffer, read_count, use_arith)
    names, tokens = [], []
    for name_index in range(read_count):
        name = _decode_name(name_index, streams, names, tokens)
        if name is None:
            break
        names.append(name)
    output = b''.join(names)
    if len(output) != uncompressed_length:
        raise ValueError(
            'Name tokenizer produced {} bytes, expected {}'.format(
                len(output), uncompressed_length
            )
        )
    return output


def tok3_decode_names(data):
    """Decode a name tokenizer block into a list of names.

    Args:
        data (bytes): the compressed block payload

    Returns:
        list of str: the read names, in order

    Raises:
        ValueError: if the data is malformed or truncated
    """
    return [
        name.decode('latin_1')
        for name in tok3_decode(data).split(b'\x00')[:-1]
    ]
