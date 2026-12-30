# -*- coding: utf-8 -*-
"""Decompression of xz (LZMA2) data, with a pure Python fallback.

CRAM files may compress blocks with method 3 ("lzma"), which stores data in
the `xz`_ container format using the LZMA2 filter. Python 3 (CPython and PyPy)
ships the :py:mod:`lzma` module for this, but Python 2.7 does not. This module
uses :py:mod:`lzma` whenever it is importable and otherwise falls back to a
decoder written in pure Python, so that every supported interpreter can read
such blocks.

The fallback implements only what is needed to read xz streams produced by
htslib and by :py:mod:`lzma`: the xz container (stream header, blocks, index
and footer, with CRC32, CRC64 or SHA-256 integrity checks) and the LZMA2
filter. Other filters (for example BCJ or delta) raise :py:exc:`ValueError`.
It is considerably slower than the C implementation.

Example:
    >>> data = b'bamnostic ' * 100
    >>> try:
    ...     import lzma
    ...     compressed = lzma.compress(data)
    ... except ImportError:
    ...     compressed = None
    >>> compressed is None or decompress(compressed) == data
    True

.. _xz: https://tukaani.org/xz/xz-file-format.txt

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

import hashlib
import struct
import zlib

try:
    import lzma as _lzma
except ImportError:
    _lzma = None

_XZ_HEADER_MAGIC = b'\xfd7zXZ\x00'
_XZ_FOOTER_MAGIC = b'YZ'
_LZMA2_FILTER_ID = 0x21

_CHECK_NONE = 0x00
_CHECK_CRC32 = 0x01
_CHECK_CRC64 = 0x04
_CHECK_SHA256 = 0x0A
_CHECK_SIZES = {
    0x00: 0,
    0x01: 4,
    0x02: 4,
    0x03: 4,
    0x04: 8,
    0x05: 8,
    0x06: 8,
    0x07: 16,
    0x08: 16,
    0x09: 16,
    0x0A: 32,
    0x0B: 32,
    0x0C: 32,
    0x0D: 64,
    0x0E: 64,
    0x0F: 64,
}

_CRC64_POLYNOMIAL = 0xC96C5795D7870F42
_CRC64_TABLE = []
for _index in range(256):
    _value = _index
    for _ in range(8):
        _value = (
            (_value >> 1) ^ _CRC64_POLYNOMIAL if _value & 1 else _value >> 1
        )
    _CRC64_TABLE.append(_value)
del _index, _value


def have_native_lzma():
    """Report whether the C-backed :py:mod:`lzma` module is available.

    Returns:
        bool: True on Python 3 and PyPy 3, False on Python 2.7
    """
    return _lzma is not None


def decompress(data):
    """Decompress xz data, using :py:mod:`lzma` when it is available.

    Args:
        data (bytes): one or more concatenated xz streams

    Returns:
        bytes: the decompressed data

    Raises:
        ValueError: if the data is not a valid xz stream
    """
    if _lzma is not None:
        try:
            return _lzma.decompress(data, format=_lzma.FORMAT_XZ)
        except _lzma.LZMAError as error:
            raise ValueError('Invalid xz data: {}'.format(error))
    return decompress_xz(data)


def crc64(data, crc=0):
    """Compute the CRC64 (ECMA-182) checksum used by the xz format.

    Args:
        data (bytes): data to checksum
        crc (int): running checksum from a previous call (default: 0)

    Returns:
        int: the 64-bit checksum

    Example:
        >>> crc64(b'123456789') == 0x995DC9BBDF1939FA
        True
    """
    crc ^= 0xFFFFFFFFFFFFFFFF
    for byte in bytearray(data):
        crc = _CRC64_TABLE[(crc ^ byte) & 0xFF] ^ (crc >> 8)
    return crc ^ 0xFFFFFFFFFFFFFFFF


def decompress_xz(data):
    """Decompress xz data in pure Python.

    Args:
        data (bytes): one or more concatenated xz streams, optionally followed by
            stream padding (null bytes in multiples of four)

    Returns:
        bytes: the decompressed data

    Raises:
        ValueError: if the data is not a valid xz stream or uses an unsupported filter
    """
    buffer = bytearray(data)
    output = bytearray()
    position = 0
    while position < len(buffer):
        if buffer[position : position + 4] == b'\x00\x00\x00\x00':
            position += 4
            continue
        position = _read_stream(buffer, position, output)
    return bytes(output)


def _read_vli(buffer, position):
    """Read an xz variable-length integer.

    Returns:
        tuple: ``(value, next_position)``
    """
    value = 0
    for shift in range(0, 63, 7):
        if position >= len(buffer):
            raise ValueError('Truncated xz variable-length integer')
        byte = buffer[position]
        position += 1
        value |= (byte & 0x7F) << shift
        if not byte & 0x80:
            return value, position
    raise ValueError('xz variable-length integer is too long')


def _read_stream(buffer, position, output):
    """Decode one xz stream starting at `position`, appending to `output`.

    Returns:
        int: the position just after the stream footer
    """
    if bytes(buffer[position : position + 6]) != _XZ_HEADER_MAGIC:
        raise ValueError('Not an xz stream (bad header magic)')
    stream_flags = buffer[position + 6 : position + 8]
    stored_crc = struct.unpack(
        '<I', bytes(buffer[position + 8 : position + 12])
    )[0]
    if zlib.crc32(bytes(stream_flags)) & 0xFFFFFFFF != stored_crc:
        raise ValueError('xz stream header CRC32 mismatch')
    if stream_flags[0] != 0 or stream_flags[1] & 0xF0:
        raise ValueError('Unsupported xz stream flags')
    check_type = stream_flags[1] & 0x0F
    position += 12

    block_records = []
    while True:
        if position >= len(buffer):
            raise ValueError('Truncated xz stream')
        if buffer[position] == 0x00:
            break
        uncompressed_start = len(output)
        position, unpadded_size = _read_block(
            buffer, position, output, check_type
        )
        block_records.append((unpadded_size, len(output) - uncompressed_start))

    position = _read_index(buffer, position, block_records)
    footer = buffer[position : position + 12]
    if len(footer) < 12 or bytes(footer[10:12]) != _XZ_FOOTER_MAGIC:
        raise ValueError('Invalid xz stream footer')
    if bytes(footer[8:10]) != bytes(stream_flags):
        raise ValueError('xz stream header and footer flags differ')
    return position + 12


def _read_block(buffer, position, output, check_type):
    """Decode one xz block.

    Returns:
        tuple: ``(position, unpadded_size)``: the position after the block's check
        field, and the block size without padding as recorded in the xz index
    """
    header_size = (buffer[position] + 1) * 4
    header = buffer[position : position + header_size]
    if len(header) < header_size:
        raise ValueError('Truncated xz block header')
    stored_crc = struct.unpack('<I', bytes(header[-4:]))[0]
    if zlib.crc32(bytes(header[:-4])) & 0xFFFFFFFF != stored_crc:
        raise ValueError('xz block header CRC32 mismatch')
    block_flags = header[1]
    filter_count = (block_flags & 0x03) + 1
    cursor = 2
    compressed_size = uncompressed_size = None
    if block_flags & 0x40:
        compressed_size, cursor = _read_vli(header, cursor)
    if block_flags & 0x80:
        uncompressed_size, cursor = _read_vli(header, cursor)
    filters = []
    for _ in range(filter_count):
        filter_id, cursor = _read_vli(header, cursor)
        properties_size, cursor = _read_vli(header, cursor)
        filters.append((filter_id, header[cursor : cursor + properties_size]))
        cursor += properties_size
    if len(filters) != 1 or filters[0][0] != _LZMA2_FILTER_ID:
        raise ValueError('Only the LZMA2 filter is supported in xz blocks')

    data_start = position + header_size
    block_output = bytearray()
    data_end = _decode_lzma2(buffer, data_start, block_output)
    if (
        compressed_size is not None
        and data_end - data_start != compressed_size
    ):
        raise ValueError('xz block compressed size mismatch')
    if (
        uncompressed_size is not None
        and len(block_output) != uncompressed_size
    ):
        raise ValueError('xz block uncompressed size mismatch')

    check_size = _CHECK_SIZES[check_type]
    unpadded_size = data_end - position + check_size
    while (data_end - position) % 4:
        if buffer[data_end] != 0:
            raise ValueError('Non-zero xz block padding')
        data_end += 1
    check_value = bytes(buffer[data_end : data_end + check_size])
    _verify_check(check_type, bytes(block_output), check_value)
    output.extend(block_output)
    return data_end + check_size, unpadded_size


def _verify_check(check_type, data, stored):
    """Verify a block's integrity check, if it is one this module knows."""
    if check_type == _CHECK_CRC32:
        valid = struct.pack('<I', zlib.crc32(data) & 0xFFFFFFFF) == stored
    elif check_type == _CHECK_CRC64:
        valid = struct.pack('<Q', crc64(data)) == stored
    elif check_type == _CHECK_SHA256:
        valid = hashlib.sha256(data).digest() == stored
    else:
        valid = True
    if not valid:
        raise ValueError('xz block integrity check failed')


def _read_index(buffer, position, block_records):
    """Validate the xz index against the decoded blocks. Returns the footer position."""
    index_start = position
    position += 1
    record_count, position = _read_vli(buffer, position)
    if record_count != len(block_records):
        raise ValueError('xz index record count mismatch')
    for unpadded_expected, uncompressed_expected in block_records:
        unpadded_size, position = _read_vli(buffer, position)
        uncompressed_size, position = _read_vli(buffer, position)
        if (unpadded_size, uncompressed_size) != (
            unpadded_expected,
            uncompressed_expected,
        ):
            raise ValueError('xz index does not match the blocks')
    while (position - index_start) % 4:
        position += 1
    stored_crc = struct.unpack('<I', bytes(buffer[position : position + 4]))[0]
    if (
        zlib.crc32(bytes(buffer[index_start:position])) & 0xFFFFFFFF
        != stored_crc
    ):
        raise ValueError('xz index CRC32 mismatch')
    return position + 4


def _decode_lzma2(buffer, position, output):
    """Decode LZMA2 chunks starting at `position` into `output`.

    Returns:
        int: the position just after the end-of-data control byte
    """
    decoder = None
    dictionary_start = 0
    while True:
        if position >= len(buffer):
            raise ValueError('Truncated LZMA2 data')
        control = buffer[position]
        position += 1
        if control == 0x00:
            return position
        if control in (0x01, 0x02):
            chunk_size = ((buffer[position] << 8) | buffer[position + 1]) + 1
            position += 2
            if control == 0x01:
                dictionary_start = len(output)
            elif decoder is None and dictionary_start == len(output) == 0:
                raise ValueError(
                    'LZMA2 data must start with a dictionary reset'
                )
            output.extend(buffer[position : position + chunk_size])
            position += chunk_size
            if decoder is not None:
                decoder.needs_state_reset = True
            continue
        if control < 0x80:
            raise ValueError(
                'Invalid LZMA2 control byte 0x{:02x}'.format(control)
            )
        uncompressed_size = (
            ((control & 0x1F) << 16)
            | (buffer[position] << 8)
            | buffer[position + 1]
        ) + 1
        compressed_size = (
            (buffer[position + 2] << 8) | buffer[position + 3]
        ) + 1
        position += 4
        reset = (control >> 5) & 0x03
        if reset == 3:
            dictionary_start = len(output)
        if reset >= 2:
            properties = buffer[position]
            position += 1
            if decoder is None:
                decoder = _LzmaDecoder()
            decoder.set_properties(properties)
        if decoder is None:
            raise ValueError('LZMA2 chunk without properties')
        if reset >= 1 or decoder.needs_state_reset:
            decoder.reset_state()
        chunk = buffer[position : position + compressed_size]
        if len(chunk) != compressed_size:
            raise ValueError('Truncated LZMA2 chunk')
        decoder.decode_chunk(
            chunk, output, uncompressed_size, dictionary_start
        )
        position += compressed_size


class _RangeDecoder(object):
    """The binary range decoder used by LZMA."""

    __slots__ = ['data', 'position', 'range', 'code']

    def __init__(self, data):
        if len(data) < 5 or data[0] != 0:
            raise ValueError('Corrupt LZMA range coder header')
        self.data = data
        self.position = 5
        self.range = 0xFFFFFFFF
        self.code = (
            (data[1] << 24) | (data[2] << 16) | (data[3] << 8) | data[4]
        )

    def _next_byte(self):
        if self.position >= len(self.data):
            raise ValueError('Truncated LZMA chunk')
        byte = self.data[self.position]
        self.position += 1
        return byte

    def decode_bit(self, probabilities, index):
        probability = probabilities[index]
        bound = (self.range >> 11) * probability
        if self.code < bound:
            self.range = bound
            probabilities[index] = probability + ((2048 - probability) >> 5)
            bit = 0
        else:
            self.range -= bound
            self.code -= bound
            probabilities[index] = probability - (probability >> 5)
            bit = 1
        if self.range < 0x1000000:
            self.range = (self.range << 8) & 0xFFFFFFFF
            self.code = ((self.code << 8) | self._next_byte()) & 0xFFFFFFFF
        return bit

    def decode_direct_bits(self, bit_count):
        result = 0
        for _ in range(bit_count):
            self.range >>= 1
            if self.code >= self.range:
                self.code -= self.range
                result = (result << 1) | 1
            else:
                result <<= 1
            if self.range < 0x1000000:
                self.range = (self.range << 8) & 0xFFFFFFFF
                self.code = ((self.code << 8) | self._next_byte()) & 0xFFFFFFFF
        return result

    def decode_tree(self, probabilities, offset, bit_count):
        symbol = 1
        for _ in range(bit_count):
            symbol = (symbol << 1) | self.decode_bit(
                probabilities, offset + symbol
            )
        return symbol - (1 << bit_count)

    def decode_reverse_tree(self, probabilities, offset, bit_count):
        symbol = 1
        result = 0
        for bit_index in range(bit_count):
            bit = self.decode_bit(probabilities, offset + symbol)
            symbol = (symbol << 1) | bit
            result |= bit << bit_index
        return result


class _LengthDecoder(object):
    """Decodes match lengths (both new matches and repeated matches)."""

    __slots__ = ['choice', 'low', 'middle', 'high']

    def __init__(self):
        self.choice = [1024, 1024]
        self.low = [1024] * (16 << 3)
        self.middle = [1024] * (16 << 3)
        self.high = [1024] * 256

    def decode(self, range_decoder, position_state):
        if range_decoder.decode_bit(self.choice, 0) == 0:
            return range_decoder.decode_tree(self.low, position_state << 3, 3)
        if range_decoder.decode_bit(self.choice, 1) == 0:
            return 8 + range_decoder.decode_tree(
                self.middle, position_state << 3, 3
            )
        return 16 + range_decoder.decode_tree(self.high, 0, 8)


class _LzmaDecoder(object):
    """LZMA decoder state shared across the chunks of one LZMA2 stream."""

    def __init__(self):
        self.literal_context_bits = 3
        self.literal_position_bits = 0
        self.position_bits = 2
        self.needs_state_reset = True

    def set_properties(self, properties):
        if properties >= 9 * 5 * 5:
            raise ValueError('Invalid LZMA properties byte')
        self.literal_context_bits = properties % 9
        properties //= 9
        self.literal_position_bits = properties % 5
        self.position_bits = properties // 5
        if self.literal_context_bits + self.literal_position_bits > 4:
            raise ValueError('Invalid LZMA2 literal properties')

    def reset_state(self):
        self.state = 0
        self.repeats = [0, 0, 0, 0]
        self.is_match = [1024] * (12 << 4)
        self.is_repeat = [1024] * 12
        self.is_repeat_g0 = [1024] * 12
        self.is_repeat_g1 = [1024] * 12
        self.is_repeat_g2 = [1024] * 12
        self.is_repeat0_long = [1024] * (12 << 4)
        self.position_slot = [1024] * (4 << 6)
        self.position_decoders = [1024] * 115
        self.align = [1024] * 16
        self.length_decoder = _LengthDecoder()
        self.repeat_length_decoder = _LengthDecoder()
        self.literals = [1024] * (
            0x300 << (self.literal_context_bits + self.literal_position_bits)
        )
        self.needs_state_reset = False

    def _decode_distance(self, range_decoder, length):
        length_state = min(length, 3)
        slot = range_decoder.decode_tree(
            self.position_slot, length_state << 6, 6
        )
        if slot < 4:
            return slot
        direct_bits = (slot >> 1) - 1
        distance = (2 | (slot & 1)) << direct_bits
        if slot < 14:
            return distance + range_decoder.decode_reverse_tree(
                self.position_decoders, distance - slot, direct_bits
            )
        distance += range_decoder.decode_direct_bits(direct_bits - 4) << 4
        return distance + range_decoder.decode_reverse_tree(self.align, 0, 4)

    def decode_chunk(self, chunk, output, uncompressed_size, dictionary_start):
        """Decode one compressed LZMA2 chunk, appending exactly `uncompressed_size` bytes."""
        range_decoder = _RangeDecoder(chunk)
        position_mask = (1 << self.position_bits) - 1
        literal_position_mask = (1 << self.literal_position_bits) - 1
        context_bits = self.literal_context_bits
        state = self.state
        rep0, rep1, rep2, rep3 = self.repeats
        target = len(output) + uncompressed_size

        while len(output) < target:
            dictionary_position = len(output) - dictionary_start
            position_state = dictionary_position & position_mask
            if (
                range_decoder.decode_bit(
                    self.is_match, (state << 4) + position_state
                )
                == 0
            ):
                previous = output[-1] if dictionary_position > 0 else 0
                literal_state = (
                    (dictionary_position & literal_position_mask)
                    << context_bits
                ) + (previous >> (8 - context_bits))
                offset = 0x300 * literal_state
                symbol = 1
                if state >= 7:
                    match_byte = output[-rep0 - 1]
                    while symbol < 0x100:
                        match_bit = (match_byte >> 7) & 1
                        match_byte <<= 1
                        bit = range_decoder.decode_bit(
                            self.literals,
                            offset + ((1 + match_bit) << 8) + symbol,
                        )
                        symbol = (symbol << 1) | bit
                        if match_bit != bit:
                            break
                while symbol < 0x100:
                    symbol = (symbol << 1) | range_decoder.decode_bit(
                        self.literals, offset + symbol
                    )
                output.append(symbol - 0x100)
                state = (
                    0
                    if state < 4
                    else (state - 3 if state < 10 else state - 6)
                )
                continue

            if range_decoder.decode_bit(self.is_repeat, state):
                if dictionary_position == 0:
                    raise ValueError('LZMA repeated match before any data')
                if range_decoder.decode_bit(self.is_repeat_g0, state) == 0:
                    if (
                        range_decoder.decode_bit(
                            self.is_repeat0_long, (state << 4) + position_state
                        )
                        == 0
                    ):
                        state = 9 if state < 7 else 11
                        output.append(output[-rep0 - 1])
                        continue
                else:
                    if range_decoder.decode_bit(self.is_repeat_g1, state) == 0:
                        distance = rep1
                    else:
                        if (
                            range_decoder.decode_bit(self.is_repeat_g2, state)
                            == 0
                        ):
                            distance = rep2
                        else:
                            distance = rep3
                            rep3 = rep2
                        rep2 = rep1
                    rep1 = rep0
                    rep0 = distance
                length = self.repeat_length_decoder.decode(
                    range_decoder, position_state
                )
                state = 8 if state < 7 else 11
            else:
                rep3, rep2, rep1 = rep2, rep1, rep0
                length = self.length_decoder.decode(
                    range_decoder, position_state
                )
                state = 7 if state < 7 else 10
                rep0 = self._decode_distance(range_decoder, length)
                if rep0 == 0xFFFFFFFF:
                    raise ValueError(
                        'Unexpected LZMA end marker inside an LZMA2 chunk'
                    )
                if rep0 >= dictionary_position:
                    raise ValueError(
                        'LZMA match distance exceeds the dictionary'
                    )

            length += 2
            if len(output) + length > target:
                raise ValueError('LZMA match runs past the end of the chunk')
            source = len(output) - rep0 - 1
            if rep0 + 1 >= length:
                output.extend(output[source : source + length])
            else:
                for index in range(length):
                    output.append(output[source + index])

        self.state = state
        self.repeats = [rep0, rep1, rep2, rep3]
