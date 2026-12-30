# -*- coding: utf-8 -*-
"""rANS entropy codecs used by CRAM block compression.

`rANS`_ (range variant of Asymmetric Numeral Systems) is the entropy coder
behind CRAM block compression methods 4 (``rANS 4x8``, CRAM 3.0) and 5
(``rANS Nx16``, CRAM 3.1). The formats are defined in the `CRAM codecs`_
specification; this module follows its pseudocode closely so that the two can
be read side by side.

Both codecs are implemented in pure Python. rANS 4x8 can also encode, which
lets :py:class:`bamnostic.cram.CramWriter` produce compressed blocks; rANS
Nx16 is decoded with all of its optional transforms (bit packing, run-length
encoding, striping and uncompressed "cat" blocks, with 4 or 32 states).

Example:
    Decoding an order-0 rANS 4x8 stream of the string ``'abracadabra'``:

    >>> stream = rans4x8_encode(b'abracadabra', order=0)
    >>> rans4x8_decode(stream)
    b'abracadabra'

.. _rANS: https://arxiv.org/abs/1311.2540
.. _CRAM codecs: https://samtools.github.io/hts-specs/CRAMcodecs.pdf

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

import struct

_TOTAL_FREQUENCY_BITS = 12
_TOTAL_FREQUENCY = 1 << _TOTAL_FREQUENCY_BITS
_FREQUENCY_MASK = _TOTAL_FREQUENCY - 1
_LOWER_BOUND = 1 << 23


class _ByteReader(object):
    """Sequential reader over a bytearray with bounds checking."""

    __slots__ = ['data', 'position']

    def __init__(self, data, position=0):
        self.data = data
        self.position = position

    def read_byte(self):
        if self.position >= len(self.data):
            raise ValueError('Truncated rANS stream')
        byte = self.data[self.position]
        self.position += 1
        return byte

    def read_itf8(self):
        first = self.read_byte()
        if first < 0x80:
            return first
        if first < 0xC0:
            return ((first & 0x7F) << 8) | self.read_byte()
        if first < 0xE0:
            return (
                ((first & 0x3F) << 16)
                | (self.read_byte() << 8)
                | self.read_byte()
            )
        if first < 0xF0:
            value = (first & 0x1F) << 24
            for shift in (16, 8, 0):
                value |= self.read_byte() << shift
            return value
        value = (first & 0x0F) << 28
        for shift in (20, 12, 4):
            value |= self.read_byte() << shift
        return value | (self.read_byte() & 0x0F)

    def read_uint32(self):
        if self.position + 4 > len(self.data):
            raise ValueError('Truncated rANS stream')
        value = struct.unpack(
            '<I', bytes(self.data[self.position : self.position + 4])
        )[0]
        self.position += 4
        return value


def _read_frequency_table(reader):
    """Read one order-0 style frequency table (rANS 4x8).

    Symbols are listed in ascending order with run-length encoding of
    consecutive symbols, each followed by its ITF8 frequency, and the table
    ends with a zero symbol.

    Returns:
        list: 256 frequencies, one per byte value
    """
    frequencies = [0] * 256
    symbol = reader.read_byte()
    last_symbol = symbol
    run_length = 0
    while True:
        frequencies[symbol] = reader.read_itf8()
        if run_length > 0:
            run_length -= 1
            symbol += 1
        else:
            symbol = reader.read_byte()
            if symbol == last_symbol + 1:
                run_length = reader.read_byte()
        last_symbol = symbol
        if symbol == 0:
            return frequencies


def _read_context_symbols(reader, read_entry):
    """Walk the run-length encoded symbol list shared by both table orders."""
    symbol = reader.read_byte()
    last_symbol = symbol
    run_length = 0
    while True:
        read_entry(symbol)
        if run_length > 0:
            run_length -= 1
            symbol += 1
        else:
            symbol = reader.read_byte()
            if symbol == last_symbol + 1:
                run_length = reader.read_byte()
        last_symbol = symbol
        if symbol == 0:
            return


def _build_decoding_table(frequencies):
    """Return ``(cumulative, lookup)`` for a frequency table summing to at most 4096."""
    cumulative = [0] * 256
    lookup = bytearray(_TOTAL_FREQUENCY)
    total = 0
    for symbol in range(256):
        frequency = frequencies[symbol]
        if not frequency:
            continue
        if total + frequency > _TOTAL_FREQUENCY:
            raise ValueError('rANS frequency table sums to more than 4096')
        cumulative[symbol] = total
        lookup[total : total + frequency] = bytearray([symbol]) * frequency
        total += frequency
    return cumulative, lookup


def _renormalize(state, reader):
    while state < _LOWER_BOUND:
        state = (state << 8) | reader.read_byte()
    return state


def rans4x8_decode(data):
    """Decode a CRAM rANS 4x8 stream (block compression method 4).

    Args:
        data (bytes): the compressed block, starting with the order byte and the
            compressed and uncompressed sizes

    Returns:
        bytes: the decoded data

    Raises:
        ValueError: if the stream is malformed or truncated
    """
    buffer = bytearray(data)
    if len(buffer) < 9:
        raise ValueError('rANS 4x8 stream is too short')
    order = buffer[0]
    compressed_size, uncompressed_size = struct.unpack(
        '<II', bytes(buffer[1:9])
    )
    if compressed_size + 9 > len(buffer):
        raise ValueError('rANS 4x8 stream is truncated')
    reader = _ByteReader(buffer, 9)
    if order == 0:
        return _decode_order0(reader, uncompressed_size)
    if order == 1:
        return _decode_order1(reader, uncompressed_size)
    raise ValueError('Unknown rANS 4x8 order {}'.format(order))


def _decode_order0(reader, output_size):
    frequencies = _read_frequency_table(reader)
    cumulative, lookup = _build_decoding_table(frequencies)
    states = [reader.read_uint32() for _ in range(4)]
    output = bytearray(output_size)
    for index in range(output_size):
        lane = index & 3
        state = states[lane]
        slot = state & _FREQUENCY_MASK
        symbol = lookup[slot]
        output[index] = symbol
        state = (
            frequencies[symbol] * (state >> _TOTAL_FREQUENCY_BITS)
            + slot
            - cumulative[symbol]
        )
        states[lane] = _renormalize(state, reader)
    return bytes(output)


def _decode_order1(reader, output_size):
    context_tables = {}

    def read_context(context):
        frequencies = _read_frequency_table(reader)
        cumulative, lookup = _build_decoding_table(frequencies)
        context_tables[context] = (frequencies, cumulative, lookup)

    _read_context_symbols(reader, read_context)
    states = [reader.read_uint32() for _ in range(4)]
    output = bytearray(output_size)
    quarter = output_size >> 2
    positions = [0, quarter, 2 * quarter, 3 * quarter]
    contexts = [0, 0, 0, 0]

    def decode_one(lane):
        try:
            frequencies, cumulative, lookup = context_tables[contexts[lane]]
        except KeyError:
            raise ValueError(
                'rANS order-1 context {} has no frequency table'.format(
                    contexts[lane]
                )
            )
        state = states[lane]
        slot = state & _FREQUENCY_MASK
        symbol = lookup[slot]
        output[positions[lane]] = symbol
        positions[lane] += 1
        contexts[lane] = symbol
        state = (
            frequencies[symbol] * (state >> _TOTAL_FREQUENCY_BITS)
            + slot
            - cumulative[symbol]
        )
        states[lane] = _renormalize(state, reader)

    for _ in range(quarter):
        for lane in range(4):
            decode_one(lane)
    while positions[3] < output_size:
        decode_one(3)
    return bytes(output)


def _normalize_frequencies(counts):
    """Scale symbol counts so they sum to 4095 with every present symbol >= 1."""
    total = sum(counts)
    if total == 0:
        return [0] * 256
    target = _TOTAL_FREQUENCY - 1
    frequencies = [0] * 256
    for symbol, count in enumerate(counts):
        if count:
            frequencies[symbol] = max(1, count * target // total)
    difference = target - sum(frequencies)
    largest = max(range(256), key=lambda symbol: frequencies[symbol])
    frequencies[largest] += difference
    if frequencies[largest] < 1:
        raise ValueError('Cannot normalize rANS frequencies')
    return frequencies


def _write_itf8(value, output):
    if value < 0x80:
        output.append(value)
    else:
        output.append(0x80 | (value >> 8))
        output.append(value & 0xFF)


def _write_symbol_list(symbols, output, write_entry):
    """Write ascending symbols with the run-length scheme, then the zero terminator."""
    index = 0
    previous = None
    while index < len(symbols):
        symbol = symbols[index]
        output.append(symbol)
        if previous is not None and symbol == previous + 1:
            run = 0
            while (
                index + run + 1 < len(symbols)
                and run < 255
                and symbols[index + run + 1] == symbols[index + run] + 1
            ):
                run += 1
            output.append(run)
            for offset in range(run + 1):
                write_entry(symbols[index + offset])
            previous = symbols[index + run]
            index += run + 1
            continue
        write_entry(symbol)
        previous = symbol
        index += 1
    output.append(0)


def rans4x8_encode(data, order=0):
    """Encode data as a CRAM rANS 4x8 stream (block compression method 4).

    Args:
        data (bytes): data to compress
        order (int): 0 or 1, the order of the frequency model (default: 0)

    Returns:
        bytes: the compressed stream, readable by :py:func:`rans4x8_decode` and htslib

    Raises:
        ValueError: if `order` is not 0 or 1
    """
    buffer = bytearray(data)
    if order == 0:
        body = _encode_order0(buffer)
    elif order == 1:
        body = _encode_order1(buffer)
    else:
        raise ValueError('rANS 4x8 order must be 0 or 1')
    return struct.pack('<BII', order, len(body), len(buffer)) + bytes(body)


def _encode_symbol(state, frequency, cumulative, output):
    limit = ((_LOWER_BOUND >> _TOTAL_FREQUENCY_BITS) << 8) * frequency
    while state >= limit:
        output.append(state & 0xFF)
        state >>= 8
    return (
        ((state // frequency) << _TOTAL_FREQUENCY_BITS)
        + (state % frequency)
        + cumulative
    )


def _cumulative_from(frequencies):
    cumulative, total = [0] * 256, 0
    for symbol in range(256):
        cumulative[symbol] = total
        total += frequencies[symbol]
    return cumulative


def _encode_order0(buffer):
    counts = [0] * 256
    for byte in buffer:
        counts[byte] += 1
    if not buffer:
        counts[0] = 1
    frequencies = _normalize_frequencies(counts)
    cumulative = _cumulative_from(frequencies)
    table = bytearray()
    symbols = [symbol for symbol in range(256) if frequencies[symbol]]
    _write_symbol_list(
        symbols, table, lambda symbol: _write_itf8(frequencies[symbol], table)
    )
    states = [_LOWER_BOUND] * 4
    reversed_bytes = bytearray()
    for index in range(len(buffer) - 1, -1, -1):
        lane = index & 3
        symbol = buffer[index]
        states[lane] = _encode_symbol(
            states[lane],
            frequencies[symbol],
            cumulative[symbol],
            reversed_bytes,
        )
    for lane in (3, 2, 1, 0):
        state = states[lane]
        for shift in (24, 16, 8, 0):
            reversed_bytes.append((state >> shift) & 0xFF)
    reversed_bytes.reverse()
    return table + reversed_bytes


def _encode_order1(buffer):
    size = len(buffer)
    quarter = size >> 2
    starts = [0, quarter, 2 * quarter, 3 * quarter]
    ends = [quarter, 2 * quarter, 3 * quarter, size]
    counts = {}
    for lane in range(4):
        context = 0
        for index in range(starts[lane], ends[lane]):
            counts.setdefault(context, [0] * 256)[buffer[index]] += 1
            context = buffer[index]
    if not counts:
        counts[0] = [1] + [0] * 255
    tables = {}
    for context, context_counts in counts.items():
        frequencies = _normalize_frequencies(context_counts)
        tables[context] = (frequencies, _cumulative_from(frequencies))
    table = bytearray()

    def write_context(context):
        frequencies = tables[context][0]
        symbols = [symbol for symbol in range(256) if frequencies[symbol]]
        _write_symbol_list(
            symbols,
            table,
            lambda symbol: _write_itf8(frequencies[symbol], table),
        )

    _write_symbol_list(sorted(tables), table, write_context)

    states = [_LOWER_BOUND] * 4
    reversed_bytes = bytearray()
    lane_indices = []
    for lane in range(4):
        lane_indices.append(list(range(starts[lane], ends[lane])))
    remainder = lane_indices[3][quarter:]
    for index in reversed(remainder):
        context = buffer[index - 1] if index > starts[3] else 0
        frequencies, cumulative = tables[context]
        states[3] = _encode_symbol(
            states[3],
            frequencies[buffer[index]],
            cumulative[buffer[index]],
            reversed_bytes,
        )
    for step in range(quarter - 1, -1, -1):
        for lane in (3, 2, 1, 0):
            index = starts[lane] + step
            context = buffer[index - 1] if step > 0 else 0
            frequencies, cumulative = tables[context]
            states[lane] = _encode_symbol(
                states[lane],
                frequencies[buffer[index]],
                cumulative[buffer[index]],
                reversed_bytes,
            )
    for lane in (3, 2, 1, 0):
        state = states[lane]
        for shift in (24, 16, 8, 0):
            reversed_bytes.append((state >> shift) & 0xFF)
    reversed_bytes.reverse()
    return table + reversed_bytes


_NX16_ORDER = 0x01
_NX16_N32 = 0x04
_NX16_STRIPE = 0x08
_NX16_NOSIZE = 0x10
_NX16_CAT = 0x20
_NX16_RLE = 0x40
_NX16_PACK = 0x80
_NX16_LOWER_BOUND = 1 << 15


def _read_uint7(reader):
    """Read a CRAM codecs ``uint7`` value: 7-bit groups, most significant first."""
    value = 0
    while True:
        byte = reader.read_byte()
        value = (value << 7) | (byte & 0x7F)
        if byte < 0x80:
            return value


def _read_bytes(reader, size):
    if reader.position + size > len(reader.data):
        raise ValueError('Truncated rANS Nx16 stream')
    chunk = reader.data[reader.position : reader.position + size]
    reader.position += size
    return chunk


def _read_alphabet(reader):
    """Read the run-length encoded list of symbols present in a frequency table."""
    symbols = []
    _read_context_symbols(reader, symbols.append)
    return symbols


def _normalize_nx16(frequencies, bits):
    """Scale frequencies up by a power of two so that they sum to ``2 ** bits``."""
    total = sum(frequencies)
    target = 1 << bits
    if total == 0 or total == target:
        return
    shift = 0
    while total < target:
        total <<= 1
        shift += 1
    if total != target:
        raise ValueError('rANS Nx16 frequencies do not sum to a power of two')
    for symbol in range(256):
        frequencies[symbol] <<= shift


def _nx16_tables(frequencies, bits):
    total = 1 << bits
    cumulative = [0] * 256
    lookup = bytearray(total)
    position = 0
    for symbol in range(256):
        frequency = frequencies[symbol]
        if not frequency:
            continue
        if position + frequency > total:
            raise ValueError(
                'rANS Nx16 frequency table overflows {} bits'.format(bits)
            )
        cumulative[symbol] = position
        lookup[position : position + frequency] = (
            bytearray([symbol]) * frequency
        )
        position += frequency
    return frequencies, cumulative, lookup


def _renormalize_nx16(state, reader):
    if state < _NX16_LOWER_BOUND:
        if reader.position + 2 > len(reader.data):
            raise ValueError('Truncated rANS Nx16 stream')
        data = reader.data
        state = (
            (state << 16)
            | data[reader.position]
            | (data[reader.position + 1] << 8)
        )
        reader.position += 2
    return state


def _nx16_order0(reader, length, state_count):
    frequencies = [0] * 256
    for symbol in _read_alphabet(reader):
        frequencies[symbol] = _read_uint7(reader)
    _normalize_nx16(frequencies, 12)
    frequencies, cumulative, lookup = _nx16_tables(frequencies, 12)
    states = [reader.read_uint32() for _ in range(state_count)]
    output = bytearray(length)
    for index in range(length):
        lane = index % state_count
        state = states[lane]
        slot = state & 0xFFF
        symbol = lookup[slot]
        output[index] = symbol
        state = frequencies[symbol] * (state >> 12) + slot - cumulative[symbol]
        states[lane] = _renormalize_nx16(state, reader)
    return output


def _nx16_order1(reader, length, state_count):
    flags = reader.read_byte()
    bits = flags >> 4
    if flags & 1:
        uncompressed_size = _read_uint7(reader)
        compressed_size = _read_uint7(reader)
        packed_table = _read_bytes(reader, compressed_size)
        source = _ByteReader(
            _nx16_order0(_ByteReader(packed_table), uncompressed_size, 4)
        )
    else:
        source = reader
    alphabet = _read_alphabet(source)
    tables = {}
    for context in alphabet:
        frequencies = [0] * 256
        run = 0
        for symbol in alphabet:
            if run > 0:
                run -= 1
                continue
            frequencies[symbol] = _read_uint7(source)
            if frequencies[symbol] == 0:
                run = source.read_byte()
        _normalize_nx16(frequencies, bits)
        tables[context] = _nx16_tables(frequencies, bits)

    mask = (1 << bits) - 1
    states = [reader.read_uint32() for _ in range(state_count)]
    contexts = [0] * state_count
    output = bytearray(length)
    segment = length // state_count

    def decode_one(lane, position):
        try:
            frequencies, cumulative, lookup = tables[contexts[lane]]
        except KeyError:
            raise ValueError(
                'rANS Nx16 order-1 context {} has no frequency table'.format(
                    contexts[lane]
                )
            )
        state = states[lane]
        slot = state & mask
        symbol = lookup[slot]
        output[position] = symbol
        state = (
            frequencies[symbol] * (state >> bits) + slot - cumulative[symbol]
        )
        states[lane] = _renormalize_nx16(state, reader)
        contexts[lane] = symbol

    for index in range(segment):
        for lane in range(state_count):
            decode_one(lane, index + lane * segment)
    for position in range(segment * state_count, length):
        decode_one(state_count - 1, position)
    return output


def _read_pack_metadata(reader):
    symbol_count = reader.read_byte()
    symbol_map = bytearray(reader.read_byte() for _ in range(symbol_count))
    return symbol_map, symbol_count, _read_uint7(reader)


def _unpack(data, symbol_map, symbol_count, length):
    if symbol_count <= 1:
        return bytearray(symbol_map[:1]) * length
    if symbol_count <= 2:
        bits_per_symbol = 1
    elif symbol_count <= 4:
        bits_per_symbol = 2
    elif symbol_count <= 16:
        bits_per_symbol = 4
    else:
        raise ValueError('rANS Nx16 bit packing allows at most 16 symbols')
    per_byte = 8 // bits_per_symbol
    mask = (1 << bits_per_symbol) - 1
    output = bytearray(length)
    for index in range(length):
        byte = data[index // per_byte]
        output[index] = symbol_map[
            (byte >> (bits_per_symbol * (index % per_byte))) & mask
        ]
    return output


def _read_rle_metadata(reader, state_count):
    metadata_length = _read_uint7(reader)
    literal_length = _read_uint7(reader)
    if metadata_length & 1:
        metadata = _read_bytes(reader, metadata_length // 2)
    else:
        compressed_length = _read_uint7(reader)
        compressed = _read_bytes(reader, compressed_length)
        metadata = _nx16_order0(
            _ByteReader(compressed), metadata_length // 2, state_count
        )
    metadata_reader = _ByteReader(bytearray(metadata))
    symbol_count = metadata_reader.read_byte() or 256
    run_symbols = set(metadata_reader.read_byte() for _ in range(symbol_count))
    return run_symbols, metadata_reader, literal_length


def _expand_runs(literals, run_symbols, metadata_reader, length):
    output = bytearray()
    for symbol in literals:
        if symbol in run_symbols:
            output.extend(
                bytearray([symbol]) * (_read_uint7(metadata_reader) + 1)
            )
        else:
            output.append(symbol)
    if len(output) != length:
        raise ValueError(
            'rANS Nx16 run-length expansion produced {} bytes, expected {}'.format(
                len(output), length
            )
        )
    return output


def _decode_stripes(reader, length):
    stripe_count = reader.read_byte()
    compressed_lengths = [_read_uint7(reader) for _ in range(stripe_count)]
    output = bytearray(length)
    for stripe, compressed_length in enumerate(compressed_lengths):
        stripe_length = length // stripe_count + (
            1 if length % stripe_count > stripe else 0
        )
        sub_stream = _ByteReader(_read_bytes(reader, compressed_length))
        output[stripe::stripe_count] = _decode_nx16(sub_stream, stripe_length)
    return output


def _decode_nx16(reader, length=None):
    flags = reader.read_byte()
    if not flags & _NX16_NOSIZE:
        length = _read_uint7(reader)
    if length is None:
        raise ValueError(
            'rANS Nx16 stream has no stored size and none was given'
        )
    if flags & _NX16_STRIPE:
        return _decode_stripes(reader, length)
    state_count = 32 if flags & _NX16_N32 else 4
    if flags & _NX16_PACK:
        packed_output_length = length
        symbol_map, symbol_count, length = _read_pack_metadata(reader)
    if flags & _NX16_RLE:
        expanded_length = length
        run_symbols, metadata_reader, length = _read_rle_metadata(
            reader, state_count
        )
    if flags & _NX16_CAT:
        data = bytearray(_read_bytes(reader, length))
    elif flags & _NX16_ORDER:
        data = _nx16_order1(reader, length, state_count)
    else:
        data = _nx16_order0(reader, length, state_count)
    if flags & _NX16_RLE:
        data = _expand_runs(
            data, run_symbols, metadata_reader, expanded_length
        )
    if flags & _NX16_PACK:
        data = _unpack(data, symbol_map, symbol_count, packed_output_length)
    return bytes(data)


def ransNx16_decode(data, output_size=None):
    """Decode a CRAM 3.1 rANS Nx16 stream (block compression method 5).

    Handles order-0 and order-1 entropy coding with 4 or 32 interleaved
    states, and the bit-packing, run-length, stripe and uncompressed ("cat")
    transforms, in any combination the format allows.

    Args:
        data (bytes): the compressed stream, starting with its flags byte
        output_size (int): the uncompressed size, needed only when the stream
            does not store it (the ``NoSize`` flag)

    Returns:
        bytes: the decoded data

    Raises:
        ValueError: if the stream is malformed or truncated
    """
    return _decode_nx16(_ByteReader(bytearray(data)), output_size)
