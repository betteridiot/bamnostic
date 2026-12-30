# -*- coding: utf-8 -*-
"""The adaptive arithmetic (range) coder used by CRAM 3.1 block compression.

CRAM block compression method 6 combines a byte-wise range coder with
adaptive frequency models, described in the "Range coding" section of the
`CRAM codecs`_ specification. Models start with every symbol at frequency 1
and learn as they decode, so no frequency tables are stored. Order-0 and
order-1 models are available, optionally with run-length modelling, and the
same bit-packing, stripe and uncompressed ("cat") transforms as rANS Nx16. A
stream may also hand its data to bzip2 (the ``Ext`` flag).

Where the specification's pseudocode differs from the reference
implementation in `htscodecs`_ (the size flag test and the run-length loop),
this module follows htscodecs, which is what htslib writes.

Example:
    Decoding a CRAM block compressed with method 6, such as one written by
    ``samtools view -O cram,version=3.1,archive``:

    .. code-block:: python

        from bamnostic import arith
        data = arith.arith_decode(compressed_block_payload, raw_size)

.. _CRAM codecs: https://samtools.github.io/hts-specs/CRAMcodecs.pdf
.. _htscodecs: https://github.com/samtools/htscodecs

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import

import bz2

from bamnostic.rans import (
    _ByteReader,
    _read_bytes,
    _read_pack_metadata,
    _read_uint7,
    _unpack,
)

_ORDER = 0x01
_EXT = 0x04
_STRIPE = 0x08
_NOSIZE = 0x10
_CAT = 0x20
_RLE = 0x40
_PACK = 0x80

_MODEL_STEP = 16
_MODEL_MAX_TOTAL = (1 << 16) - 17
_RANGE_BOTTOM = 1 << 24
_MASK_32 = 0xFFFFFFFF


class _RangeDecoder(object):
    """Byte-wise range decoder (``RangeDecodeCreate``/``RangeDecode`` in the specification)."""

    __slots__ = ['data', 'position', 'range', 'code']

    def __init__(self, reader):
        self.data = reader.data
        self.position = reader.position
        self.range = _MASK_32
        self.code = 0
        for _ in range(5):
            self.code = ((self.code << 8) | self._next_byte()) & _MASK_32

    def _next_byte(self):
        if self.position >= len(self.data):
            raise ValueError('Truncated arithmetic coder stream')
        byte = self.data[self.position]
        self.position += 1
        return byte

    def get_frequency(self, total_frequency):
        self.range //= total_frequency
        return self.code // self.range

    def decode(self, symbol_low, symbol_frequency):
        self.code -= symbol_low * self.range
        self.range *= symbol_frequency
        while self.range < _RANGE_BOTTOM:
            self.range = (self.range << 8) & _MASK_32
            self.code = ((self.code << 8) | self._next_byte()) & _MASK_32


class _AdaptiveModel(object):
    """Adaptive frequency model kept roughly sorted, most frequent symbol first."""

    __slots__ = ['symbols', 'frequencies', 'total']

    def __init__(self, symbol_count):
        self.symbols = list(range(symbol_count))
        self.frequencies = [1] * symbol_count
        self.total = symbol_count

    def decode(self, range_decoder):
        target = range_decoder.get_frequency(self.total)
        frequencies = self.frequencies
        index = 0
        cumulative = 0
        last_index = len(frequencies) - 1
        while index < last_index and cumulative + frequencies[index] <= target:
            cumulative += frequencies[index]
            index += 1
        range_decoder.decode(cumulative, frequencies[index])
        frequencies[index] += _MODEL_STEP
        self.total += _MODEL_STEP
        if self.total > _MODEL_MAX_TOTAL:
            self._renormalize()
        symbol = self.symbols[index]
        if index > 0 and frequencies[index] > frequencies[index - 1]:
            frequencies[index], frequencies[index - 1] = (
                frequencies[index - 1],
                frequencies[index],
            )
            self.symbols[index], self.symbols[index - 1] = (
                self.symbols[index - 1],
                self.symbols[index],
            )
        return symbol

    def _renormalize(self):
        total = 0
        for index, frequency in enumerate(self.frequencies):
            frequency -= frequency >> 1
            self.frequencies[index] = frequency
            total += frequency
        self.total = total


def _symbol_count(reader):
    return reader.read_byte() or 256


def _decode_order0(reader, length):
    model = _AdaptiveModel(_symbol_count(reader))
    range_decoder = _RangeDecoder(reader)
    output = bytearray(model.decode(range_decoder) for _ in range(length))
    reader.position = range_decoder.position
    return output


def _decode_order1(reader, length):
    symbol_count = _symbol_count(reader)
    models = [_AdaptiveModel(symbol_count) for _ in range(symbol_count)]
    range_decoder = _RangeDecoder(reader)
    output = bytearray(length)
    last = 0
    for index in range(length):
        last = models[last].decode(range_decoder)
        output[index] = last
    reader.position = range_decoder.position
    return output


def _decode_with_runs(reader, length, order):
    symbol_count = _symbol_count(reader)
    literal_models = [
        _AdaptiveModel(symbol_count)
        for _ in range(symbol_count if order else 1)
    ]
    run_models = [_AdaptiveModel(4) for _ in range(258)]
    range_decoder = _RangeDecoder(reader)
    output = bytearray()
    last = 0
    while len(output) < length:
        symbol = literal_models[last if order else 0].decode(range_decoder)
        part = run_models[symbol].decode(range_decoder)
        run = part
        run_context = 256
        while part == 3:
            part = run_models[run_context].decode(range_decoder)
            run_context = 257
            run += part
        if len(output) + run + 1 > length:
            raise ValueError(
                'Arithmetic run-length data runs past the end of the block'
            )
        output.extend(bytearray([symbol]) * (run + 1))
        last = symbol
    reader.position = range_decoder.position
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
        output[stripe::stripe_count] = _decode_stream(
            sub_stream, stripe_length
        )
    return output


def _decode_stream(reader, length=None):
    flags = reader.read_byte()
    if not flags & _NOSIZE:
        length = _read_uint7(reader)
    if length is None:
        raise ValueError(
            'Arithmetic coder stream has no stored size and none was given'
        )
    if flags & _STRIPE:
        return bytes(_decode_stripes(reader, length))
    if flags & _PACK:
        packed_output_length = length
        symbol_map, symbol_count, length = _read_pack_metadata(reader)
    if flags & _CAT:
        data = bytearray(_read_bytes(reader, length))
    elif flags & _EXT:
        decompressor = bz2.BZ2Decompressor()
        remaining = bytes(reader.data[reader.position :])
        data = bytearray(decompressor.decompress(remaining))
        reader.position += len(remaining) - len(decompressor.unused_data)
        if len(data) != length:
            raise ValueError(
                'bzip2 data in an arithmetic coder stream has the wrong size'
            )
    elif flags & _RLE:
        data = _decode_with_runs(reader, length, flags & _ORDER)
    elif flags & _ORDER:
        data = _decode_order1(reader, length)
    else:
        data = _decode_order0(reader, length)
    if flags & _PACK:
        data = _unpack(data, symbol_map, symbol_count, packed_output_length)
    return bytes(data)


def arith_decode(data, output_size=None):
    """Decode a CRAM 3.1 adaptive arithmetic coder stream (block compression method 6).

    Args:
        data (bytes): the compressed stream, starting with its flags byte
        output_size (int): the uncompressed size, needed only when the stream
            does not store it (the ``NoSize`` flag)

    Returns:
        bytes: the decoded data

    Raises:
        ValueError: if the stream is malformed or truncated
    """
    return _decode_stream(_ByteReader(bytearray(data)), output_size)
