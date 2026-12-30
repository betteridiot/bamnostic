# -*- coding: utf-8 -*-
"""The FQZComp quality score codec used by CRAM 3.1.

CRAM block compression method 7 stores base qualities with an adaptive
statistical model: each quality value is predicted from a 16-bit context
built from the previous qualities, the position in the read, a running count
of how often the quality has changed, and an optional per-read selector. The
predictions drive the same range coder and adaptive models as the
arithmetic codec (:py:mod:`bamnostic.arith`). The format is described in the
"FQZComp quality codec" section of the `CRAM codecs`_ specification.

Where that pseudocode and the reference implementation in `htscodecs`_
disagree, this module follows htscodecs, which is what htslib writes:

* parameter flag 4 marks a *fixed* read length (decoded once and reused);
* the starting ``context`` of a parameter block applies only to the first
  quality of each read; later contexts are built from zero;
* contexts are updated with the first parameter block, whichever block the
  selector chose for the read's length, duplication and starting context.

Example:
    Decoding a method 7 block gives the concatenated qualities of every read:

    .. code-block:: python

        from bamnostic import fqzcomp
        qualities, lengths = fqzcomp.fqzcomp_decode_with_lengths(compressed_block_payload)

.. _CRAM codecs: https://samtools.github.io/hts-specs/CRAMcodecs.pdf
.. _htscodecs: https://github.com/samtools/htscodecs

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import

from bamnostic.arith import _AdaptiveModel, _RangeDecoder
from bamnostic.rans import _ByteReader, _read_uint7

FQZ_VERSION = 5

_GFLAG_MULTI_PARAM = 1
_GFLAG_HAVE_STAB = 2
_GFLAG_DO_REV = 4

_PFLAG_DO_DEDUP = 2
_PFLAG_FIXED_LEN = 4
_PFLAG_DO_SEL = 8
_PFLAG_HAVE_QMAP = 16
_PFLAG_HAVE_PTAB = 32
_PFLAG_HAVE_DTAB = 64
_PFLAG_HAVE_QTAB = 128

_CONTEXT_MASK = (1 << 16) - 1


def _read_array(reader, size):
    """Read a two-level run-length encoded lookup table (``ReadArray``).

    Args:
        reader: byte reader positioned at the table
        size (int): number of entries in the table

    Returns:
        list of int: the table, mapping 0..size-1 to monotonically increasing values

    Raises:
        ValueError: if the table is malformed
    """
    runs = []
    total = 0
    last = -1
    while total < size:
        run = reader.read_byte()
        runs.append(run)
        total += run
        if run == last:
            copies = reader.read_byte()
            runs.extend([run] * copies)
            total += run * copies
        last = run
    table = []
    run_index = 0
    value = 0
    while len(table) < size:
        run_length = 0
        while True:
            if run_index >= len(runs):
                raise ValueError('FQZComp lookup table runs out of data')
            part = runs[run_index]
            run_index += 1
            run_length += part
            if part != 255:
                break
        table.extend([value] * min(run_length, size - len(table)))
        value += 1
    return table


class _Parameters(object):
    """One FQZComp parameter block."""

    def __init__(self, reader):
        self.context = reader.read_byte() | (reader.read_byte() << 8)
        flags = reader.read_byte()
        self.do_dedup = bool(flags & _PFLAG_DO_DEDUP)
        self.fixed_len = bool(flags & _PFLAG_FIXED_LEN)
        self.do_sel = bool(flags & _PFLAG_DO_SEL)
        self.max_sym = reader.read_byte()
        packed = reader.read_byte()
        self.qbits, self.qshift = packed >> 4, packed & 0x0F
        self.qmask = (1 << self.qbits) - 1
        packed = reader.read_byte()
        self.qloc, self.sloc = packed >> 4, packed & 0x0F
        packed = reader.read_byte()
        self.ploc, self.dloc = packed >> 4, packed & 0x0F
        if flags & _PFLAG_HAVE_QMAP:
            self.qmap = [reader.read_byte() for _ in range(self.max_sym)] + [
                0
            ] * (256 - self.max_sym)
        else:
            self.qmap = list(range(256))
        self.qtab = list(range(256))
        if self.qbits and flags & _PFLAG_HAVE_QTAB:
            self.qtab = _read_array(reader, 256)
        self.ptab = [0] * 1024
        if flags & _PFLAG_HAVE_PTAB:
            self.ptab = [
                value << self.ploc for value in _read_array(reader, 1024)
            ]
        self.dtab = [0] * 256
        if flags & _PFLAG_HAVE_DTAB:
            self.dtab = [
                value << self.dloc for value in _read_array(reader, 256)
            ]


def _read_parameters(reader):
    version = reader.read_byte()
    if version != FQZ_VERSION:
        raise ValueError('Unsupported FQZComp version {}'.format(version))
    global_flags = reader.read_byte()
    parameter_count = (
        reader.read_byte() if global_flags & _GFLAG_MULTI_PARAM else 1
    )
    if parameter_count <= 0:
        raise ValueError('FQZComp data has no parameter blocks')
    max_selector = parameter_count if parameter_count > 1 else 0
    if global_flags & _GFLAG_HAVE_STAB:
        max_selector = reader.read_byte()
        selector_table = _read_array(reader, 256)
    else:
        selector_table = list(range(parameter_count)) + [
            parameter_count - 1
        ] * (256 - parameter_count)
    parameters = [_Parameters(reader) for _ in range(parameter_count)]
    if any(block.do_sel for block in parameters) and max_selector == 0:
        raise ValueError('FQZComp parameters use a selector but define none')
    return global_flags, max_selector, selector_table, parameters


def fqzcomp_decode_with_lengths(data):
    """Decode a CRAM 3.1 FQZComp block and report each read's quality count.

    Args:
        data (bytes): the compressed block payload

    Returns:
        tuple: ``(qualities, lengths)``, the concatenated quality values of all
        reads and the number of qualities in each read

    Raises:
        ValueError: if the data is malformed or truncated
    """
    reader = _ByteReader(bytearray(data))
    total_length = _read_uint7(reader)
    global_flags, max_selector, selector_table, parameters = _read_parameters(
        reader
    )
    symbol_count = max(block.max_sym for block in parameters) + 1
    quality_models = {}
    length_models = [_AdaptiveModel(256) for _ in range(4)]
    reverse_model = _AdaptiveModel(2)
    duplicate_model = _AdaptiveModel(2)
    selector_model = (
        _AdaptiveModel(max_selector + 1) if max_selector > 0 else None
    )
    range_decoder = _RangeDecoder(reader)

    first_block = parameters[0]
    output = bytearray(total_length)
    lengths, reversed_flags = [], []
    position = 0
    remaining = 0
    first_length = True
    last_length = 0
    context = 0
    quality_context = delta = previous_quality = selector = 0

    while position < total_length:
        if remaining == 0:
            selector = (
                selector_model.decode(range_decoder)
                if first_block.do_sel
                else 0
            )
            block_index = (
                selector_table[min(255, selector)]
                if global_flags & _GFLAG_HAVE_STAB
                else selector
            )
            if block_index >= len(parameters):
                raise ValueError(
                    'FQZComp selector chooses a missing parameter block'
                )
            block = parameters[block_index]
            record_length = last_length
            if not block.fixed_len or first_length:
                record_length = 0
                for byte_index, model in enumerate(length_models):
                    record_length |= model.decode(range_decoder) << (
                        8 * byte_index
                    )
                first_length = False
                last_length = record_length
            if record_length <= 0 or record_length > total_length - position:
                raise ValueError(
                    'FQZComp read length {} is invalid'.format(record_length)
                )
            lengths.append(record_length)
            reversed_flags.append(
                reverse_model.decode(range_decoder)
                if global_flags & _GFLAG_DO_REV
                else 0
            )
            if block.do_dedup and duplicate_model.decode(range_decoder):
                if record_length > position:
                    raise ValueError(
                        'FQZComp duplicate read has no earlier read to copy'
                    )
                output[position : position + record_length] = output[
                    position - record_length : position
                ]
                position += record_length
                continue
            remaining = record_length
            quality_context = delta = previous_quality = 0
            context = block.context

        while remaining and position < total_length:
            model = quality_models.get(context)
            if model is None:
                model = quality_models[context] = _AdaptiveModel(symbol_count)
            quality = model.decode(range_decoder)
            quality_context = (
                (quality_context << first_block.qshift)
                + first_block.qtab[quality]
            ) & 0xFFFFFFFF
            context = (
                ((quality_context & first_block.qmask) << first_block.qloc)
                + first_block.ptab[min(1023, remaining)]
                + first_block.dtab[min(255, delta)]
                + (selector << first_block.sloc)
            ) & _CONTEXT_MASK
            delta += previous_quality != quality
            previous_quality = quality
            remaining -= 1
            output[position] = first_block.qmap[quality]
            position += 1

    if global_flags & _GFLAG_DO_REV:
        start = 0
        for record_length, is_reversed in zip(lengths, reversed_flags):
            if is_reversed:
                output[start : start + record_length] = output[
                    start : start + record_length
                ][::-1]
            start += record_length
    return bytes(output), lengths


def fqzcomp_decode(data):
    """Decode a CRAM 3.1 FQZComp block (compression method 7).

    Args:
        data (bytes): the compressed block payload

    Returns:
        bytes: the concatenated quality values of every read

    Raises:
        ValueError: if the data is malformed or truncated
    """
    return fqzcomp_decode_with_lengths(data)[0]
