# -*- coding: utf-8 -*-
"""CRAM file handling.

`CRAM`_ is a reference-based, column-oriented alternative to BAM. A CRAM file
is a file definition followed by containers. The first container holds the
SAM header; each later container holds a compression header and one or more
slices, and every piece of data lives in a *block* that is compressed with one
of the methods below:

======  ===================  ============  =============================
Method  Name                 CRAM version  Implementation
======  ===================  ============  =============================
0       raw                  3.0           built in
1       gzip                 3.0           :py:mod:`zlib`
2       bzip2                3.0           :py:mod:`bz2`
3       lzma (xz)            3.0           :py:mod:`bamnostic.xz`
4       rANS 4x8             3.0           :py:mod:`bamnostic.rans`
5       rANS Nx16            3.1           :py:mod:`bamnostic.rans`
6       adaptive arithmetic  3.1           :py:mod:`bamnostic.arith`
7       fqzcomp qualities    3.1           :py:mod:`bamnostic.fqzcomp`
8       name tokenizer       3.1           :py:mod:`bamnostic.tokenizer`
======  ===================  ============  =============================

Note:
    CRAM support is being built out for bamnostic 2.0. This module currently
    reads the file structure (file definition, containers, blocks and the SAM
    header) and decompresses blocks with every CRAM 3.0 and 3.1 method. Record
    decoding is in progress.

.. _CRAM: https://samtools.github.io/hts-specs/CRAMv3.pdf

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import print_function
from __future__ import absolute_import
from __future__ import division

import bz2
import hashlib
import io
import os
import struct
import zlib

from bamnostic import arith
from bamnostic import fqzcomp
from bamnostic import rans
from bamnostic import tokenizer
from bamnostic import xz
from bamnostic.bam import BamReader, _alignment_end
from bamnostic.records import encode_record

_CRAM_MAGIC = b'CRAM'
_EOF_START = 4542278

BLOCK_METHODS = {
    0: 'raw',
    1: 'gzip',
    2: 'bzip2',
    3: 'lzma',
    4: 'rans4x8',
    5: 'ransNx16',
    6: 'arith',
    7: 'fqzcomp',
    8: 'tok3',
}
"""Names of the CRAM block compression methods, keyed by method number."""

CONTENT_TYPES = {
    0: 'FILE_HEADER',
    1: 'COMPRESSION_HEADER',
    2: 'MAPPED_SLICE',
    3: 'RESERVED',
    4: 'EXTERNAL_DATA',
    5: 'CORE_DATA',
}
"""Names of the CRAM block content types, keyed by content type number."""


def read_itf8(buffer, position=0):
    """Read a CRAM ITF8 integer (a signed 32-bit value in 1 to 5 bytes).

    Args:
        buffer (bytes | bytearray): data holding the integer
        position (int): offset of the first byte (default: 0)

    Returns:
        tuple: ``(value, next_position)``

    Raises:
        ValueError: if the buffer ends inside the integer

    Examples:
        >>> read_itf8(b'\\x7f')
        (127, 1)
        >>> read_itf8(b'\\x80\\x80')
        (128, 2)
        >>> value, end = read_itf8(b'\\xff\\xff\\xff\\xff\\x0f')
        >>> print(value, end)
        -1 5
    """
    data = bytearray(buffer[position : position + 5])
    if not data:
        raise ValueError('Truncated ITF8 integer')
    first = data[0]
    if first < 0x80:
        size, value = 1, first
    elif first < 0xC0:
        size, value = 2, first & 0x3F
    elif first < 0xE0:
        size, value = 3, first & 0x1F
    elif first < 0xF0:
        size, value = 4, first & 0x0F
    else:
        size, value = 5, first & 0x0F
    if len(data) < size:
        raise ValueError('Truncated ITF8 integer')
    if size == 5:
        value = (
            (value << 28)
            | (data[1] << 20)
            | (data[2] << 12)
            | (data[3] << 4)
            | (data[4] & 0x0F)
        )
    else:
        for byte in data[1:size]:
            value = (value << 8) | byte
    if value >= 1 << 31:
        value -= 1 << 32
    return value, position + size


def write_itf8(value):
    """Encode an integer as CRAM ITF8.

    Args:
        value (int): a signed 32-bit integer

    Returns:
        bytes: 1 to 5 bytes

    Examples:
        >>> write_itf8(127)
        b'\\x7f'
        >>> write_itf8(-1)
        b'\\xff\\xff\\xff\\xff\\x0f'
        >>> read_itf8(write_itf8(1234567))[0]
        1234567
    """
    value &= 0xFFFFFFFF
    if value < 1 << 7:
        return bytes(bytearray([value]))
    if value < 1 << 14:
        return bytes(bytearray([0x80 | (value >> 8), value & 0xFF]))
    if value < 1 << 21:
        return bytes(
            bytearray(
                [0xC0 | (value >> 16), (value >> 8) & 0xFF, value & 0xFF]
            )
        )
    if value < 1 << 28:
        return bytes(
            bytearray(
                [
                    0xE0 | (value >> 24),
                    (value >> 16) & 0xFF,
                    (value >> 8) & 0xFF,
                    value & 0xFF,
                ]
            )
        )
    return bytes(
        bytearray(
            [
                0xF0 | (value >> 28),
                (value >> 20) & 0xFF,
                (value >> 12) & 0xFF,
                (value >> 4) & 0xFF,
                value & 0x0F,
            ]
        )
    )


def read_ltf8(buffer, position=0):
    """Read a CRAM LTF8 integer (a signed 64-bit value in 1 to 9 bytes).

    Args:
        buffer (bytes | bytearray): data holding the integer
        position (int): offset of the first byte (default: 0)

    Returns:
        tuple: ``(value, next_position)``

    Raises:
        ValueError: if the buffer ends inside the integer

    Examples:
        >>> read_ltf8(b'\\x05')
        (5, 1)
        >>> value, end = read_ltf8(write_ltf8(2 ** 40))
        >>> print(value, end)
        1099511627776 6
    """
    data = bytearray(buffer[position : position + 9])
    if not data:
        raise ValueError('Truncated LTF8 integer')
    first = data[0]
    extra = 0
    while extra < 8 and first & (0x80 >> extra):
        extra += 1
    size = extra + 1
    if len(data) < size:
        raise ValueError('Truncated LTF8 integer')
    value = first & (0xFF >> (extra + 1)) if extra < 7 else 0
    for byte in data[1:size]:
        value = (value << 8) | byte
    if value >= 1 << 63:
        value -= 1 << 64
    return int(value), position + size


def write_ltf8(value):
    """Encode an integer as CRAM LTF8.

    Args:
        value (int): a signed 64-bit integer

    Returns:
        bytes: 1 to 9 bytes

    Example:
        >>> read_ltf8(write_ltf8(-5))[0]
        -5
    """
    value &= 0xFFFFFFFFFFFFFFFF
    for extra in range(8):
        if value < 1 << (7 * (extra + 1)):
            prefix = (0xFF00 >> extra) & 0xFF
            raw = bytearray()
            for shift in range(8 * extra, -8, -8):
                raw.append((value >> shift) & 0xFF)
            raw[0] |= prefix
            return bytes(raw)
    return b'\xff' + struct.pack('>Q', value)


def decompress_block_data(method, data, raw_size):
    """Decompress the payload of one CRAM block.

    Args:
        method (int): the block compression method (see :py:data:`BLOCK_METHODS`)
        data (bytes): the compressed payload
        raw_size (int): the expected uncompressed size

    Returns:
        bytes: the uncompressed payload

    Raises:
        ValueError: if the method is unknown, the payload is malformed, or the
            result has the wrong size

    Example:
        >>> decompress_block_data(0, b'ACGT', 4)
        b'ACGT'
    """
    if method == 0:
        result = bytes(data)
    elif method == 1:
        result = zlib.decompress(bytes(data), 15 + 32)
    elif method == 2:
        result = bz2.decompress(bytes(data))
    elif method == 3:
        result = xz.decompress(bytes(data))
    elif method == 4:
        result = rans.rans4x8_decode(data)
    elif method == 5:
        result = rans.ransNx16_decode(data, raw_size)
    elif method == 6:
        result = arith.arith_decode(data, raw_size)
    elif method == 7:
        result = fqzcomp.fqzcomp_decode(data)
    elif method == 8:
        result = tokenizer.tok3_decode(data)
    else:
        raise ValueError(
            'Unknown CRAM block compression method {}'.format(method)
        )
    if len(result) != raw_size:
        raise ValueError(
            'CRAM block decompressed to {} bytes, expected {}'.format(
                len(result), raw_size
            )
        )
    return result


class Block(object):
    """One CRAM block: a compressed payload with its content type and ID.

    Attributes:
        method (int): compression method number
        content_type (int): content type number (see :py:data:`CONTENT_TYPES`)
        content_id (int): ID linking external blocks to data series
        compressed_size (int): size of the stored payload in bytes
        raw_size (int): size of the payload after decompression
        compressed_data (bytes): the stored payload
    """

    __slots__ = [
        'method',
        'content_type',
        'content_id',
        'compressed_size',
        'raw_size',
        'compressed_data',
        '_data',
    ]

    def __init__(
        self,
        method,
        content_type,
        content_id,
        compressed_size,
        raw_size,
        compressed_data,
    ):
        self.method = method
        self.content_type = content_type
        self.content_id = content_id
        self.compressed_size = compressed_size
        self.raw_size = raw_size
        self.compressed_data = compressed_data
        self._data = None

    @property
    def data(self):
        """bytes: the decompressed payload, decoded on first access."""
        if self._data is None:
            self._data = decompress_block_data(
                self.method, self.compressed_data, self.raw_size
            )
        return self._data

    def __repr__(self):
        return 'Block(method={}, content_type={}, content_id={}, compressed_size={}, raw_size={})'.format(
            BLOCK_METHODS.get(self.method, self.method),
            CONTENT_TYPES.get(self.content_type, self.content_type),
            self.content_id,
            self.compressed_size,
            self.raw_size,
        )


def read_block(buffer, position, major_version=3):
    """Parse one block from a buffer.

    Args:
        buffer (bytes | bytearray): container data
        position (int): offset of the block
        major_version (int): CRAM major version; version 3 blocks end with a CRC32

    Returns:
        tuple: ``(block, next_position)``

    Raises:
        ValueError: if the block is truncated or its CRC32 does not match
    """
    start = position
    if position + 2 > len(buffer):
        raise ValueError('Truncated CRAM block header')
    method = bytearray(buffer[position : position + 1])[0]
    content_type = bytearray(buffer[position + 1 : position + 2])[0]
    position += 2
    content_id, position = read_itf8(buffer, position)
    compressed_size, position = read_itf8(buffer, position)
    raw_size, position = read_itf8(buffer, position)
    data_end = position + compressed_size
    if data_end > len(buffer):
        raise ValueError('Truncated CRAM block payload')
    compressed_data = bytes(buffer[position:data_end])
    if major_version >= 3:
        stored_crc = struct.unpack(
            '<I', bytes(buffer[data_end : data_end + 4])
        )[0]
        if (
            zlib.crc32(bytes(buffer[start:data_end])) & 0xFFFFFFFF
            != stored_crc
        ):
            raise ValueError('CRAM block CRC32 mismatch')
        data_end += 4
    return (
        Block(
            method,
            content_type,
            content_id,
            compressed_size,
            raw_size,
            compressed_data,
        ),
        data_end,
    )


class ContainerHeader(object):
    """The header of a CRAM container.

    Attributes:
        length (int): size of the container data after this header, in bytes
        reference_id (int): reference sequence ID; -1 for unmapped, -2 for multiple
        start (int): 1-based alignment start
        span (int): alignment span
        record_count (int): number of records in the container
        record_counter (int): number of records before this container
        base_count (int): number of bases in the container
        block_count (int): number of blocks in the container
        landmarks (list of int): offsets of each slice from the end of this header
        offset (int): file position of the header
        header_size (int): size of the header itself, in bytes
    """

    __slots__ = [
        'length',
        'reference_id',
        'start',
        'span',
        'record_count',
        'record_counter',
        'base_count',
        'block_count',
        'landmarks',
        'offset',
        'header_size',
    ]

    @property
    def is_eof(self):
        """bool: True for the special empty container that marks the end of a CRAM file."""
        return (
            self.record_count == 0
            and self.reference_id == -1
            and self.start == _EOF_START
        )


def read_container_header(handle, major_version=3):
    """Read a container header from a file object positioned at its start.

    Args:
        handle (file): binary file object
        major_version (int): CRAM major version

    Returns:
        :py:class:`ContainerHeader` or None: None at the end of the file

    Raises:
        ValueError: if the header is truncated or its CRC32 does not match
    """
    offset = handle.tell()
    length_bytes = handle.read(4)
    if not length_bytes:
        return None
    if len(length_bytes) < 4:
        raise ValueError('Truncated CRAM container header')
    raw = bytearray(length_bytes)
    raw.extend(handle.read(64))
    header = ContainerHeader()
    header.offset = offset
    header.length = struct.unpack('<i', length_bytes)[0]
    position = 4
    header.reference_id, position = read_itf8(raw, position)
    header.start, position = read_itf8(raw, position)
    header.span, position = read_itf8(raw, position)
    header.record_count, position = read_itf8(raw, position)
    if major_version >= 3:
        header.record_counter, position = read_ltf8(raw, position)
        header.base_count, position = read_ltf8(raw, position)
    else:
        header.record_counter, position = read_itf8(raw, position)
        header.base_count, position = read_ltf8(raw, position)
    header.block_count, position = read_itf8(raw, position)
    landmark_count, position = read_itf8(raw, position)
    needed = position + 5 * landmark_count + 4
    if needed > len(raw):
        raw.extend(handle.read(needed - len(raw)))
    header.landmarks = []
    for _ in range(landmark_count):
        landmark, position = read_itf8(raw, position)
        header.landmarks.append(landmark)
    if major_version >= 3:
        stored_crc = struct.unpack('<I', bytes(raw[position : position + 4]))[
            0
        ]
        if zlib.crc32(bytes(raw[:position])) & 0xFFFFFFFF != stored_crc:
            raise ValueError(
                'CRAM container header CRC32 mismatch at offset {}'.format(
                    offset
                )
            )
        position += 4
    header.header_size = position
    handle.seek(offset + position)
    return header


_CF_QUALITY_ARRAY = 0x1
_CF_DETACHED = 0x2
_CF_MATE_DOWNSTREAM = 0x4
_CF_NO_SEQUENCE = 0x8
_CF_EXPLICIT_TLEN = 0x10

_FLAG_PAIRED = 0x1
_FLAG_UNMAPPED = 0x4
_FLAG_MATE_UNMAPPED = 0x8
_FLAG_REVERSE = 0x10
_FLAG_MATE_REVERSE = 0x20
_FLAG_READ1 = 0x40

_CIGAR_MATCH, _CIGAR_INSERTION, _CIGAR_DELETION, _CIGAR_SKIP = 0, 1, 2, 3
_CIGAR_SOFT_CLIP, _CIGAR_HARD_CLIP, _CIGAR_PAD = 4, 5, 6
_MISSING_QUALITY = 0xFF
_SUBSTITUTE_QUALITY = 30


class SliceHeader(object):
    """The header of a CRAM slice.

    Attributes:
        reference_id (int): reference ID; -1 for unplaced reads, -2 for multiple references
        start (int): 1-based alignment start
        span (int): alignment span
        record_count (int): number of records
        record_counter (int): 0-based index of the first record in the file
        block_count (int): number of data blocks in the slice
        content_ids (list of int): content IDs of those blocks
        embedded_reference_id (int): content ID of an embedded reference block, or -1
        md5 (bytes): MD5 of the reference bases covered by the slice (zeros if unset)
    """

    def __init__(self, data, major_version=3):
        position = 0
        self.reference_id, position = read_itf8(data, position)
        self.start, position = read_itf8(data, position)
        self.span, position = read_itf8(data, position)
        self.record_count, position = read_itf8(data, position)
        if major_version >= 3:
            self.record_counter, position = read_ltf8(data, position)
        else:
            self.record_counter, position = read_itf8(data, position)
        self.block_count, position = read_itf8(data, position)
        content_id_count, position = read_itf8(data, position)
        self.content_ids = []
        for _ in range(content_id_count):
            content_id, position = read_itf8(data, position)
            self.content_ids.append(content_id)
        self.embedded_reference_id, position = read_itf8(data, position)
        self.md5 = bytes(data[position : position + 16])


class _CramRecord(object):
    """Working state for one record while its slice is decoded."""

    __slots__ = [
        'flag',
        'cram_flags',
        'reference_id',
        'length',
        'position',
        'end',
        'read_group',
        'name',
        'mate_flags',
        'mate_reference_id',
        'mate_position',
        'mate_line',
        'template_length',
        'explicit_template_length',
        'tags',
        'sequence',
        'qualities',
        'cigar',
        'mapping_quality',
    ]


class _SliceReference(object):
    """Reference bases available to one slice: a whole sequence or an embedded block."""

    def __init__(self, bases, start, length):
        self.bases = bases
        self.start = start
        self.length = length

    def base(self, position):
        """Upper-case base at a zero-based position, or ``'N'`` outside the sequence."""
        offset = position - self.start
        if position >= self.length or offset < 0 or offset >= len(self.bases):
            return 'N'
        return self.bases[offset]

    def bases_between(self, start, end):
        return ''.join(self.base(position) for position in range(start, end))


def _bam_tag_bytes(key, value):
    """Turn a CRAM tag key and value into a BAM binary auxiliary field."""
    if key[2:3] in (b'Z', b'H') and not value.endswith(b'\x00'):
        value += b'\x00'
    return key + value


class _MdState(object):
    """Running MD string pieces, distance since the last difference, and NM count."""

    __slots__ = ['pieces', 'distance', 'mismatches']

    def __init__(self):
        self.pieces = []
        self.distance = 0
        self.mismatches = 0

    def add_difference(self, reference_base):
        self.pieces.append(str(self.distance))
        self.pieces.append(reference_base)
        self.distance = 0


def _md_nm_tags(nm, md_pieces, write_md, write_nm):
    tags = b''
    if write_md:
        tags += b'MDZ' + ''.join(md_pieces).encode('ascii') + b'\x00'
    if write_nm:
        if nm <= 0xFF:
            tags += b'NMC' + struct.pack('<B', nm)
        elif nm <= 0xFFFF:
            tags += b'NMS' + struct.pack('<H', nm)
        else:
            tags += b'NMI' + struct.pack('<I', nm)
    return tags


class _SliceDecoder(object):
    """Decodes the records of one slice, following htslib's ``cram_decode_slice``."""

    def __init__(
        self, reader, compression, slice_header, blocks, positions_only=False
    ):
        from bamnostic.cram_encodings import DecodingContext

        self.reader = reader
        # With positions_only, bases are not rebuilt from the reference, so no reference is
        # needed: enough to find where reads lie (as htslib does when building a CRAI index).
        self.positions_only = positions_only
        self.compression = compression
        self.header = slice_header
        core = [block.data for block in blocks if block.content_type == 5]
        external = dict(
            (block.content_id, block.data)
            for block in blocks
            if block.content_type == 4
        )
        self.context = DecodingContext(core[0] if core else b'', external)
        self.embedded = None
        if slice_header.embedded_reference_id >= 0:
            self.embedded = external.get(slice_header.embedded_reference_id)

    def _int(self, key, default=0):
        encoding = self.compression.data_series.get(key)
        return (
            encoding.read_int(self.context)
            if encoding is not None
            else default
        )

    def _byte(self, key):
        return self.compression.data_series[key].read_byte(self.context)

    def _bytes(self, key, count):
        return self.compression.data_series[key].read_bytes(
            self.context, count
        )

    def _array(self, key):
        return self.compression.data_series[key].read_array(self.context)

    def _reference_for(self, reference_id):
        if reference_id < 0 or self.positions_only:
            return None
        if self.embedded is not None:
            return _SliceReference(
                self.embedded.decode('ascii').upper(),
                self.header.start - 1,
                self.reader.lengths[reference_id],
            )
        if not self.compression.reference_required:
            return None
        return self.reader._reference(reference_id)

    def decode(self):
        header = self.header
        records = []
        last_position = header.start
        slice_reference = None
        if header.reference_id >= 0:
            slice_reference = self._reference_for(header.reference_id)
            if not self.positions_only:
                self.reader._check_slice_md5(
                    header, slice_reference, self.embedded
                )
        current_reference_id = None
        for index in range(header.record_count):
            record = _CramRecord()
            record.flag = self._int('BF', _FLAG_UNMAPPED)
            record.cram_flags = self._int('CF')
            if header.reference_id == -2:
                record.reference_id = self._int('RI', -1)
                if record.reference_id != current_reference_id:
                    slice_reference = self._reference_for(record.reference_id)
                    current_reference_id = record.reference_id
            else:
                record.reference_id = header.reference_id
            record.length = self._int('RL')
            if 'AP' in self.compression.data_series:
                record.position = self._int('AP')
                if self.compression.ap_delta:
                    record.position += last_position
                last_position = record.position
            else:
                record.position = header.start
            record.read_group = self._int('RG', -1)
            record.name = (
                self._array('RN')
                if self.compression.read_names_included
                else b''
            )
            self._decode_mate(record, index)
            self._decode_tags(record)
            if record.flag & _FLAG_UNMAPPED:
                self._decode_unmapped(record)
            else:
                self._decode_mapped(record, slice_reference)
            if (
                not self.compression.qualities_in_sequence_order
                and record.flag & _FLAG_REVERSE
            ):
                record.qualities = record.qualities[::-1]
            records.append(record)
        self._resolve_mates(records)
        self._name_records(records)
        return records

    def _decode_mate(self, record, index):
        record.mate_flags = 0
        record.mate_reference_id = -1
        record.mate_position = 0
        record.mate_line = -1
        record.template_length = None
        record.explicit_template_length = None
        cram_flags = record.cram_flags
        if cram_flags & _CF_DETACHED:
            record.mate_flags = self._int('MF')
            if not self.compression.read_names_included:
                record.name = self._array('RN')
            record.mate_reference_id = self._int('NS', -1)
            record.mate_position = self._int('NP')
            record.template_length = self._int('TS')
        elif cram_flags & _CF_MATE_DOWNSTREAM:
            record.mate_line = self._int('NF') + index + 1
            if cram_flags & _CF_EXPLICIT_TLEN:
                record.explicit_template_length = self._int('TS')
        elif cram_flags & _CF_EXPLICIT_TLEN:
            record.explicit_template_length = self._int('TS')

    def _decode_tags(self, record):
        record.tags = []
        tag_line = self._int('TL')
        dictionary = self.compression.tag_dictionary
        if not dictionary:
            return
        if not 0 <= tag_line < len(dictionary):
            raise ValueError(
                'CRAM tag line {} is not in the tag dictionary'.format(
                    tag_line
                )
            )
        for key in dictionary[tag_line]:
            encoding = self.compression.tag_encodings.get(key)
            if encoding is None:
                raise ValueError('CRAM tag {!r} has no encoding'.format(key))
            record.tags.append((key, encoding.read_array(self.context)))

    def _decode_unmapped(self, record):
        record.cigar = []
        record.end = record.position
        record.mapping_quality = 0
        record.sequence = (
            self._bytes('BA', record.length).decode('ascii')
            if record.length
            else ''
        )
        if record.cram_flags & _CF_QUALITY_ARRAY:
            record.qualities = bytearray(self._bytes('QS', record.length))
        else:
            record.qualities = bytearray([_MISSING_QUALITY]) * record.length

    # One branch per CRAM read feature, mirroring htslib's cram_decode_seq so the two can be
    # compared line by line; splitting it up would hide that correspondence.
    def _decode_mapped(self, record, reference):  # noqa: C901
        length = record.length
        tag_names = set(key[:2] for key, _ in record.tags)
        suppress_md = suppress_nm = False
        for key, value in record.tags:
            if key == b'cFC' and len(value) == 1:
                flags = bytearray(value)[0]
                suppress_md, suppress_nm = bool(flags & 1), bool(flags & 2)
        record.tags = [
            (key, value) for key, value in record.tags if key != b'cFC'
        ]
        has_reference = reference is not None and record.reference_id >= 0
        no_sequence = bool(record.cram_flags & _CF_NO_SEQUENCE)
        decode_md = (
            self.reader._generate_md_nm
            and has_reference
            and not no_sequence
            and b'MD' not in tag_names
            and not suppress_md
        )
        decode_nm = (
            self.reader._generate_md_nm
            and has_reference
            and not no_sequence
            and b'NM' not in tag_names
            and not suppress_nm
        )

        sequence = (
            bytearray(b'=' * length)
            if not has_reference
            else bytearray(b'N' * length)
        )
        qualities = bytearray([_MISSING_QUALITY]) * length
        cigar = []
        state = {'op': _CIGAR_MATCH, 'length': 0}
        md = _MdState()
        sequence_position = 1
        reference_position = record.position - 1
        reference_length = (
            self.reader.lengths[record.reference_id]
            if record.reference_id >= 0
            else 0
        )

        def flush_unless(op):
            if state['length'] and state['op'] != op:
                cigar.append((state['op'], state['length']))
                state['length'] = 0

        def ensure_substitute_qualities():
            if (
                not record.cram_flags & _CF_QUALITY_ARRAY
                and length
                and qualities[0] == _MISSING_QUALITY
            ):
                qualities[:] = bytearray([_SUBSTITUTE_QUALITY]) * length

        def place(position, data):
            if length:
                end = min(length, position - 1 + len(data))
                sequence[position - 1 : end] = bytearray(
                    data[: end - position + 1]
                )

        feature_count = self._int('FN')
        previous_position = 0
        for _ in range(feature_count):
            operation = chr(self._byte('FC'))
            position = self._int('FP') + previous_position
            if position <= 0:
                raise ValueError('CRAM read feature at an invalid position')
            if position > sequence_position:
                self._fill_from_reference(
                    sequence,
                    sequence_position,
                    reference_position,
                    position - sequence_position,
                    reference,
                    has_reference,
                    reference_length,
                    decode_md or decode_nm,
                    decode_md,
                    md,
                    length,
                )
                flush_unless(_CIGAR_MATCH)
                state['op'] = _CIGAR_MATCH
                state['length'] += position - sequence_position
                reference_position += position - sequence_position
                sequence_position = position
            previous_position = position

            if operation == 'S':
                bases = self._array('SC')
                flush_unless(None)
                place(position, bases)
                cigar.append((_CIGAR_SOFT_CLIP, len(bases)))
                state['op'] = _CIGAR_SOFT_CLIP
                sequence_position += len(bases)
            elif operation == 'X':
                code = self._byte('BS')
                if code > 3:
                    raise ValueError(
                        'CRAM substitution code {} is out of range'.format(
                            code
                        )
                    )
                flush_unless(_CIGAR_MATCH)
                if not has_reference or reference_position >= reference_length:
                    base = self.compression.substitute('N', code)
                    if decode_md or decode_nm:
                        if md.distance >= 0 and decode_md:
                            md.pieces.append(str(md.distance))
                        md.distance = -1
                        md.mismatches -= 1
                else:
                    reference_call = reference.base(reference_position)
                    base = self.compression.substitute(reference_call, code)
                    if decode_md:
                        md.add_difference(reference_call)
                place(position, base.encode('ascii'))
                state['op'] = _CIGAR_MATCH
                md.mismatches += 1
                state['length'] += 1
                sequence_position += 1
                reference_position += 1
            elif operation == 'D':
                deletion = self._int('DL')
                flush_unless(_CIGAR_DELETION)
                if decode_md or decode_nm:
                    if md.distance >= 0 and decode_md:
                        md.pieces.append(str(md.distance))
                    if reference_position + deletion <= reference_length:
                        if decode_md:
                            md.pieces.append(
                                '^'
                                + reference.bases_between(
                                    reference_position,
                                    reference_position + deletion,
                                )
                            )
                            md.distance = 0
                        md.mismatches += deletion
                    else:
                        if reference_length >= reference_position:
                            if decode_md:
                                md.pieces.append(
                                    '^'
                                    + reference.bases_between(
                                        reference_position, reference_length
                                    )
                                )
                                md.pieces.append('0')
                            md.mismatches += (
                                reference_length - reference_position
                            )
                        md.distance = -1
                state['op'] = _CIGAR_DELETION
                state['length'] += deletion
                reference_position += deletion
            elif operation == 'I':
                bases = self._array('IN')
                flush_unless(_CIGAR_INSERTION)
                place(position, bases)
                state['op'] = _CIGAR_INSERTION
                state['length'] += len(bases)
                sequence_position += len(bases)
                md.mismatches += len(bases)
            elif operation == 'i':
                base = self._byte('BA')
                flush_unless(_CIGAR_INSERTION)
                place(position, bytearray([base]))
                state['op'] = _CIGAR_INSERTION
                state['length'] += 1
                sequence_position += 1
                md.mismatches += 1
            elif operation == 'b':
                bases = self._array('BB')
                flush_unless(_CIGAR_MATCH)
                place(position, bases)
                if decode_md or decode_nm:
                    if md.distance >= 0 and decode_md:
                        md.pieces.append(str(md.distance))
                    counted = 0
                    for offset in range(len(bases)):
                        if offset and decode_md:
                            md.pieces.append('0')
                        if (
                            reference_position + offset >= reference_length
                            or not has_reference
                        ):
                            md.distance = -1
                            break
                        if decode_md:
                            md.pieces.append(
                                reference.base(reference_position + offset)
                            )
                        counted += 1
                    else:
                        md.distance = 0
                    md.mismatches += counted
                state['op'] = _CIGAR_MATCH
                state['length'] += len(bases)
                sequence_position += len(bases)
                reference_position += len(bases)
            elif operation == 'q':
                scores = self._array('QQ')
                flush_unless(_CIGAR_MATCH)
                ensure_substitute_qualities()
                if length:
                    end = min(length, position - 1 + len(scores))
                    qualities[position - 1 : end] = bytearray(
                        scores[: end - position + 1]
                    )
                state['op'] = _CIGAR_MATCH
            elif operation == 'B':
                base = self._byte('BA')
                flush_unless(_CIGAR_MATCH)
                place(position, bytearray([base]))
                if decode_md or decode_nm:
                    if md.distance >= 0 and decode_md:
                        md.pieces.append(str(md.distance))
                    if (
                        reference_position >= reference_length
                        or not has_reference
                    ):
                        md.distance = -1
                    else:
                        if decode_md:
                            md.pieces.append(
                                reference.base(reference_position)
                            )
                        md.mismatches += 1
                        md.distance = 0
                ensure_substitute_qualities()
                quality = self._byte('QS')
                if length and position - 1 < length:
                    qualities[position - 1] = quality
                state['op'] = _CIGAR_MATCH
                state['length'] += 1
                sequence_position += 1
                reference_position += 1
            elif operation == 'Q':
                ensure_substitute_qualities()
                quality = self._byte('QS')
                if length and position - 1 < length:
                    qualities[position - 1] = quality
            elif operation in ('H', 'P', 'N'):
                op_code = {
                    'H': _CIGAR_HARD_CLIP,
                    'P': _CIGAR_PAD,
                    'N': _CIGAR_SKIP,
                }[operation]
                count = self._int({'H': 'HC', 'P': 'PD', 'N': 'RS'}[operation])
                if count < 0:
                    raise ValueError(
                        'CRAM read feature {} has a negative length'.format(
                            operation
                        )
                    )
                flush_unless(op_code)
                state['op'] = op_code
                state['length'] += count
                if operation == 'N':
                    reference_position += count
            else:
                raise ValueError(
                    'Unknown CRAM read feature code {!r}'.format(operation)
                )

        if length >= sequence_position:
            remaining = length - sequence_position + 1
            self._fill_from_reference(
                sequence,
                sequence_position,
                reference_position,
                remaining,
                reference,
                has_reference,
                reference_length,
                decode_md or decode_nm,
                decode_md,
                md,
                length,
            )
            if has_reference or record.reference_id >= 0:
                reference_position += remaining
            flush_unless(_CIGAR_MATCH)
            state['op'] = _CIGAR_MATCH
            state['length'] += remaining
        if decode_md and md.distance >= 0:
            md.pieces.append(str(md.distance))
        if state['length']:
            cigar.append((state['op'], state['length']))

        record.cigar = cigar
        record.end = (
            reference_position
            if reference_position > record.position
            else record.position
        )
        record.mapping_quality = (
            self._int('MQ', 40) if 'MQ' in self.compression.data_series else 40
        )
        if record.cram_flags & _CF_QUALITY_ARRAY:
            qualities = bytearray(self._bytes('QS', length))
        record.sequence = '' if no_sequence else sequence.decode('ascii')
        record.qualities = bytearray() if no_sequence else qualities
        generated = _md_nm_tags(
            max(md.mismatches, 0), md.pieces, decode_md, decode_nm
        )
        record.tags.append((b'', generated))

    @staticmethod
    def _fill_from_reference(
        sequence,
        sequence_position,
        reference_position,
        count,
        reference,
        has_reference,
        reference_length,
        track_differences,
        decode_md,
        md,
        length,
    ):
        """Copy `count` matching bases from the reference and update the MD/NM state.

        Reference ``N`` bases inside a match count as differences, as in htslib.
        Bases past the end of the reference become ``N``.
        """
        if not has_reference:
            return
        available = max(0, min(count, reference_length - reference_position))
        bases = reference.bases_between(
            reference_position, reference_position + available
        )
        bases += 'N' * (count - available)
        if available < count:
            if md.distance >= 0:
                md.distance += count
        elif track_differences:
            for base in bases:
                if base == 'N':
                    if decode_md:
                        md.add_difference('N')
                    else:
                        md.distance = 0
                    md.mismatches += 1
                else:
                    md.distance += 1
        if length:
            end = min(length, sequence_position - 1 + count)
            sequence[sequence_position - 1 : end] = bytearray(
                bases[: end - sequence_position + 1].encode('ascii')
            )

    def _resolve_mates(self, records):
        record_count = len(records)
        for index, record in enumerate(records):
            if record.mate_line >= 0:
                if record.mate_line >= record_count:
                    raise ValueError(
                        'CRAM mate line {} is beyond the slice'.format(
                            record.mate_line
                        )
                    )
                if record.template_length is None:
                    self._template_lengths(records, index)
                mate = records[record.mate_line]
                record.mate_position = mate.position
                record.mate_reference_id = mate.reference_id
                record.flag |= _FLAG_PAIRED
                if mate.flag & _FLAG_UNMAPPED:
                    record.flag |= _FLAG_MATE_UNMAPPED
                    record.template_length = 0
                if record.flag & _FLAG_UNMAPPED:
                    record.template_length = 0
                if mate.flag & _FLAG_REVERSE:
                    record.flag |= _FLAG_MATE_REVERSE
            else:
                if record.mate_flags & 1:
                    record.flag |= _FLAG_PAIRED | _FLAG_MATE_REVERSE
                if record.mate_flags & 2:
                    record.flag |= _FLAG_MATE_UNMAPPED
                if not record.flag & _FLAG_PAIRED:
                    record.mate_reference_id = -1
            if record.template_length is None:
                record.template_length = 0
        for record in records:
            if record.explicit_template_length is not None:
                record.template_length = record.explicit_template_length

    @staticmethod
    def _template_lengths(records, first):
        record = records[first]
        left, right = record.position, record.end
        left_count = right_count = 0
        reference_id = record.reference_id
        current = first
        while True:
            member = records[current]
            if left > member.position:
                left, left_count = member.position, 1
            elif left == member.position:
                left_count += 1
            if right < member.end:
                right, right_count = member.end, 1
            elif right == member.end:
                right_count += 1
            if member.mate_line == -1:
                member.mate_line = first
                break
            if member.mate_line <= current or member.mate_line >= len(records):
                raise ValueError('CRAM mate lines do not form a chain')
            current = member.mate_line
            if records[current].reference_id != reference_id:
                reference_id = -1
            if current == first:
                break
        if reference_id != -1:
            length = right - left + 1
            if record.position == left and (
                record.end < right or left_count <= 1
            ):
                record.template_length = length
                length = -length
            elif (
                record.position == left
                and record.end == right
                and left_count > 1
                and right_count > 1
            ):
                if record.flag & _FLAG_READ1:
                    record.template_length = length
                    length = -length
                else:
                    record.template_length = -length
            else:
                record.template_length = -length
            current = record.mate_line
            while current != first:
                records[current].template_length = length
                current = records[current].mate_line
        else:
            record.template_length = 0
            current = record.mate_line
            while current != first:
                records[current].template_length = 0
                current = records[current].mate_line

    def _name_records(self, records):
        prefix = self.reader._name_prefix
        counter = self.header.record_counter
        for index, record in enumerate(records):
            if record.name:
                continue
            mate_line = record.mate_line
            if 0 <= mate_line < len(records) and records[mate_line].name:
                record.name = records[mate_line].name
            elif 0 <= mate_line < index:
                record.name = '{}:{}'.format(
                    prefix, counter + mate_line + 1
                ).encode('ascii')
            else:
                record.name = '{}:{}'.format(
                    prefix, counter + index + 1
                ).encode('ascii')

    def bam_records(self, records):
        """Encode decoded records as BAM records, adding ``RG`` from the header."""
        read_groups = self.reader._read_group_names
        output = []
        for record in records:
            tags = b''.join(
                _bam_tag_bytes(key, value) if key else value
                for key, value in record.tags
            )
            if record.read_group >= 0:
                if record.read_group >= len(read_groups):
                    raise ValueError(
                        'CRAM read group {} is not in the header'.format(
                            record.read_group
                        )
                    )
                tags += (
                    b'RGZ'
                    + read_groups[record.read_group].encode('utf-8')
                    + b'\x00'
                )
            qualities = bytes(record.qualities) if record.sequence else None
            if qualities is not None and qualities.count(b'\xff') == len(
                qualities
            ):
                qualities = None
            output.append(
                encode_record(
                    record.name,
                    record.flag,
                    record.reference_id,
                    record.position - 1,
                    record.mapping_quality,
                    record.cigar,
                    record.mate_reference_id,
                    record.mate_position - 1,
                    record.template_length,
                    record.sequence,
                    qualities,
                    tags,
                )
            )
        return output


class CramReader(BamReader):
    """Reader for CRAM files.

    Reads are decoded with the reference sequence they were stored against and
    returned as :py:class:`bamnostic.AlignedSegment` objects, exactly like reads
    from a BAM file. As in htslib, ``MD`` and ``NM`` tags are generated from the
    reference unless they were stored in the file, and ``RG`` is restored from
    the read group data series.

    With a CRAI index (``.crai``), :py:meth:`fetch`, :py:meth:`count`,
    :py:meth:`count_coverage` and :py:meth:`mate` work as they do for BAM files.
    CRAI indexes do not record per-reference read counts, so :py:attr:`mapped`,
    :py:attr:`unmapped` and :py:attr:`nocoordinate` raise :py:exc:`ValueError`.

    Args:
        filepath_or_object (str | file): path or binary file object of the CRAM file
        mode (str): ``'rc'`` (default); kept for pysam compatibility
        reference_filename (str): FASTA file holding the reference sequences. If it
            is not given, the ``UR`` field of each ``@SQ`` header line is tried.
        filename (str): synonym for `filepath_or_object`
        decode_md (bool): generate ``MD`` and ``NM`` tags when they are not stored
            (default: True, as in htslib)
        ignore_md5 (bool): skip the check of slice reference checksums (default: False)
        index_filename (str): path to the CRAI index, if it is not named ``<file>.crai``
        filepath_index (str): synonym for `index_filename`
        require_index (bool): raise if no index is found (default: False)
        ignore_truncation (bool): accept a file without the CRAM EOF container
            (default: False)

    Attributes:
        major_version (int): CRAM major version
        minor_version (int): CRAM minor version
        file_id (bytes): the 20-byte file identifier
        text (str): the SAM header text
        header (dict): the parsed SAM header, in the same layout as
            :py:attr:`bamnostic.bam.BamReader.header`
        references (tuple of str): reference names from the ``@SQ`` lines
        lengths (tuple of int): reference lengths from the ``@SQ`` lines

    Raises:
        ValueError: if the file is not a CRAM file

    Example:
        The packaged CRAM files hold the example reads stored against the packaged
        reference, with CRAI indexes:

        >>> import bamnostic
        >>> cram = bamnostic.AlignmentFile(bamnostic.example_cram, 'rc',
        ...                                reference_filename=bamnostic.example_fasta)
        >>> type(cram).__name__, cram.major_version, cram.minor_version
        ('CramReader', 3, 0)
        >>> cram.count('chr2', 1000, 1100)
        178
        >>> read = next(cram.fetch('chr2', 1000, 1100))
        >>> read.read_name, read.cigarstring, read.get_tag('MD')
        ('B7_593:2:81:435:410', '36M', '36')
    """

    def __init__(
        self,
        filepath_or_object=None,
        mode='rc',
        reference_filename=None,
        filename=None,
        decode_md=True,
        ignore_md5=False,
        index_filename=None,
        filepath_index=None,
        require_index=False,
        ignore_truncation=False,
        **unused_keywords
    ):
        from bamnostic.sam import SamTextHeader

        source = filename if filepath_or_object is None else filepath_or_object
        if hasattr(os, 'fspath') and not hasattr(source, 'read'):
            source = os.fspath(source)
        if isinstance(source, io.IOBase) or hasattr(source, 'read'):
            self._handle = source
        else:
            self._handle = open(source, 'rb')
        definition = self._handle.read(26)
        if len(definition) < 26 or definition[:4] != _CRAM_MAGIC:
            raise ValueError('Not a CRAM file (missing CRAM magic)')
        version = bytearray(definition[4:6])
        self.major_version, self.minor_version = version[0], version[1]
        if self.major_version not in (2, 3):
            raise ValueError(
                'Unsupported CRAM version {}.{}'.format(
                    self.major_version, self.minor_version
                )
            )
        self.file_id = definition[6:26]
        header_text = self._read_header_text()
        self._install_header(SamTextHeader(header_text, 0), check_sq=False)
        self.ref2tid = dict(
            (name, reference_id)
            for reference_id, (name, _) in self._header.refs.items()
        )
        self._read_group_names = [
            entry.get('ID', '')
            for entry in (self._header.SAMheader or {}).get('RG', [])
        ]
        file_name = getattr(self._handle, 'name', 'cram')
        self._name_prefix = (
            os.path.basename(file_name)
            if hasattr(file_name, 'split')
            else 'cram'
        )
        self._data_start = self._handle.tell()
        self._reference_filename = reference_filename
        self._fasta = None
        self._reference_cache = (None, None)
        self._generate_md_nm = decode_md
        self._ignore_md5 = ignore_md5
        self._ignore_truncation = ignore_truncation
        self._pending = None
        self._compression_headers = {}
        self._truncated = not self.has_eof()
        if self._truncated and not ignore_truncation:
            raise Exception(
                'CRAM file may be truncated. Set ignore_truncation=True if you wish to continue'
            )
        self._index_ext = None
        self._index = None
        self._check_idx = self.check_index(
            index_filename or filepath_index, require_index
        )
        if self._check_idx:
            from bamnostic.crai import CraiIndex

            self._index = CraiIndex.from_file(self._index_path)

    def _read_header_text(self):
        header = read_container_header(self._handle, self.major_version)
        if header is None:
            raise ValueError('CRAM file has no header container')
        data = self._handle.read(header.length)
        block, _ = read_block(data, 0, self.major_version)
        if block.content_type != 0:
            raise ValueError(
                'First CRAM container does not hold the SAM header'
            )
        payload = block.data
        text_length = struct.unpack('<i', payload[:4])[0]
        self._handle.seek(header.offset + header.header_size + header.length)
        return payload[4 : 4 + text_length].rstrip(b'\x00').decode('utf-8')

    def _index_candidates(self, file_path):
        absolute_path = os.path.abspath(file_path)
        return [('{}.crai'.format(absolute_path), 'crai')]

    def _require_index_statistics(self):
        raise ValueError(
            'mapping information not recorded in index or index not available'
        )

    def get_index_stats(self):
        """Not available for CRAM files.

        Raises:
            ValueError: always, because CRAI indexes do not record read counts
        """
        self._require_index_statistics()

    def seekable(self):
        """Return True when a CRAI index is available for random access."""
        return bool(self._check_idx)

    def _reopen(self):
        file_path = getattr(self._handle, 'name', None)
        if not hasattr(file_path, 'split') or not os.path.isfile(file_path):
            raise ValueError(
                'a second iterator requires a file opened from a path on disk'
            )
        return CramReader(
            file_path,
            reference_filename=self._reference_filename,
            decode_md=self._generate_md_nm,
            ignore_md5=self._ignore_md5,
            index_filename=getattr(self, '_index_path', None),
            ignore_truncation=self._ignore_truncation,
        )

    def _open_fasta(self, reference_id):
        from bamnostic.fasta import FastaFile

        if self._fasta is not None:
            return self._fasta
        candidates = []
        if self._reference_filename:
            candidates.append(self._reference_filename)
        uri = (
            self.header['SQ'][reference_id].get('UR', '')
            if self.header.get('SQ')
            else ''
        )
        if uri.startswith('file://'):
            uri = uri[len('file://') :]
        if uri:
            candidates.append(uri)
        for candidate in candidates:
            if os.path.isfile(candidate):
                self._fasta = FastaFile(candidate)
                return self._fasta
        raise ValueError(
            'CRAM decoding needs the reference for {}; pass reference_filename'.format(
                self.references[reference_id]
            )
        )

    def _reference(self, reference_id):
        """Return the upper-case bases of a reference sequence, caching the last one used."""
        cached_id, cached = self._reference_cache
        if cached_id == reference_id:
            return cached
        name = self.references[reference_id]
        fasta = self._open_fasta(reference_id)
        if name not in fasta:
            raise ValueError(
                'Reference {} is not in {}'.format(name, fasta.filename)
            )
        reference = _SliceReference(
            fasta.fetch(name).upper(), 0, self.lengths[reference_id]
        )
        self._reference_cache = (reference_id, reference)
        return reference

    def _check_slice_md5(self, slice_header, reference, embedded):
        if self._ignore_md5 or slice_header.md5 == b'\x00' * 16:
            return
        if embedded is not None:
            covered = embedded.upper()
        elif reference is not None:
            start = slice_header.start - 1
            covered = reference.bases_between(
                start, min(start + slice_header.span, reference.length)
            ).encode('ascii')
        else:
            return
        if hashlib.md5(covered).digest() != slice_header.md5:
            raise ValueError(
                'Reference MD5 mismatch for {}:{}-{}; is this the right reference?'.format(
                    self.references[slice_header.reference_id],
                    slice_header.start,
                    slice_header.start + slice_header.span - 1,
                )
            )

    def containers(self):
        """Iterate over the data containers after the header container.

        Yields:
            tuple: ``(container_header, blocks)`` where ``blocks`` is the list of
            :py:class:`Block` objects in the container, in file order. The EOF
            container is not yielded.
        """
        self._handle.seek(self._data_start)
        while True:
            header = read_container_header(self._handle, self.major_version)
            if header is None or header.is_eof:
                return
            data = self._handle.read(header.length)
            if len(data) < header.length:
                raise ValueError(
                    'Truncated CRAM container at offset {}'.format(
                        header.offset
                    )
                )
            blocks = []
            position = 0
            while position < len(data) and len(blocks) < header.block_count:
                block, position = read_block(
                    data, position, self.major_version
                )
                blocks.append(block)
            yield header, blocks

    def _compression_header(self, container_offset, compression_block):
        from bamnostic.cram_encodings import CompressionHeader

        cached = self._compression_headers.get(container_offset)
        if cached is None:
            if compression_block.content_type != 1:
                raise ValueError(
                    'CRAM container does not start with a compression header'
                )
            cached = CompressionHeader(compression_block.data)
            self._compression_headers = {container_offset: cached}
        return cached

    def _slice_records(self, entry):
        """Decode the slice an index entry points to, as BAM record bytes."""
        self._handle.seek(entry.container_offset)
        container = read_container_header(self._handle, self.major_version)
        if container is None:
            raise ValueError('CRAI points past the end of the CRAM file')
        data = self._handle.read(container.length)
        compression_block, _ = read_block(data, 0, self.major_version)
        compression = self._compression_header(
            entry.container_offset, compression_block
        )
        slice_block, position = read_block(
            data, entry.slice_offset, self.major_version
        )
        if slice_block.content_type != 2:
            raise ValueError(
                'CRAI slice offset does not point at a slice header'
            )
        slice_header = SliceHeader(slice_block.data, self.major_version)
        data_blocks = []
        for _ in range(slice_header.block_count):
            block, position = read_block(data, position, self.major_version)
            data_blocks.append(block)
        decoder = _SliceDecoder(self, compression, slice_header, data_blocks)
        return decoder.bam_records(decoder.decode())

    def _reads_in_slices(self, entries):
        import bamnostic
        from bamnostic.sam import _RecordSource

        for entry in entries:
            for record in self._slice_records(entry):
                yield bamnostic.AlignedSegment(_RecordSource(self, record))

    def fetch(
        self,
        contig=None,
        start=None,
        stop=None,
        region=None,
        tid=None,
        until_eof=False,
        multiple_iterators=False,
        reference=None,
        end=None,
        one_based=False,
    ):
        """Yield the reads that overlap a region, using the CRAI index.

        The arguments and behavior match :py:meth:`bamnostic.bam.BamReader.fetch`:
        a read is returned when it starts before `stop` and its alignment ends
        after `start`, and ``'*'`` returns the unplaced reads.

        Args:
            contig (str): name of reference/contig
            start (int): start position of region of interest (0-based)
            stop (int): stop position of region of interest (0-based)
            region (str): SAM region formatted string
            tid (int): the refID or target id of a reference/contig
            until_eof (bool): yield every read from the first overlapping one to the end
            multiple_iterators (bool): read through a separate file handle
            reference (str): synonym for `contig`
            end (int): synonym for `stop`
            one_based (bool): read the start of a SAM region string as 1-based

        Yields:
            :py:class:`bamnostic.AlignedSegment`: reads over the region of interest

        Raises:
            ValueError: if there is no index or the region is malformed
            KeyError: if the reference is not in the header
        """
        if start is not None and start == stop:
            return
        if not self._random_access:
            raise ValueError(
                'Random access not available due to lack of index file'
            )
        if multiple_iterators:
            for read in self._independent_fetch(
                contig=contig,
                start=start,
                stop=stop,
                region=region,
                tid=tid,
                until_eof=until_eof,
                reference=reference,
                end=end,
                one_based=one_based,
            ):
                yield read
            return
        if self._is_unplaced_request(contig, reference, region, tid):
            for read in self._reads_in_slices(self._index.unplaced_slices()):
                if read.refID == -1:
                    yield read
            return
        query = self._resolve_region(
            contig=contig,
            start=start,
            stop=stop,
            region=region,
            tid=tid,
            reference=reference,
            end=end,
            one_based=one_based,
        )
        self._validate_query(query, tid)
        if query.start == query.stop:
            return
        entries = self._index.query(query.tid, query.start, query.stop)
        if until_eof and entries:
            first = self._index.entries.index(entries[0])
            entries = self._index._unique_slices(self._index.entries[first:])
        started = False
        for read in self._reads_in_slices(entries):
            overlaps = (
                read.refID == query.tid
                and read.pos < query.stop
                and _alignment_end(read) > query.start
            )
            if until_eof:
                started = started or overlaps
                if started:
                    yield read
            elif overlaps:
                yield read

    def head(self, n=5, multiple_iterators=False):
        """List the first `n` reads without moving the current position.

        Args:
            n (int): number of reads (default: 5)
            multiple_iterators (bool): kept for compatibility; a separate pass over
                the file is always used

        Returns:
            list of :py:class:`bamnostic.AlignedSegment`: the first `n` reads
        """
        import bamnostic
        from bamnostic.sam import _RecordSource

        position = self._handle.tell()
        try:
            reads = []
            for record in self._bam_records():
                if len(reads) == n:
                    break
                reads.append(
                    bamnostic.AlignedSegment(_RecordSource(self, record))
                )
            return reads
        finally:
            self._handle.seek(position)

    def _bam_records(self):
        """Yield every record of the file as BAM record bytes, in file order."""
        from bamnostic.cram_encodings import CompressionHeader

        for _, blocks in self.containers():
            if not blocks or blocks[0].content_type != 1:
                raise ValueError(
                    'CRAM container does not start with a compression header'
                )
            compression = CompressionHeader(blocks[0].data)
            index = 1
            while index < len(blocks):
                slice_block = blocks[index]
                if slice_block.content_type != 2:
                    raise ValueError('Expected a CRAM slice header block')
                slice_header = SliceHeader(
                    slice_block.data, self.major_version
                )
                data_blocks = blocks[
                    index + 1 : index + 1 + slice_header.block_count
                ]
                index += 1 + slice_header.block_count
                decoder = _SliceDecoder(
                    self, compression, slice_header, data_blocks
                )
                for record in decoder.bam_records(decoder.decode()):
                    yield record

    def has_eof(self):
        """Check that the file ends with the CRAM EOF container.

        Returns:
            bool: True if the last container is the EOF marker
        """
        position = self._handle.tell()
        try:
            self._handle.seek(self._data_start)
            last = None
            while True:
                header = read_container_header(
                    self._handle, self.major_version
                )
                if header is None:
                    break
                last = header
                self._handle.seek(
                    header.offset + header.header_size + header.length
                )
            return last is not None and last.is_eof
        finally:
            self._handle.seek(position)

    def __iter__(self):
        return self

    def __next__(self):
        """Return the next read.

        Returns:
            :py:class:`bamnostic.AlignedSegment`: the next alignment in the file

        Raises:
            StopIteration: at the end of the file
        """
        import bamnostic
        from bamnostic.sam import _RecordSource

        if self._pending is None:
            self._pending = self._bam_records()
        record = next(self._pending)
        return bamnostic.AlignedSegment(_RecordSource(self, record))

    next = __next__

    def close(self):
        """Close the file and any reference FASTA file."""
        self._handle.close()
        if self._fasta is not None:
            self._fasta.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
