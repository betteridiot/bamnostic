# -*- coding: utf-8 -*-
"""Conversion of SAM text records into BAM binary records.

bamnostic represents every alignment as an :py:class:`bamnostic.AlignedSegment`,
which is built from the binary record layout described in the `SAM
specification`_ (section 4.2). Reading SAM (and later CRAM) therefore works by
encoding each record into that layout first, so that every read, whatever file
it came from, has the same attributes and methods.

The encoding follows htslib's choices so that the bytes match what
``samtools view -b`` produces: integer tags use the smallest type that holds
the value, CIGARs with more than 65,535 operations are moved to a ``CG`` tag,
and the ``bin`` field is computed from the alignment span.

Example:
    >>> line = 'read1\\t0\\tchr1\\t100\\t60\\t3M\\t*\\t0\\t0\\tACG\\tIII\\tNM:i:0'
    >>> record = encode_sam_record(line, {'chr1': 0})
    >>> len(record)
    55

.. _SAM specification: https://samtools.github.io/hts-specs/SAMv1.pdf

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import
from __future__ import division

import re
import struct

_CIGAR_OPERATIONS = 'MIDNSHP=X'
_CIGAR_PATTERN = re.compile(r'(\d+)([MIDNSHP=X])')
_REFERENCE_CONSUMING_OPS = frozenset('MDN=X')
_QUERY_CONSUMING_OPS = frozenset('MIS=X')
_SEQUENCE_CODES = dict(
    (base, code) for code, base in enumerate('=ACMGRSVTWYHKDBN')
)
_MAX_CIGAR_OPERATIONS = 0xFFFF
_UNMAPPED_BIN = 4680
_ARRAY_FORMATS = {
    'c': 'b',
    'C': 'B',
    's': 'h',
    'S': 'H',
    'i': 'i',
    'I': 'I',
    'f': 'f',
}
_FIXED_RECORD = struct.Struct('<iiBBHHHiiii')


def reg2bin(start, end):
    """Compute the BAI bin of a zero-based, half-open interval.

    Args:
        start (int): zero-based start
        end (int): exclusive end

    Returns:
        int: the bin number, as stored in BAM records

    Examples:
        >>> reg2bin(0, 1)
        4681
        >>> reg2bin(-1, 0)
        4680
    """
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


def parse_cigar_string(cigar_string):
    """Split a CIGAR string into ``(operation_code, length)`` pairs.

    Args:
        cigar_string (str): SAM CIGAR text, or ``'*'``

    Returns:
        list of tuple: operation codes (0 to 8, in ``MIDNSHP=X`` order) and lengths

    Raises:
        ValueError: if the text is not a valid CIGAR string

    Examples:
        >>> parse_cigar_string('5S10M2I3D')
        [(4, 5), (0, 10), (1, 2), (2, 3)]
        >>> parse_cigar_string('*')
        []
    """
    if cigar_string == '*':
        return []
    operations = _CIGAR_PATTERN.findall(cigar_string)
    if (
        ''.join(length + operation for length, operation in operations)
        != cigar_string
    ):
        raise ValueError('Invalid CIGAR string: {}'.format(cigar_string))
    return [
        (_CIGAR_OPERATIONS.index(operation), int(length))
        for length, operation in operations
    ]


def _integer_tag_type(value):
    """Pick the smallest BAM integer type for a value, as htslib does."""
    if value < 0:
        if value >= -0x80:
            return 'c'
        if value >= -0x8000:
            return 's'
        if value >= -0x80000000:
            return 'i'
    else:
        if value <= 0xFF:
            return 'C'
        if value <= 0xFFFF:
            return 'S'
        if value <= 0xFFFFFFFF:
            return 'I'
    raise ValueError(
        'Integer tag value {} does not fit in 32 bits'.format(value)
    )


def encode_tag(tag, value_type, value_text):
    """Encode one optional field from its SAM text form.

    Args:
        tag (str): two-character tag name
        value_type (str): SAM type letter (``A``, ``i``, ``f``, ``Z``, ``H`` or ``B``)
        value_text (str): the value as written in SAM

    Returns:
        bytes: the binary tag, including its name and type

    Raises:
        ValueError: if the type is unknown or the value is malformed

    Examples:
        >>> encode_tag('NM', 'i', '3')
        b'NMC\\x03'
        >>> encode_tag('XB', 'B', 'c,1,-2')
        b'XBBc\\x02\\x00\\x00\\x00\\x01\\xfe'
    """
    name = tag.encode('ascii')
    if len(name) != 2:
        raise ValueError(
            'Tag names must have two characters: {!r}'.format(tag)
        )
    if value_type == 'A':
        if len(value_text) != 1:
            raise ValueError(
                'Type A tags hold one character: {!r}'.format(value_text)
            )
        return name + b'A' + value_text.encode('latin_1')
    if value_type == 'i':
        value = int(value_text)
        integer_type = _integer_tag_type(value)
        return (
            name
            + integer_type.encode('ascii')
            + struct.pack('<' + _ARRAY_FORMATS[integer_type], value)
        )
    if value_type == 'f':
        return name + b'f' + struct.pack('<f', float(value_text))
    if value_type in ('Z', 'H'):
        return (
            name
            + value_type.encode('ascii')
            + value_text.encode('latin_1')
            + b'\x00'
        )
    if value_type == 'B':
        parts = value_text.split(',')
        array_type = parts[0]
        if array_type not in _ARRAY_FORMATS:
            raise ValueError(
                'Unknown B array subtype: {!r}'.format(array_type)
            )
        converter = float if array_type == 'f' else int
        values = [converter(part) for part in parts[1:]]
        return (
            name
            + b'B'
            + array_type.encode('ascii')
            + struct.pack('<i', len(values))
            + struct.pack(
                '<{}{}'.format(len(values), _ARRAY_FORMATS[array_type]),
                *values
            )
        )
    raise ValueError('Unknown tag type: {!r}'.format(value_type))


def _pack_sequence(sequence):
    codes = bytearray(
        _SEQUENCE_CODES.get(base, 15) for base in sequence.upper()
    )
    if len(codes) % 2:
        codes.append(0)
    return bytes(
        bytearray(
            (codes[index] << 4) | codes[index + 1]
            for index in range(0, len(codes), 2)
        )
    )


def encode_sam_record(line, reference_ids):
    """Encode one SAM alignment line as a BAM record.

    Args:
        line (str): a SAM alignment line, with or without its trailing newline
        reference_ids (dict): reference name to reference ID (the header's order)

    Returns:
        bytes: the binary record, starting with its 4-byte ``block_size``

    Raises:
        ValueError: if the line has fewer than 11 fields or a field is malformed
        KeyError: if RNAME or RNEXT is not one of `reference_ids`
    """
    fields = line.rstrip('\r\n').split('\t')
    if len(fields) < 11:
        raise ValueError(
            'SAM records need 11 mandatory fields, found {}'.format(
                len(fields)
            )
        )
    (
        read_name,
        flag,
        reference_name,
        position,
        mapping_quality,
        cigar_text,
        mate_reference_name,
        mate_position,
        template_length,
        sequence,
        qualities,
    ) = fields[:11]

    reference_id = (
        -1 if reference_name == '*' else reference_ids[reference_name]
    )
    if mate_reference_name == '=':
        mate_reference_id = reference_id
    elif mate_reference_name == '*':
        mate_reference_id = -1
    else:
        mate_reference_id = reference_ids[mate_reference_name]
    zero_based_position = int(position) - 1
    cigar = parse_cigar_string(cigar_text)
    sequence = '' if sequence == '*' else sequence
    sequence_length = len(sequence)
    if qualities == '*':
        quality_bytes = b'\xff' * sequence_length
    else:
        if len(qualities) != sequence_length:
            raise ValueError(
                'SEQ and QUAL lengths differ for read {}'.format(read_name)
            )
        quality_bytes = bytes(
            bytearray(ord(character) - 33 for character in qualities)
        )

    tags = b''.join(
        encode_tag(*field.split(':', 2)) for field in fields[11:] if field
    )
    return encode_record(
        read_name.encode('ascii'),
        int(flag),
        reference_id,
        zero_based_position,
        int(mapping_quality),
        cigar,
        mate_reference_id,
        int(mate_position) - 1,
        int(template_length),
        sequence,
        quality_bytes,
        tags,
    )


def encode_record(
    read_name,
    flag,
    reference_id,
    position,
    mapping_quality,
    cigar,
    mate_reference_id,
    mate_position,
    template_length,
    sequence,
    qualities=None,
    tags=b'',
):
    """Encode alignment fields as a BAM record.

    Args:
        read_name (bytes): the read name, without a terminating NUL
        flag (int): SAM flag
        reference_id (int): reference ID, or -1
        position (int): zero-based leftmost position, or -1
        mapping_quality (int): MAPQ
        cigar (list of tuple): ``(operation_code, length)`` pairs
        mate_reference_id (int): mate reference ID, or -1
        mate_position (int): zero-based mate position, or -1
        template_length (int): TLEN
        sequence (str | bytes): bases, or an empty value when SEQ is ``*``
        qualities (bytes): raw Phred values, one per base, or None for QUAL ``*``
        tags (bytes): optional fields already in BAM binary form

    Returns:
        bytes: the binary record, starting with its 4-byte ``block_size``

    Raises:
        ValueError: if the name is too long or the qualities do not match the sequence
    """
    if isinstance(sequence, bytes):
        sequence = sequence.decode('ascii')
    sequence_length = len(sequence)
    if qualities is None:
        qualities = b'\xff' * sequence_length
    elif len(qualities) != sequence_length:
        raise ValueError(
            'Expected {} quality values, got {}'.format(
                sequence_length, len(qualities)
            )
        )
    reference_span = sum(
        length
        for code, length in cigar
        if _CIGAR_OPERATIONS[code] in _REFERENCE_CONSUMING_OPS
    )
    if position < 0:
        bin_number = _UNMAPPED_BIN
    else:
        bin_number = reg2bin(position, position + max(reference_span, 1))
    if len(cigar) > _MAX_CIGAR_OPERATIONS:
        long_cigar = ','.join(
            str((length << 4) | code) for code, length in cigar
        )
        tags = bytes(tags) + encode_tag('CG', 'B', 'I,' + long_cigar)
        cigar = [(4, sequence_length), (3, reference_span)]
    name_bytes = bytes(read_name) + b'\x00'
    if len(name_bytes) > 255:
        raise ValueError(
            'Read names are limited to 254 characters: {!r}'.format(read_name)
        )
    body = b''.join(
        [
            _FIXED_RECORD.pack(
                reference_id,
                position,
                len(name_bytes),
                mapping_quality,
                bin_number,
                len(cigar),
                flag,
                sequence_length,
                mate_reference_id,
                mate_position,
                template_length,
            ),
            name_bytes,
            struct.pack(
                '<{}I'.format(len(cigar)),
                *[(length << 4) | code for code, length in cigar]
            ),
            _pack_sequence(sequence),
            bytes(qualities),
            bytes(tags),
        ]
    )
    return struct.pack('<i', len(body)) + body


_TAG_VALUE_SIZES = {
    'A': 1,
    'c': 1,
    'C': 1,
    's': 2,
    'S': 2,
    'i': 4,
    'I': 4,
    'f': 4,
}
_ARRAY_ELEMENT_SIZES = {'c': 1, 'C': 1, 's': 2, 'S': 2, 'i': 4, 'I': 4, 'f': 4}
_SEQUENCE_ALPHABET = '=ACMGRSVTWYHKDBN'


class DecodedRecord(object):
    """The fields of one BAM record, with optional fields kept in binary form.

    Attributes:
        read_name (bytes): read name without its terminating NUL
        flag (int): SAM flag
        reference_id (int): reference ID, or -1
        position (int): zero-based leftmost position, or -1
        mapping_quality (int): MAPQ
        cigar (list of tuple): ``(operation_code, length)`` pairs (a ``CG`` tag is
            expanded into the real CIGAR)
        mate_reference_id (int): mate reference ID, or -1
        mate_position (int): zero-based mate position, or -1
        template_length (int): TLEN
        sequence (str): the bases, or an empty string for SEQ ``*``
        qualities (bytes | None): raw Phred values, or None for QUAL ``*``
        tags (list of tuple): ``(key, value)`` where ``key`` is the 3-byte tag name and
            type and ``value`` the binary value as stored in BAM
    """

    __slots__ = [
        'read_name',
        'flag',
        'reference_id',
        'position',
        'mapping_quality',
        'cigar',
        'mate_reference_id',
        'mate_position',
        'template_length',
        'sequence',
        'qualities',
        'tags',
    ]


def split_tags(data):
    """Split binary BAM optional fields into ``(key, value)`` pairs.

    Args:
        data (bytes): the optional fields of a BAM record

    Returns:
        list of tuple: 3-byte keys (name and type) and their binary values

    Raises:
        ValueError: if a field has an unknown type or runs past the end of the data

    Example:
        >>> split_tags(encode_tag('NM', 'i', '2') + encode_tag('XS', 'Z', 'hi'))
        [(b'NMC', b'\\x02'), (b'XSZ', b'hi\\x00')]
    """
    data = bytes(data)
    tags = []
    position = 0
    while position < len(data):
        if position + 3 > len(data):
            raise ValueError('Truncated BAM optional field')
        key = data[position : position + 3]
        value_type = key[2:3].decode('ascii')
        start = position + 3
        if value_type in _TAG_VALUE_SIZES:
            end = start + _TAG_VALUE_SIZES[value_type]
        elif value_type in ('Z', 'H'):
            end = data.find(b'\x00', start)
            if end == -1:
                raise ValueError('Unterminated BAM string field')
            end += 1
        elif value_type == 'B':
            element_type = data[start : start + 1].decode('ascii')
            if element_type not in _ARRAY_ELEMENT_SIZES:
                raise ValueError(
                    'Unknown BAM array subtype {!r}'.format(element_type)
                )
            count = struct.unpack('<i', data[start + 1 : start + 5])[0]
            end = start + 5 + count * _ARRAY_ELEMENT_SIZES[element_type]
        else:
            raise ValueError(
                'Unknown BAM optional field type {!r}'.format(value_type)
            )
        if end > len(data):
            raise ValueError('Truncated BAM optional field')
        tags.append((key, data[start:end]))
        position = end
    return tags


def decode_record(record):
    """Parse one binary BAM record.

    Args:
        record (bytes): the record, starting with its 4-byte ``block_size``

    Returns:
        DecodedRecord: the record's fields

    Raises:
        ValueError: if the record is truncated or malformed

    Example:
        >>> fields = decode_record(encode_sam_record(
        ...     'r1\\t0\\tchr1\\t5\\t60\\t2S3M\\t*\\t0\\t0\\tTTACG\\tIIIII\\tNM:i:1', {'chr1': 0}))
        >>> fields.read_name, fields.position, fields.cigar, fields.sequence
        (b'r1', 4, [(4, 2), (0, 3)], 'TTACG')
    """
    record = bytes(record)
    block_size = struct.unpack('<i', record[:4])[0]
    if block_size + 4 > len(record) or block_size < 32:
        raise ValueError('Truncated BAM record')
    (
        reference_id,
        position,
        name_length,
        mapping_quality,
        _,
        cigar_count,
        flag,
        sequence_length,
        mate_reference_id,
        mate_position,
        template_length,
    ) = _FIXED_RECORD.unpack(record[4:36])
    cursor = 36
    fields = DecodedRecord()
    fields.read_name = record[cursor : cursor + name_length - 1]
    cursor += name_length
    raw_cigar = struct.unpack(
        '<{}I'.format(cigar_count), record[cursor : cursor + 4 * cigar_count]
    )
    cursor += 4 * cigar_count
    packed = bytearray(record[cursor : cursor + (sequence_length + 1) // 2])
    cursor += (sequence_length + 1) // 2
    sequence = []
    for byte in packed:
        sequence.append(_SEQUENCE_ALPHABET[byte >> 4])
        sequence.append(_SEQUENCE_ALPHABET[byte & 0x0F])
    qualities = record[cursor : cursor + sequence_length]
    cursor += sequence_length
    tags = split_tags(record[cursor : block_size + 4])
    cigar = [(operation & 0x0F, operation >> 4) for operation in raw_cigar]
    long_cigar = [value for key, value in tags if key == b'CGB']
    if (
        long_cigar
        and len(cigar) == 2
        and cigar[0] == (4, sequence_length)
        and cigar[1][0] == 3
    ):
        values = long_cigar[0]
        count = struct.unpack('<i', values[1:5])[0]
        cigar = [
            (operation & 0x0F, operation >> 4)
            for operation in struct.unpack(
                '<{}I'.format(count), values[5 : 5 + 4 * count]
            )
        ]
        tags = [(key, value) for key, value in tags if key != b'CGB']
    fields.flag = flag
    fields.reference_id = reference_id
    fields.position = position
    fields.mapping_quality = mapping_quality
    fields.cigar = cigar
    fields.mate_reference_id = mate_reference_id
    fields.mate_position = mate_position
    fields.template_length = template_length
    fields.sequence = ''.join(sequence[:sequence_length])
    fields.qualities = (
        None
        if sequence_length and qualities == b'\xff' * sequence_length
        else qualities
    )
    if not sequence_length:
        fields.qualities = None
    fields.tags = tags
    return fields
