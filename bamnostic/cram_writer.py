# -*- coding: utf-8 -*-
"""Writing CRAM files.

:py:class:`CramWriter` writes CRAM 3.0 (or 3.1) files that htslib, samtools,
pysam and bamnostic can read back without loss. It favours simple, fully
specified choices over the last few percent of compression:

* every data series is stored in its own external block, compressed with gzip
  or rANS 4x8, whichever is smaller for that block;
* with a reference, read bases are stored as differences from it
  (substitutions, insertions, deletions, clips and skips); with
  ``no_ref=True`` they are stored verbatim and no reference is needed to read
  the file;
* mate information is stored with each read ("detached"), which the
  specification permits and which round-trips exactly;
* optional fields are stored verbatim. Reads without ``MD`` or ``NM`` are
  marked (with htslib's ``cF`` tag) so that readers do not generate them;
* coordinate-sorted input is written with one reference per slice, and a
  CRAI index can be written when the file is closed. Once the input is seen to
  be unsorted, later slices hold reads from several references, as htslib does.

Example:
    Convert the packaged example BAM file to CRAM against the packaged reference:

    >>> import os, tempfile, bamnostic
    >>> source = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
    >>> path = os.path.join(tempfile.mkdtemp(), 'example.cram')
    >>> with CramWriter(path, copy_header=source, index=True,
    ...                 reference_filename=bamnostic.example_fasta) as out:
    ...     for read in source:
    ...         out.write(read)
    >>> converted = bamnostic.AlignmentFile(path, 'rc', reference_filename=bamnostic.example_fasta)
    >>> converted.count('chr1'), converted.count('chr2')
    (1464, 1806)

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import
from __future__ import division

import binascii
import gzip
import hashlib
import os
import struct
import zlib

from bamnostic import rans
from bamnostic.cram import write_itf8, write_ltf8
from bamnostic.records import decode_record

try:
    FileExistsError
except NameError:
    FileExistsError = OSError

_CRAM_EOF_3 = binascii.unhexlify(
    '0f000000ffffffff0fe0454f4600000000010005bdd94f00010006060100010001'
    '00ee63014b'
)
_SUBSTITUTION_BASES = 'ACGTN'
_SUBSTITUTION_MATRIX = b'\x1b' * 5

_INTEGER_SERIES = (
    'BF',
    'CF',
    'RI',
    'RL',
    'AP',
    'RG',
    'MF',
    'NS',
    'NP',
    'TS',
    'TL',
    'FN',
    'FP',
    'DL',
    'RS',
    'PD',
    'HC',
    'MQ',
)
_BYTE_SERIES = ('FC', 'BS', 'BA', 'QS')
_ARRAY_SERIES = ('RN', 'IN', 'SC', 'BB')

_CF_QUALITY_ARRAY = 0x1
_CF_DETACHED = 0x2
_CF_NO_SEQUENCE = 0x8

_CONTENT_HEADER, _CONTENT_COMPRESSION, _CONTENT_SLICE = 0, 1, 2
_CONTENT_EXTERNAL, _CONTENT_CORE = 4, 5
_METHOD_RAW, _METHOD_GZIP, _METHOD_RANS4X8 = 0, 1, 4
_QUERY_OPS = frozenset((0, 1, 4, 7, 8))
_REFERENCE_OPS = frozenset((0, 2, 3, 7, 8))


def _series_ids():
    """Assign an external block content ID to every data series."""
    ids = {}
    next_id = 1
    for name in _INTEGER_SERIES + _BYTE_SERIES:
        ids[name] = next_id
        next_id += 1
    for name in _ARRAY_SERIES:
        ids[name] = (next_id, next_id + 1)
        next_id += 2
    return ids


_SERIES_IDS = _series_ids()
_FIRST_TAG_ID = 1000


def _encoding_bytes(codec_id, parameters):
    return write_itf8(codec_id) + write_itf8(len(parameters)) + parameters


def _external(content_id):
    return _encoding_bytes(1, write_itf8(content_id))


def _byte_array_length(length_id, value_id):
    return _encoding_bytes(4, _external(length_id) + _external(value_id))


def _map_bytes(entries):
    body = write_itf8(len(entries)) + b''.join(entries)
    return write_itf8(len(body)) + body


def _block_bytes(method, content_type, content_id, raw, compressed):
    body = (
        struct.pack('<BB', method, content_type)
        + write_itf8(content_id)
        + write_itf8(len(compressed))
        + write_itf8(len(raw))
        + compressed
    )
    return body + struct.pack('<I', zlib.crc32(body) & 0xFFFFFFFF)


def _compressed_block(content_type, content_id, raw, level):
    """Encode a block with whichever of raw, gzip and rANS 4x8 is smallest."""
    raw = bytes(raw)
    candidates = [(_METHOD_RAW, raw)]
    if len(raw) > 32:
        compressor = zlib.compressobj(level, zlib.DEFLATED, 31)
        candidates.append(
            (_METHOD_GZIP, compressor.compress(raw) + compressor.flush())
        )
        candidates.append((_METHOD_RANS4X8, rans.rans4x8_encode(raw, order=0)))
        candidates.append((_METHOD_RANS4X8, rans.rans4x8_encode(raw, order=1)))
    method, compressed = min(
        candidates, key=lambda candidate: len(candidate[1])
    )
    return _block_bytes(method, content_type, content_id, raw, compressed)


def _container_header(
    length,
    reference_id,
    start,
    span,
    record_count,
    record_counter,
    base_count,
    block_count,
    landmarks,
):
    body = (
        struct.pack('<i', length)
        + write_itf8(reference_id)
        + write_itf8(start)
        + write_itf8(span)
        + write_itf8(record_count)
        + write_ltf8(record_counter)
        + write_ltf8(base_count)
        + write_itf8(block_count)
        + write_itf8(len(landmarks))
        + b''.join(write_itf8(landmark) for landmark in landmarks)
    )
    return body + struct.pack('<I', zlib.crc32(body) & 0xFFFFFFFF)


def _substitution_code(reference_base, read_base):
    """Return the BS code for a read base against a reference base, or None if impossible."""
    row = reference_base if reference_base in 'ACGT' else 'N'
    alternatives = [base for base in _SUBSTITUTION_BASES if base != row]
    return alternatives.index(read_base) if read_base in alternatives else None


class _SliceBuilder(object):
    """Collects the encoded data series of the records in one slice."""

    def __init__(self, reference_id, record_counter, multi_reference=False):
        self.reference_id = reference_id
        self.multi_reference = multi_reference
        self.record_counter = record_counter
        self.records = 0
        self.base_count = 0
        self.positions = []
        self.spans = {}
        self.streams = {}
        self.tag_lines = []
        self.tag_ids = {}

    def stream(self, content_id):
        stream = self.streams.get(content_id)
        if stream is None:
            stream = self.streams[content_id] = bytearray()
        return stream

    def integer(self, series, value):
        self.stream(_SERIES_IDS[series]).extend(write_itf8(value))

    def byte(self, series, value):
        self.stream(_SERIES_IDS[series]).append(value)

    def bytes_(self, series, data):
        self.stream(_SERIES_IDS[series]).extend(data)

    def array(self, series, data):
        length_id, value_id = _SERIES_IDS[series]
        self.stream(length_id).extend(write_itf8(len(data)))
        self.stream(value_id).extend(data)

    def add_position(self, reference_id, position, alignment_end):
        """Record a read's reference and 1-based start and end for AP, RI and the index."""
        self.positions.append((reference_id, position))
        if reference_id >= 0:
            start, end = self.spans.get(
                reference_id, (position, alignment_end)
            )
            self.spans[reference_id] = (
                min(start, position),
                max(end, alignment_end),
            )
        else:
            self.spans.setdefault(-1, (0, 0))

    def last_position(self):
        return self.positions[-1][1] if self.positions else None

    def tag_line(self, keys):
        keys = tuple(keys)
        if keys not in self.tag_lines:
            self.tag_lines.append(keys)
        return self.tag_lines.index(keys)

    def tag_value(self, key, value):
        ids = self.tag_ids.get(key)
        if ids is None:
            first = _FIRST_TAG_ID + 2 * len(self.tag_ids)
            ids = self.tag_ids[key] = (first, first + 1)
        self.stream(ids[0]).extend(write_itf8(len(value)))
        self.stream(ids[1]).extend(value)


class CramWriter(object):
    """Writer for CRAM files.

    Args:
        filepath_or_object (str | file): path or binary file object to write to
        mode (str): ``'wc'`` to create or overwrite, ``'xc'`` to refuse an existing file
            (default: ``'wc'``)
        reference_filename (str): FASTA file of the reference the reads are aligned to
        header (str | bytes): SAM header text
        reference_names (list of str): reference names, added as ``@SQ`` lines if the
            header has none
        reference_lengths (list of int): reference lengths, matching `reference_names`
        copy_header (str | reader): copy the header from another SAM, BAM or CRAM file
        version (str): ``'3.0'`` (default) or ``'3.1'``
        records_per_slice (int): maximum number of reads in each slice (default: 10000)
        no_ref (bool): store bases verbatim so that no reference is needed (default: False)
        index (bool): write a ``.crai`` index next to the file when it is closed
            (default: False; needs a path, and coordinate-sorted input to be useful)
        compresslevel (int): gzip compression level for the blocks (default: 6)

    Raises:
        ValueError: if no reference is given and `no_ref` is False, or the version is unknown
        FileExistsError: in mode ``'xc'`` if the file exists (``OSError`` on Python 2)
    """

    def __init__(
        self,
        filepath_or_object,
        mode='wc',
        reference_filename=None,
        header='',
        reference_names=None,
        reference_lengths=None,
        copy_header=None,
        version='3.0',
        records_per_slice=10000,
        no_ref=False,
        index=False,
        compresslevel=6,
    ):
        if version not in ('3.0', '3.1'):
            raise ValueError(
                "CRAM version must be '3.0' or '3.1', not {!r}".format(version)
            )
        if not no_ref and not reference_filename:
            raise ValueError(
                'Writing CRAM needs reference_filename, or no_ref=True'
            )
        if hasattr(os, 'fspath') and not hasattr(filepath_or_object, 'write'):
            filepath_or_object = os.fspath(filepath_or_object)
        if hasattr(filepath_or_object, 'write'):
            self._handle = filepath_or_object
            self._path = None
        else:
            if 'x' in mode and os.path.exists(filepath_or_object):
                raise FileExistsError(
                    '{} already exists'.format(filepath_or_object)
                )
            self._handle = open(filepath_or_object, 'wb')
            self._path = filepath_or_object
        self.text = self._header_text(
            header, reference_names, reference_lengths, copy_header
        )
        sequences = [
            line for line in self.text.splitlines() if line.startswith('@SQ\t')
        ]
        self.references = []
        for line in sequences:
            fields = dict(
                field.split(':', 1)
                for field in line.split('\t')[1:]
                if ':' in field
            )
            self.references.append((fields['SN'], int(fields['LN'])))
        self.ref2tid = dict(
            (name, index) for index, (name, _) in enumerate(self.references)
        )
        self._no_ref = no_ref
        self._fasta = None
        if not no_ref:
            from bamnostic.fasta import FastaFile

            self._fasta = FastaFile(reference_filename)
        self._reference_cache = []
        self._multi_reference = False
        self._minor_version = int(version.split('.')[1])
        self._records_per_slice = records_per_slice
        self._compresslevel = compresslevel
        self._write_index = index
        self._index_entries = []
        self._record_counter = 0
        self._slice = None
        self._closed = False
        self._write_file_definition()
        self._write_header_container()

    @staticmethod
    def _header_text(header, reference_names, reference_lengths, copy_header):
        from bamnostic.sam import SamWriter

        return SamWriter._header_text(
            header, reference_names, reference_lengths, copy_header
        )

    def _write_file_definition(self):
        name = os.path.basename(self._path or 'bamnostic').encode('utf-8')[:20]
        self._handle.write(
            b'CRAM'
            + struct.pack('<BB', 3, self._minor_version)
            + name
            + b'\x00' * (20 - len(name))
        )

    def _write_header_container(self):
        text = self.text.encode('utf-8')
        raw = struct.pack('<i', len(text)) + text
        block = _block_bytes(_METHOD_RAW, _CONTENT_HEADER, 0, raw, raw)
        self._handle.write(
            _container_header(len(block), 0, 0, 0, 0, 0, 0, 1, [0]) + block
        )

    _REFERENCE_CACHE_SIZE = 4

    def _reference_bases(self, reference_id):
        """Return the upper-case bases of a reference, keeping the last few used in memory."""
        for cached_id, cached in self._reference_cache:
            if cached_id == reference_id:
                return cached
        name = self.references[reference_id][0]
        if name not in self._fasta:
            raise ValueError(
                'Reference {} is not in {}'.format(name, self._fasta.filename)
            )
        bases = self._fasta.fetch(name).upper()
        self._reference_cache = (
            [(reference_id, bases)] + self._reference_cache
        )[: self._REFERENCE_CACHE_SIZE]
        return bases

    def write(self, read):
        """Add one read to the file.

        Args:
            read (:py:class:`bamnostic.AlignedSegment` | bytes): a read, or a complete
                binary BAM record (starting with its ``block_size``)

        Raises:
            ValueError: if the writer is closed or the read's reference is unknown
        """
        if self._closed:
            raise ValueError('CramWriter is closed')
        record = decode_record(
            bytes(read._raw_stream)
            if hasattr(read, '_raw_stream')
            else bytes(read)
        )
        reference_id = (
            record.reference_id
            if record.reference_id < len(self.references)
            else -1
        )
        position = record.position + 1
        current = self._slice
        if current is not None:
            if current.records >= self._records_per_slice:
                self._flush_slice()
            elif (
                not current.multi_reference
                and current.reference_id != reference_id
            ):
                moving_backwards = current.reference_id == -1 or (
                    reference_id != -1 and reference_id < current.reference_id
                )
                self._multi_reference = (
                    self._multi_reference or moving_backwards
                )
                self._flush_slice()
            elif (
                not current.multi_reference
                and reference_id >= 0
                and position < current.last_position()
            ):
                self._multi_reference = True
                self._flush_slice()
        if self._slice is None:
            self._slice = _SliceBuilder(
                -2 if self._multi_reference else reference_id,
                self._record_counter,
                self._multi_reference,
            )
        self._add_record(self._slice, record, reference_id)
        self._record_counter += 1

    def _add_record(self, builder, record, reference_id):
        unmapped = bool(record.flag & 0x4)
        query_length = sum(
            length for op, length in record.cigar if op in _QUERY_OPS
        )
        read_length = (
            len(record.sequence)
            if record.sequence
            else (0 if unmapped else query_length)
        )
        position = record.position + 1
        reference_span = sum(
            length for op, length in record.cigar if op in _REFERENCE_OPS
        )
        alignment_end = (
            position if unmapped else position + max(reference_span, 1) - 1
        )
        builder.add_position(reference_id, position, alignment_end)
        cram_flags = _CF_DETACHED
        if record.qualities is not None:
            cram_flags |= _CF_QUALITY_ARRAY
        if not unmapped and not record.sequence:
            cram_flags |= _CF_NO_SEQUENCE
        builder.integer('BF', record.flag)
        builder.integer('CF', cram_flags)
        if builder.multi_reference:
            builder.integer('RI', reference_id)
        builder.integer('RL', read_length)
        builder.integer('RG', -1)
        builder.array('RN', record.read_name)
        builder.integer(
            'MF',
            (1 if record.flag & 0x20 else 0) | (2 if record.flag & 0x8 else 0),
        )
        builder.integer('NS', record.mate_reference_id)
        builder.integer('NP', record.mate_position + 1)
        builder.integer('TS', record.template_length)
        tags = list(record.tags)
        if not unmapped and not self._no_ref and reference_id >= 0:
            names = set(key[:2] for key, _ in tags)
            suppress = (1 if b'MD' not in names else 0) | (
                2 if b'NM' not in names else 0
            )
            if suppress:
                tags.append((b'cFC', struct.pack('<B', suppress)))
        builder.integer('TL', builder.tag_line([key for key, _ in tags]))
        for key, value in tags:
            builder.tag_value(key, value)
        if unmapped:
            if read_length:
                builder.bytes_('BA', record.sequence.encode('ascii'))
        else:
            self._add_features(builder, record, reference_id)
            builder.integer('MQ', record.mapping_quality)
        if record.qualities is not None:
            builder.bytes_('QS', record.qualities)
        builder.records += 1
        builder.base_count += read_length

    def _add_features(self, builder, record, reference_id):
        """Encode the read's CIGAR and bases as CRAM read features."""
        features = []
        sequence = record.sequence
        use_reference = not self._no_ref and reference_id >= 0
        reference = (
            self._reference_bases(reference_id) if use_reference else ''
        )
        read_position = 1
        reference_position = record.position
        for op, length in record.cigar:
            if op in (0, 7, 8):
                if sequence:
                    if use_reference:
                        self._match_features(
                            features,
                            sequence,
                            read_position,
                            reference,
                            reference_position,
                            length,
                        )
                    else:
                        features.append(
                            (
                                'b',
                                read_position,
                                sequence[
                                    read_position
                                    - 1 : read_position
                                    - 1
                                    + length
                                ],
                            )
                        )
                read_position += length
                reference_position += length
            elif op in (1, 4):
                bases = (
                    sequence[read_position - 1 : read_position - 1 + length]
                    if sequence
                    else 'N' * length
                )
                features.append(
                    ('I' if op == 1 else 'S', read_position, bases)
                )
                read_position += length
            elif op == 2:
                features.append(('D', read_position, length))
                reference_position += length
            elif op == 3:
                features.append(('N', read_position, length))
                reference_position += length
            elif op == 5:
                features.append(('H', read_position, length))
            elif op == 6:
                features.append(('P', read_position, length))
        builder.integer('FN', len(features))
        previous = 0
        for code, position, data in features:
            builder.byte('FC', ord(code))
            builder.integer('FP', position - previous)
            previous = position
            if code == 'X':
                builder.byte('BS', data)
            elif code in ('I', 'S', 'b'):
                builder.array(
                    {'I': 'IN', 'S': 'SC', 'b': 'BB'}[code],
                    data.encode('ascii'),
                )
            else:
                builder.integer(
                    {'D': 'DL', 'N': 'RS', 'H': 'HC', 'P': 'PD'}[code], data
                )

    @staticmethod
    def _match_features(
        features,
        sequence,
        read_position,
        reference,
        reference_position,
        length,
    ):
        """Describe the bases of an alignment match as differences from the reference."""
        verbatim_start = None
        for offset in range(length):
            read_base = sequence[read_position - 1 + offset]
            index = reference_position + offset
            reference_base = (
                reference[index] if index < len(reference) else 'N'
            )
            if read_base == '=':
                read_base = reference_base
            code = None
            if read_base != reference_base:
                code = _substitution_code(reference_base, read_base)
            needs_verbatim = read_base != reference_base and code is None
            if verbatim_start is not None and not needs_verbatim:
                features.append(
                    (
                        'b',
                        read_position + verbatim_start,
                        sequence[
                            read_position
                            - 1
                            + verbatim_start : read_position
                            - 1
                            + offset
                        ],
                    )
                )
                verbatim_start = None
            if needs_verbatim:
                if verbatim_start is None:
                    verbatim_start = offset
            elif code is not None:
                features.append(('X', read_position + offset, code))
        if verbatim_start is not None:
            features.append(
                (
                    'b',
                    read_position + verbatim_start,
                    sequence[
                        read_position
                        - 1
                        + verbatim_start : read_position
                        - 1
                        + length
                    ],
                )
            )

    def _compression_header(self, builder):
        preservation = [
            b'RN' + b'\x01',
            b'AP' + b'\x01',
            b'RR' + (b'\x00' if self._no_ref else b'\x01'),
            b'SM' + _SUBSTITUTION_MATRIX,
        ]
        dictionary = b''.join(
            b''.join(keys) + b'\x00' for keys in builder.tag_lines
        )
        preservation.append(b'TD' + write_itf8(len(dictionary)) + dictionary)
        series = []
        for name in _INTEGER_SERIES + _BYTE_SERIES:
            series.append(name.encode('ascii') + _external(_SERIES_IDS[name]))
        for name in _ARRAY_SERIES:
            series.append(
                name.encode('ascii') + _byte_array_length(*_SERIES_IDS[name])
            )
        tags = []
        for key, (length_id, value_id) in sorted(builder.tag_ids.items()):
            key_value = (
                (bytearray(key)[0] << 16)
                | (bytearray(key)[1] << 8)
                | bytearray(key)[2]
            )
            tags.append(
                write_itf8(key_value) + _byte_array_length(length_id, value_id)
            )
        return _map_bytes(preservation) + _map_bytes(series) + _map_bytes(tags)

    def _flush_slice(self):
        builder = self._slice
        self._slice = None
        if builder is None or builder.records == 0:
            return
        reference_id = builder.reference_id
        if reference_id >= 0:
            first, last = builder.spans[reference_id]
            start, span = first, last - first + 1
        else:
            start, span = 0, 0
        previous = start
        positions = builder.stream(_SERIES_IDS['AP'])
        for _, position in builder.positions:
            positions.extend(write_itf8(position - previous))
            previous = position
        md5 = b'\x00' * 16
        if reference_id >= 0 and not self._no_ref:
            reference = self._reference_bases(reference_id)
            md5 = hashlib.md5(
                reference[start - 1 : start - 1 + span].encode('ascii')
            ).digest()
        content_ids = sorted(builder.streams)
        data_blocks = [_block_bytes(_METHOD_RAW, _CONTENT_CORE, 0, b'', b'')]
        data_blocks.extend(
            _compressed_block(
                _CONTENT_EXTERNAL,
                content_id,
                builder.streams[content_id],
                self._compresslevel,
            )
            for content_id in content_ids
        )
        block_content_ids = [0] + content_ids
        slice_header = (
            write_itf8(reference_id)
            + write_itf8(start)
            + write_itf8(span)
            + write_itf8(builder.records)
            + write_ltf8(builder.record_counter)
            + write_itf8(len(data_blocks))
            + write_itf8(len(block_content_ids))
            + b''.join(
                write_itf8(content_id) for content_id in block_content_ids
            )
            + write_itf8(-1)
            + md5
        )
        compression_header = self._compression_header(builder)
        compression_block = _block_bytes(
            _METHOD_RAW,
            _CONTENT_COMPRESSION,
            0,
            compression_header,
            compression_header,
        )
        slice_block = _block_bytes(
            _METHOD_RAW, _CONTENT_SLICE, 0, slice_header, slice_header
        )
        body = compression_block + slice_block + b''.join(data_blocks)
        container_offset = self._handle.tell() if self._path else None
        self._handle.write(
            _container_header(
                len(body),
                reference_id,
                start,
                span,
                builder.records,
                builder.record_counter,
                builder.base_count,
                2 + len(data_blocks),
                [len(compression_block)],
            )
            + body
        )
        if container_offset is not None:
            slice_size = len(slice_block) + sum(
                len(block) for block in data_blocks
            )
            for indexed_id in sorted(
                builder.spans, key=lambda value: (value < 0, value)
            ):
                first, last = builder.spans[indexed_id]
                indexed_span = last - first + 1 if indexed_id >= 0 else 0
                self._index_entries.append(
                    (
                        indexed_id,
                        first,
                        indexed_span,
                        container_offset,
                        len(compression_block),
                        slice_size,
                    )
                )

    def close(self):
        """Write any buffered reads and the EOF container, then close the file.

        When `index` was requested, the CRAI index is written to ``<file>.crai``.
        """
        if self._closed:
            return
        self._flush_slice()
        self._handle.write(_CRAM_EOF_3)
        self._handle.flush()
        if self._path is not None:
            self._handle.close()
            if self._write_index:
                self._write_crai(self._path + '.crai')
        if self._fasta is not None:
            self._fasta.close()
        self._closed = True

    def _write_crai(self, path):
        lines = ''.join(
            '{}\t{}\t{}\t{}\t{}\t{}\n'.format(*entry)
            for entry in self._index_entries
        )
        with open(path, 'wb') as handle:
            with gzip.GzipFile(fileobj=handle, mode='wb') as compressed:
                compressed.write(lines.encode('ascii'))

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
