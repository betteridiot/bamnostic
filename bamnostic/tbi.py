# -*- coding: utf-8 -*-
"""Readers for the indexes of bgzipped text files: tabix (TBI), CSI and BAI.

A SAM file compressed with ``bgzip`` can be indexed for random access in
several ways: ``tabix -p sam`` writes a `TBI`_ index, ``tabix --csi -p sam``
writes a `CSI`_ index, and ``samtools index`` writes a BAI index (or CSI with
``-c``). TBI and CSI files are themselves BGZF compressed; BAI files are not. They share the BAI binning
scheme (TBI exactly; CSI generalises it with configurable ``min_shift`` and
``depth``) and both can carry the tabix "meta" block that names the indexed
references and the columns holding the sequence name and positions.

:py:class:`TabixIndex` reads either kind and answers region queries with the
virtual file offset where reading should begin, following the same chunk
selection rules as htslib.

Example:
    >>> index = TabixIndex.from_bytes(build_tbi_bytes(['chr1'], [{}], [[]]))
    >>> index.kind, index.names
    ('tbi', ['chr1'])
    >>> index.query(0, 0, 100) is None
    True

.. _TBI: https://samtools.github.io/hts-specs/tabix.pdf
.. _CSI: https://samtools.github.io/hts-specs/CSIv1.pdf

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import
from __future__ import division

import gzip
import io
import struct

from bamnostic.bai import Unmapped

_TBI_MAGIC = b'TBI\x01'
_CSI_MAGIC = b'CSI\x01'
_BAI_MAGIC = b'BAI\x01'
_LINEAR_SHIFT = 14

FORMAT_GENERIC = 0
FORMAT_SAM = 1
FORMAT_VCF = 2
FORMAT_ZERO_BASED = 0x10000


class ReferenceIndex(object):
    """Binning (and, for TBI, linear) index data for one reference sequence.

    Attributes:
        bins (dict): bin number to a list of ``(chunk_begin, chunk_end)`` virtual offsets
        intervals (list of int): linear index offsets, one per 16 kb window (TBI only)
        bin_offsets (dict): bin number to its smallest record offset (CSI ``loffset`` only)
    """

    __slots__ = ['bins', 'intervals', 'bin_offsets']

    def __init__(self, bins, intervals, bin_offsets=None):
        self.bins = bins
        self.intervals = intervals
        self.bin_offsets = bin_offsets or {}


class TabixIndex(object):
    """A TBI, CSI or BAI index of a bgzipped text file.

    Attributes:
        kind (str): ``'tbi'``, ``'csi'`` or ``'bai'``
        min_shift (int): bits in the smallest bin (14 for TBI)
        depth (int): levels of the binning scheme below the root (5 for TBI)
        file_format (int | None): tabix format code (1 for SAM), if the meta block is present
        column_sequence (int | None): 1-based column of the sequence name
        column_begin (int | None): 1-based column of the start position
        column_end (int | None): 1-based column of the end position, or 0
        meta_char (str | None): leading character of header lines (``'@'`` for SAM)
        skip_lines (int | None): number of leading lines to skip
        names (list of str): reference names in index order (empty if not stored)
        references (list of :py:class:`ReferenceIndex`): one entry per indexed reference
        unmapped (dict): index reference ID to :py:class:`bamnostic.bai.Unmapped` statistics,
            for references whose index holds the optional pseudo-bin
        n_no_coor (int | None): number of unplaced reads, if recorded
    """

    def __init__(self):
        self.kind = None
        self.min_shift = _LINEAR_SHIFT
        self.depth = 5
        self.file_format = None
        self.column_sequence = None
        self.column_begin = None
        self.column_end = None
        self.meta_char = None
        self.skip_lines = None
        self.names = []
        self.references = []
        self.unmapped = {}
        self.n_no_coor = None

    @classmethod
    def from_file(cls, path):
        """Read a TBI or CSI index from disk.

        Args:
            path (str): path to the ``.tbi`` or ``.csi`` file

        Returns:
            TabixIndex: the parsed index

        Raises:
            ValueError: if the file is not a TBI or CSI index
        """
        with open(path, 'rb') as handle:
            return cls.from_bytes(handle.read())

    @classmethod
    def from_bytes(cls, data):
        """Parse a TBI or CSI index from its (BGZF compressed) bytes.

        Args:
            data (bytes): the index file contents

        Returns:
            TabixIndex: the parsed index

        Raises:
            ValueError: if the data is not a TBI or CSI index
        """
        index = cls()
        if data[:4] == _BAI_MAGIC:
            index._parse_bai(data)
            return index
        raw = gzip.GzipFile(fileobj=io.BytesIO(data)).read()
        magic = raw[:4]
        if magic == _TBI_MAGIC:
            index._parse_tbi(raw)
        elif magic == _CSI_MAGIC:
            index._parse_csi(raw)
        else:
            raise ValueError(
                'Not a TBI, CSI or BAI index (magic {!r})'.format(magic)
            )
        return index

    @property
    def pseudo_bin(self):
        """int: bin number of the per-reference statistics pseudo-bin."""
        return ((1 << ((self.depth + 1) * 3)) - 1) // 7 + 1

    def _parse_meta(self, raw, position):
        (
            self.file_format,
            self.column_sequence,
            self.column_begin,
            self.column_end,
            meta,
            self.skip_lines,
            names_length,
        ) = struct.unpack('<7i', raw[position : position + 28])
        self.meta_char = chr(meta)
        position += 28
        names = raw[position : position + names_length].split(b'\x00')
        self.names = [name.decode('utf-8') for name in names if name]
        return position + names_length

    def _parse_bai(self, raw):
        self.kind = 'bai'
        reference_count = struct.unpack('<i', raw[4:8])[0]
        self._parse_linear_indexed_references(raw, 8, reference_count)

    def _parse_tbi(self, raw):
        self.kind = 'tbi'
        reference_count = struct.unpack('<i', raw[4:8])[0]
        position = self._parse_meta(raw, 8)
        self._parse_linear_indexed_references(raw, position, reference_count)

    def _parse_linear_indexed_references(self, raw, position, reference_count):
        for reference_id in range(reference_count):
            bins = {}
            bin_count = struct.unpack('<i', raw[position : position + 4])[0]
            position += 4
            for _ in range(bin_count):
                bin_number, chunk_count = struct.unpack(
                    '<Ii', raw[position : position + 8]
                )
                position += 8
                chunks = [
                    struct.unpack(
                        '<QQ',
                        raw[
                            position + 16 * chunk : position + 16 * chunk + 16
                        ],
                    )
                    for chunk in range(chunk_count)
                ]
                position += 16 * chunk_count
                bins[bin_number] = chunks
            interval_count = struct.unpack('<i', raw[position : position + 4])[
                0
            ]
            position += 4
            intervals = list(
                struct.unpack(
                    '<{}Q'.format(interval_count),
                    raw[position : position + 8 * interval_count],
                )
            )
            position += 8 * interval_count
            self._store_reference(reference_id, bins, intervals)
        self._read_no_coordinate_count(raw, position)

    def _parse_csi(self, raw):
        self.kind = 'csi'
        self.min_shift, self.depth, aux_length = struct.unpack(
            '<3i', raw[4:16]
        )
        position = 16
        if aux_length >= 28:
            self._parse_meta(raw, position)
        position += aux_length
        reference_count = struct.unpack('<i', raw[position : position + 4])[0]
        position += 4
        for reference_id in range(reference_count):
            bins, bin_offsets = {}, {}
            bin_count = struct.unpack('<i', raw[position : position + 4])[0]
            position += 4
            for _ in range(bin_count):
                bin_number, first_offset, chunk_count = struct.unpack(
                    '<IQi', raw[position : position + 16]
                )
                position += 16
                chunks = [
                    struct.unpack(
                        '<QQ',
                        raw[
                            position + 16 * chunk : position + 16 * chunk + 16
                        ],
                    )
                    for chunk in range(chunk_count)
                ]
                position += 16 * chunk_count
                bins[bin_number] = chunks
                bin_offsets[bin_number] = first_offset
            self._store_reference(reference_id, bins, [], bin_offsets)
        self._read_no_coordinate_count(raw, position)

    def _store_reference(
        self, reference_id, bins, intervals, bin_offsets=None
    ):
        statistics = bins.pop(self.pseudo_bin, None)
        if statistics is not None and len(statistics) == 2:
            (begin, end), (mapped, unmapped) = statistics
            self.unmapped[reference_id] = Unmapped(
                begin, end, mapped, unmapped
            )
        if bin_offsets:
            bin_offsets.pop(self.pseudo_bin, None)
        self.references.append(ReferenceIndex(bins, intervals, bin_offsets))

    def _read_no_coordinate_count(self, raw, position):
        if len(raw) >= position + 8:
            self.n_no_coor = struct.unpack('<Q', raw[position : position + 8])[
                0
            ]

    def overlapping_bins(self, start, stop):
        """List the bins that may hold records overlapping ``[start, stop)``.

        Args:
            start (int): zero-based start
            stop (int): exclusive end

        Returns:
            list of int: bin numbers, from the root down

        Example:
            >>> TabixIndex().overlapping_bins(0, 1)
            [0, 1, 9, 73, 585, 4681]
        """
        stop -= 1
        bins = []
        level_offset = 0
        shift = self.min_shift + self.depth * 3
        for level in range(self.depth + 1):
            bins.extend(
                range(
                    level_offset + (start >> shift),
                    level_offset + (stop >> shift) + 1,
                )
            )
            level_offset += 1 << (level * 3)
            shift -= 3
        return bins

    def query(self, reference_id, start, stop):
        """Find the virtual offset at which to start reading records in a region.

        Args:
            reference_id (int): reference ID in index order
            start (int): zero-based start
            stop (int): exclusive end

        Returns:
            int | None: the virtual offset of the earliest chunk that can hold an
            overlapping record, or None if the index has no such chunk

        Raises:
            ValueError: if the region is malformed
        """
        if not 0 <= start <= stop:
            raise ValueError(
                'Malformed region: start should be <= stop, you entered {}, {}'.format(
                    start, stop
                )
            )
        if not 0 <= reference_id < len(self.references):
            return None
        reference = self.references[reference_id]
        minimum_offset = 0
        if reference.intervals:
            window = start >> _LINEAR_SHIFT
            minimum_offset = reference.intervals[
                min(window, len(reference.intervals) - 1)
            ]
        candidates = []
        for bin_number in self.overlapping_bins(start, max(stop, start + 1)):
            for chunk_begin, chunk_end in reference.bins.get(bin_number, ()):
                if chunk_end > minimum_offset:
                    candidates.append(max(chunk_begin, minimum_offset))
        return min(candidates) if candidates else None


def build_tbi_bytes(
    names, bins_per_reference, intervals_per_reference, file_format=FORMAT_SAM
):
    """Assemble an uncompressed-then-gzipped TBI index (used for tests and examples).

    Args:
        names (list of str): reference names in index order
        bins_per_reference (list of dict): bin number to list of ``(begin, end)`` chunks
        intervals_per_reference (list of list): linear index offsets per reference
        file_format (int): tabix format code (default: SAM)

    Returns:
        bytes: a gzip-compressed TBI index
    """
    encoded_names = b''.join(name.encode('utf-8') + b'\x00' for name in names)
    parts = [
        _TBI_MAGIC,
        struct.pack(
            '<8i',
            len(names),
            file_format,
            3,
            4,
            0,
            ord('@'),
            0,
            len(encoded_names),
        ),
        encoded_names,
    ]
    for bins, intervals in zip(bins_per_reference, intervals_per_reference):
        parts.append(struct.pack('<i', len(bins)))
        for bin_number in sorted(bins):
            parts.append(struct.pack('<Ii', bin_number, len(bins[bin_number])))
            for begin, end in bins[bin_number]:
                parts.append(struct.pack('<QQ', begin, end))
        parts.append(struct.pack('<i', len(intervals)))
        parts.append(struct.pack('<{}Q'.format(len(intervals)), *intervals))
    buffer = io.BytesIO()
    with gzip.GzipFile(fileobj=buffer, mode='wb') as handle:
        handle.write(b''.join(parts))
    return buffer.getvalue()
