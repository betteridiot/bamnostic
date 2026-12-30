# -*- coding: utf-8 -*-
"""Building indexes for BAM, bgzipped SAM and CRAM files.

:py:func:`build_index` writes the same indexes as ``samtools index`` and
``tabix``:

* BAM: ``.bai`` (default) or ``.csi``;
* bgzipped SAM: ``.bai`` or ``.csi`` as samtools writes them, with reference IDs
  taken from the header, or (``tabix=True``) ``.tbi`` or ``.csi`` as tabix
  writes them, with sequence names taken from the records;
* CRAM: ``.crai``.

The binning, chunk merging and linear index follow htslib's ``hts.c``
(``hts_idx_push``, ``hts_idx_finish``, ``compress_binning``), so the indexes
hold exactly what htslib's would. The one difference is cosmetic: bins are
written in numeric order, where htslib writes them in hash-table order.

Example:
    Index copies of the packaged example files (each index lands next to its file):

    >>> import os, shutil, tempfile, bamnostic
    >>> folder = tempfile.mkdtemp()
    >>> copies = [shutil.copy(path, folder) for path in
    ...           (bamnostic.example_bam, bamnostic.example_sam_gz, bamnostic.example_cram)]
    >>> paths = [os.path.join(folder, name) for name in ('example.bam', 'example.sam.gz', 'example.cram')]
    >>> [os.path.basename(build_index(path)) for path in paths]
    ['example.bam.bai', 'example.sam.gz.bai', 'example.cram.crai']
    >>> os.path.basename(build_index(paths[0], index_format='csi'))
    'example.bam.csi'
    >>> os.path.basename(build_index(paths[1], tabix=True))
    'example.sam.gz.tbi'

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import
from __future__ import division

import os
import struct

from bamnostic import bgzf

_MIN_MARKER_DISTANCE = 0x10000
_UNSET_OFFSET = (1 << 64) - 1
_TABIX_MAX_SHIFT = 31
_MAX_LEVELS = 9
_REFERENCE_CIGAR_OPS = frozenset('MDN=X')
_TABIX_CIGAR_OPS = frozenset('MDN')
_TABIX_SAM_CONF = (1, 3, 4, 0, ord('@'), 0)


def bin_first(level):
    """First bin number on a level of the binning scheme."""
    return ((1 << (3 * level)) - 1) // 7


def bin_parent(bin_number):
    return (bin_number - 1) >> 3


def bin_maxpos(min_shift, depth):
    return 1 << (min_shift + 3 * depth)


def region_to_bin(start, end, min_shift, depth):
    """Smallest bin containing a zero-based, half-open region (htslib's ``hts_reg2bin``).

    Example:
        >>> region_to_bin(0, 1, 14, 5), region_to_bin(16189, 16489, 14, 5), region_to_bin(0, 1 << 29, 14, 5)
        (4681, 585, 0)
    """
    end -= 1
    shift = min_shift
    first = bin_first(depth)
    for level in range(depth, 0, -1):
        if start >> shift == end >> shift:
            return first + (start >> shift)
        shift += 3
        first -= 1 << (3 * (level - 1))
    return 0


def _bin_bottom(bin_number, depth):
    if bin_number < 0:
        raise ValueError('Invalid bin number {}'.format(bin_number))
    level = 0
    parent = bin_number
    while parent:
        level += 1
        parent = bin_parent(parent)
    return (bin_number - bin_first(level)) << ((depth - level) * 3)


def adjust_csi_settings(max_length, min_shift, depth):
    """Grow the depth (or min_shift) until the longest reference fits (``hts_adjust_csi_settings``)."""
    max_length += 256
    if max_length <= bin_maxpos(min_shift, _MAX_LEVELS):
        maxpos = bin_maxpos(min_shift, depth)
        while max_length > maxpos:
            depth += 1
            maxpos *= 8
        return min_shift, depth
    depth = _MAX_LEVELS
    maxpos = bin_maxpos(min_shift, depth)
    while max_length > maxpos:
        min_shift += 1
        maxpos *= 2
    return min_shift, depth


class BinningIndex(object):
    """An index under construction, fed one record at a time in file order.

    Args:
        min_shift (int): bits of the smallest bin (14 for BAI and TBI)
        depth (int): number of binning levels below the root (5 for BAI and TBI)
        first_offset (int): virtual offset of the first record
        reference_count (int): number of references known in advance

    Raises:
        ValueError: (from :py:meth:`push`) if records are not coordinate-sorted or a
            position does not fit the binning scheme
    """

    def __init__(
        self, min_shift=14, depth=5, first_offset=0, reference_count=0
    ):
        self.min_shift = min_shift
        self.depth = depth
        self.bin_count = ((1 << (3 * depth + 3)) - 1) // 7
        self.meta_bin = self.bin_count + 1
        self.bins = [None] * reference_count
        self.linear = [[] for _ in range(reference_count)]
        self.bin_offsets = [None] * reference_count
        self.unplaced_count = 0
        self._save_tid = self._last_tid = -1
        self._save_bin = self._last_bin = None
        self._save_offset = self._last_offset = self._offset_begin = (
            first_offset
        )
        self._last_coordinate = None
        self._mapped = self._unmapped = 0
        self._finished = False

    @property
    def reference_count(self):
        return len(self.bins)

    def _ensure_reference(self, tid):
        while len(self.bins) <= tid:
            self.bins.append(None)
            self.linear.append([])
            self.bin_offsets.append(None)

    def _insert_chunk(self, tid, bin_number, begin, end):
        self.bins[tid].setdefault(bin_number, []).append([begin, end])

    def _insert_linear(self, tid, begin, end, offset):
        windows = self.linear[tid]
        first, last = begin >> self.min_shift, (end - 1) >> self.min_shift
        if len(windows) < last + 1:
            windows.extend([_UNSET_OFFSET] * (last + 1 - len(windows)))
        for window in range(first, last + 1):
            if windows[window] == _UNSET_OFFSET:
                windows[window] = offset

    def push(self, tid, begin, end, offset, is_mapped):
        """Add one record.

        Args:
            tid (int): reference ID, or -1 for unplaced records
            begin (int): zero-based start
            end (int): exclusive end
            offset (int): virtual offset just after the record
            is_mapped (bool): whether the record counts as mapped
        """
        if tid < 0:
            begin, end = -1, 0
        elif begin > bin_maxpos(
            self.min_shift, self.depth
        ) or end > bin_maxpos(self.min_shift, self.depth):
            raise ValueError(
                'Region {}-{} does not fit this index; use a CSI index or a larger min_shift'.format(
                    begin, end
                )
            )
        if tid >= 0:
            self._ensure_reference(tid)
        if self._last_tid != tid or (self._last_tid >= 0 and tid < 0):
            if tid >= 0 and self.unplaced_count:
                raise ValueError(
                    'Placed records follow unplaced ones; the file is not coordinate-sorted'
                )
            if tid >= 0 and self.bins[tid] is not None:
                raise ValueError(
                    'Records for reference {} are not contiguous; sort the file first'.format(
                        tid
                    )
                )
            self._last_tid = tid
            self._last_bin = None
        elif (
            tid >= 0
            and self._last_coordinate is not None
            and self._last_coordinate > begin
        ):
            raise ValueError(
                'Records are out of order at reference {}, position {}; sort the file first'.format(
                    tid, begin
                )
            )
        if end < begin:
            raise ValueError(
                'Record ends before it starts at reference {}, position {}'.format(
                    tid, begin
                )
            )
        if tid >= 0:
            if self.bins[tid] is None:
                self.bins[tid] = {}
            begin = max(begin, 0)
            end = max(end, 1)
            self._insert_linear(tid, begin, end, self._last_offset)
        else:
            self.unplaced_count += 1
        bin_number = region_to_bin(begin, end, self.min_shift, self.depth)
        if self._last_bin != bin_number:
            if self._save_bin is not None:
                self._insert_chunk(
                    self._save_tid,
                    self._save_bin,
                    self._save_offset,
                    self._last_offset,
                )
            if self._last_bin is None and self._save_bin is not None:
                self._insert_chunk(
                    self._save_tid,
                    self.meta_bin,
                    self._offset_begin,
                    self._last_offset,
                )
                self._insert_chunk(
                    self._save_tid, self.meta_bin, self._mapped, self._unmapped
                )
                self._mapped = self._unmapped = 0
                self._offset_begin = self._last_offset
            self._save_offset = self._last_offset
            self._save_bin = self._last_bin = bin_number
            self._save_tid = tid
        if is_mapped:
            self._mapped += 1
        else:
            self._unmapped += 1
        self._last_offset = offset
        self._last_coordinate = begin

    def finish(self, final_offset):
        """Close the last chunk and compact the index.

        Args:
            final_offset (int): virtual offset at the end of the data
        """
        if self._finished:
            return
        if self._save_tid >= 0:
            self._insert_chunk(
                self._save_tid, self._save_bin, self._save_offset, final_offset
            )
            self._insert_chunk(
                self._save_tid, self.meta_bin, self._offset_begin, final_offset
            )
            self._insert_chunk(
                self._save_tid, self.meta_bin, self._mapped, self._unmapped
            )
        for tid in range(self.reference_count):
            self._fill_linear_offsets(tid)
            self._compress_bins(tid)
        self._finished = True

    def _fill_linear_offsets(self, tid):
        windows = self.linear[tid]
        for window in range(len(windows) - 2, -1, -1):
            if windows[window] == _UNSET_OFFSET:
                windows[window] = windows[window + 1]
        bins = self.bins[tid]
        if bins is None:
            return
        offsets = {}
        for bin_number in bins:
            if bin_number < self.bin_count:
                bottom = _bin_bottom(bin_number, self.depth)
                offsets[bin_number] = (
                    windows[bottom] if bottom < len(windows) else 0
                )
            else:
                offsets[bin_number] = 0
        self.bin_offsets[tid] = offsets

    def _compress_bins(self, tid):
        bins = self.bins[tid]
        if bins is None:
            return
        for level in range(self.depth, 0, -1):
            start = bin_first(level)
            for bin_number in sorted(bins):
                if (
                    bin_number >= self.bin_count
                    or bin_number < start
                    or bin_number not in bins
                ):
                    continue
                chunks = bins[bin_number]
                if level < self.depth and len(chunks) > 1:
                    chunks.sort(key=lambda chunk: chunk[0])
                if (chunks[-1][1] >> 16) - (
                    chunks[0][0] >> 16
                ) < _MIN_MARKER_DISTANCE:
                    parent = bin_parent(bin_number)
                    if parent not in bins:
                        continue
                    bins[parent].extend(chunks)
                    del bins[bin_number]
        if 0 in bins:
            bins[0].sort(key=lambda chunk: chunk[0])
        for bin_number, chunks in bins.items():
            if bin_number >= self.bin_count:
                continue
            merged = [chunks[0]]
            for chunk in chunks[1:]:
                if merged[-1][1] >> 16 >= chunk[0] >> 16:
                    merged[-1][1] = max(merged[-1][1], chunk[1])
                else:
                    merged.append(chunk)
            bins[bin_number] = merged

    def _references_bytes(self, with_linear_index, with_bin_offsets):
        parts = []
        for tid in range(self.reference_count):
            bins = self.bins[tid] or {}
            parts.append(struct.pack('<i', len(bins)))
            for bin_number in sorted(bins):
                chunks = bins[bin_number]
                parts.append(struct.pack('<I', bin_number))
                if with_bin_offsets:
                    parts.append(
                        struct.pack(
                            '<Q', self.bin_offsets[tid].get(bin_number, 0)
                        )
                    )
                parts.append(struct.pack('<i', len(chunks)))
                parts.extend(
                    struct.pack('<QQ', begin, end) for begin, end in chunks
                )
            if with_linear_index:
                windows = self.linear[tid]
                parts.append(struct.pack('<i', len(windows)))
                parts.extend(struct.pack('<Q', window) for window in windows)
        parts.append(struct.pack('<Q', self.unplaced_count))
        return b''.join(parts)

    def bai_bytes(self):
        """Serialise as a BAI index (uncompressed, as htslib writes it)."""
        return (
            b'BAI\x01'
            + struct.pack('<i', self.reference_count)
            + self._references_bytes(True, False)
        )

    def csi_payload(self, auxiliary=b''):
        """Serialise as CSI, before BGZF compression."""
        return (
            b'CSI\x01'
            + struct.pack('<iiI', self.min_shift, self.depth, len(auxiliary))
            + auxiliary
            + struct.pack('<i', self.reference_count)
            + self._references_bytes(False, True)
        )

    def tbi_payload(self, auxiliary):
        """Serialise as TBI, before BGZF compression."""
        return (
            b'TBI\x01'
            + struct.pack('<i', self.reference_count)
            + auxiliary
            + self._references_bytes(True, False)
        )


def _tabix_metadata(names):
    names_bytes = b''.join(name.encode('utf-8') + b'\x00' for name in names)
    return (
        struct.pack('<7i', *(_TABIX_SAM_CONF + (len(names_bytes),)))
        + names_bytes
    )


def _reference_end(position, cigar_text, flag, operations):
    """Exclusive end of an alignment from its CIGAR, at least one base past the start."""
    length = 0
    if not flag & 0x4 or operations is _TABIX_CIGAR_OPS:
        number = ''
        for character in cigar_text:
            if character.isdigit():
                number += character
            else:
                if character.upper() in operations and number:
                    length += int(number)
                number = ''
    return position + (length or 1)


def _htslib_tell(reader):
    """Virtual offset as htslib reports it: the end of a block is the start of the next one.

    :py:meth:`bamnostic.bgzf.BgzfReader.tell` keeps pointing at the end of a block
    that has been read completely; htslib moves on to the next block. Both name
    the same file position, and this form makes indexes match htslib's exactly.
    """
    buffer_length = len(reader._buffer)
    if buffer_length and reader._within_block_offset == buffer_length:
        return bgzf.make_virtual_offset(
            reader._block_start_offset + reader._block_raw_length, 0
        )
    return reader.tell()


def _bam_records(path):
    """Yield ``(tid, begin, end, offset_after, is_mapped)`` for each BAM record, plus header facts."""
    reader = bgzf.BgzfReader(path, 'rb')
    try:
        if reader.read(4) != b'BAM\x01':
            raise ValueError('{} is not a BAM file'.format(path))
        text_length = struct.unpack('<i', reader.read(4))[0]
        reader.read(text_length)
        reference_count = struct.unpack('<i', reader.read(4))[0]
        lengths = []
        for _ in range(reference_count):
            name_length = struct.unpack('<i', reader.read(4))[0]
            reader.read(name_length)
            lengths.append(struct.unpack('<i', reader.read(4))[0])
        yield ('header', reference_count, lengths, _htslib_tell(reader))
        while True:
            size_bytes = reader.read(4)
            if len(size_bytes) < 4:
                break
            record = reader.read(struct.unpack('<i', size_bytes)[0])
            tid, position = struct.unpack('<ii', record[:8])
            cigar_count, flag = struct.unpack('<HH', record[12:16])
            name_length = bytearray(record[8:9])[0]
            cigar = struct.unpack(
                '<{}I'.format(cigar_count),
                record[32 + name_length : 32 + name_length + 4 * cigar_count],
            )
            span = 0
            if not flag & 0x4:
                span = sum(
                    operation >> 4
                    for operation in cigar
                    if (operation & 0xF) in (0, 2, 3, 7, 8)
                )
            yield (
                tid,
                position,
                position + (span or 1),
                _htslib_tell(reader),
                not flag & 0x4,
            )
    finally:
        reader.close()


def _sam_lines(path):
    """Yield ``(line, offset_before, offset_after)`` for each line of a bgzipped SAM file."""
    reader = bgzf.BgzfReader(path, 'rb')
    try:
        while True:
            before = _htslib_tell(reader)
            line = reader.readline()
            if not line:
                break
            yield line.rstrip(b'\r\n').decode('latin_1'), before, _htslib_tell(
                reader
            )
    finally:
        reader.close()


def _index_bam(path, index_format, min_shift):
    records = _bam_records(path)
    _, reference_count, lengths, first_offset = next(records)
    depth = 5
    if index_format == 'csi':
        min_shift, depth = adjust_csi_settings(
            max(lengths or [0]), min_shift, 0
        )
    index = BinningIndex(min_shift, depth, first_offset, reference_count)
    final_offset = first_offset
    for tid, begin, end, offset, mapped in records:
        index.push(tid, begin, end, offset, mapped)
        final_offset = offset
    index.finish(final_offset)
    return index, b''


def _sam_index_settings(index_format, min_shift, tabix, lengths):
    """Bin size and depth for a SAM index, as samtools (or tabix, with `tabix`) chooses them."""
    if index_format != 'csi':
        return 14, 5
    if tabix:
        depth = (_TABIX_MAX_SHIFT - min_shift + 2) // 3
        return (
            adjust_csi_settings(max(lengths), min_shift, depth)
            if lengths
            else (min_shift, depth)
        )
    return adjust_csi_settings(max(lengths or [0]), min_shift, 0)


def _index_sam(path, index_format, min_shift, tabix):
    names, lengths = [], []
    index = None
    final_offset = 0
    tabix_ids = {}
    header_offset = 0
    for line, before, after in _sam_lines(path):
        if line.startswith('@'):
            if line.startswith('@SQ\t'):
                fields = dict(
                    field.split(':', 1)
                    for field in line.split('\t')[1:]
                    if ':' in field
                )
                names.append(fields.get('SN', ''))
                lengths.append(int(fields.get('LN', 0)))
            header_offset = after
            continue
        if not line:
            continue
        if index is None:
            shift, depth = _sam_index_settings(
                index_format, min_shift, tabix, lengths
            )
            index = BinningIndex(
                shift, depth, header_offset, 0 if tabix else len(names)
            )
            reference_ids = dict((name, tid) for tid, name in enumerate(names))
        fields = line.split('\t')
        if len(fields) < 11:
            raise ValueError('Malformed SAM line: {!r}'.format(line[:80]))
        flag, position, cigar = int(fields[1]), int(fields[3]), fields[5]
        begin = max(position - 1, 0)
        if tabix:
            tid = tabix_ids.setdefault(fields[2], len(tabix_ids))
            end = _reference_end(begin, cigar, flag, _TABIX_CIGAR_OPS)
            index.push(tid, begin, end, after, True)
        else:
            tid = reference_ids.get(fields[2], -1) if fields[2] != '*' else -1
            if fields[2] != '*' and tid == -1:
                raise ValueError(
                    'Reference {} is not in the SAM header'.format(fields[2])
                )
            end = _reference_end(begin, cigar, flag, _REFERENCE_CIGAR_OPS)
            index.push(
                tid,
                position - 1 if tid >= 0 else -1,
                end,
                after,
                not flag & 0x4,
            )
        final_offset = after
    if index is None:
        shift, depth = _sam_index_settings(
            index_format, min_shift, tabix, lengths
        )
        index = BinningIndex(
            shift, depth, header_offset, 0 if tabix else len(names)
        )
        final_offset = header_offset
    index.finish(final_offset)
    auxiliary = b''
    if tabix:
        ordered = sorted(tabix_ids, key=tabix_ids.get)
        auxiliary = _tabix_metadata(ordered)
    return index, auxiliary


def build_crai_entries(cram_reader):
    """Compute CRAI lines for an open CRAM file, as htslib's ``cram_index_build`` does.

    Single-reference slices give one line from their slice header. Multi-reference
    slices are decoded and give one line per run of consecutive reads on the same
    reference (span from the run's first start to its furthest end).

    Args:
        cram_reader (:py:class:`bamnostic.cram.CramReader`): the file to index

    Returns:
        list of tuple: ``(reference_id, start, span, container_offset, slice_offset, size)``
    """
    from bamnostic.cram import (
        SliceHeader,
        _SliceDecoder,
        read_block,
        read_container_header,
    )
    from bamnostic.cram_encodings import CompressionHeader

    entries = []
    handle = cram_reader._handle
    handle.seek(cram_reader._data_start)
    while True:
        container = read_container_header(handle, cram_reader.major_version)
        if container is None or container.is_eof:
            break
        data = handle.read(container.length)
        blocks, starts = [], []
        position = 0
        while position < len(data) and len(blocks) < container.block_count:
            starts.append(position)
            block, position = read_block(
                data, position, cram_reader.major_version
            )
            blocks.append(block)
        starts.append(position)
        compression = None
        for landmark in container.landmarks:
            first = starts.index(landmark)
            header = SliceHeader(blocks[first].data, cram_reader.major_version)
            last = first + header.block_count
            size = starts[last + 1] - starts[first]
            if header.reference_id != -2:
                entries.append(
                    (
                        header.reference_id,
                        header.start,
                        header.span,
                        container.offset,
                        landmark,
                        size,
                    )
                )
                continue
            if compression is None:
                compression = CompressionHeader(blocks[0].data)
            decoder = _SliceDecoder(
                cram_reader,
                compression,
                header,
                blocks[first + 1 : last + 1],
                positions_only=True,
            )
            current, run_start, run_end = None, 0, 0
            for record in decoder.decode():
                if record.reference_id == current:
                    run_end = max(run_end, record.end)
                    continue
                if current is not None:
                    entries.append(
                        (
                            current,
                            run_start,
                            run_end - run_start + 1,
                            container.offset,
                            landmark,
                            size,
                        )
                    )
                current, run_start, run_end = (
                    record.reference_id,
                    record.position,
                    record.end,
                )
            if current is not None:
                entries.append(
                    (
                        current,
                        run_start,
                        run_end - run_start + 1,
                        container.offset,
                        landmark,
                        size,
                    )
                )
    return entries


def build_index(
    filepath,
    index_filename=None,
    index_format=None,
    min_shift=14,
    tabix=False,
    reference_filename=None,
):
    """Write an index for a BAM, bgzipped SAM or CRAM file.

    Args:
        filepath (str): the file to index; it must be coordinate-sorted (and
            bgzip-compressed, for SAM)
        index_filename (str): where to write the index (default: `filepath` plus
            ``.bai``, ``.csi``, ``.tbi`` or ``.crai``)
        index_format (str): ``'bai'``, ``'csi'``, ``'tbi'`` or ``'crai'``; the default
            is ``'bai'`` for BAM and SAM, ``'tbi'`` with `tabix`, ``'crai'`` for CRAM
        min_shift (int): smallest bin size, as a power of two, for CSI (default: 14)
        tabix (bool): index a SAM file as tabix does, by sequence name rather than
            header reference ID (default: False)
        reference_filename (str): not needed; accepted for symmetry with the readers.
            Like htslib, bamnostic indexes CRAM files without their reference

    Returns:
        str: the path of the index written

    Raises:
        ValueError: if the file is not sorted, not bgzip-compressed, or the format
            does not fit the file type
    """
    from bamnostic.core import detect_format

    if hasattr(os, 'fspath'):
        filepath = os.fspath(filepath)
    file_format = detect_format(filepath)
    if file_format == 'CRAM':
        if index_format not in (None, 'crai'):
            raise ValueError(
                'CRAM files are indexed with CRAI, not {}'.format(index_format)
            )
        from bamnostic.cram import CramReader

        reader = CramReader(
            filepath,
            reference_filename=reference_filename,
            ignore_truncation=True,
            ignore_md5=True,
        )
        entries = build_crai_entries(reader)
        reader.close()
        target = index_filename or filepath + '.crai'
        text = ''.join(
            '{}\t{}\t{}\t{}\t{}\t{}\n'.format(*entry) for entry in entries
        ).encode('ascii')
        writer = bgzf.BgzfWriter(target, 'wb')
        writer.write(text)
        writer.close()
        return target
    index_format = index_format or ('tbi' if tabix else 'bai')
    allowed = ('tbi', 'csi') if tabix else ('bai', 'csi')
    if index_format not in allowed:
        raise ValueError(
            '{} cannot be written for this file; choose one of {}'.format(
                index_format, allowed
            )
        )
    with open(filepath, 'rb') as handle:
        if handle.read(4) != b'\x1f\x8b\x08\x04':
            raise ValueError(
                'Only BGZF-compressed files can be indexed; compress SAM files with bgzip first'
            )
    if file_format == 'BAM':
        if tabix:
            raise ValueError(
                'tabix indexes are for text files; index BAM files with BAI or CSI'
            )
        index, auxiliary = _index_bam(filepath, index_format, min_shift)
    else:
        index, auxiliary = _index_sam(filepath, index_format, min_shift, tabix)
    target = index_filename or '{}.{}'.format(filepath, index_format)
    if index_format == 'bai':
        with open(target, 'wb') as handle:
            handle.write(index.bai_bytes())
    else:
        payload = (
            index.csi_payload(auxiliary)
            if index_format == 'csi'
            else index.tbi_payload(auxiliary)
        )
        writer = bgzf.BgzfWriter(target, 'wb')
        writer.write(payload)
        writer.close()
    return target
