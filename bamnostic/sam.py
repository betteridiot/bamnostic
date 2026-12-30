# -*- coding: utf-8 -*-
"""Readers and writers for SAM (Sequence Alignment/Map) text files.

:py:class:`SamReader` reads plain or ``bgzip``-compressed SAM files. Every
alignment line is converted to the BAM record layout (see
:py:mod:`bamnostic.records`), so reads from a SAM file are ordinary
:py:class:`bamnostic.AlignedSegment` objects, and :py:class:`SamReader` shares
:py:meth:`fetch`, :py:meth:`count`, :py:meth:`count_coverage`, :py:meth:`mate`
and :py:meth:`head` with :py:class:`bamnostic.bam.BamReader`.

Random access needs a bgzipped SAM file and an index. Every index kind that
htslib writes for SAM is supported: tabix (``.tbi``, from ``tabix -p sam``),
CSI (``.csi``, from ``tabix --csi -p sam`` or ``samtools index -c``) and BAI
(``.bai``, from ``samtools index``).

:py:class:`SamWriter` writes SAM text, optionally compressed with BGZF.

Example:
    >>> import os, tempfile
    >>> path = os.path.join(tempfile.mkdtemp(), 'example.sam')
    >>> with SamWriter(path, header='@SQ\\tSN:chr1\\tLN:100\\n') as writer:
    ...     writer.write('r1\\t0\\tchr1\\t5\\t60\\t4M\\t*\\t0\\t0\\tACGT\\tIIII')
    >>> reader = SamReader(path)
    >>> read = next(reader)
    >>> read.reference_name, read.pos, read.cigarstring
    ('chr1', 4, '4M')

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import print_function
from __future__ import absolute_import
from __future__ import division

import io
import os
import warnings

import bamnostic
from bamnostic import bam, bgzf
from bamnostic.bam import _parse_sam_header_text
from bamnostic.records import encode_sam_record
from bamnostic.tbi import TabixIndex

_BGZF_MAGIC = b'\x1f\x8b\x08\x04'

try:
    FileExistsError
except NameError:
    FileExistsError = OSError


class SamTextHeader(object):
    """A SAM header held as text, with the same attributes as :py:class:`bamnostic.bam.BAMheader`.

    Args:
        text (str): the header lines, each starting with ``@``
        records_offset (int): position of the first alignment line (a virtual
            offset for bgzipped files, a byte offset for plain files)

    Attributes:
        SAMheader (dict | None): the parsed header, or None if there is no header
        refs (dict): reference ID to ``(name, length)``, from the ``@SQ`` lines
        n_refs (int): number of reference sequences
    """

    def __init__(self, text, records_offset):
        self._SAMheader_raw = text.encode('utf-8') if text else None
        self._header_length = len(self._SAMheader_raw or b'')
        self.SAMheader = _parse_sam_header_text(text) if text else None
        sequences = (self.SAMheader or {}).get('SQ', [])
        self.refs = dict(
            (reference_id, (entry['SN'], entry['LN']))
            for reference_id, entry in enumerate(sequences)
        )
        self.n_refs = len(self.refs)
        self._records_voffset = records_offset
        self._header_block = None

    def __len__(self):
        return len(self.refs)

    def __getitem__(self, key):
        return self.refs[key]

    def to_header(self):
        """Return the header text as bytes.

        Returns:
            bytes: the SAM header text
        """
        return self._SAMheader_raw or b''

    def __call__(self):
        return (
            self._SAMheader_raw.decode('utf-8').rstrip()
            if self._SAMheader_raw
            else self.refs
        )

    def __repr__(self):
        return (
            self._SAMheader_raw.decode('utf-8').rstrip()
            if self._SAMheader_raw
            else str(self.refs)
        )

    __str__ = __repr__


class _HeaderOrderedIndex(object):
    """Adapts a :py:class:`bamnostic.tbi.TabixIndex` to header reference IDs.

    Tabix indexes list references in the order they first appear in the file,
    which need not match the ``@SQ`` order, so IDs are translated by name.
    """

    def __init__(self, index, references):
        self._index = index
        if index.names:
            position_by_name = dict(
                (name, position) for position, name in enumerate(index.names)
            )
            self._index_ids = dict(
                (header_id, position_by_name.get(name))
                for header_id, (name, _) in references.items()
            )
        else:
            self._index_ids = dict(
                (header_id, header_id) for header_id in references
            )
        self.unmapped = dict(
            (header_id, index.unmapped[index_id])
            for header_id, index_id in self._index_ids.items()
            if index_id is not None and index_id in index.unmapped
        )
        self.n_no_coor = index.n_no_coor

    def query(self, reference_id, start, stop):
        index_id = self._index_ids.get(reference_id)
        if index_id is None:
            return None
        return self._index.query(index_id, start, stop)


class _RecordSource(object):
    """Presents one encoded BAM record to :py:class:`bamnostic.AlignedSegment`.

    :py:class:`bamnostic.AlignedSegment` reads its bytes from the object it is
    given and looks up reference names through it; this adapter supplies the
    record bytes and forwards everything else to the reader.
    """

    def __init__(self, reader, record):
        self._reader = reader
        self._record = io.BytesIO(record)

    def read(self, size):
        return self._record.read(size)

    def __getattr__(self, name):
        return getattr(self._reader, name)


class SamReader(bam.BamReader):
    """Reader for plain and bgzip-compressed SAM files.

    The constructor arguments mirror :py:class:`bamnostic.bam.BamReader`.

    Args:
        filepath_or_object (str): path of the SAM file
        mode (str): ``'r'`` (default); kept for pysam compatibility
        max_cache (int): number of BGZF blocks to cache (bgzipped files only)
        index_filename (str): path to a ``.tbi``, ``.csi`` or ``.bai`` index, if it is not
            named after the SAM file
        filename (str): synonym for `filepath_or_object`
        check_sq (bool): raise if the header has no ``@SQ`` lines (default: True)
        filepath_index (str): synonym for `index_filename`
        require_index (bool): raise if no index is found (default: False)
        ignore_truncation (bool): accept a bgzipped file without the BGZF EOF marker

    Attributes:
        compressed (bool): True for a bgzipped file

    Raises:
        KeyError: if `check_sq` is set and the header has no ``@SQ`` lines
        IOError: if `require_index` is set and no index is found

    Example:
        The packaged bgzipped SAM file is indexed, so region queries work; the plain
        SAM file can only be read from start to end.

        >>> sam = bamnostic.AlignmentFile(bamnostic.example_sam_gz, 'r')
        >>> type(sam).__name__, sam.references
        ('SamReader', ('chr1', 'chr2'))
        >>> sam.count('chr1', 100, 200)
        50
        >>> plain = bamnostic.AlignmentFile(bamnostic.example_sam, 'r')
        >>> next(plain).read_name
        'EAS56_57:6:190:289:82'
    """

    # records are text lines, parsed by __next__
    _binary_records = False

    def __init__(
        self,
        filepath_or_object,
        mode='r',
        max_cache=128,
        index_filename=None,
        filename=None,
        check_sq=True,
        filepath_index=None,
        require_index=False,
        ignore_truncation=False,
        **unused_keywords
    ):
        file_path = (
            filename if filepath_or_object is None else filepath_or_object
        )
        if hasattr(os, 'fspath'):
            file_path = os.fspath(file_path)
        with open(file_path, 'rb') as probe:
            self.compressed = probe.read(4) == _BGZF_MAGIC
        self._ignore_truncation = ignore_truncation
        self._pending_line = None
        if self.compressed:
            bgzf.BgzfReader.__init__(
                self, file_path, mode='rb', max_cache=max_cache
            )
            self._truncated = self._check_truncation()
            if self._truncated and not ignore_truncation:
                raise Exception(
                    'SAM file may be truncated. Set ignore_truncation=True if you wish to continue'
                )
        else:
            self._handle = open(file_path, 'rb')
            self._truncated = False
        self._index_ext = None
        self._index = None
        self._load_text_header(check_sq)
        self.ref2tid = dict(
            (name, reference_id)
            for reference_id, (name, _) in self._header.refs.items()
        )
        if self.compressed:
            self._check_idx = self.check_index(
                index_filename or filepath_index, require_index
            )
            self._init_index()
        else:
            if require_index:
                raise IOError(
                    'Random access needs a bgzip-compressed SAM file and its index'
                )
            self._check_idx = False
            self._random_access = False

    def _index_candidates(self, file_path):
        absolute_path = os.path.abspath(file_path)
        return [
            ('{}.tbi'.format(absolute_path), 'tbi'),
            ('{}.csi'.format(absolute_path), 'csi'),
            ('{}.bai'.format(absolute_path), 'bai'),
        ]

    def _open_index(self, index_path, extension):
        return _HeaderOrderedIndex(
            TabixIndex.from_file(index_path), self._header.refs
        )

    def _read_line(self):
        if self._pending_line is not None:
            line, self._pending_line = self._pending_line, None
            return line
        if self.compressed:
            return bgzf.BgzfReader.readline(self)
        return self._handle.readline()

    def _load_text_header(self, check_sq):
        header_lines = []
        while True:
            offset = self.tell()
            line = self._read_line()
            if not line.startswith(b'@'):
                self._pending_line = line or None
                break
            header_lines.append(line.decode('utf-8'))
        self._records_offset = offset
        self._install_header(
            SamTextHeader(''.join(header_lines), offset), check_sq
        )
        if self._pending_line is not None and self.compressed:
            self.seek(offset)

    def tell(self):
        """Return the position of the next line.

        Returns:
            int: a BGZF virtual offset for bgzipped files, otherwise a byte offset
        """
        if self.compressed:
            return bgzf.BgzfReader.tell(self)
        return self._handle.tell()

    def seek(self, offset):
        """Move to a position returned by :py:meth:`tell`.

        Args:
            offset (int): a BGZF virtual offset (bgzipped files) or byte offset (plain files)
        """
        self._pending_line = None
        if self.compressed:
            bgzf.BgzfReader.seek(self, offset)
        else:
            self._handle.seek(offset)

    def _reopen(self):
        file_path = getattr(self._handle, 'name', None)
        if not hasattr(file_path, 'split') or not os.path.isfile(file_path):
            raise ValueError(
                'a second iterator requires a file opened from a path on disk'
            )
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            return SamReader(
                file_path,
                index_filename=getattr(self, '_index_path', None),
                check_sq=False,
                ignore_truncation=self._ignore_truncation,
            )

    def head(self, n=5, multiple_iterators=False):
        """List the first `n` reads without moving the current position.

        Args:
            n (int): number of reads (default: 5)
            multiple_iterators (bool): read them through a separate file handle

        Returns:
            list of :py:class:`bamnostic.AlignedSegment`: the first `n` reads
        """
        if multiple_iterators:
            reader = self._reopen()
            try:
                return [next(reader) for _ in range(n)]
            finally:
                reader.close()
        position = self.tell()
        pending = self._pending_line
        self.seek(self._records_offset)
        try:
            return [next(self) for _ in range(n)]
        finally:
            self.seek(position)
            self._pending_line = pending

    def __next__(self):
        """Return the next read.

        Returns:
            :py:class:`bamnostic.AlignedSegment`: the next alignment in the file

        Raises:
            StopIteration: at the end of the file
        """
        line = self._read_line()
        while line in (b'\n', b'\r\n'):
            line = self._read_line()
        if not line:
            raise StopIteration
        record = encode_sam_record(line.decode('latin_1'), self.ref2tid)
        return bamnostic.AlignedSegment(_RecordSource(self, record))

    next = __next__

    def seekable(self):
        """Return True when random access is available (bgzipped file with an index)."""
        return bool(self._check_idx)

    def close(self):
        """Close the file."""
        if self.compressed:
            bgzf.BgzfReader.close(self)
        else:
            self._handle.close()


def _open_header_source(path):
    """Open a SAM, BAM or CRAM file just to read its header."""
    from bamnostic.core import detect_format

    file_format = detect_format(path)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        if file_format == 'CRAM':
            from bamnostic.cram import CramReader

            return CramReader(path, ignore_truncation=True)
        if file_format == 'SAM':
            return SamReader(path, ignore_truncation=True)
        return bam.BamReader(path, check_sq=False, ignore_truncation=True)


class SamWriter(object):
    """Writer for SAM text files, plain or BGZF compressed.

    Args:
        filepath_or_object (str | file): path or binary file object to write to
        mode (str): ``'w'`` to create or overwrite, ``'x'`` to refuse an existing
            file, or ``'a'`` to append (default: ``'w'``)
        header (str | bytes): SAM header text
        reference_names (list of str): reference names, added as ``@SQ`` lines if
            the header has none
        reference_lengths (list of int): reference lengths, matching `reference_names`
        copy_header (str | reader): copy the header from another SAM, BAM or CRAM file
        bgzip (bool): compress the output with BGZF so that it can be indexed
            (default: False)
        compresslevel (int): BGZF compression level (default: 6)

    Raises:
        FileExistsError: in mode ``'x'`` if the file exists (``OSError`` on Python 2)
        ValueError: if the header lines are malformed or the mode is unknown

    Example:
        >>> import os, tempfile
        >>> source = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
        >>> path = os.path.join(tempfile.mkdtemp(), 'first_reads.sam')
        >>> with SamWriter(path, copy_header=source) as out:
        ...     for read in source.head(3):
        ...         out.write(read)
        >>> len(list(bamnostic.AlignmentFile(path, 'r')))
        3
    """

    def __init__(
        self,
        filepath_or_object,
        mode='w',
        header='',
        reference_names=None,
        reference_lengths=None,
        copy_header=None,
        bgzip=False,
        compresslevel=6,
    ):
        if mode.replace('b', '') not in ('w', 'x', 'a'):
            raise ValueError(
                "SamWriter mode must be 'w', 'x' or 'a', not {!r}".format(mode)
            )
        if hasattr(os, 'fspath') and not hasattr(filepath_or_object, 'write'):
            filepath_or_object = os.fspath(filepath_or_object)
        if (
            'x' in mode
            and not hasattr(filepath_or_object, 'write')
            and os.path.exists(filepath_or_object)
        ):
            raise FileExistsError(
                '{} already exists'.format(filepath_or_object)
            )
        appending = 'a' in mode
        if bgzip:
            if appending and not hasattr(filepath_or_object, 'write'):
                bam._remove_bgzf_eof(filepath_or_object)
            open_mode = 'ab' if appending else 'wb'
            self._stream = bgzf.BgzfWriter(
                filepath_or_object, mode=open_mode, compresslevel=compresslevel
            )
        elif hasattr(filepath_or_object, 'write'):
            self._stream = filepath_or_object
        else:
            self._stream = open(
                filepath_or_object, 'ab' if appending else 'wb'
            )
        self.bgzip = bgzip
        self.text = self._header_text(
            header, reference_names, reference_lengths, copy_header
        )
        if not appending and self.text:
            self._stream.write(self.text.encode('utf-8'))
            if bgzip:
                self._stream.flush()

    @staticmethod
    def _header_text(header, reference_names, reference_lengths, copy_header):
        if copy_header is not None and not isinstance(
            copy_header, bam.BamReader
        ):
            copy_header = _open_header_source(copy_header)
        if copy_header is not None:
            header_bytes, references = (
                bam._header_from_bam(copy_header)
                if not isinstance(copy_header, SamReader)
                else (copy_header._header.to_header(), [])
            )
            header = header_bytes
            if references and b'@SQ' not in header_bytes:
                reference_names = [name for name, _ in references]
                reference_lengths = [length for _, length in references]
        if isinstance(header, bytes):
            header = header.decode('utf-8')
        text, _ = bam._cross_check_header_refs(
            None, header or '', reference_names, reference_lengths
        )
        return bam._check_header_text(text)

    def write(self, read):
        """Write one alignment.

        Args:
            read (:py:class:`bamnostic.AlignedSegment` | str): a read, or one SAM line

        Raises:
            ValueError: if a text line has fewer than 11 tab-separated fields
        """
        line = read if hasattr(read, 'split') else str(read)
        if len(line.rstrip('\r\n').split('\t')) < 11:
            raise ValueError('SAM records need 11 mandatory fields')
        self._stream.write((line.rstrip('\r\n') + '\n').encode('latin_1'))

    def close(self):
        """Flush and close the file (writing the BGZF EOF marker when compressed)."""
        self._stream.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
