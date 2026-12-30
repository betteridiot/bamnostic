"""Reading, querying and writing BAM files.

:py:class:`BamReader` reads BAM files, with random access (``fetch``, ``count``,
``count_coverage``) through a BAI or CSI index, and :py:class:`BamWriter` writes them.
The format is described in the `SAM specification`_.

.. _SAM specification: https://samtools.github.io/hts-specs/SAMv1.pdf

The reader began as a modified version of the BioPython ``bgzf`` module, with an LRU
buffer dictionary added; the notes below record that history.

Copyright (c) 2018, Marcus D. Sherman

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

Some methods are modified versions of their counterparts within the BioPython.bgzf
module. BioPython BGZF is now under a 3-clause BSD license. The same license
found in this package. Refer to LICENSE for information.
Copyright (c) 2010-2015 by Peter Cock.

Description: Read and write BGZF compressed files (the GZIP variant used in BAM).
Significant changes were made to the original BGZF module, produced by
Peter Cock. Aside from adding an LRU dictionary, the new BGZF module can read
BAM files directly, decompressing and unpacking the byte-encoded data structure
outlined in the BAM_ format.

.. _BAM: https://samtools.github.io/hts-specs/SAMv1.pdf

@author: "Marcus D. Sherman"
@copyright: "Copyright 2018, University of Michigan, Mills Lab
@email: "mdsherman<at>betteridiot<dot>tech"

"""

from __future__ import print_function
from __future__ import absolute_import
from __future__ import division


import sys
import struct
import io
import os
import warnings
import array
import re

import bamnostic
from bamnostic import bgzf, bai, csi
from bamnostic.utils import *

_PY_VERSION = sys.version_info

if _PY_VERSION[0] == 2:
    from io import open

try:
    FileExistsError
except NameError:
    FileExistsError = OSError

_INTEGER_HEADER_FIELDS = frozenset(('LN', 'PI'))
_TRAILING_MATE_SUFFIX = re.compile(r'/[12]$')


class BAMheader(object):
    """Parse and store the BAM file header

    The BAM header is the plain text and byte-encoded metadata of a given BAM file.
    Information stored in the header are the number, length, and name of the reference
    sequences that reads were aligned to; version of software used; read group identifiers; etc.
    The BAM_ format also stipulates that the first block of any BAM file should be reserved
    just for the BAM header block.

    Attributes:
        _io (:py:obj:`file`): opened BAM file object
        SAMheader (:py:obj:`dict`): parsed dictionary of the SAM header
        n_refs (int): number of references
        refs (:py:obj:`dict`): reference names and lengths listed in the BAM header

    .. _BAM: https://samtools.github.io/hts-specs/SAMv1.pdf

    """

    __slots__ = [
        '_magic',
        '_header_length',
        '_header_block',
        '_SAMheader_raw',
        '_SAMheader_end',
        'SAMheader',
        'n_refs',
        'refs',
        '_BAMheader_end',
        '_records_voffset',
    ]

    def __init__(self, _io):
        """Initialize the header

        Args:
            _io (:py:obj:`file`): opened BAM file object

        Raises:
            ValueError: if BAM magic line not found at the top of the file

        """
        magic, self._header_length = unpack('<4si', _io)

        if magic != b'BAM\x01':
            raise ValueError(
                'Incorrect BAM magic line. File head may be unaligned or this is not a BAM file'
            )

        if self._header_length > 0:
            # If SAM header is present, it is in plain text. Process it and save it as rows
            self._SAMheader_raw = unpack(
                '<{}s'.format(self._header_length), _io
            )
            self.SAMheader = _parse_sam_header_text(
                self._SAMheader_raw.rstrip(b'\x00').decode('utf-8')
            )
        else:
            self._SAMheader_raw = None
            self.SAMheader = None

        self._SAMheader_end = _io._handle.tell()

        # Each reference is listed with the @SQ tag. We need the number of refs to process the data
        self.n_refs = unpack('<i', _io)

        # create a dictionary of all the references and their lengths
        self.refs = {}
        for r in range(self.n_refs):
            name_len = unpack_int32(_io.read(4))[0]
            ref_name = unpack(
                '{}s'.format(name_len - 1), _io.read(name_len)[:-1]
            )  # get rid of null: \x00
            ref_len = unpack_int32(_io.read(4))[0]
            self.refs.update({r: (ref_name.decode(), ref_len)})
        self._BAMheader_end = _io._handle.tell()
        self._records_voffset = _io.tell()

        self._header_block = bgzf.get_block(_io)

    def __len__(self):
        return len(self.refs)

    def __getitem__(self, key):
        return self.refs[key]

    def to_header(self):
        """Allows the user to directly copy the header of another BAM file

        Returns:
            (bytesarray): packed byte code of entire header BGZF block

        """

        return self._header_block

    def __call__(self):
        """Used as a synonym for printing by calling the object directly

        Note:
            Preferentially prints out the SAM header (if present). Otherwise, it will print
            the string representation of the BAM header dictionary

        """
        return (
            self._SAMheader_raw.decode().rstrip()
            if self._SAMheader_raw
            else self.refs
        )

    def __repr__(self):
        return (
            self._SAMheader_raw.decode().rstrip()
            if self._SAMheader_raw
            else str(self.refs)
        )

    def __str__(self):
        """Used for printing the header

        Note:
            Preferentially prints out the SAM header (if present). Otherwise, it will print
            the string representation of the BAM header dictionary

        """

        return (
            self._SAMheader_raw.decode().rstrip()
            if self._SAMheader_raw
            else str(self.refs)
        )


class BamReader(bgzf.BgzfReader):
    """The BAM reader. Heavily modified from Peter Cock's BgzfReader.

    Attributes:
        header: representation of header data (if present)
        lengths (:py:obj:`list` of :py:obj:`int`): lengths of references listed in header
        nocoordinate (int): number of reads that have no coordinates
        nreferences (int): number of references in header
        ref2tid (:py:obj:`dict` of :py:obj:`str`, :py:obj:`int`): refernce names and refID dictionary
        references (:py:obj:`list` of :py:obj:`str`): names of references listed in header
        text (str): SAM header (if present)
        unmapped (int): number of unmapped reads

    Note:
        This implementation is likely to change. While the API was meant to
        mirror `pysam`, it makes sense to include the `pysam`-like API in an extension
        that will wrap the core reader. This would be a major refactor, and therefore
        will not happen any time soon (30 May 2018).

    """

    # records are binary BAM records (fetch can read them raw)
    _binary_records = True

    def __init__(
        self,
        filepath_or_object,
        mode='rb',
        max_cache=128,
        index_filename=None,
        filename=None,
        check_header=False,
        check_sq=True,
        reference_filename=None,
        filepath_index=None,
        require_index=False,
        duplicate_filehandle=None,
        ignore_truncation=False,
    ):
        """Initialize the class.

        Args:
            filepath_or_object (str | :py:obj:`file`): the path or file object of the BAM file
            mode (str): Mode for reading. BAM files are binary by nature (default: 'rb').
            max_cache (int): number of desired LRU cache size, preferably a multiple of 2 (default: 128).
            index_filename (str): path to index file (BAI) if it is named differently than the BAM file (default: None).
            filename (str | :py:obj:`file`): synonym for `filepath_or_object`
            check_header (bool): Obsolete method maintained for backwards compatibility (default: False)
            check_sq (bool): Inspect BAM file for `@SQ` entries within the header
            reference_filename (str): reference FASTA; used for CRAM files and ignored for BAM, as in pysam
            filepath_index (str): synonym for `index_filename`
            require_index (bool): require the presence of an index file or raise (default: False)
            duplicate_filehandle (bool): Not implemented. Raises warning if True.
            ignore_truncation (bool): Whether or not to allow trucated file processing (default: False).

        """

        # # Connect to the BAM file
        # self._handle = handle
        super_args = {
            'filepath_or_object': locals()['filepath_or_object'],
            'mode': locals()['mode'],
            'max_cache': locals()['max_cache'],
            'filename': locals()['filename'],
            'ignore_truncation': locals()['ignore_truncation'],
            'duplicate_filehandle': locals()['duplicate_filehandle'],
        }
        super(BamReader, self).__init__(**super_args)

        self._ignore_truncation = ignore_truncation
        self._truncated = self._check_truncation()

        # Check BAM file integrity
        if not self._ignore_truncation:
            if self._truncated:
                raise Exception(
                    'BAM file may be truncated. Set ignore_truncation=True if you wish to continue'
                )

        # Connect and process the Index file (if present)
        self._index_ext = None
        self._index = None

        if (
            filepath_index
            and index_filename
            and index_filename != filepath_index
        ):
            raise IOError('Use index_filename or filepath_or_object. Not both')

        self._check_idx = self.check_index(
            index_filename if index_filename else filepath_index, require_index
        )
        self._init_index()

        # Load in the BAM header as an instance attribute
        self._load_header(check_sq)

        # Helper dictionary for changing reference names to refID/TID
        self.ref2tid = {v[0]: k for k, v in self._header.refs.items()}

        # Final exception handling
        if check_header:
            warnings.warn('Obsolete method', UserWarning)
        if duplicate_filehandle:
            warnings.warn(
                'duplicate_filehandle not necessary as the C API for samtools is not used',
                UserWarning,
            )

    def check_index(self, index_filename=None, req_idx=False):
        """Checks to make sure index file is available. If not, it disables random access.

        Args:
            index_filename (str): path to index file (BAI) if it does not fit naming convention (default: None).
            req_idx (bool): Raise error if index file is not present (default: False).

        Returns:
            (bool): True if index is present, else False

        Raises:
            IOError: If the index file is closed or index could not be opened

        Warns:
            UserWarning: If index could not be loaded. Random access is disabled.

        Examples:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam)
            >>> bam.check_index(bamnostic.example_bam + '.bai')
            True

            >>> bam.check_index('not_a_file.bai')
            False

        """

        if index_filename is None:
            for possible_index_path, ext in self._index_candidates(
                self._handle.name
            ):
                if os.path.isfile(possible_index_path):
                    self._index_path = possible_index_path
                    self._random_access = True
                    self._index_ext = ext
                    return True
            if req_idx:
                raise IOError('htsfile is closed or index could not be opened')
            warnings.warn(
                'No index file was found. Random access disabled', UserWarning
            )
            self._random_access = False
            return False
        else:
            if os.path.isfile(index_filename):
                self._index_path = index_filename
                self._random_access = True
                self._index_ext = index_filename.split('.')[-1]
                return True
            else:
                if req_idx:
                    raise IOError(
                        'htsfile is closed or index could not be opened'
                    )
                warnings.warn(
                    "Index file '{}' was not found. Random access disabled".format(
                        index_filename
                    ),
                    UserWarning,
                )
                self._random_access = False
                return False

    def _index_candidates(self, file_path):
        """List the index paths to look for next to `file_path`, in priority order.

        Args:
            file_path (str): path of the alignment file

        Returns:
            list of tuple: ``(index_path, extension)`` pairs
        """
        return _candidate_index_paths(file_path)

    def _open_index(self, index_path, extension):
        """Open an index file of the given kind.

        Args:
            index_path (str): path to the index file
            extension (str): ``'bai'`` or ``'csi'``

        Returns:
            :py:class:`bamnostic.bai.Bai` or :py:class:`bamnostic.csi.Csi`: the index
        """
        if extension == 'csi':
            return csi.Csi(index_path)
        return bai.Bai(index_path)

    def _reopen(self):
        """Open a second, independent reader on the same file and index.

        Returns:
            BamReader: a reader of the same class with its own file handle

        Raises:
            ValueError: if this reader was not opened from a path on disk
        """
        file_path = getattr(self._handle, 'name', None)
        if not hasattr(file_path, 'split') or not os.path.isfile(file_path):
            raise ValueError(
                'a second iterator requires a file opened from a path on disk'
            )
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            return type(self)(
                file_path,
                index_filename=getattr(self, '_index_path', None),
                check_sq=False,
                ignore_truncation=self._ignore_truncation,
            )

    def _init_index(self):
        """Initialize the index file (BAI)"""

        if self._check_idx:
            self._index = self._open_index(self._index_path, self._index_ext)

            self.__nocoordinate = self._index.n_no_coor
            self.__mapped = sum(
                self._index.unmapped[ref_id].n_mapped
                for ref_id in self._index.unmapped
            )
            self.__unmapped = sum(
                self._index.unmapped[ref_id].n_unmapped
                for ref_id in self._index.unmapped
            )

    @property
    def nocoordinate(self):
        """Get the number of reads without coordiantes according to the statistics recorded in the index.

        Returns:
            (int): sum of reads without coordinates
        """
        self._require_index_statistics()
        return self.__nocoordinate

    @property
    def mapped(self):
        """Get the number of mapped reads according  to the statistics recorded in the index.

        Returns:
            (int): sum of mapped reads
        """
        self._require_index_statistics()
        return self.__mapped

    @property
    def unmapped(self):
        """Get the number of unmapped reads without coordiantes **and**
        without coordinate.

        Returns:
            (int): sum of unmapped reads and reads without coordinates
        """
        self._require_index_statistics()
        return self.__unmapped + (self.__nocoordinate or 0)

    def _require_index_statistics(self):
        """Raise if the per-reference read counts stored in an index are unavailable.

        Raises:
            ValueError: if no index file (BAI or CSI) was loaded
        """
        if getattr(self, '_index', None) is None:
            raise ValueError(
                'mapping information not recorded in index or index not available'
            )

    def _check_sq(self):
        """Inspect BAM file for @SQ entries within the header

        The implementation of this check is for BAM files specifically. I inspects
        the SAM header (if present) for the `@SQ` entires. However, if the SAM header
        is not present, will inspect the BAM header for reference sequence entries. If this
        test ever returns `FALSE`, the BAM file is not operational.

        Returns:
            (bool): True if present, else false

        Example:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> bam._check_sq()
            True

        """

        if self._header._header_length == 0:
            if not self._header.refs:
                return False
        else:
            if 'SQ' not in self._header.SAMheader:
                return False
        return True

    def _load_header(self, check_sq=True):
        """Loads the header into the reader object

        Args:
            check_sq (bool): whether to check for file header or not (default: True).

        Raises:
            KeyError: If 'SQ' entry is not present in BAM header
        """

        self._install_header(BAMheader(self), check_sq)

    def _install_header(self, parsed_header, check_sq=True):
        """Store a parsed header and the pysam-style attributes derived from it.

        Args:
            parsed_header: a :py:class:`BAMheader`, or an object with the same attributes
            check_sq (bool): raise if the header lists no reference sequences

        Raises:
            KeyError: if `check_sq` is set and there are no ``@SQ`` entries
        """
        self._header = parsed_header
        self.header = (
            self._header.SAMheader if self._header.SAMheader else self._header
        )
        self.text = self._header._SAMheader_raw

        # make compatible with pysam attributes, even though the data exists elsewhere
        self.__references = []
        self.__lengths = []
        for n in range(self._header.n_refs):
            self.__references.append(self._header.refs[n][0])
            self.__lengths.append(self._header.refs[n][1])
        self.__nreferences = self._header.n_refs

        if check_sq:
            if not self._check_sq():
                raise KeyError('No SQ entries in header')

    @property
    def references(self):
        """Get all references used in alignment.

        Returns:
            (:py:obj:`tuple` of :py:obj:`str`): reference names

        """
        return tuple(self.__references)

    @property
    def nreferences(self):
        """Get the number of references listed in alignment

        Returns:
            (int): count of references

        """
        return self.__nreferences

    @property
    def lengths(self):
        """Get all reference lengths used in alignment.

        Returns:
            (:py:obj:`tuple` of :py:obj:`int`): reference lengths

        """
        return tuple(self.__lengths)

    def _check_truncation(self):
        """Confusing function to check for file truncation.

        Every BAM file should contain an EOF signature within the last
        28 bytes of the file. This function checks for that signature.

        Returns:
            (bool): True if truncated, else False

        Warns:
            BytesWarning: if no EOF signature found.
        """

        temp_pos = self._handle.tell()
        self._handle.seek(-28, 2)
        eof = self._handle.read()
        self._handle.seek(temp_pos)
        if eof == bgzf._bgzf_eof:
            return False
        else:
            warnings.warn(
                'No EOF character found. File may be truncated', BytesWarning
            )
            return True

    def pileup(self):
        raise NotImplementedError(
            'Pileup is not implemented. Consider using `fetch` instead'
        )

    def has_index(self):
        """Checks if file has index and it is open

        Returns:
            bool: True if present and opened, else False
        """

        return bool(self._check_idx and self._index)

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
        """Creates a generator that returns all reads within the given region. (inclusive, exclusive)

        Args:
            contig (str): name of reference/contig
            start (int): start position of region of interest (0-based)
            stop (int): stop position of region of interest (0-based)
            region (str): SAM region formatted string. Accepts tab-delimited values as well
            tid (int): the refID or target id of a reference/contig
            until_eof (bool): iterate until end of file
            multiple_iterators (bool): give this query its own view into the BAM file so it
                can be consumed alongside other iteration over the same file (default: False).
                Notice: each iterator opens a new file handle and index, so overhead will apply.
            reference (str): synonym for `contig`
            end (str): synonym for `stop`
            one_based (bool): read the start of a SAM region string (``'chr1:100-200'``) as
                1-based and inclusive, as ``samtools`` does (default: False, 0-based).
                Tab-delimited (BED-style) strings and the `start`/`stop` arguments are
                always 0-based.

        Yields:
            reads over the region of interest if any

        Raises:
            ValueError: if the genomic coordinates are out of range or invalid
            KeyError: Reference is not found in header

        Note:
            SAM region formatted strings take on the following form:
            'chr1:100000-200000'

        Usage:
            .. code-block:: python

                AlignmentFile.fetch(contig='chr1', start=1, stop= 1000)
                AlignmentFile.fetch('chr1', 1, 1000)
                AlignmentFile.fetch('chr1:1-1000')
                AlignmentFile.fetch('chr1', 1)
                AlignmentFile.fetch('chr1')

        Examples:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> next(bam.fetch('chr1', 1, 100)) # doctest: +ELLIPSIS, +NORMALIZE_WHITESPACE
            EAS56_57:6:190:289:82 69 chr1 100 0 * = 100 0 CTCAAGGTTGTTGCAAGGGGGTCTATGTGAACAAA ... MF:i:192

            >>> next(bam.fetch('chr10', 1, 10))
            Traceback (most recent call last):
                ...
            KeyError: 'chr10 was not found in the file header'

            >>> next(bam.fetch('chr1', 1700, 1701))
            Traceback (most recent call last):
                ...
            ValueError: Genomic region out of bounds.

            >>> next(bam.fetch('chr1', 100, 10))
            Traceback (most recent call last):
                ...
            ValueError: Malformed region: start should be <= stop, you entered 100, 10

            SAM region strings can be read the way ``samtools`` reads them:

            >>> bam.count('chr1:100-100', one_based=True) == bam.count('chr1', 99, 100)
            True
            >>> bam.count('chr1:100-100')  # 0-based default: an empty interval
            0

            Independent iterators can be consumed side by side:

            >>> first = bam.fetch('chr1', 100, 120, multiple_iterators=True)
            >>> second = bam.fetch('chr2', 100, 120, multiple_iterators=True)
            >>> next(first).reference_name, next(second).reference_name
            ('chr1', 'chr2')

        """
        # Inclusive, exclusive. This means if start and stop are
        # the same, then the user is *essentially* looking at nothing
        # e.g. a = "abc"; print(a[1:1]) -> ''
        if start is not None and start == stop:
            return

        if not self._random_access:
            raise ValueError(
                'Random access not available due to lack of index file'
            )
        if multiple_iterators:
            for independent_read in self._independent_fetch(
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
                yield independent_read
            return

        if self._is_unplaced_request(contig, reference, region, tid):
            for unplaced_read in self._fetch_unplaced():
                yield unplaced_read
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

        # from the index, get the virtual offset of the chunk that
        # begins the overlapping region of interest
        first_read_block = self._index.query(
            query.tid, query.start, query.stop
        )
        if first_read_block is None:
            return
        # move to that virtual offset...should load the block into the cache
        # if it hasn't been visited before
        self.seek(first_read_block)

        if self._binary_records and not until_eof:
            for overlapping_read in self._overlapping_records(query):
                yield overlapping_read
            return

        for next_read in self:
            if not until_eof:
                if next_read.reference_name != query.contig:
                    return
                if next_read.pos >= query.stop:
                    return
                if _alignment_end(next_read) <= query.start:
                    continue
                yield next_read

            # Read until the end of file
            else:
                try:
                    yield next_read
                except Exception:
                    return
        else:
            return

    def _overlapping_records(self, query):
        """Yield the reads from the current position that overlap a region.

        Each record's position is checked from its fixed fields, and a full
        :py:class:`bamnostic.AlignedSegment` is built only for the records that
        overlap: an index chunk can start well before the region, and the reads
        before it are skipped without being decoded.
        """
        from bamnostic.sam import _RecordSource

        while True:
            record = self._next_record_bytes()
            if record is None:
                return
            reference_id, position, alignment_end = _record_extent(record)
            if reference_id != query.tid or position >= query.stop:
                return
            if alignment_end <= query.start:
                continue
            yield bamnostic.AlignedSegment(_RecordSource(self, record))

    def _next_record_bytes(self):
        """Read the next binary record, with its 4-byte ``block_size``.

        Returns:
            bytes: the record, or None at the end of the data. A record cut short is
            returned as it is, so that :py:class:`bamnostic.AlignedSegment` reports it.
        """
        size_bytes = self.read(4)
        if not size_bytes:
            return None
        if len(size_bytes) < 4:
            return size_bytes
        return size_bytes + self.read(struct.unpack('<i', size_bytes)[0])

    def _validate_query(self, query, tid=None):
        """Fill in and check the reference and bounds of a parsed region, in place.

        Args:
            query (:py:class:`bamnostic.utils.Roi`): the parsed region
            tid (int): the reference ID the caller passed, if any

        Raises:
            KeyError: if the reference is not in the header
            ValueError: if the region is malformed or out of bounds
        """
        if query.tid is not None and query.contig is None:
            query.contig = self.get_reference_name(tid)
        elif query.tid is not None and query.contig is not None:
            if self.ref2tid[query.contig] != tid:
                raise ValueError('tid and contig name do not match')
        elif query.contig is not None and query.tid is None:
            try:
                query.tid = self.ref2tid[query.contig]
            except KeyError:
                raise KeyError(
                    '{} was not found in the file header'.format(query.contig)
                )

        try:
            if query.start is None:
                query.start = 0
            if query.start < 0:
                raise ValueError(
                    'Malformed region: start should be >= 0, you entered {}'.format(
                        query.start
                    )
                )
            if query.start > self._header.refs[query.tid][1]:
                raise ValueError('Genomic region out of bounds.')
            if query.stop is None:
                query.stop = self._header.refs[query.tid][1]
            if query.start > query.stop:
                raise ValueError(
                    'Malformed region: start should be <= stop, you entered {}, {}'.format(
                        query.start, query.stop
                    )
                )
        except KeyError:
            raise KeyError(
                '{} was not found in the file header'.format(query.contig)
            )

    def count(
        self,
        contig=None,
        start=None,
        stop=None,
        region=None,
        until_eof=False,
        tid=None,
        read_callback='nofilter',
        reference=None,
        end=None,
        one_based=False,
    ):
        r"""Count the number of reads in the given region

        Note: this counts the number of reads that **overlap** the given region.

        Can potentially make use of a filter for the reads (or custom function
        that returns `True` or `False` for each read).

        Args:
            contig (str): the reference name (Default: None)
            reference (str): synonym for `contig` (Default: None)
            start (int): 0-based inclusive start position (Default: None)
            stop (int): 0-based exclusive start position (Default: None)
            end (int): Synonym for `stop` (Default: None)
            region (str): SAM-style region format. \
                Example: 'chr1:10000-50000' (Default: None)
            until_eof (bool): count number of reads from start to end of file \
                Note, this can potentially be an expensive operation. \
                (Default: False)
            read_callback (str|function): select (or create) a filter of which \
                reads to count. Built-in filters:

                * `all`: skips reads that contain the following flags:

                    * 0x4 (4): read unmapped
                    * 0x100 (256): not primary alignment
                    * 0x200 (512): QC Fail
                    * 0x400 (1024): PCR or optical duplicate
                * `nofilter`: uses all reads (Default)
                * The user can also supply a custom function that \
                    returns boolean objects for each read
        Returns:
            (int): count of reads in the given region that meet parameters

        Raises:
            ValueError: if genomic coordinates are out of range or invalid or random access is disabled
            RuntimeError: if `read_callback` is not properly set
            KeyError: Reference is not found in header
            ValueError: if genomic region is malformed

        Notes:
            SAM region formatted strings take on the following form:
            'chr1:100000-200000'

        Usage:
                AlignmentFile.count(contig='chr1', start=1, stop= 1000)
                AlignmentFile.count('chr1', 1, 1000)
                AlignmentFile.count('chr1:1-1000')
                AlignmentFile.count('chr1', 1)
                AlignmentFile.count('chr1')

        Example:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> bam.count('chr1', 1, 100)
            2

            >>> bam.count('chr1', 1, 100, read_callback='all')
            1

            >>> bam.count('chr10', 1, 10)
            Traceback (most recent call last):
                ...
            KeyError: 'chr10 was not found in the file header'

            >>> bam.count('chr1', 1700, 1701)
            Traceback (most recent call last):
                ...
            ValueError: Genomic region out of bounds.

            >>> bam.count('chr1', 100, 10)
            Traceback (most recent call last):
                ...
            ValueError: Malformed region: start should be <= stop, you entered 100, 10

        """

        # pass the signature to fetch
        check_read_callback(read_callback)
        signature = locals()
        signature.pop('read_callback')
        signature.pop('self')
        roi_reads = self.fetch(**signature)
        # make `nofilter` the default filter unless told otherwise
        # read_callback = kwargs.get('read_callback', 'nofilter')

        # go through all the reads over a given region and count them
        count = 0
        for read in roi_reads:
            if filter_read(read, read_callback):
                count += 1
        return count

    def count_coverage(
        self,
        contig=None,
        start=None,
        stop=None,
        region=None,
        quality_threshold=15,
        read_callback='all',
        reference=None,
        end=None,
        base_quality_threshold=0,
        one_based=False,
    ):
        """ Counts the coverage of each base supported by a read the given interval.

        Given an interval (inclusive, exclusive), this method pulls each read that overlaps
        with the region. To ensure that the read truly overlaps with the region, the CIGAR string
        is required. These reads can further be filtered out by their flags, MAPQ qualities, or
        custom filtering function. Using the CIGAR string, the aligned portion of the read
        is traversed and the presence of each nucleotide base is tallied into respective arrays.
        Additionally, the user can choose to filter the counted bases based on its base quality
        score that is stored in the quality string.

        Args:
            contig (str): the reference name (Default: None)
            reference (str): synonym for `contig` (Default: None)
            start (int): 0-based inclusive start position (Default: None)
            stop (int): 0-based exclusive start position (Default: None)
            end (int): Synonym for `stop` (Default: None)
            region (str): SAM-style region format. \
                Example: 'chr1:10000-50000' (Default: None)
            quality_threshold (int): MAPQ quality threshold (Default: 15)
            base_quality_threshold (int): base quality score threshold (Default: 0)
            read_callback (str|function): select (or create) a filter of which \
                reads to count. Built-in filters:

                * `all`: skips reads that contain the following flags:
                    * 0x4 (4): read unmapped
                    * 0x100 (256): not primary alignment
                    * 0x200 (512): QC Fail
                    * 0x400 (1024): PCR or optical duplicate

                * `nofilter`: uses all reads (Default)
                * The user can also supply a custom function that \
                    returns boolean objects for each read
        Returns:
            (:py:obj:`array.array`): Four arrays in the order of **A**, **C**, **G**, **T**

        Raises:
            ValueError: if genomic coordinates are out of range or invalid, random access is
                disabled, or nucleotide base is unrecognized
            RuntimeError: if `read_callback` is not properly set
            KeyError: Reference is not found in header
            ValueError: if genomic region is malformed

        Notes:
            SAM region formatted strings take on the following form:
            'chr1:100-200'

        Usage:
                AlignmentFile.count_coverage(contig='chr1', start=1, stop= 1000)
                AlignmentFile.count_coverage('chr1', 1, 1000)
                AlignmentFile.count_coverage('chr1:1-1000')
                AlignmentFile.count_coverage('chr1', 1)
                AlignmentFile.count_coverage('chr1')

        Examples:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> for arr in bam.count_coverage('chr1', 100, 150): # doctest: +ELLIPSIS, +NORMALIZE_WHITESPACE
            ...     print("array('{}', {})".format(arr.typecode, list(map(int, arr.tolist()))))
            array('L', [0, 0, 0, 0, ..., 0, 0, 0, 0, 0])
            array('L', [0, 0, 0, 0, ..., 15, 0, 14, 0, 0])
            array('L', [1, 1, 2, 2, ..., 0, 0, 0, 0, 14])
            array('L', [0, 0, 0, 0, ..., 0, 15, 0, 14, 0])

            >>> for arr in bam.count_coverage(  # doctest: +ELLIPSIS, +NORMALIZE_WHITESPACE
            ...         'chr1', 100, 150, quality_threshold=20, base_quality_threshold=25):
            ...     print("array('{}', {})".format(arr.typecode, list(map(int, arr.tolist()))))
            array('L', [0, 0, 0, 0, ..., 0, 0, 0, 0, 0])
            array('L', [0, 0, 0, 0, ..., 13, 0, 14, 0, 0])
            array('L', [1, 1, 2, 2, ..., 0, 0, 0, 0, 13])
            array('L', [0, 0, 0, 0, ..., 0, 14, 0, 13, 0])

        """

        check_read_callback(read_callback)
        query = self._resolve_region(
            contig=contig,
            start=start,
            stop=stop,
            region=region,
            reference=reference,
            end=end,
            one_based=one_based,
        )
        if query.tid is None:
            query.tid = self.get_tid(query.contig)
        start = query.start if query.start is not None else 0
        stop = (
            query.stop
            if query.stop is not None
            else self._header.refs[query.tid][1]
        )
        signature = {'contig': query.contig, 'start': start, 'stop': stop}

        adenine = array.array('L', [0] * (stop - start))
        cytosine = adenine[:]
        guanine = adenine[:]
        thymine = adenine[:]

        for read in self.fetch(**signature):
            if read.cigarstring is not None and read.mapq >= quality_threshold:
                if filter_read(read, read_callback):
                    for base, index in cigar_alignment(
                        seq=read.seq,
                        cigar=read.cigarstring,
                        start_pos=read.pos,
                        qualities=read.query_qualities,
                        base_qual_thresh=base_quality_threshold,
                    ):
                        if start <= index < stop:
                            if base == 'A':
                                adenine[
                                    index - start if index - start > 0 else 0
                                ] += 1
                            elif base == 'G':
                                guanine[
                                    index - start if index - start > 0 else 0
                                ] += 1
                            elif base == 'C':
                                cytosine[
                                    index - start if index - start > 0 else 0
                                ] += 1
                            elif base == 'T':
                                thymine[
                                    index - start if index - start > 0 else 0
                                ] += 1

        return adenine, cytosine, guanine, thymine

    def get_index_stats(self):
        """Inspects the index file (BAI) for alignment statistics.

        Every BAM index file contains metrics regarding the alignment
        process for the given BAM file. The stored data are the number
        of mapped and unmapped reads for a given reference. Unmapped reads
        are paired end reads where only one part is mapped. Additionally,
        index files also contain the number of unplaced unmapped reads. This
        is stored within the `nocoordinate` instance attribute (if present).

        Returns:
            idx_stats (:py:obj:`list` of :py:obj:`tuple`): list of tuples for each reference
                in the order seen in the header. Each tuple contains the number of mapped
                reads, unmapped reads, and the sum of both.

        Raises:
            AssertionError: if the index file is not available

        Example:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> bam.get_index_stats()
            [(1446, 18, 1464), (1789, 17, 1806)]

            >>> bam_no_bai = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb', index_filename='not_a_file.bai')
            >>> bam_no_bai.get_index_stats()
            Traceback (most recent call last):
                ...
            AssertionError: No index available

        """

        assert self._check_idx, 'No index available'
        idx_stats = []
        for ref in range(self._header.n_refs):
            try:
                mapped = self._index.unmapped[ref].n_mapped
                unmapped = self._index.unmapped[ref].n_unmapped
                idx_stats.append((mapped, unmapped, mapped + unmapped))
            except KeyError:
                idx_stats.append((0, 0, 0))
        return idx_stats

    def is_valid_tid(self, tid):
        """Return `True` if TID/RefID is valid.

        Returns:
            `True` if TID/refID is valid, else `False`

        Example:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> bam.is_valid_tid(0)
            True

            >>> bam.is_valid_tid(10) # because there are only 2 in this file
            False
        """
        return True if tid in self._header.refs else False

    def get_reference_name(self, tid):
        """Convert TID/refID to reference name.

        The TID/refID is the position a reference sequence is seen
        within the header file of the BAM file. The references are
        sorted by ASCII order. Therefore, for a **Homo sapien** aligned
        to GRCh38, 'chr10' comes before 'chr1' in the header. Therefore,
        'chr10' would have the TID/refID of 0, not 'chr1'.

        Args:
            tid (int): TID/refID of desired reference/contig

        Returns:
            String representation of chromosome if valid, else None

        Raises:
            KeyError: if TID/refID is not valid

        Examples:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> bam.get_reference_name(0) # doctest: +ALLOW_UNICODE
            \'chr1'

            >>> bam.get_reference_name(10)
            Traceback (most recent call last):
                ...
            KeyError: '10 is not a valid TID/refID for this file.'

        """
        if self.is_valid_tid(tid):
            return self._header.refs[tid][0]
        else:
            raise KeyError(
                '{} is not a valid TID/refID for this file.'.format(tid)
            )

    def get_tid(self, reference):
        """Convert reference/contig name to refID/TID.

        The TID/refID is the position a reference sequence is seen
        within the header file of the BAM file. The references are
        sorted by ASCII order. Therefore, for a **Homo sapien** aligned
        to GRCh38, 'chr10' comes before 'chr1' in the header. Therefore,
        'chr10' would have the TID/refID of 0, not 'chr1'.

        Args:
            reference (str): reference/contig name

        Returns:
            (int): the TID/refID of desired reference/contig

        Raises:
            KeyError: if reference name not found file header

        Example:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> bam.get_tid('chr1')
            0

            >>> bam.get_tid('chr10')
            Traceback (most recent call last):
                ...
            KeyError: 'chr10 was not found in the file header'

        """

        tid = self.ref2tid.get(reference, -1)
        if tid == -1:
            raise KeyError(
                '{} was not found in the file header'.format(reference)
            )
        return tid

    def mate(self, AlignedSegment):
        """Gets the mate to a given AlignedSegment.

        Note:
            Slow, when compared to the C-API. Not meant for high-throughput analysis.

        Does not advance current iterator position.

        Args:
            AlignedSegment (:py:class:`bamnostic.AlignedSegment`): a bamnostic AlignedSegment read with a mate

        Returns:
            (:py:class:`bamnostic.AlignedSegment`): if read has a valid mate, else None

        Raises:
            ValueError: if AlignedSegment is unpaired

        """
        with self._reopen() as mate_head:

            # Don't look if there isn't a pair
            if not AlignedSegment.is_paired:
                raise ValueError('Read is unpaired')

            # Based on standard convention
            read_name_base = _template_name(AlignedSegment.read_name)
            rnext = AlignedSegment.next_reference_id

            # Look for available mate information
            if rnext < 0:
                return None  # Information is unavailable
            pnext = AlignedSegment.next_reference_start
            if pnext < 0:
                return None  # no information available on read

            mate_gen = mate_head.fetch(tid=rnext, start=pnext, stop=pnext + 1)
            for read in mate_gen:
                if (
                    read.pos != pnext
                    or _template_name(read.read_name) != read_name_base
                ):
                    continue
                if AlignedSegment.is_read1 is not read.is_read1:
                    return read

    def head(self, n=5, multiple_iterators=False):
        """ List out the first **n** reads of the file.

        This method is primarily used when doing an initial exploration
        of the data. Whether or not `multiple_iterators` is used, cursor
        position within the file will not change.

        Note:
            Using `multiple_interators` opens a new file object of the
            same file currently in use and, thus, impacts the memory
            footprint of your analysis.

        Args:
            n (int): number of aligned reads to print (default: 5)
            mutliple_iterators (bool): Whether to use current file object or create a new one (default: False).

        Returns:
            head_reads (:py:obj:`list` of :py:obj:`AlignedSegment`): list of **n** reads from the front of the BAM file

        Example:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> bam.head(n=5, multiple_iterators = False)[0] # doctest: +ELLIPSIS, +NORMALIZE_WHITESPACE
            EAS56_57:6:190:289:82	...	MF:i:192

            >>> bam.head(n = 5)[1] # doctest: +ELLIPSIS, +NORMALIZE_WHITESPACE
            EAS56_57:6:190:289:82	...	UQ:i:0

        """
        if multiple_iterators:
            head_iter = self._reopen()
        else:
            curr_pos = self.tell()
            # BAMheader uses byte specific positions (and not BGZF virtual offsets)
            #             self._handle.seek(self._header._BAMheader_end)
            self.seek(self._header._records_voffset)
            head_iter = self

        head_reads = [next(head_iter) for read in range(n)]

        if multiple_iterators:
            # close the independent file object
            head_iter.close()
        else:
            # otherwise, just go back to old position
            self.seek(curr_pos)
            assert self.tell() == curr_pos
        return head_reads

    def _resolve_region(
        self,
        contig=None,
        start=None,
        stop=None,
        region=None,
        tid=None,
        reference=None,
        end=None,
        one_based=False,
    ):
        """Turn user region arguments into a region of interest.

        Contig names are matched against the header before any string
        splitting, so names containing ``:``, ``-`` or ``*`` (for example
        ``HLA-A*01:01:01:01``) are honored. Region strings may also use the
        ``{contig}:start-stop`` form and thousands separators. Coordinates keep
        the existing bamnostic convention used by :py:func:`parse_region`.

        Args:
            contig (str): name of reference/contig
            start (int): start position of region of interest (0-based)
            stop (int): stop position of region of interest (0-based)
            region (str): SAM region formatted string
            tid (int): the refID or target id of a reference/contig
            reference (str): synonym for `contig`
            end (int): synonym for `stop`
            one_based (bool): read the start of a SAM region string as 1-based

        Returns:
            :py:class:`bamnostic.utils.Roi`: the parsed region of interest
        """
        region_string = region
        if (
            region_string is None
            and hasattr(contig, 'split')
            and contig not in self.ref2tid
        ):
            if ':' in contig or '\t' in contig:
                region_string = contig
                contig = None
        if region_string is not None and '\t' not in region_string:
            header_region = self._split_header_region(region_string)
            if header_region is not None:
                contig, start, stop = header_region
                if one_based and start is not None:
                    start -= 1
                region_string = None
        if region_string is not None:
            return parse_region(
                region=region_string, until_eof=True, one_based=one_based
            )
        header_contig = contig if contig is not None else reference
        if header_contig in self.ref2tid:
            if (
                contig is not None
                and reference is not None
                and contig != reference
            ):
                raise ValueError(
                    'either contig or reference must be set, not both'
                )
            if stop is not None and end is not None and stop != end:
                raise ValueError('either stop or end must be set, not both')
            query = Roi(
                header_contig, start, stop if stop is not None else end
            )
            query.tid = tid
            return query
        return parse_region(
            contig=contig,
            start=start,
            stop=stop,
            tid=tid,
            reference=reference,
            end=end,
            until_eof=True,
        )

    def _split_header_region(self, region_string):
        """Split a region string using the header's reference names.

        Args:
            region_string (str): text such as ``chr1``, ``chr1:100-200`` or
                ``{HLA-A*01:01:01:01}:1-400``

        Returns:
            tuple: ``(contig, start, stop)`` when the contig is in the header,
            otherwise None
        """
        if region_string in self.ref2tid:
            return region_string, None, None
        if region_string.startswith('{') and '}' in region_string:
            contig, _, coordinates = region_string[1:].partition('}')
            coordinates = coordinates.lstrip(':')
        else:
            contig, separator, coordinates = region_string.rpartition(':')
            if not separator:
                return None
        if contig not in self.ref2tid:
            return None
        coordinates = coordinates.replace(',', '')
        start_text, _, stop_text = coordinates.partition('-')
        start = int(start_text) if start_text else None
        stop = int(stop_text) if stop_text else None
        return contig, start, stop

    def _independent_fetch(self, **fetch_arguments):
        """Run :py:meth:`fetch` on a separate reader opened on the same file.

        The separate reader has its own file handle, block cache and index, so
        the reads it yields do not move this reader's position. It is closed
        when the generator is exhausted or discarded.

        Args:
            **fetch_arguments: the arguments given to :py:meth:`fetch`

        Yields:
            :py:class:`bamnostic.AlignedSegment`: reads over the region of interest

        Raises:
            ValueError: if the BAM file was not opened from a path on disk
        """
        independent_reader = self._reopen()
        try:
            for read in independent_reader.fetch(
                multiple_iterators=False, **fetch_arguments
            ):
                yield read
        finally:
            independent_reader.close()

    def _is_unplaced_request(self, contig, reference, region, tid):
        """Check whether the caller asked for unplaced reads with ``'*'``."""
        requested = region or contig or reference
        return tid is None and requested == '*' and '*' not in self.ref2tid

    def _fetch_unplaced(self):
        """Yield reads that have no reference (RNAME ``*``) using the index.

        Raises:
            ValueError: if random access is unavailable or the index lacks
                the per-reference statistics needed to locate unplaced reads
        """
        if not self._random_access:
            raise ValueError(
                'Random access not available due to lack of index file'
            )
        reference_statistics = getattr(self._index, 'unmapped', None) or {}
        end_offsets = [
            statistics.unmapped_end
            for statistics in reference_statistics.values()
        ]
        if end_offsets:
            self.seek(max(end_offsets))
        elif self._header.n_refs == 0:
            self.seek(self._header._records_voffset)
        else:
            raise ValueError(
                'Index does not record where unplaced reads begin'
            )
        for next_read in self:
            if next_read.refID == -1:
                yield next_read

    def __next__(self):
        """Return the next line (Py2 Compatibility)."""

        read = bamnostic.AlignedSegment(self)
        if not read:
            raise StopIteration
        return read

    def next(self):
        """Return the next line."""

        read = bamnostic.AlignedSegment(self)
        if not read:
            return
        return read

    def seekable(self):
        """Return True indicating the BGZF supports random access.

        Note:
            Modified from original Bio.BgzfReader: checks to see if BAM
            file has associated index file (BAI)

        """

        return self._check_idx


def _parse_sam_header_text(header_text):
    """Parse SAM header text into the bamnostic header dictionary.

    Each record type (``HD``, ``SQ``, ``RG``, ``PG``...) maps to a list of
    dictionaries keyed by field tag. Values are split on the first ``:`` only,
    so values that contain colons (URIs, command lines, contig names) are kept
    whole. Only the fields defined as integers by the SAM specification
    (``LN`` and ``PI``) are converted to :py:obj:`int`. ``@CO`` lines are free
    text and are kept as strings.

    Args:
        header_text (str): plain-text SAM header

    Returns:
        dict: parsed header records
    """
    header_records = {}
    for line in header_text.split('\n'):
        if not line.startswith('@'):
            continue
        record_type, _, field_text = line[1:].partition('\t')
        if record_type == 'CO':
            header_records.setdefault('CO', []).append(field_text)
            continue
        fields = {}
        for field in field_text.split('\t'):
            if not field:
                continue
            field_tag, _, field_value = field.partition(':')
            if field_tag in _INTEGER_HEADER_FIELDS:
                try:
                    field_value = int(field_value)
                except ValueError:
                    pass
            fields[field_tag] = field_value
        header_records.setdefault(record_type, []).append(fields)
    return header_records


def _candidate_index_paths(bam_path):
    """List index file locations in the order htslib looks for them.

    Args:
        bam_path (str): path to the BAM file

    Returns:
        list: ``(path, extension)`` pairs for ``.csi`` and ``.bai`` indices
    """
    absolute_path = os.path.abspath(bam_path)
    stem, extension = os.path.splitext(absolute_path)
    candidates = [
        ('{}.csi'.format(absolute_path), 'csi'),
        ('{}.bai'.format(absolute_path), 'bai'),
    ]
    if extension.lower() == '.bam':
        candidates.extend(
            [('{}.csi'.format(stem), 'csi'), ('{}.bai'.format(stem), 'bai')]
        )
    return candidates


def _record_extent(record):
    """Reference ID, position and overlap end of a binary record, from its fixed fields.

    The end follows :py:func:`_alignment_end`: the reference span of the CIGAR, or one
    base for a read without one.
    """
    reference_id, position = struct.unpack('<ii', record[4:12])
    name_length = bytearray(record[12:13])[0]
    cigar_count = struct.unpack('<H', record[16:18])[0]
    cigar_start = 36 + name_length
    cigar = struct.unpack(
        '<{}I'.format(cigar_count),
        record[cigar_start : cigar_start + 4 * cigar_count],
    )
    span = sum(
        operation >> 4
        for operation in cigar
        if operation & 0xF in (0, 2, 3, 7, 8)
    )
    return (
        reference_id,
        position,
        position + span if span > 0 else position + 1,
    )


def _alignment_end(read):
    """Return the exclusive reference end used for region overlap.

    Reads without a reference span (no CIGAR) occupy one base, as in htslib.
    """
    if read.reference_end is None or read.reference_end <= read.pos:
        return read.pos + 1
    return read.reference_end


def _template_name(read_name):
    """Remove a trailing ``/1`` or ``/2`` mate suffix from a read name."""
    return _TRAILING_MATE_SUFFIX.sub('', read_name)


def _sam_header_to_ref_list(header):
    """Modified code from Peter Cock's `BamWriter`__.

    __ https://github.com/peterjc/biopython/blob/SamBam2015/Bio/Sequencing/SamBam/__init__.py#L1714

    Removes blank lines, ensures trailing newlines, spots some errors.

    """
    references = []
    for line in header.split('\n'):
        if line.startswith('@SQ\t'):
            r = None
            l = None
            for part in line[3:].rstrip().split('\t'):
                if part.startswith('SN:'):
                    r = part[3:]
                elif part.startswith('LN:'):
                    l = int(part[3:])
            if r is None or l is None:
                raise ValueError(
                    'Malformed @SQ header (SN and LN required):\n%r' % line
                )
            references.append((r, l))
    return references


def _ref_list_to_sam_header(references):
    """Modified code from Peter Cock's `BamWriter`__.

    __ https://github.com/peterjc/biopython/blob/SamBam2015/Bio/Sequencing/SamBam/__init__.py#L1714

    Removes blank lines, ensures trailing newlines, spots some errors.

    """
    return ''.join(
        ['@SQ\tSN:%s\tLN:%i\n' % (name, length) for name, length in references]
    )


def _check_header_text(text):
    """Modified code from Peter Cock's `BamWriter`__.

    __ https://github.com/peterjc/biopython/blob/SamBam2015/Bio/Sequencing/SamBam/__init__.py#L1714

    Removes blank lines, ensures trailing newlines, spots some errors.

    """

    lines = []
    for line in text.split('\n'):
        if not line:
            continue
            # raise ValueError("Blank line in header")
        elif line[0] != '@':
            raise ValueError(
                'SAM header lines must start with @, not %s' % line
            )
        lines.append(line + '\n')
    return ''.join(lines)


def _cross_check_header_refs(
    reads, header='', referencenames=None, referencelengths=None
):
    """Modified code from Peter Cock's `BamWriter`__.

    __ https://github.com/peterjc/biopython/blob/SamBam2015/Bio/Sequencing/SamBam/__init__.py#L1714
    """
    if not header:
        # If the reads argument is a SamIterator or BamIterator this works:
        try:
            header = reads.text
        except AttributeError:
            pass
    if referencenames is not None or referencelengths is not None:
        assert len(referencenames) == len(referencelengths)
        references = list(zip(referencenames, referencelengths))
        alt_refs = _sam_header_to_ref_list(header)
        if not alt_refs:
            # Append minimal @SQ lines to the header
            header += _ref_list_to_sam_header(references)
        elif alt_refs != references:
            raise ValueError(
                'Reference names and lengths inconsistent with header @SQ lines'
            )
    else:
        references = _sam_header_to_ref_list(header)
    return header, references


class BamWriter(bgzf.BgzfWriter):

    # Number of references in the header written by this writer (None when appending
    # to an existing file, whose header is not read back).
    _reference_count = None
    # True while no header has been written: one is written before the first record
    # (or on close), so that write_header() can still be called after opening.
    _header_pending = False

    def __init__(
        self,
        filepath_or_object,
        mode='xb',
        compresslevel=6,
        ignore_overwrite=False,
        copy_header=None,
        header=b'',
        reference_names=None,
        reference_lengths=None,
    ):
        """Useful class for writing BAM files.

        Note:
            As of right now, it is tuned for working within a pipeline where reads
            are being filtered or modified from another BAM file.

        Args:
            filepath_or_object (str | :py:obj:`file`): the path or file object of the BAM file
            mode (str): Mode for writing. BAM files are binary by nature (default: 'xb')
            compresslevel (int): desired level of Gzip compression (default: 6)
            ignore_overwrite (bool): whether or not to ignore overwrite detection
            copy_header (filepath_or_object): copy the header from another BAM file
            header (bytes): SAM-style header
            reference_names (:py:obj:`list` of :py:obj:`str`): list of all reference names used in file
            reference_lengths (:py:obj:`list` of :py:obj:`int`): list of all reference lengths used in file

        Raises:
            IOError: if the mode is not binary or is a read-only mode
            FileExistsError: if the file exists and overwriting was declined or
                exclusive creation (``x``) was requested. On Python 2 this is
                :py:obj:`OSError`.

        """
        if 'b' not in mode:
            raise IOError(
                "BAM files must be written in binary mode, try '{}b'".format(
                    mode
                )
            )
        if 'r' in mode and '+' not in mode:
            raise IOError(
                'bamnostic.bam.BamWriter cannot operate in reading (r) mode'
            )
        if hasattr(os, 'fspath') and not isinstance(
            filepath_or_object, io.IOBase
        ):
            filepath_or_object = os.fspath(filepath_or_object)

        if isinstance(filepath_or_object, io.IOBase):
            super(BamWriter, self).__init__(
                filepath_or_object, mode=mode, compresslevel=compresslevel
            )

        elif 'a' in mode:
            _remove_bgzf_eof(filepath_or_object)
            super(BamWriter, self).__init__(
                filepath_or_object, mode=mode, compresslevel=compresslevel
            )
            return None

        elif 'x' in mode:
            if os.path.exists(filepath_or_object):
                raise FileExistsError(
                    '{} already exists'.format(filepath_or_object)
                )
            super(BamWriter, self).__init__(
                filepath_or_object,
                mode=mode.replace('x', 'w'),
                compresslevel=compresslevel,
            )

        elif 'w' in mode:
            if not ignore_overwrite and os.path.isfile(filepath_or_object):
                if not yes_no(
                    '{} already exists. Going further will overwrite the file'.format(
                        filepath_or_object
                    )
                ):
                    raise FileExistsError('User declined overwrite')
            super(BamWriter, self).__init__(
                filepath_or_object, mode=mode, compresslevel=compresslevel
            )

        else:
            super(BamWriter, self).__init__(
                filepath_or_object, mode=mode, compresslevel=compresslevel
            )
            if 'r' in mode:
                return None

        self.write_header(
            copy_header=copy_header,
            header=header,
            reference_names=reference_names,
            reference_lengths=reference_lengths,
        )

    def write_header(
        self,
        copy_header=None,
        header=b'',
        reference_names=None,
        reference_lengths=None,
    ):
        """Modified code from Peter Cock's `BamWriter`__.

        __ https://github.com/peterjc/biopython/blob/SamBam2015/Bio/Sequencing/SamBam/__init__.py#L1714

            Writes the header into a BAM file. The header is written through the
            BGZF compressor and flushed so that it occupies its own BGZF block(s),
            as the BAM specification recommends.

            Args:
                copy_header (filepath_or_object): copy the header from another BAM file
                header (bytes): SAM-style header
                reference_names (:py:obj:`list` of :py:obj:`str`): list of all reference names used in file
                reference_lengths (:py:obj:`list` of :py:obj:`int`): list of all reference lengths used in file

            Raises:
                IOError: if only one of the reference lists is given, or they differ in size
                ValueError: if the reference lists disagree with ``@SQ`` lines in `header`
        """
        if copy_header is not None:
            header_text, references = _header_from_bam(copy_header)
        elif (
            header
            or reference_names is not None
            or reference_lengths is not None
        ):
            if (reference_names is None) != (reference_lengths is None):
                raise IOError(
                    'Reference names and reference lengths must both be given'
                )
            if reference_names is not None and len(reference_names) != len(
                reference_lengths
            ):
                raise IOError(
                    'Reference names and reference lengths must be equal is size'
                )
            if isinstance(header, bytes):
                header = header.decode('utf-8')
            header_text, references = _cross_check_header_refs(
                None, header, reference_names, reference_lengths
            )
            header_text = _check_header_text(header_text)
        else:
            # No header information: write an empty header (no references) before
            # the first record, unless write_header() is called again with one.
            self._header_pending = True
            return
        self._write_bam_header(header_text, references)

    def _write_bam_header(self, header_text, references):
        """Encode and write the BAM header, then flush it into its own block.

        Args:
            header_text (str | bytes): plain-text SAM header
            references (:py:obj:`list` of :py:obj:`tuple`): ``(name, length)`` pairs
        """
        self._header_pending = False
        self._reference_count = len(references)
        if isinstance(header_text, bytes):
            header_bytes = header_text
        else:
            header_bytes = header_text.encode('utf-8')
        header_record = [
            _BAM_MAGIC,
            struct.pack('<i', len(header_bytes)),
            header_bytes,
            struct.pack('<i', len(references)),
        ]
        for reference_name, reference_length in references:
            encoded_name = bgzf._as_bytes(reference_name) + b'\x00'
            header_record.append(struct.pack('<i', len(encoded_name)))
            header_record.append(encoded_name)
            header_record.append(struct.pack('<i', reference_length))
        bgzf.BgzfWriter.write(self, b''.join(header_record))
        self.flush()

    def write(self, data):
        """Write one BAM record, keeping each record inside a single BGZF block.

        Args:
            data (bytes | bytearray | :py:class:`bamnostic.AlignedSegment`): a
                complete BAM record (including its leading ``block_size``) or a
                read obtained from a bamnostic reader
        """
        if hasattr(data, '_raw_stream'):
            data = data._raw_stream
        data = bgzf._as_bytes(data)
        if self._header_pending:
            self._write_bam_header('', [])
        self._check_references(data)
        if (
            len(data) + len(self._buffer) > bgzf._BGZF_MAX_DATA_SIZE
            and len(self._buffer) != 0
        ):
            self.flush()
        super(BamWriter, self).write(data)

    def _check_references(self, record):
        """Refuse a record whose reference or mate reference is not in the header.

        Such a file could not be read by htslib, samtools or bamnostic, so the error is
        raised here rather than leaving a broken file behind.

        Raises:
            ValueError: if the record refers to a reference the header does not define
        """
        if self._reference_count is None or len(record) < 36:
            return
        reference_id = struct.unpack('<i', record[4:8])[0]
        mate_reference_id = struct.unpack('<i', record[24:28])[0]
        for value in (reference_id, mate_reference_id):
            if not -1 <= value < self._reference_count:
                name_length = bytearray(record[12:13])[0]
                read_name = record[36 : 36 + name_length - 1].decode(
                    'ascii', 'replace'
                )
                raise ValueError(
                    'Read {} refers to reference {}, but the header defines {} '
                    'reference(s). Give the writer a header, for example '
                    'copy_header=<the input file>, or header=, reference_names= and '
                    'reference_lengths='.format(
                        read_name, value, self._reference_count
                    )
                )

    def close(self):
        """Write any pending header and the BGZF end-of-file marker, then close."""
        if self._header_pending:
            self._write_bam_header('', [])
        bgzf.BgzfWriter.close(self)


_BAM_MAGIC = b'BAM\x01'


def _remove_bgzf_eof(bam_path):
    """Strip the BGZF end-of-file marker so new records can be appended.

    The file is only truncated when its last 28 bytes are exactly the marker.

    Args:
        bam_path (str): path to an existing BAM file
    """
    if not os.path.isfile(bam_path):
        return
    marker_length = len(bgzf._bgzf_eof)
    with open(bam_path, 'rb+') as bam_handle:
        bam_handle.seek(0, os.SEEK_END)
        if bam_handle.tell() < marker_length:
            return
        bam_handle.seek(-marker_length, os.SEEK_END)
        if bam_handle.read() == bgzf._bgzf_eof:
            bam_handle.seek(-marker_length, os.SEEK_END)
            bam_handle.truncate()


def _header_from_bam(source):
    """Get the raw header text and reference list from another BAM file.

    Args:
        source (str | :py:class:`BamReader`): an open bamnostic reader or a path

    Returns:
        tuple: ``(header_bytes, references)`` where references is a list of
        ``(name, length)`` pairs
    """
    if isinstance(source, BamReader):
        source_header = source._header
    else:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            reader = BamReader(source, check_sq=False)
        source_header = reader._header
        reader.close()
    header_bytes = source_header._SAMheader_raw or b''
    references = [
        source_header.refs[ref_id] for ref_id in range(source_header.n_refs)
    ]
    return header_bytes, references
