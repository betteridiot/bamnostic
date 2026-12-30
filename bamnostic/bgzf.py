"""Reading and writing BGZF, the blocked GZIP format used by BAM, CRAI, CSI and TBI files.

BGZF files are series of independent GZIP members of at most 64 KiB, so a position in
the file can be given as a *virtual offset*: the byte offset of a block shifted left 16
bits, plus the offset within that block's uncompressed data. :py:class:`BgzfReader` reads
and seeks by virtual offset; :py:class:`BgzfWriter` writes blocks and the end-of-file
marker. The format is described in the `SAM specification`_.

This module began as a modified copy of the ``Bio.bgzf`` module of `Biopython`_, written
by Peter Cock, and keeps his design of the reader and writer:

    Copyright (c) 2010-2015 by Peter Cock. All rights reserved.

Biopython's ``Bio.bgzf`` is distributed under the 3-clause BSD license, the same license
as bamnostic; see the LICENSE file. bamnostic adds a block cache, line reading and
end-of-file handling, and keeps Python 2.7 compatibility.

.. _SAM specification: https://samtools.github.io/hts-specs/SAMv1.pdf
.. _Biopython: https://biopython.org

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.
"""

import sys
import zlib
import struct
import io
import os

import bamnostic  # noqa: F401 (used by the docstring examples)
from bamnostic.utils import *

_PY_VERSION = sys.version_info

if _PY_VERSION[0] == 2:
    from io import open


# Constants used in BGZF format
_bgzf_magic = b'\x1f\x8b\x08\x04'  # First 4 bytes of BAM file
_bgzf_header = b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00'  # Ideal GZIP header
# 28 null byte signature at the end of a non-truncated BAM file
_bgzf_eof = (
    b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00'
    b'\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
)
_bytes_BC = b'BC'  # "Payload" or Subfield Identifiers 1 & 2 of GZIP header

# BSIZE (total block size minus one) is a 16-bit field, so no encoded block may exceed 64 KiB.
_BGZF_MAX_BLOCK_SIZE = 1 << 16

# Fixed bytes around the DEFLATE payload: header, BSIZE, then CRC32 and ISIZE.
_BGZF_BLOCK_OVERHEAD = len(_bgzf_header) + 2 + 8

# Uncompressed bytes per block. DEFLATE can expand incompressible input (and always does at
# compression level 0), so blocks hold less than 64 KiB of data. 0xff00 is the value htslib
# uses; its worst-case encoding is well under _BGZF_MAX_BLOCK_SIZE.
_BGZF_MAX_DATA_SIZE = 0xFF00


def _as_bytes(s):
    """Used to ensure string is treated as bytes

    The output

    Args:
        s (str): string to convert to bytes

    Returns:
        byte-encoded string

    Example:
        >>> str(_as_bytes('Hello, World').decode()) # Duck typing to check for byte-type object
        'Hello, World'

    """
    if isinstance(s, bytes):
        return s
    if isinstance(s, (bytearray, memoryview)):
        return bytes(s)
    return s.encode('latin_1')


# Helper compiled structures
unpack_gzip_header = struct.Struct('<4BI2BH').unpack
_gzip_header_size = struct.calcsize('<4BI2BH')

unpack_subfields = struct.Struct('<2s2H').unpack
_subfield_size = struct.calcsize('<2s2H')

unpack_gzip_integrity = struct.Struct('<2I').unpack
_integrity_size = struct.calcsize('<2I')

unpack_bgzf_metaheader = struct.Struct('<4BI2BH2BH').unpack
_metaheader_size = struct.calcsize('<4BI2BH2BH')


def _bgzf_metaheader(handle):
    """Pull out the metadata header for a BGZF block

    BAM files essentially concatenated GZIP blocks put together into a cohesive file
    format. The caveat to this is that the GZIP blocks are specially formatted to contain
    metadata that indicates them as being part of a larger BAM file. Due to these specifications,
    these blocks are identified as BGZF blocks. Listed below are those specifications. These
    specifications can be found `here <https://samtools.github.io/hts-specs/SAMv1.pdf>`_.

    The following GZIP fields are to have these expected values:

    ==================== ===========  ===========
    Field:               Label:       Exp.Value:
    ==================== ===========  ===========
    Identifier1          **ID1**      31
    Identifier2          **ID2**      139
    Compression Method   **CM**       8
    Flags                **FLG**      4
    Subfield Identifier1 **SI1**      66
    Subfield Identifier2 **SI2**      67
    Subfield Length      **SLEN**     2
    ==================== ===========  ===========

    Args:
        handle (:py:obj:`file`): Open BAM file object

    Returns:
        :py:obj:`tuple` of (:py:obj:`tuple`, :py:obj:`bytes`): the unpacked metadata and its raw bytestring

    Raises:
        ValueError: if the header does not match expected values

    .. _here: https://samtools.github.io/hts-specs/SAMv1.pdf

    """
    block_offset = handle.tell() if hasattr(handle, 'tell') else None
    meta_raw = handle.read(_metaheader_size)
    if not meta_raw:
        raise StopIteration('End of file reached')
    if len(meta_raw) < _metaheader_size:
        raise IOError(
            'Truncated BGZF block header at offset {}'.format(block_offset)
        )
    meta = unpack_bgzf_metaheader(meta_raw)
    ID1, ID2, CM, FLG, MTIME, XFL, OS, XLEN, SI1, SI2, SLEN = meta

    # check the header integrity
    checks = [
        ID1 == 31,
        ID2 == 139,
        CM == 8,
        FLG == 4,
        SI1 == 66,
        SI2 == 67,
        SLEN == 2,
    ]

    if not all(checks):
        raise ValueError('Malformed BGZF block')

    return meta, meta_raw


def get_block(handle, offset=0):
    r"""Pulls out entire GZIP block

    Used primarily for copying the header block of a BAM file. However,
    it can be used to copy any BGZF block within a BAM file that starts at
    the given offset.

    Note:
        Does not progress file cursor position.

    Args:
        handle (:py:obj:`file`): open BAM file
        offset (int): offset of BGZF block (default: 0)

    Returns:
        Complete BGZF block

    Raises:
        ValueError: if the BGZF block header is malformed

    Example:
        >>> bam_header = get_block(bamnostic.example_bam)
        >>> try:
        ...     bam_header.startswith(b'\x1f\x8b\x08\x04')
        ... except SyntaxError:
        ...     bam_header.startswith('\x1f\x8b\x08\x04')
        True

    """

    if hasattr(handle, '_handle'):
        handle = handle._handle.name
    elif type(handle) == str:
        handle = handle
    with open(handle, 'rb') as header_handle:
        header_handle.seek(offset)  # get to the start of the BGZF block

        # Capture raw bytes of metadata header
        _, meta_raw = _bgzf_metaheader(header_handle)

        BSIZE_raw = header_handle.read(2)
        BSIZE = struct.unpack('<H', BSIZE_raw)[0]

        block_tail = header_handle.read(
            BSIZE + 1 - len(meta_raw) - len(BSIZE_raw)
        )
        return meta_raw + BSIZE_raw + block_tail


def _load_bgzf_block(handle):
    r"""Load the next BGZF block of compressed data (PRIVATE).

    BAM files essentially concatenated GZIP blocks put together into a cohesive file
    format. The caveat to this is that the GZIP blocks are specially formatted to contain
    metadata that indicates them as being part of a larger BAM file. Due to these specifications,
    these blocks are identified as BGZF blocks.

    Args:
        handle (:py:obj:`file`): open BAM file

    Returns:
        deflated GZIP data

    Raises:
        ValueError: if CRC32 or ISIZE do not match deflated data

    Example:
        >>> with open(bamnostic.example_bam,'rb') as bam:
        ...     block = _load_bgzf_block(bam)
        ...     try:
        ...         block[0] == 53 and block[1].startswith(b'BAM\x01')
        ...     except TypeError:
        ...         block[0] == 53 and block[1].startswith('BAM\x01')
        True

    """

    # Pull in the BGZF block header information
    block_offset = handle.tell() if hasattr(handle, 'tell') else None
    header, _ = _bgzf_metaheader(handle)
    XLEN = header[-4]
    bsize_bytes = handle.read(2)
    if len(bsize_bytes) < 2:
        raise IOError('Truncated BGZF block at offset {}'.format(block_offset))
    BSIZE = struct.unpack('<H', bsize_bytes)[0]

    # Expose the compressed data
    d_size = BSIZE - XLEN - 19
    compressed = handle.read(d_size)
    integrity = handle.read(_integrity_size)
    if len(compressed) < d_size or len(integrity) < _integrity_size:
        raise IOError(
            'Truncated BGZF block at offset {}: the file ends inside it'.format(
                block_offset
            )
        )
    d_obj = zlib.decompressobj(-15)
    data = d_obj.decompress(compressed) + d_obj.flush()

    # Checking data integrity
    CRC32, ISIZE = unpack_gzip_integrity(integrity)
    deflated_crc = zlib.crc32(data)
    if deflated_crc < 0:
        deflated_crc = deflated_crc % (1 << 32)
    if CRC32 != deflated_crc:
        raise ValueError(
            'CRCs are not equal: is {}, not {}'.format(CRC32, deflated_crc)
        )
    # ISIZE repeats the uncompressed length. The CRC check above already proves the data
    # intact, and htslib reads blocks whose ISIZE is wrong, so a mismatch is not an error.

    return BSIZE + 1, data


class BgzfReader(object):
    """The BAM reader. Heavily modified from Peter Cock's BgzfReader."""

    def __init__(
        self,
        filepath_or_object,
        mode='rb',
        max_cache=None,
        filename=None,
        duplicate_filehandle=None,
        ignore_truncation=False,
    ):
        """Initialize the class.

        Args:
            filepath_or_object (str | :py:obj:`file`): the path or file object of the BAM file
            mode (str): Mode for reading. BAM files are binary by nature (default: 'rb').
            max_cache (int): number of desired LRU cache size, preferably a multiple of 2 (default: 128).
            filename (str | :py:obj:`file`): synonym for `filepath_or_object`
            duplicate_filehandle (bool): Not implemented. Raises warning if True.
            ignore_truncation (bool): Whether or not to allow trucated file processing (default: False).

        """

        # Set up the LRU buffer dictionary
        if max_cache is None:
            pass
        elif max_cache < 1:
            raise ValueError('Use max_cache with a minimum of 1')
        self._buffers = LruDict(max_cache=max_cache)

        # handle contradictory arguments caused by synonyms
        if filepath_or_object and filename and filename != filepath_or_object:
            raise ValueError(
                'filepath_or_object and filename parameters do not match. Try using only one'
            )
        elif filepath_or_object:
            pass
        else:
            if filename:
                filepath_or_object = filename
            else:
                raise ValueError(
                    'either filepath_or_object or filename must be set'
                )

        # Check to see if file object or path was passed
        if isinstance(filepath_or_object, io.IOBase):
            handle = filepath_or_object
        else:
            handle = open(filepath_or_object, 'rb')

        self._text = 'b' not in mode.lower()
        if 'b' not in mode.lower():
            raise IOError('BGZF file format requires binary mode ("rb")')

        # Connect to the BAM file
        self._handle = handle

        # Load the first block into the buffer and initialize cursor attributes
        self._block_start_offset = None
        self._block_raw_length = None
        self._load_block(handle.tell())

    def _load_block(self, start_offset=None):
        """(PRIVATE) Used to load next BGZF block into the buffer, and orients the cursor position.

        Args:
            start_offset (int): byte offset of BGZF block (default: None)

        """

        if start_offset is None:
            # If the file is being read sequentially, then _handle.tell()
            # should be pointing at the start of the next block.
            # However, if seek has been used, we can't assume that.
            start_offset = self._block_start_offset + self._block_raw_length
        if start_offset == self._block_start_offset:
            self._within_block_offset = 0
            return
        elif start_offset in self._buffers:
            # Already in cache
            try:
                self._buffer, self._block_raw_length = self._buffers.get(
                    start_offset
                )
            except TypeError:
                pass
            self._within_block_offset = 0
            self._block_start_offset = start_offset
            return

        # Now load the block
        handle = self._handle
        if start_offset is not None:
            handle.seek(start_offset)
        self._block_start_offset = handle.tell()
        try:
            block_size, self._buffer = _load_bgzf_block(handle)
        except StopIteration:
            # EOF
            block_size = 0
            if self._text:
                self._buffer = ''
            else:
                self._buffer = b''
        self._within_block_offset = 0
        self._block_raw_length = block_size

        # Finally save the block in our cache,
        self._buffers[self._block_start_offset] = self._buffer, block_size

    def tell(self):
        """Return a 64-bit unsigned BGZF virtual offset."""

        return make_virtual_offset(
            self._block_start_offset, self._within_block_offset
        )

    def seek(self, virtual_offset):
        """Seek to a 64-bit unsigned BGZF virtual offset.

        A virtual offset is a composite number made up of the compressed
        offset (`coffset`) position of the start position of the BGZF block that
        the position originates within, and the uncompressed offset (`uoffset`)
        within the deflated BGZF block where the position starts. The virtual offset
        is defined as

        `virtual_offset = coffset << 16 | uoffset`

        Args:
            virtual_offset (int): 64-bit unsigned composite byte offset

        Returns:
            virtual_offset (int): an echo of the new position

        Raises:
            ValueError: if within block offset is more than block size
            AssertionError: if the start position is not the block start position

        Example:
            >>> bam = bamnostic.AlignmentFile(bamnostic.example_bam, 'rb')
            >>> bam.seek(10)
            10

            >>> bam.seek(bamnostic.utils.make_virtual_offset(0, 42))
            Traceback (most recent call last):
                ...
            ValueError: Within offset 42 but block size only 38

        """

        # Do this inline to avoid a function call,
        # start_offset, within_block = split_virtual_offset(virtual_offset)
        start_offset = virtual_offset >> 16
        within_block = virtual_offset ^ (start_offset << 16)
        if start_offset != self._block_start_offset:
            # Don't need to load the block if already there
            # (this avoids a function call since _load_block would do nothing)
            self._load_block(start_offset)
            assert start_offset == self._block_start_offset
        if within_block > len(self._buffer):
            if not (within_block == 0 and len(self._buffer) == 0):
                raise ValueError(
                    'Within offset {} but block size only {}'.format(
                        within_block, len(self._buffer)
                    )
                )
        self._within_block_offset = within_block
        return virtual_offset

    def read(self, size=-1):
        """Read method for the BGZF module.

        Args:
            size (int): the number of bytes to read from file. Advances the cursor.

        Returns:
            data (:py:obj:`bytes`): byte string of length `size`

        Raises:
            NotImplementedError: if the user tries to read the whole file
            AssertionError: if read does not return any data

        """

        if size < 0:
            raise NotImplementedError(
                "Don't be greedy, that could be massive!"
            )
        elif size == 0:
            if self._text:
                return ''
            else:
                return b''

        # If size is a real positive integer
        else:
            if self._text:
                data = ''
            else:
                data = b''

            # Avoids recursion, but will still effectively get all the data
            # for both long and short reads. It doesn't matter if it overflows
            # to multiple blocks, or fully contained within one.
            while size:
                if self._within_block_offset + size <= len(self._buffer):
                    # This may leave us right at the end of a block
                    # (lazy loading, don't load the next block unless we have too)
                    data += self._buffer[
                        self._within_block_offset : self._within_block_offset
                        + size
                    ]
                    self._within_block_offset += size
                    assert data  # Must be at least 1 byte
                    return data
                else:
                    # if read data overflows to next block
                    # pull in rest of data in current block
                    sub_data = self._buffer[self._within_block_offset :]
                    data += sub_data
                    # decrement size so that we only pull the rest of the data
                    # from next block
                    size -= len(sub_data)
                    # Empty blocks may appear anywhere in a BGZF file (htslib skips them);
                    # only the end of the file ends the data.
                    if not self._load_next_nonempty_block():
                        return data  # EOF

            else:
                # Only needed the end of the last block
                return data

    def readline(self):
        """Read one line from the BGZF file, including its trailing newline.

        Lines may span any number of BGZF blocks. After a line that ends exactly
        at the end of a block, the next block is loaded so that :py:meth:`tell`
        returns the virtual offset of the following line.

        Returns:
            bytes: the next line, or an empty bytes object at the end of the file
        """
        pieces = []
        while True:
            newline_index = self._buffer.find(b'\n', self._within_block_offset)
            if newline_index == -1:
                pieces.append(self._buffer[self._within_block_offset :])
                if not self._load_next_nonempty_block():
                    return b''.join(pieces)
                continue
            line_end = newline_index + 1
            pieces.append(self._buffer[self._within_block_offset : line_end])
            if line_end == len(self._buffer):
                self._load_next_nonempty_block()
            else:
                self._within_block_offset = line_end
            return b''.join(pieces)

    def _load_next_nonempty_block(self):
        """Load the next BGZF block that holds data, skipping empty blocks.

        Returns:
            bool: False once the end of the file is reached
        """
        while True:
            next_offset = self._block_start_offset + self._block_raw_length
            if next_offset >= self._file_size():
                self._buffer = b''
                self._within_block_offset = 0
                return False
            self._load_block(next_offset)
            if self._buffer:
                return True

    def _file_size(self):
        """Return the size of the underlying file in bytes, measured once."""
        if getattr(self, '_cached_file_size', None) is None:
            position = self._handle.tell()
            self._handle.seek(0, os.SEEK_END)
            self._cached_file_size = self._handle.tell()
            self._handle.seek(position)
        return self._cached_file_size

    def __iter__(self):
        """Iterate over the lines in the BGZF file."""

        return self

    def close(self):
        """Close BGZF file."""

        self._handle.close()
        self._buffer = None
        self._block_start_offset = None
        self._buffers = None

    def seekable(self):
        """Return True indicating the BGZF supports random access.

        Note:
            Modified from original Bio.BgzfReader: checks to see if BAM
            file has associated index file (BAI)

        """

        return self._check_idx

    def isatty(self):
        """Return True if connected to a TTY device."""

        return False

    def fileno(self):
        """Return integer file descriptor."""

        return self._handle.fileno()

    def __enter__(self):
        """Open a file operable with WITH statement."""

        return self

    def __exit__(self, type, value, traceback):
        """Close a file with WITH statement."""

        self.close()


class BgzfWriter(object):
    """Define a BGZFWriter object."""

    def __init__(self, filepath_or_object, mode='wb', compresslevel=6):
        """Initialize the class."""
        if isinstance(filepath_or_object, io.IOBase):
            handle = filepath_or_object
        else:
            handle = open(filepath_or_object, mode=mode)
        """
        if fileobj:
            assert filename is None
            handle = fileobj
        else:
            if "w" not in mode.lower() and "a" not in mode.lower():
                raise ValueError("Must use write or append mode, not %r" % mode)
            if "a" in mode.lower():
                handle = open(filename, "ab")
            else:
                handle = open(filename, "wb")
        """
        self._text = 'b' not in mode.lower()
        self._handle = handle
        self._buffer = b''
        self.compresslevel = compresslevel

    def _write_block(self, block):
        """Write provided data to file as a single BGZF compressed block (PRIVATE).

        Args:
            block (bytes): uncompressed data, at most ``_BGZF_MAX_DATA_SIZE`` bytes

        Raises:
            ValueError: if `block` is too large, or its encoded form would not
                fit in the 16-bit BSIZE field of the BGZF header
        """
        if len(block) > _BGZF_MAX_DATA_SIZE:
            raise ValueError(
                'BGZF blocks hold at most {} uncompressed bytes, got {}'.format(
                    _BGZF_MAX_DATA_SIZE, len(block)
                )
            )

        # Giving a negative window bits means no gzip/zlib headers,
        # -15 used in samtools
        compressor = zlib.compressobj(
            self.compresslevel, zlib.DEFLATED, -15, zlib.DEF_MEM_LEVEL, 0
        )
        compressed = compressor.compress(block) + compressor.flush()

        block_size = len(compressed) + _BGZF_BLOCK_OVERHEAD
        if block_size > _BGZF_MAX_BLOCK_SIZE:
            raise ValueError(
                'Encoded BGZF block of {} bytes exceeds the {} byte limit'.format(
                    block_size, _BGZF_MAX_BLOCK_SIZE
                )
            )

        bsize = struct.pack('<H', block_size - 1)
        crc = struct.pack('<I', zlib.crc32(block) & 0xFFFFFFFF)
        uncompressed_length = struct.pack('<I', len(block))
        # Fixed 16 bytes,
        # gzip magic bytes (4) mod time (4),
        # gzip flag (1), os (1), extra length which is six (2),
        # sub field which is BC (2), sub field length of two (2),
        # Variable data,
        # 2 bytes: block length as BC sub field (2)
        # X bytes: the data
        # 8 bytes: crc (4), uncompressed data length (4)
        self._handle.write(
            _bgzf_header + bsize + compressed + crc + uncompressed_length
        )

    def write(self, data):
        """Buffer data and write out every full BGZF block.

        Args:
            data (bytes | bytearray | str): data to compress into the file
        """
        self._buffer += _as_bytes(data)
        while len(self._buffer) >= _BGZF_MAX_DATA_SIZE:
            self._write_block(self._buffer[:_BGZF_MAX_DATA_SIZE])
            self._buffer = self._buffer[_BGZF_MAX_DATA_SIZE:]

    def flush(self):
        """Flush data explicitly."""
        while len(self._buffer) >= _BGZF_MAX_DATA_SIZE:
            self._write_block(self._buffer[:_BGZF_MAX_DATA_SIZE])
            self._buffer = self._buffer[_BGZF_MAX_DATA_SIZE:]
        self._write_block(self._buffer)
        self._buffer = b''
        self._handle.flush()

    def close(self):
        """Flush data, write 28 bytes BGZF EOF marker, and close BGZF file.

        samtools will look for a magic EOF marker, just a 28 byte empty BGZF
        block, and if it is missing warns the BAM file may be truncated. In
        addition to samtools writing this block, so too does bgzip - so this
        implementation does too.
        """

        if self._buffer:
            self.flush()
        self._handle.write(_bgzf_eof)
        self._handle.flush()
        self._handle.close()

    def tell(self):
        """Return a BGZF 64-bit virtual offset."""
        return make_virtual_offset(self._handle.tell(), len(self._buffer))

    def seekable(self):
        """Return True indicating the BGZF supports random access."""
        # Not seekable, but we do support tell...
        return False

    def isatty(self):
        """Return True if connected to a TTY device."""
        return False

    def fileno(self):
        """Return integer file descriptor."""
        return self._handle.fileno()

    def __enter__(self):
        """Open a file operable with WITH statement."""
        return self

    def __exit__(self, type, value, traceback):
        """Close a file with WITH statement."""
        self.close()
