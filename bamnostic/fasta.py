# -*- coding: utf-8 -*-
"""Random access to reference sequences in FASTA files.

:py:class:`FastaFile` reads regions of a FASTA file using its ``.fai`` index,
as written by ``samtools faidx``. If the index is missing it is built in memory
by scanning the file once. The interface follows :py:class:`pysam.FastaFile`.

CRAM decoding uses this module to fetch the reference bases that reads are
stored against, but it is equally useful on its own.

Example:
    >>> import os, tempfile
    >>> path = os.path.join(tempfile.mkdtemp(), 'tiny.fa')
    >>> with open(path, 'w') as handle:
    ...     _ = handle.write('>chrA test sequence\\nACGTACGTAC\\nGTAC\\n>chrB\\nNNNN\\n')
    >>> fasta = FastaFile(path)
    >>> fasta.references, fasta.lengths
    (('chrA', 'chrB'), (14, 4))
    >>> fasta.fetch('chrA', 8, 12)
    'ACGT'
    >>> fasta.fetch(region='chrA:1-4')
    'ACGT'

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import
from __future__ import division

import hashlib
import os
import re

_REGION_PATTERN = re.compile(
    r'^(?P<contig>.+?)(?::(?P<start>[\d,]+)(?:-(?P<end>[\d,]+))?)?$'
)


class FaiEntry(object):
    """One line of a FASTA index (``.fai``).

    Attributes:
        name (str): sequence name
        length (int): number of bases
        offset (int): byte offset of the first base
        line_bases (int): bases per full line
        line_width (int): bytes per full line, including the line ending
    """

    __slots__ = ['name', 'length', 'offset', 'line_bases', 'line_width']

    def __init__(self, name, length, offset, line_bases, line_width):
        self.name = name
        self.length = length
        self.offset = offset
        self.line_bases = line_bases
        self.line_width = line_width

    def byte_offset(self, position):
        """Return the file offset of a zero-based position in this sequence."""
        if self.line_bases == 0:
            return self.offset
        return (
            self.offset
            + (position // self.line_bases) * self.line_width
            + position % self.line_bases
        )


def build_fai_entries(path):
    """Scan a FASTA file and compute its index entries.

    Args:
        path (str): path to an uncompressed FASTA file

    Returns:
        list of :py:class:`FaiEntry`: one entry per sequence, in file order; sequences
        with no bases are left out, as ``samtools faidx`` does

    Raises:
        ValueError: if sequence lines have inconsistent lengths within a record, or the
            file holds no sequences (``samtools faidx`` refuses both)
    """
    entries = []
    current = None
    offset = 0
    last_line_short = False
    with open(path, 'rb') as handle:
        for line in handle:
            line_length = len(line)
            if line.startswith(b'>'):
                if current is not None:
                    if current.length:
                        entries.append(current)
                name = (
                    line[1:].split()[0].decode('utf-8')
                    if line[1:].strip()
                    else ''
                )
                current = FaiEntry(name, 0, offset + line_length, 0, 0)
                last_line_short = False
            elif current is not None:
                bases = len(line.rstrip(b'\r\n'))
                if bases:
                    if last_line_short:
                        raise ValueError(
                            'Sequence {} has lines of differing lengths'.format(
                                current.name
                            )
                        )
                    if current.line_bases == 0:
                        current.line_bases, current.line_width = (
                            bases,
                            line_length,
                        )
                    elif bases > current.line_bases:
                        raise ValueError(
                            'Sequence {} has lines of differing lengths'.format(
                                current.name
                            )
                        )
                    last_line_short = bases < current.line_bases
                    current.length += bases
            offset += line_length
    if current is not None and current.length:
        entries.append(current)
    if not entries:
        raise ValueError(
            '{} holds no sequences, so it cannot be indexed'.format(path)
        )
    return entries


def read_fai(path):
    """Read index entries from a ``.fai`` file.

    Args:
        path (str): path to the ``.fai`` file

    Returns:
        list of :py:class:`FaiEntry`: one entry per sequence
    """
    entries = []
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) >= 5:
                entries.append(
                    FaiEntry(
                        fields[0],
                        int(fields[1]),
                        int(fields[2]),
                        int(fields[3]),
                        int(fields[4]),
                    )
                )
    return entries


class FastaFile(object):
    """Random access to an uncompressed FASTA file.

    Args:
        filename (str): path to the FASTA file
        filepath_index (str): path to its ``.fai`` index (default: ``filename + '.fai'``);
            built in memory if the file does not exist

    Attributes:
        filename (str): path to the FASTA file
        references (tuple of str): sequence names, in file order
        lengths (tuple of int): sequence lengths
        nreferences (int): number of sequences

    Raises:
        IOError: if the FASTA file does not exist

    Example:
        >>> import bamnostic
        >>> reference = FastaFile(bamnostic.example_fasta)
        >>> reference.fetch('chr1', 0, 20)
        'CACTAGTGGCTCATTGTAAA'
    """

    def __init__(self, filename, filepath_index=None):
        if hasattr(os, 'fspath'):
            filename = os.fspath(filename)
        if not os.path.isfile(filename):
            raise IOError('FASTA file not found: {}'.format(filename))
        self.filename = filename
        index_path = filepath_index or filename + '.fai'
        entries = (
            read_fai(index_path)
            if os.path.isfile(index_path)
            else build_fai_entries(filename)
        )
        self._entries = dict((entry.name, entry) for entry in entries)
        self.references = tuple(entry.name for entry in entries)
        self.lengths = tuple(entry.length for entry in entries)
        self.nreferences = len(entries)
        self._handle = open(filename, 'rb')

    def get_reference_length(self, reference):
        """Return the length of a sequence.

        Args:
            reference (str): sequence name

        Returns:
            int: number of bases

        Raises:
            KeyError: if the sequence is not in the file
        """
        return self._entry(reference).length

    def _entry(self, reference):
        try:
            return self._entries[reference]
        except KeyError:
            raise KeyError('{} is not in {}'.format(reference, self.filename))

    def fetch(self, reference=None, start=None, end=None, region=None):
        """Return the bases of a region, as stored in the file.

        Args:
            reference (str): sequence name
            start (int): zero-based start (default: 0)
            end (int): exclusive end (default: the end of the sequence)
            region (str): ``'name'``, ``'name:start'`` or ``'name:start-end'`` with
                1-based inclusive coordinates, as in ``samtools faidx``

        Returns:
            str: the bases; positions past the end of the sequence are left out, so a
            region that starts past the end gives an empty string (as in pysam)

        Raises:
            KeyError: if the sequence is not in the file
            ValueError: if the region is malformed
        """
        if region is not None:
            reference, start, end = self._parse_region(region)
        entry = self._entry(reference)
        if start is not None and end is not None and start > end:
            raise ValueError(
                'Malformed region: start should be <= end, you entered {}, {}'.format(
                    start, end
                )
            )
        start = 0 if start is None else max(0, start)
        end = entry.length if end is None else min(end, entry.length)
        if start >= end:
            return ''
        self._handle.seek(entry.byte_offset(start))
        raw = self._handle.read(
            entry.byte_offset(end) - entry.byte_offset(start)
        )
        return raw.replace(b'\n', b'').replace(b'\r', b'').decode('ascii')

    def _parse_region(self, region):
        if region in self._entries:
            return region, None, None
        match = _REGION_PATTERN.match(region)
        if not match or match.group('contig') not in self._entries:
            raise KeyError('{} is not in {}'.format(region, self.filename))
        start = match.group('start')
        end = match.group('end')
        start = int(start.replace(',', '')) - 1 if start else None
        end = int(end.replace(',', '')) if end else None
        return match.group('contig'), start, end

    def md5(self, reference):
        """Return the MD5 checksum of a sequence as used by ``@SQ M5`` and CRAM.

        The checksum covers the bases converted to upper case, without line breaks.

        Args:
            reference (str): sequence name

        Returns:
            str: 32 hexadecimal characters
        """
        return hashlib.md5(
            self.fetch(reference).upper().encode('ascii')
        ).hexdigest()

    def close(self):
        """Close the FASTA file."""
        self._handle.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()

    def __len__(self):
        return self.nreferences

    def __contains__(self, reference):
        return reference in self._entries
