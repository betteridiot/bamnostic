# -*- coding: utf-8 -*-
"""The CRAM index (CRAI).

A CRAI file is a gzipped, tab-delimited text file with one line per slice of a
coordinate-sorted CRAM file (multi-reference slices have one line per
reference they hold). Each line gives the reference ID, the alignment start and
span, the byte offset of the slice's container, the offset of the slice from
the end of that container's header, and the slice size. See the "Indexing"
section of the `CRAM specification`_.

Example:
    >>> import gzip, io
    >>> text = (b'0\\t1\\t500\\t2000\\t200\\t9000\\n'
    ...         b'0\\t480\\t520\\t11000\\t200\\t8000\\n'
    ...         b'-1\\t0\\t0\\t19000\\t150\\t700\\n')
    >>> buffer = io.BytesIO()
    >>> with gzip.GzipFile(fileobj=buffer, mode='wb') as handle:
    ...     _ = handle.write(text)
    >>> index = CraiIndex.from_bytes(buffer.getvalue())
    >>> [entry.container_offset for entry in index.query(0, 490, 495)]
    [2000, 11000]
    >>> [entry.container_offset for entry in index.unplaced_slices()]
    [19000]

.. _CRAM specification: https://samtools.github.io/hts-specs/CRAMv3.pdf

This code is part of the bamnostic distribution and governed by its
license.  Please see the LICENSE file that should have been included
as part of this package.

"""

from __future__ import absolute_import

import gzip
import io


class CraiEntry(object):
    """One line of a CRAI index: a slice, or one reference within a multi-reference slice.

    Attributes:
        reference_id (int): reference ID, or -1 for unplaced reads
        start (int): 1-based alignment start
        span (int): alignment span
        container_offset (int): byte offset of the slice's container in the CRAM file
        slice_offset (int): offset of the slice from the end of the container header
        size (int): size of the slice in bytes
    """

    __slots__ = [
        'reference_id',
        'start',
        'span',
        'container_offset',
        'slice_offset',
        'size',
    ]

    def __init__(
        self, reference_id, start, span, container_offset, slice_offset, size
    ):
        self.reference_id = reference_id
        self.start = start
        self.span = span
        self.container_offset = container_offset
        self.slice_offset = slice_offset
        self.size = size

    @property
    def slice_key(self):
        """tuple: ``(container_offset, slice_offset)``, which identifies the slice."""
        return self.container_offset, self.slice_offset

    def overlaps(self, start, stop):
        """Check overlap with a zero-based, half-open region on the same reference."""
        return self.start <= stop and self.start + self.span - 1 >= start + 1


class CraiIndex(object):
    """A parsed CRAI index.

    Attributes:
        entries (list of :py:class:`CraiEntry`): index lines, in file order
    """

    def __init__(self, entries):
        self.entries = sorted(
            entries,
            key=lambda entry: (entry.container_offset, entry.slice_offset),
        )

    @classmethod
    def from_file(cls, path):
        """Read a CRAI index from disk.

        Args:
            path (str): path to the ``.crai`` file

        Returns:
            CraiIndex: the parsed index

        Raises:
            ValueError: if a line does not have six integer columns
        """
        with open(path, 'rb') as handle:
            return cls.from_bytes(handle.read())

    @classmethod
    def from_bytes(cls, data):
        """Parse a CRAI index from its gzipped bytes.

        Args:
            data (bytes): the ``.crai`` file contents

        Returns:
            CraiIndex: the parsed index

        Raises:
            ValueError: if a line does not have six integer columns
        """
        text = gzip.GzipFile(fileobj=io.BytesIO(data)).read().decode('ascii')
        entries = []
        for line_number, line in enumerate(text.splitlines(), 1):
            if not line.strip():
                continue
            fields = line.split('\t')
            if len(fields) != 6:
                raise ValueError(
                    'CRAI line {} has {} columns, expected 6'.format(
                        line_number, len(fields)
                    )
                )
            entries.append(CraiEntry(*[int(field) for field in fields]))
        return cls(entries)

    def query(self, reference_id, start, stop):
        """Find the slices to decode for a region.

        Returns every slice from the first to the last that overlaps the region,
        in file order, so that reads are produced in the same order as a full
        scan would produce them.

        Args:
            reference_id (int): reference ID
            start (int): zero-based start
            stop (int): exclusive end

        Returns:
            list of :py:class:`CraiEntry`: one entry per slice, without duplicates
        """
        overlapping = [
            index
            for index, entry in enumerate(self.entries)
            if entry.reference_id == reference_id
            and entry.overlaps(start, stop)
        ]
        if not overlapping:
            return []
        return self._unique_slices(
            self.entries[overlapping[0] : overlapping[-1] + 1]
        )

    def unplaced_slices(self):
        """List the slices that hold unplaced reads (reference ID -1).

        Returns:
            list of :py:class:`CraiEntry`: one entry per slice, in file order
        """
        return self._unique_slices(
            [entry for entry in self.entries if entry.reference_id == -1]
        )

    @staticmethod
    def _unique_slices(entries):
        seen = set()
        unique = []
        for entry in entries:
            if entry.slice_key not in seen:
                seen.add(entry.slice_key)
                unique.append(entry)
        return unique
