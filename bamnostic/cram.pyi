from typing import Any, BinaryIO, Dict, Iterator, List, Optional, Tuple, Union

from bamnostic.bam import BamReader
from bamnostic.core import AlignedSegment

_Buffer = Union[bytes, bytearray]

BLOCK_METHODS: Dict[int, str]
CONTENT_TYPES: Dict[int, str]

def read_itf8(buffer: _Buffer, position: int = ...) -> Tuple[int, int]: ...
def write_itf8(value: int) -> bytes: ...
def read_ltf8(buffer: _Buffer, position: int = ...) -> Tuple[int, int]: ...
def write_ltf8(value: int) -> bytes: ...
def decompress_block_data(
    method: int, data: _Buffer, raw_size: int
) -> bytes: ...

class Block:
    method: int
    content_type: int
    content_id: int
    compressed_size: int
    raw_size: int
    compressed_data: bytes
    def __init__(
        self,
        method: int,
        content_type: int,
        content_id: int,
        compressed_size: int,
        raw_size: int,
        compressed_data: bytes,
    ) -> None: ...
    @property
    def data(self) -> bytes: ...

def read_block(
    buffer: _Buffer, position: int, major_version: int = ...
) -> Tuple[Block, int]: ...

class ContainerHeader:
    length: int
    reference_id: int
    start: int
    span: int
    record_count: int
    record_counter: int
    base_count: int
    block_count: int
    landmarks: List[int]
    offset: int
    header_size: int
    @property
    def is_eof(self) -> bool: ...

def read_container_header(
    handle: BinaryIO, major_version: int = ...
) -> Optional[ContainerHeader]: ...

class SliceHeader:
    reference_id: int
    start: int
    span: int
    record_count: int
    record_counter: int
    block_count: int
    content_ids: List[int]
    embedded_reference_id: int
    md5: bytes
    def __init__(self, data: _Buffer, major_version: int = ...) -> None: ...

class CramReader(BamReader):
    major_version: int
    minor_version: int
    file_id: bytes
    def __init__(
        self,
        filepath_or_object: Union[str, BinaryIO, None] = ...,
        mode: str = ...,
        reference_filename: Optional[str] = ...,
        filename: Optional[str] = ...,
        decode_md: bool = ...,
        ignore_md5: bool = ...,
        index_filename: Optional[str] = ...,
        filepath_index: Optional[str] = ...,
        require_index: bool = ...,
        ignore_truncation: bool = ...,
        **unused_keywords: Any
    ) -> None: ...
    def get_index_stats(self) -> None: ...
    def seekable(self) -> bool: ...
    def fetch(
        self,
        contig: Optional[str] = ...,
        start: Optional[int] = ...,
        stop: Optional[int] = ...,
        region: Optional[str] = ...,
        tid: Optional[int] = ...,
        until_eof: bool = ...,
        multiple_iterators: bool = ...,
        reference: Optional[str] = ...,
        end: Optional[int] = ...,
        one_based: bool = ...,
    ) -> Iterator[AlignedSegment]: ...
    def head(
        self, n: int = ..., multiple_iterators: bool = ...
    ) -> List[AlignedSegment]: ...
    def containers(self) -> Iterator[Tuple[ContainerHeader, List[Block]]]: ...
    def has_eof(self) -> bool: ...
    def __iter__(self) -> CramReader: ...
    def __next__(self) -> AlignedSegment: ...
    def next(self) -> AlignedSegment: ...
    def close(self) -> None: ...
    def __enter__(self) -> CramReader: ...
    def __exit__(
        self, exc_type: object, exc_value: object, traceback: object
    ) -> None: ...
