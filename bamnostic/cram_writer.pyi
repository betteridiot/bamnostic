from typing import Any, BinaryIO, List, Optional, Union

from bamnostic.core import AlignedSegment

class CramWriter:
    text: str
    references: List[Any]
    ref2tid: dict
    def __init__(
        self,
        filepath_or_object: Union[str, BinaryIO],
        mode: str = ...,
        reference_filename: Optional[str] = ...,
        header: Union[str, bytes] = ...,
        reference_names: Optional[List[str]] = ...,
        reference_lengths: Optional[List[int]] = ...,
        copy_header: Any = ...,
        version: str = ...,
        records_per_slice: int = ...,
        no_ref: bool = ...,
        index: bool = ...,
        compresslevel: int = ...,
    ) -> None: ...
    def write(self, read: Union[AlignedSegment, bytes]) -> None: ...
    def close(self) -> None: ...
    def __enter__(self) -> CramWriter: ...
    def __exit__(
        self, exc_type: object, exc_value: object, traceback: object
    ) -> None: ...
