from typing import Any, Dict, List, Optional, Tuple

def bin_first(level: int) -> int: ...
def bin_parent(bin_number: int) -> int: ...
def bin_maxpos(min_shift: int, depth: int) -> int: ...
def region_to_bin(start: int, end: int, min_shift: int, depth: int) -> int: ...
def adjust_csi_settings(
    max_length: int, min_shift: int, depth: int
) -> Tuple[int, int]: ...

class BinningIndex:
    min_shift: int
    depth: int
    bin_count: int
    meta_bin: int
    bins: List[Optional[Dict[int, List[List[int]]]]]
    linear: List[List[int]]
    bin_offsets: List[Optional[Dict[int, int]]]
    unplaced_count: int
    def __init__(
        self,
        min_shift: int = ...,
        depth: int = ...,
        first_offset: int = ...,
        reference_count: int = ...,
    ) -> None: ...
    @property
    def reference_count(self) -> int: ...
    def push(
        self, tid: int, begin: int, end: int, offset: int, is_mapped: bool
    ) -> None: ...
    def finish(self, final_offset: int) -> None: ...
    def bai_bytes(self) -> bytes: ...
    def csi_payload(self, auxiliary: bytes = ...) -> bytes: ...
    def tbi_payload(self, auxiliary: bytes) -> bytes: ...

def build_crai_entries(
    cram_reader: Any,
) -> List[Tuple[int, int, int, int, int, int]]: ...
def build_index(
    filepath: str,
    index_filename: Optional[str] = ...,
    index_format: Optional[str] = ...,
    min_shift: int = ...,
    tabix: bool = ...,
    reference_filename: Optional[str] = ...,
) -> str: ...
