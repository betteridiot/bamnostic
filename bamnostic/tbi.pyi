from typing import Dict, List, Optional, Sequence, Tuple

from bamnostic.bai import Unmapped

FORMAT_GENERIC: int
FORMAT_SAM: int
FORMAT_VCF: int
FORMAT_ZERO_BASED: int

_Chunk = Tuple[int, int]

class ReferenceIndex:
    bins: Dict[int, List[_Chunk]]
    intervals: List[int]
    bin_offsets: Dict[int, int]
    def __init__(
        self,
        bins: Dict[int, List[_Chunk]],
        intervals: List[int],
        bin_offsets: Optional[Dict[int, int]] = ...,
    ) -> None: ...

class TabixIndex:
    kind: Optional[str]
    min_shift: int
    depth: int
    file_format: Optional[int]
    column_sequence: Optional[int]
    column_begin: Optional[int]
    column_end: Optional[int]
    meta_char: Optional[str]
    skip_lines: Optional[int]
    names: List[str]
    references: List[ReferenceIndex]
    unmapped: Dict[int, Unmapped]
    n_no_coor: Optional[int]
    def __init__(self) -> None: ...
    @classmethod
    def from_file(cls, path: str) -> TabixIndex: ...
    @classmethod
    def from_bytes(cls, data: bytes) -> TabixIndex: ...
    @property
    def pseudo_bin(self) -> int: ...
    def overlapping_bins(self, start: int, stop: int) -> List[int]: ...
    def query(
        self, reference_id: int, start: int, stop: int
    ) -> Optional[int]: ...

def build_tbi_bytes(
    names: Sequence[str],
    bins_per_reference: Sequence[Dict[int, List[_Chunk]]],
    intervals_per_reference: Sequence[Sequence[int]],
    file_format: int = ...,
) -> bytes: ...
