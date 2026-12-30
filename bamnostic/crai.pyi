from typing import List, Sequence, Tuple

class CraiEntry:
    reference_id: int
    start: int
    span: int
    container_offset: int
    slice_offset: int
    size: int
    def __init__(
        self,
        reference_id: int,
        start: int,
        span: int,
        container_offset: int,
        slice_offset: int,
        size: int,
    ) -> None: ...
    @property
    def slice_key(self) -> Tuple[int, int]: ...
    def overlaps(self, start: int, stop: int) -> bool: ...

class CraiIndex:
    entries: List[CraiEntry]
    def __init__(self, entries: Sequence[CraiEntry]) -> None: ...
    @classmethod
    def from_file(cls, path: str) -> CraiIndex: ...
    @classmethod
    def from_bytes(cls, data: bytes) -> CraiIndex: ...
    def query(
        self, reference_id: int, start: int, stop: int
    ) -> List[CraiEntry]: ...
    def unplaced_slices(self) -> List[CraiEntry]: ...
