from typing import Dict, List, Optional, Tuple, Union

def reg2bin(start: int, end: int) -> int: ...
def parse_cigar_string(cigar_string: str) -> List[Tuple[int, int]]: ...
def encode_tag(tag: str, value_type: str, value_text: str) -> bytes: ...
def encode_sam_record(line: str, reference_ids: Dict[str, int]) -> bytes: ...

class DecodedRecord:
    read_name: bytes
    flag: int
    reference_id: int
    position: int
    mapping_quality: int
    cigar: List[Tuple[int, int]]
    mate_reference_id: int
    mate_position: int
    template_length: int
    sequence: str
    qualities: Optional[bytes]
    tags: List[Tuple[bytes, bytes]]

def split_tags(data: bytes) -> List[Tuple[bytes, bytes]]: ...
def decode_record(record: bytes) -> DecodedRecord: ...
def encode_record(
    read_name: bytes,
    flag: int,
    reference_id: int,
    position: int,
    mapping_quality: int,
    cigar: List[Tuple[int, int]],
    mate_reference_id: int,
    mate_position: int,
    template_length: int,
    sequence: Union[str, bytes],
    qualities: Optional[bytes] = ...,
    tags: bytes = ...,
) -> bytes: ...
