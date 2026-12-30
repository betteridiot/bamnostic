from typing import Dict, List, Optional, Tuple, Union

_Buffer = Union[bytes, bytearray]

ENCODING_NULL: int
ENCODING_EXTERNAL: int
ENCODING_GOLOMB: int
ENCODING_HUFFMAN: int
ENCODING_BYTE_ARRAY_LEN: int
ENCODING_BYTE_ARRAY_STOP: int
ENCODING_BETA: int
ENCODING_SUBEXP: int
ENCODING_GOLOMB_RICE: int
ENCODING_GAMMA: int

class BitReader:
    data: bytearray
    byte_position: int
    bit_position: int
    def __init__(self, data: _Buffer) -> None: ...
    def read_bit(self) -> int: ...
    def read_bits(self, count: int) -> int: ...

class ByteStream:
    data: bytearray
    position: int
    def __init__(self, data: _Buffer) -> None: ...
    def read_byte(self) -> int: ...
    def read_bytes(self, count: int) -> bytes: ...
    def read_itf8(self) -> int: ...
    def read_until(self, stop_byte: int) -> bytes: ...

class DecodingContext:
    core: BitReader
    def __init__(
        self, core_data: _Buffer, external_data: Dict[int, _Buffer]
    ) -> None: ...
    def external(self, content_id: int) -> ByteStream: ...

class Encoding:
    codec_id: Optional[int]
    def read_int(self, context: DecodingContext) -> int: ...
    def read_byte(self, context: DecodingContext) -> int: ...
    def read_bytes(self, context: DecodingContext, count: int) -> bytes: ...
    def read_array(self, context: DecodingContext) -> bytes: ...

class NullEncoding(Encoding): ...

class ExternalEncoding(Encoding):
    content_id: int
    def __init__(self, content_id: int) -> None: ...

class HuffmanEncoding(Encoding):
    def __init__(
        self, alphabet: List[int], bit_lengths: List[int]
    ) -> None: ...

class ByteArrayLengthEncoding(Encoding):
    def __init__(
        self, length_encoding: Encoding, value_encoding: Encoding
    ) -> None: ...

class ByteArrayStopEncoding(Encoding):
    def __init__(self, stop_byte: int, content_id: int) -> None: ...

class BetaEncoding(Encoding):
    def __init__(self, offset: int, bit_count: int) -> None: ...

class SubexponentialEncoding(Encoding):
    def __init__(self, offset: int, k: int) -> None: ...

class GammaEncoding(Encoding):
    def __init__(self, offset: int) -> None: ...

def parse_encoding(data: _Buffer, position: int) -> Tuple[Encoding, int]: ...

class CompressionHeader:
    read_names_included: bool
    ap_delta: bool
    reference_required: bool
    qualities_in_sequence_order: bool
    substitution_matrix: List[List[str]]
    tag_dictionary: List[List[bytes]]
    data_series: Dict[str, Encoding]
    tag_encodings: Dict[bytes, Encoding]
    def __init__(self, data: _Buffer) -> None: ...
    def substitute(self, reference_base: str, code: int) -> str: ...
