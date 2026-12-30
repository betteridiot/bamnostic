from typing import List, Union

TOKEN_TYPE: int
TOKEN_STRING: int
TOKEN_CHAR: int
TOKEN_DIGITS0: int
TOKEN_DZLEN: int
TOKEN_DUP: int
TOKEN_DIFF: int
TOKEN_DIGITS: int
TOKEN_DELTA: int
TOKEN_DELTA0: int
TOKEN_MATCH: int
TOKEN_NOP: int
TOKEN_END: int

def tok3_decode(data: Union[bytes, bytearray]) -> bytes: ...
def tok3_decode_names(data: Union[bytes, bytearray]) -> List[str]: ...
