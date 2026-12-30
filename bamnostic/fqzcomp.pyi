from typing import List, Tuple, Union

FQZ_VERSION: int

def fqzcomp_decode_with_lengths(
    data: Union[bytes, bytearray],
) -> Tuple[bytes, List[int]]: ...
def fqzcomp_decode(data: Union[bytes, bytearray]) -> bytes: ...
