import gzip
import io
import random
import struct

import pytest

from bamnostic.bgzf import BgzfReader, BgzfWriter


def random_bytes(size):
    source = random.Random(42)
    return bytes(bytearray(source.getrandbits(8) for _ in range(size)))


def check_blocks(encoded, expected):
    offset = 0
    decoded = []
    while offset < len(encoded):
        assert encoded[offset:offset + 4] == b'\x1f\x8b\x08\x04'
        assert encoded[offset + 12:offset + 16] == b'BC\x02\x00'
        size = struct.unpack('<H', encoded[offset + 16:offset + 18])[0] + 1
        assert 26 <= size <= 65536
        block = encoded[offset:offset + size]
        assert len(block) == size
        with gzip.GzipFile(fileobj=io.BytesIO(block)) as reader:
            data = reader.read()
        assert len(data) <= 65536
        assert struct.unpack('<I', block[-4:])[0] == len(data)
        decoded.append(data)
        offset += size
    assert offset == len(encoded)
    assert decoded[-1] == b''
    assert b''.join(decoded) == expected
    with gzip.GzipFile(fileobj=io.BytesIO(encoded)) as reader:
        assert reader.read() == expected


@pytest.mark.parametrize('level', [0, 1, 6, 9])
@pytest.mark.parametrize('size', [65279, 65280, 65500, 65535, 65536, 131072])
def test_incompressible_blocks(tmpdir, level, size):
    path = str(tmpdir.join('incompressible.bgzf'))
    data = random_bytes(size)
    writer = BgzfWriter(path, compresslevel=level)
    try:
        writer.write(data)
        writer.close()
    finally:
        writer._handle.close()
    with open(path, 'rb') as handle:
        check_blocks(handle.read(), data)
    with BgzfReader(path) as reader:
        assert reader.read(len(data)) == data
        assert reader.read(1) == b''


@pytest.mark.parametrize('level', [0, 6])
def test_saved_virtual_offsets_survive_later_writes(tmpdir, level):
    path = str(tmpdir.join('offsets.bgzf'))
    data = random_bytes(196608)
    positions = [0, 100, 32768, 65279, 65280, 65500, 65535, 65536,
                 130559, 130560, 131072]
    offsets = []
    writer = BgzfWriter(path, compresslevel=level)
    try:
        previous = 0
        for position in positions:
            writer.write(data[previous:position])
            offsets.append(writer.tell())
            previous = position
        writer.write(data[previous:])
        writer.close()
    finally:
        writer._handle.close()
    with BgzfReader(path) as reader:
        for position, offset in zip(positions, offsets):
            reader.seek(offset)
            assert reader.read(100) == data[position:position + 100]


@pytest.mark.parametrize('level', [0, 6])
def test_explicit_flush_preserves_offsets_and_data(tmpdir, level):
    path = str(tmpdir.join('flushed.bgzf'))
    chunks = [random_bytes(65500), b'compressible' * 7000, random_bytes(65535)]
    offsets = []
    writer = BgzfWriter(path, compresslevel=level)
    try:
        for chunk in chunks:
            offsets.append(writer.tell())
            writer.write(chunk)
            writer.flush()
        writer.close()
    finally:
        writer._handle.close()
    with open(path, 'rb') as handle:
        check_blocks(handle.read(), b''.join(chunks))
    with BgzfReader(path) as reader:
        for chunk, offset in zip(chunks, offsets):
            reader.seek(offset)
            assert reader.read(len(chunk)) == chunk
