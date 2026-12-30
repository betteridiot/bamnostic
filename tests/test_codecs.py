"""Tests for the compression codecs used by CRAM: xz (LZMA2), rANS and the CRAM block layer."""

import hashlib
import os
import random
import struct

import pytest

from bamnostic import cram, rans, xz
from tests import helpers

pytestmark = pytest.mark.advanced

CODEC_DIR = os.path.join(helpers.DATA_DIR, 'codecs')
EXPECTED_DIGESTS = {
    'dna_crc32.xz': '2f28bac9449ec46bc7f464cafcc3f1e674d4b59e',
    'quality_crc64.xz': '2620ae2132b253ee7578b5cf21e3c4a9a134673b',
}
XZ_VECTORS = sorted(EXPECTED_DIGESTS)


def sample_data():
    generator = random.Random(3)
    return [
        b'',
        b'a',
        b'abracadabra',
        b'ACGT' * 3000,
        bytes(bytearray(range(256))) * 4,
        bytes(bytearray(generator.getrandbits(8) for _ in range(4000))),
        bytes(bytearray(generator.choice(b'ACGTN') for _ in range(9001))),
    ]


@pytest.mark.parametrize('filename', XZ_VECTORS)
def test_pure_python_xz_matches_reference_digest(filename):
    data = helpers.read_bytes(os.path.join(CODEC_DIR, filename))
    digest = hashlib.sha1(xz.decompress_xz(data)).hexdigest()
    assert digest == EXPECTED_DIGESTS[filename]
    assert xz.decompress(data) == xz.decompress_xz(data)


def test_pure_python_xz_matches_lzma_module():
    lzma = pytest.importorskip('lzma')
    for data in sample_data():
        for check in (
            lzma.CHECK_NONE,
            lzma.CHECK_CRC32,
            lzma.CHECK_CRC64,
            lzma.CHECK_SHA256,
        ):
            compressed = lzma.compress(
                data, format=lzma.FORMAT_XZ, check=check
            )
            assert xz.decompress_xz(compressed) == data


@pytest.mark.parametrize('damage', ['magic', 'truncate', 'payload'])
def test_pure_python_xz_rejects_damaged_streams(damage):
    data = bytearray(
        helpers.read_bytes(os.path.join(CODEC_DIR, 'dna_crc32.xz'))
    )
    if damage == 'magic':
        data[0] ^= 0xFF
    elif damage == 'truncate':
        data = data[: len(data) // 2]
    else:
        data[len(data) // 2] ^= 0xFF
    with pytest.raises((ValueError, IndexError)):
        xz.decompress_xz(bytes(data))


def test_crc64_check_value():
    assert xz.crc64(b'123456789') == 0x995DC9BBDF1939FA


@pytest.mark.parametrize('order', [0, 1])
def test_rans4x8_round_trip(order):
    for data in sample_data():
        assert (
            rans.rans4x8_decode(rans.rans4x8_encode(data, order=order)) == data
        )


def test_rans4x8_specification_example_table():
    encoded = rans.rans4x8_encode(b'abracadabra', order=0)
    assert encoded[0:1] == b'\x00'
    assert struct.unpack('<I', encoded[5:9])[0] == 11
    assert rans.rans4x8_decode(encoded) == b'abracadabra'


def test_rans4x8_rejects_bad_streams():
    with pytest.raises(ValueError):
        rans.rans4x8_decode(b'\x02' + struct.pack('<II', 0, 0))
    with pytest.raises(ValueError):
        rans.rans4x8_decode(b'\x00\x01')
    with pytest.raises(ValueError):
        rans.rans4x8_encode(b'x', order=2)


@pytest.mark.parametrize(
    'value',
    [0, 1, 127, 128, 16383, 16384, 2**21, 2**28, 2**31 - 1, -1, -(2**31)],
)
def test_itf8_round_trip(value):
    encoded = cram.write_itf8(value)
    assert cram.read_itf8(encoded) == (value, len(encoded))


@pytest.mark.parametrize(
    'value',
    [0, 1, 127, 128, 2**14, 2**35, 2**49, 2**56, 2**63 - 1, -1, -(2**63)],
)
def test_ltf8_round_trip(value):
    encoded = cram.write_ltf8(value)
    assert cram.read_ltf8(encoded) == (value, len(encoded))


def test_itf8_rejects_truncation():
    with pytest.raises(ValueError):
        cram.read_itf8(b'\xc0\x01')


@pytest.mark.parametrize('method', [0, 1, 2, 3, 4])
def test_block_decompression_methods(method):
    import bz2
    import zlib

    payload = b'ACGTACGTNNNN' * 200
    if method == 0:
        stored = payload
    elif method == 1:
        compressor = zlib.compressobj(6, zlib.DEFLATED, 31)
        stored = compressor.compress(payload) + compressor.flush()
    elif method == 2:
        stored = bz2.compress(payload)
    elif method == 3:
        lzma = pytest.importorskip('lzma')
        stored = lzma.compress(payload)
    else:
        stored = rans.rans4x8_encode(payload, order=1)
    assert cram.decompress_block_data(method, stored, len(payload)) == payload
    with pytest.raises(ValueError):
        cram.decompress_block_data(method, stored, len(payload) + 1)


def test_block_crc_is_checked():
    body = (
        bytearray([0, 4])
        + cram.write_itf8(7)
        + cram.write_itf8(4)
        + cram.write_itf8(4)
        + b'ACGT'
    )
    good = bytes(body) + struct.pack(
        '<I', __import__('zlib').crc32(bytes(body)) & 0xFFFFFFFF
    )
    block, end = cram.read_block(good, 0)
    assert (block.content_id, block.data, end) == (7, b'ACGT', len(good))
    with pytest.raises(ValueError):
        cram.read_block(good[:-1] + b'\x00', 0)


def test_unknown_block_method():
    with pytest.raises(ValueError):
        cram.decompress_block_data(42, b'', 0)


HTSCODECS_DIR = os.path.join(CODEC_DIR, 'htscodecs')


def _htscodecs_input(name):
    import gzip

    filename = 'u32.gz' if name == 'u32' else '{}.firstcolumn.gz'.format(name)
    with gzip.open(os.path.join(HTSCODECS_DIR, filename), 'rb') as handle:
        return handle.read()


def _vectors(codec_directory):
    directory = os.path.join(HTSCODECS_DIR, codec_directory)
    return sorted(os.listdir(directory)) if os.path.isdir(directory) else []


@pytest.mark.parametrize('vector', _vectors('r4x16'))
def test_rans_nx16_matches_htscodecs_vectors(vector):
    name = vector.rsplit('.', 1)[0]
    compressed = helpers.read_bytes(
        os.path.join(HTSCODECS_DIR, 'r4x16', vector)
    )
    assert rans.ransNx16_decode(compressed) == _htscodecs_input(name)


@pytest.mark.parametrize('vector', _vectors('arith'))
def test_arith_matches_htscodecs_vectors(vector):
    from bamnostic import arith

    name = vector.rsplit('.', 1)[0]
    compressed = helpers.read_bytes(
        os.path.join(HTSCODECS_DIR, 'arith', vector)
    )
    assert arith.arith_decode(compressed) == _htscodecs_input(name)


def test_cram_blocks_route_methods_5_and_6():
    rans_vector = helpers.read_bytes(
        os.path.join(HTSCODECS_DIR, 'r4x16', 'q4.1')
    )
    arith_vector = helpers.read_bytes(
        os.path.join(HTSCODECS_DIR, 'arith', 'q4.1')
    )
    expected = _htscodecs_input('q4')
    assert (
        cram.decompress_block_data(5, rans_vector, len(expected)) == expected
    )
    assert (
        cram.decompress_block_data(6, arith_vector, len(expected)) == expected
    )


@pytest.mark.parametrize('decoder_name', ['rans', 'arith'])
def test_cram31_decoders_reject_damage(decoder_name):
    from bamnostic import arith

    directory, decode = (
        ('r4x16', rans.ransNx16_decode)
        if decoder_name == 'rans'
        else ('arith', arith.arith_decode)
    )
    compressed = helpers.read_bytes(
        os.path.join(HTSCODECS_DIR, directory, 'q4.0')
    )
    expected = _htscodecs_input('q4')
    with pytest.raises(ValueError):
        decode(compressed[:12])
    damaged = bytearray(compressed)
    damaged[len(damaged) // 2] ^= 0xFF
    try:
        assert decode(bytes(damaged)) != expected
    except ValueError:
        pass


def _gunzip(filename):
    import gzip

    with gzip.open(os.path.join(HTSCODECS_DIR, filename), 'rb') as handle:
        return handle.read()


@pytest.mark.parametrize('vector', _vectors('tok3'))
def test_name_tokenizer_matches_htscodecs_vectors(vector):
    from bamnostic import tokenizer

    name_file = vector.rsplit('.', 1)[0]
    expected = _gunzip(name_file + '.gz')
    compressed = helpers.read_bytes(
        os.path.join(HTSCODECS_DIR, 'tok3', vector)
    )
    assert (
        tokenizer.tok3_decode(compressed).replace(b'\x00', b'\n') == expected
    )
    names = tokenizer.tok3_decode_names(compressed)
    assert names == expected.decode('latin_1').splitlines()


@pytest.mark.parametrize('vector', _vectors('fqzcomp'))
def test_fqzcomp_matches_htscodecs_vectors(vector):
    from bamnostic import fqzcomp

    name = vector.rsplit('.', 1)[0]
    lines = _gunzip(name + '.lines.gz').splitlines()
    compressed = helpers.read_bytes(
        os.path.join(HTSCODECS_DIR, 'fqzcomp', vector)
    )
    qualities, lengths = fqzcomp.fqzcomp_decode_with_lengths(compressed)
    assert qualities == bytes(
        bytearray(character - 33 for character in bytearray(b''.join(lines)))
    )
    assert lengths == [len(line) for line in lines]
    assert fqzcomp.fqzcomp_decode(compressed) == qualities


def test_cram_blocks_route_methods_7_and_8():
    tokens = helpers.read_bytes(
        os.path.join(HTSCODECS_DIR, 'tok3', '09.names.1')
    )
    names = _gunzip('09.names.gz').replace(b'\n', b'\x00')
    assert cram.decompress_block_data(8, tokens, len(names)) == names
    qualities = helpers.read_bytes(
        os.path.join(HTSCODECS_DIR, 'fqzcomp', 'q4.0')
    )
    expected = bytes(
        bytearray(
            c - 33
            for c in bytearray(b''.join(_gunzip('q4.lines.gz').splitlines()))
        )
    )
    assert cram.decompress_block_data(7, qualities, len(expected)) == expected


@pytest.mark.parametrize('module_name', ['tokenizer', 'fqzcomp'])
def test_cram31_name_and_quality_codecs_reject_damage(module_name):
    import importlib

    module = importlib.import_module('bamnostic.' + module_name)
    if module_name == 'tokenizer':
        decode, vector = module.tok3_decode, os.path.join('tok3', '09.names.1')
    else:
        decode, vector = module.fqzcomp_decode, os.path.join('fqzcomp', 'q4.0')
    compressed = helpers.read_bytes(os.path.join(HTSCODECS_DIR, vector))
    with pytest.raises(ValueError):
        decode(compressed[:7])
    with pytest.raises(ValueError):
        decode(compressed[: len(compressed) // 2])
