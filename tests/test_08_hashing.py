"""Задание 8. AES-128 Davies–Meyer и «Стрибог» ГОСТ Р 34.11-2012."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_VECTORS_PATH = (
    Path(__file__).resolve().parents[1]
    / "data"
    / "8_hashing"
    / "rfc6986_vectors.json"
)
_VECTORS = json.loads(_VECTORS_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def t8(task_loader):
    return task_loader(8)


@pytest.fixture(scope="module")
def rfc_vectors(json_data):
    return json_data("8_hashing/rfc6986_vectors.json")["rfc6986"]


@pytest.fixture(scope="module")
def dm_vectors(json_data):
    return json_data("8_hashing/rfc6986_vectors.json")["aes_davies_meyer"]


def _message_for_length(length: int) -> bytes:
    return bytes((index * 11 + 3) & 0xFF for index in range(length))


@pytest.mark.parametrize("length", _VECTORS["aes_davies_meyer"]["padding_lengths"])
def test_md_strengthen_padding(t8, length):
    message = _message_for_length(length)
    padded = t8.md_strengthen(message)
    assert len(padded) % 16 == 0
    assert len(padded) >= len(message) + 9
    assert padded.endswith((length * 8).to_bytes(8, "big"))
    assert padded[:length] == message
    assert padded[length] == 0x80


def test_md_strengthen_explicit_empty_and_block_size(t8):
    assert t8.md_strengthen(b"") == b"\x80" + b"\x00" * 7 + b"\x00" * 8
    padded32 = t8.md_strengthen(b"abc", block_size=32)
    assert len(padded32) == 32
    assert padded32.endswith((24).to_bytes(8, "big"))


@pytest.mark.parametrize("block_size", [0, 1, 8, 15, 17, 24, 31])
def test_md_strengthen_rejects_bad_block_size(t8, block_size):
    with pytest.raises(ValueError):
        t8.md_strengthen(b"abc", block_size=block_size)


def test_aes_davies_meyer_known_hashes(t8, dm_vectors):
    assert t8.AES_DM_IV.hex() == dm_vectors["iv_hex"]
    assert t8.aes_davies_meyer_hash(b"").hex() == dm_vectors["empty_hex"]
    assert t8.aes_davies_meyer_hash(b"abc").hex() == dm_vectors["abc_hex"]
    assert t8.aes_davies_meyer_hash(b"abd").hex() == dm_vectors["abd_hex"]
    assert t8.aes_dm_hash_hex(b"abc") == dm_vectors["abc_hex"]


def test_aes_davies_meyer_properties(t8, dm_vectors):
    assert len(t8.aes_davies_meyer_hash(b"")) == 16
    assert t8.aes_davies_meyer_hash(b"abc") == t8.aes_davies_meyer_hash(b"abc")
    assert t8.aes_davies_meyer_hash(b"abc") != t8.aes_davies_meyer_hash(b"abd")
    assert dm_vectors["abc_hex"] != dm_vectors["abd_hex"]


@pytest.mark.regression
def test_streebog_lps_iv_step(t8, rfc_vectors):
    assert t8.streebog_lps(b"\x01" * 64).hex() == rfc_vectors["lps_iv_hex"]


@pytest.mark.regression
@pytest.mark.parametrize(
    ("message_key", "size", "digest_key"),
    [
        ("m1_display_hex", 256, "m1_256_hex"),
        ("m1_display_hex", 512, "m1_512_hex"),
        ("m2_display_hex", 256, "m2_256_hex"),
        ("m2_display_hex", 512, "m2_512_hex"),
    ],
)
def test_streebog_display_rfc_vectors(t8, rfc_vectors, message_key, size, digest_key):
    message = bytes.fromhex(rfc_vectors[message_key])
    expected = bytes.fromhex(rfc_vectors[digest_key])
    assert t8._streebog_display(message, size) == expected


@pytest.mark.regression
def test_streebog_public_interface_rfc_vectors(t8, rfc_vectors):
    ascii_message = rfc_vectors["ascii_message"].encode("ascii")
    assert t8.streebog256(ascii_message).hex() == rfc_vectors["ascii_256_hex"]
    assert t8.streebog512(ascii_message).hex() == rfc_vectors["ascii_512_hex"]
    assert t8.streebog_hash(ascii_message) == t8.streebog256(ascii_message)

    m2_actual = bytes.fromhex(rfc_vectors["m2_display_hex"])[::-1]
    assert t8.streebog256(m2_actual).hex() == rfc_vectors["m2_256_hex"]
    assert t8.streebog512(m2_actual).hex() == rfc_vectors["m2_512_hex"]


def test_streebog_digest_sizes_and_errors(t8):
    digest256 = t8.streebog256(b"message")
    digest512 = t8.streebog512(b"message")
    assert len(digest256) == 32
    assert len(digest512) == 64
    assert digest256 != digest512
    for bad_size in [0, 128, 255, 384, 1024]:
        with pytest.raises(ValueError):
            t8.streebog_hash(b"message", size=bad_size)
        with pytest.raises(ValueError):
            t8._streebog_display(b"message", size=bad_size)


def test_streebog_basic_transformations(t8):
    assert t8.PI[0] == 252
    data = bytes(range(64))
    substituted = t8.streebog_s(data)
    permuted = t8.streebog_p(data)
    linear = t8.streebog_l(data)
    assert len(substituted) == len(permuted) == len(linear) == 64
    assert substituted == bytes(t8.PI[value] for value in data)
    assert sorted(permuted) == sorted(data)
    assert t8.streebog_lps(data) == t8.streebog_l(
        t8.streebog_p(t8.streebog_s(data))
    )
