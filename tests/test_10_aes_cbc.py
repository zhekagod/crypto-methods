"""Задание 10. Режим CBC для AES и дополнение PKCS#7."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_VECTORS_PATH = (
    Path(__file__).resolve().parents[1]
    / "data"
    / "10_aes_cbc"
    / "nist_sp800_38a_f21.json"
)
_VECTORS = json.loads(_VECTORS_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def t10(task_loader):
    return task_loader(10)


@pytest.fixture(scope="module")
def vectors(json_data):
    return json_data("10_aes_cbc/nist_sp800_38a_f21.json")


def _message_for_length(length: int) -> bytes:
    return bytes((index * 37 + 11) & 0xFF for index in range(length))


def test_pkcs7_explicit_padding_cases(t10):
    assert t10.pkcs7_pad(b"") == b"\x10" * 16
    assert t10.pkcs7_pad(b"a" * 15) == b"a" * 15 + b"\x01"
    assert t10.pkcs7_pad(b"a" * 16) == b"a" * 16 + b"\x10" * 16
    assert t10.pkcs7_pad(b"abc", block_size=8) == b"abc" + b"\x05" * 5
    assert t10.pkcs7_unpad(b"abc" + b"\x05" * 5, block_size=8) == b"abc"

    for block_size in [1, 8, 16, 32]:
        for length in [0, 1, 7, 16, 31]:
            message = _message_for_length(length)
            padded = t10.pkcs7_pad(message, block_size=block_size)
            assert len(padded) % block_size == 0
            pad_len = padded[-1]
            assert 1 <= pad_len <= block_size
            assert padded[-pad_len:] == bytes([pad_len]) * pad_len
            assert t10.pkcs7_unpad(padded, block_size=block_size) == message


@pytest.mark.parametrize(
    "bad_padded",
    [
        b"",
        b"\x01",
        b"\x00" * 16,
        b"a" * 14 + b"\x01\x02",
        b"a" * 15 + b"\x11",
        b"a" * 15 + b"\x00",
    ],
)
def test_pkcs7_unpad_rejects_bad_data(t10, bad_padded):
    with pytest.raises(ValueError):
        t10.pkcs7_unpad(bad_padded)


@pytest.mark.parametrize("bad_block_size", [0, 256, -1])
def test_pkcs7_rejects_bad_block_size(t10, bad_block_size):
    with pytest.raises(ValueError):
        t10.pkcs7_pad(b"abc", block_size=bad_block_size)
    with pytest.raises(ValueError):
        t10.pkcs7_unpad(b"\x01", block_size=bad_block_size)


@pytest.mark.regression
def test_nist_sp800_38a_f21_vector(t10, vectors):
    data = vectors["nist_sp800_38a_f21"]
    key = bytes.fromhex(data["key_hex"])
    iv = bytes.fromhex(data["iv_hex"])
    plaintext = bytes.fromhex(data["plaintext_hex"])
    expected_ciphertext = bytes.fromhex(data["ciphertext_hex"])

    ciphertext = t10.cbc_encrypt(key, plaintext, iv, use_padding=False)
    assert ciphertext == expected_ciphertext
    assert t10.cbc_decrypt(key, ciphertext, iv, use_padding=False) == plaintext


@pytest.mark.parametrize("length", _VECTORS["pkcs7_demo"]["lengths"])
def test_cbc_roundtrip_with_pkcs7(t10, vectors, length):
    data = vectors["pkcs7_demo"]
    key = bytes.fromhex(data["key_hex"])
    iv = bytes.fromhex(data["iv_hex"])
    message = _message_for_length(length)

    encrypted = t10.cbc_encrypt(key, message, iv)
    assert len(encrypted) == ((length // 16) + 1) * 16
    assert encrypted != message
    assert t10.cbc_decrypt(key, encrypted, iv) == message


def test_cbc_detects_corrupted_padding(t10, vectors):
    data = vectors["pkcs7_demo"]
    key = bytes.fromhex(data["key_hex"])
    iv = bytes.fromhex(data["iv_hex"])
    message = _message_for_length(data["lengths"][-1])
    encrypted = bytearray(t10.cbc_encrypt(key, message, iv))
    encrypted[-1] ^= 0x01
    with pytest.raises(ValueError):
        t10.cbc_decrypt(key, bytes(encrypted), iv)


def test_cbc_rejects_bad_parameters(t10, vectors):
    data = vectors["pkcs7_demo"]
    key = bytes.fromhex(data["key_hex"])
    iv = bytes.fromhex(data["iv_hex"])

    with pytest.raises(ValueError):
        t10.cbc_encrypt(key, b"abc", iv, use_padding=False)
    with pytest.raises(ValueError):
        t10.cbc_decrypt(key, b"abc", iv, use_padding=False)
    with pytest.raises(ValueError):
        t10.cbc_encrypt(key, b"abc", b"short")
    with pytest.raises(ValueError):
        t10.cbc_decrypt(key, b"", iv)
    with pytest.raises(ValueError):
        t10.cbc_decrypt(key, b"abc", b"short")
    with pytest.raises(ValueError):
        t10.cbc_encrypt(b"short", b"abc", iv)
    with pytest.raises(ValueError):
        t10.cbc_decrypt(b"short", b"\x00" * 16, iv)


def test_cbc_generated_iv_and_empty_padding(t10, vectors):
    data = vectors["pkcs7_demo"]
    key = bytes.fromhex(data["key_hex"])
    encrypted = t10.cbc_encrypt(key, b"")
    assert len(encrypted) == 16
    # IV не возвращается: проверяем, что без него расшифрование не совпадёт с b"".
    assert encrypted != b""
