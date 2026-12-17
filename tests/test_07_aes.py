"""Задание 7. AES-128 / AES-192 / AES-256 (FIPS 197)."""

from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_VECTORS_PATH = (
    Path(__file__).resolve().parents[1] / "data" / "7_aes" / "fips197_vectors.json"
)
_VECTORS = json.loads(_VECTORS_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def t7(task_loader):
    return task_loader(7)


@pytest.fixture(scope="module")
def aes128(t7):
    key_hex = _VECTORS["fips197_appendix_c"][0]["key_hex"]
    return t7.AES(bytes.fromhex(key_hex))


@pytest.mark.parametrize(
    ("a", "b", "expected"),
    [
        (0x57, 0x83, 0xC1),
        (0x02, 0x80, 0x1B),
        (0x00, 0xA5, 0x00),
        (0x01, 0xFF, 0xFF),
    ],
)
def test_gf_mul_known_values(t7, a, b, expected):
    assert t7.gf_mul(a, b) == expected


def test_gf256_multiplicative_group(t7):
    assert t7.gf_pow(0x00, 0) == 1
    assert t7.gf_pow(0x57, 1) == 0x57
    assert t7.gf_inv(0) == 0
    for value in range(1, 256):
        inverse = t7.gf_inv(value)
        assert inverse == t7.gf_pow(value, 254)
        assert t7.gf_mul(value, inverse) == 1


@pytest.mark.parametrize("vector", _VECTORS["sbox_known"])
def test_sbox_known_values(t7, vector):
    value = int(vector["input"], 16)
    assert t7.SBOX[value] == int(vector["output"], 16)


def test_sbox_and_inverse_are_bijective(t7):
    assert len(t7.SBOX) == len(t7.INV_SBOX) == 256
    for value in range(256):
        assert t7.INV_SBOX[t7.SBOX[value]] == value
        assert t7.SBOX[t7.INV_SBOX[value]] == value


@pytest.mark.parametrize(
    ("key_length", "expected_round_keys"),
    [(16, 11), (24, 13), (32, 15)],
)
def test_expand_key(t7, key_length, expected_round_keys):
    key = bytes(range(key_length))
    round_keys = t7.expand_key(key)
    assert len(round_keys) == expected_round_keys
    assert all(len(round_key) == 16 for round_key in round_keys)
    assert round_keys[0] == key[:16]


@pytest.mark.parametrize("bad_length", [0, 1, 15, 17, 23, 31, 33])
def test_expand_key_rejects_bad_lengths(t7, bad_length):
    with pytest.raises(ValueError):
        t7.expand_key(b"x" * bad_length)
    with pytest.raises(ValueError):
        t7.AES(b"x" * bad_length)


@pytest.mark.regression
@pytest.mark.parametrize("vector", _VECTORS["fips197_appendix_c"], ids=lambda v: v["name"])
def test_fips197_appendix_c_vectors(t7, vector):
    key = bytes.fromhex(vector["key_hex"])
    plaintext = bytes.fromhex(vector["plaintext_hex"])
    expected_ciphertext = bytes.fromhex(vector["ciphertext_hex"])

    cipher = t7.AES(key)
    ciphertext = cipher.encrypt_block(plaintext)
    assert ciphertext == expected_ciphertext
    assert cipher.decrypt_block(ciphertext) == plaintext


def test_convenience_functions_match_class(t7):
    vector = _VECTORS["fips197_appendix_c"][0]
    key = bytes.fromhex(vector["key_hex"])
    plaintext = bytes.fromhex(vector["plaintext_hex"])
    expected_ciphertext = bytes.fromhex(vector["ciphertext_hex"])

    assert t7.aes_encrypt_block(key, plaintext) == expected_ciphertext
    assert t7.aes_decrypt_block(key, expected_ciphertext) == plaintext


@pytest.mark.parametrize("bad_block", [b"", b"x" * 15, b"x" * 17])
def test_rejects_bad_block_length(aes128, bad_block):
    with pytest.raises(ValueError):
        aes128.encrypt_block(bad_block)
    with pytest.raises(ValueError):
        aes128.decrypt_block(bad_block)


@pytest.mark.parametrize("key_length", _VECTORS["reversibility"]["key_lengths_bytes"])
def test_random_blocks_are_reversible(t7, key_length):
    seed = _VECTORS["reversibility"]["seed"] + key_length
    rng = random.Random(seed)
    cipher = t7.AES(bytes(rng.randrange(256) for _ in range(key_length)))
    for _ in range(_VECTORS["reversibility"]["blocks_per_key"]):
        block = bytes(rng.randrange(256) for _ in range(16))
        ciphertext = cipher.encrypt_block(block)
        assert ciphertext != block
        assert cipher.decrypt_block(ciphertext) == block
