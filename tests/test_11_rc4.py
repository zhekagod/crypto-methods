"""Задание 11. RC4, равномерный случайный байт и перестановки."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_VECTORS_PATH = (
    Path(__file__).resolve().parents[1] / "data" / "11_rc4" / "vectors.json"
)
_VECTORS = json.loads(_VECTORS_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def t11(task_loader):
    return task_loader(11)


@pytest.fixture(scope="module")
def vectors(json_data):
    return json_data("11_rc4/vectors.json")


@pytest.fixture
def fresh_rc4(t11):
    """Свежий генератор для каждого теста (function scope)."""
    return t11.RC4(b"Key")


@pytest.mark.regression
@pytest.mark.parametrize(
    "vector", _VECTORS["keystream_vectors"], ids=lambda v: v["key_ascii"]
)
def test_known_rc4_keystream_vectors(t11, vector):
    key = vector["key_ascii"].encode("ascii")
    length = vector["length"]
    expected = bytes.fromhex(vector["keystream_hex"])
    assert t11.rc4_keystream(key, length) == expected
    assert t11.RC4(key).keystream(length) == expected


def test_rc4_key_validation(t11):
    with pytest.raises(ValueError):
        t11.RC4(b"")
    with pytest.raises(ValueError):
        t11.RC4(b"k" * 257)
    assert len(t11.RC4(b"k" * 256).keystream(1)) == 1


def test_rc4_reset_and_keystream_continuation(t11, fresh_rc4):
    first = fresh_rc4.keystream(10)
    fresh_rc4.reset()
    assert fresh_rc4.keystream(10) == first
    assert fresh_rc4.next_byte() == fresh_rc4.__class__(b"Key").keystream(11)[-1]
    with pytest.raises(ValueError):
        fresh_rc4.keystream(-1)


@pytest.mark.parametrize("key", ["Key", "Wiki", "Secret", "range-seed"])
def test_rc4_crypt_symmetric_and_matches_keystream(t11, vectors, key):
    key_bytes = key.encode("ascii")
    message = vectors["demo_message_ascii"].encode("ascii")
    ciphertext = t11.rc4_crypt(key_bytes, message)
    keystream = t11.rc4_keystream(key_bytes, len(message))
    assert ciphertext == bytes(a ^ b for a, b in zip(message, keystream))
    assert ciphertext != message
    assert t11.rc4_crypt(key_bytes, ciphertext) == message

    assert t11.RC4(key_bytes).crypt(message) == ciphertext
    assert t11.RC4(key_bytes).crypt(ciphertext) == message


def test_random_below_validation(t11, fresh_rc4):
    with pytest.raises(TypeError):
        fresh_rc4.random_below("3")
    with pytest.raises(TypeError):
        fresh_rc4.random_below(3.5)
    for bad_n in [-1, 0, 257]:
        with pytest.raises(ValueError):
            fresh_rc4.random_below(bad_n)


def test_random_below_special_cases(t11, fresh_rc4):
    # n = 1 возвращает 0 и не расходует байты гаммы.
    assert fresh_rc4.random_below(1) == 0
    assert fresh_rc4.random_below(256) == t11.rc4_keystream(b"Key", 1)[0]
    # n = 256 берёт байты гаммы без отклонения и без смещения.
    rng = t11.RC4(b"Key")
    values_256 = [rng.random_below(256) for _ in range(5)]
    assert values_256 == list(t11.rc4_keystream(b"Key", 5))
    # Функциональные обёртки эквивалентны методам на одинаковом состоянии.
    assert t11.random_below(t11.RC4(b"Key"), 10) == t11.RC4(b"Key").random_below(10)


@pytest.mark.stochastic
def test_random_below_range_and_rough_uniformity(t11, vectors):
    seed_key = vectors["uniformity_seed_ascii"].encode("ascii")
    rng = t11.RC4(seed_key)
    draws = vectors["range_draws"]
    for n in vectors["range_n_values"]:
        values = [rng.random_below(n) for _ in range(draws)]
        assert all(0 <= value < n for value in values)
        if n <= vectors["uniformity_max_n"]:
            expected = draws / n
            tolerance = 5 * (expected ** 0.5) + 20
            for value in range(n):
                assert abs(values.count(value) - expected) < tolerance


@pytest.mark.parametrize("n", _VECTORS["permutation_sizes"])
def test_random_permutation_is_valid(t11, vectors, n):
    key = vectors["permutation_seed_prefix"].encode("ascii") + str(n).encode("ascii")
    permutation = t11.RC4(key).random_permutation(n)
    assert len(permutation) == n
    assert sorted(permutation) == list(range(n))
    assert all(0 <= value < n for value in permutation)


def test_random_permutation_determinism_and_wrappers(t11, vectors):
    key = vectors["deterministic_key_ascii"].encode("ascii")
    size = vectors["deterministic_permutation_size"]
    first = t11.RC4(key).random_permutation(size)
    second = t11.RC4(key).random_permutation(size)
    assert first == second == t11.random_permutation(t11.RC4(key), size)
    assert t11.RC4(key).random_permutation(1) == [0]
    assert t11.random_permutation(t11.RC4(b"Key"), 10) == t11.RC4(b"Key").random_permutation(10)


def test_random_permutation_validation(t11, fresh_rc4):
    with pytest.raises(TypeError):
        fresh_rc4.random_permutation("5")
    for bad_n in [-1, 0, 257]:
        with pytest.raises(ValueError):
            fresh_rc4.random_permutation(bad_n)
