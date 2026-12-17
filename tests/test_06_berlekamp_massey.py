"""Задание 6. Алгоритм Берлекэмпа — Мэсси и LFSR минимальной длины."""

from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_VECTORS_PATH = (
    Path(__file__).resolve().parents[1]
    / "data"
    / "6_berlekamp_massey"
    / "vectors.json"
)
_VECTORS = json.loads(_VECTORS_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def t6(task_loader):
    return task_loader(6)


@pytest.fixture(scope="module")
def vectors(json_data):
    return json_data("6_berlekamp_massey/vectors.json")


@pytest.mark.regression
@pytest.mark.parametrize("name", ["alternating", "zeros", "fibonacci_mod2"])
def test_known_sequences(t6, vectors, name):
    data = vectors[name]
    lfsr = t6.berlekamp_massey(data["sequence"])
    assert lfsr.length == data["length"]
    assert lfsr.connection_polynomial == data["connection_polynomial"]
    assert lfsr.feedback == data["feedback"]
    assert lfsr.modulus == 2
    assert t6.verify_lfsr(data["sequence"], lfsr) is True
    assert lfsr.reproduce(data["sequence"]) == data["sequence"]


@pytest.mark.regression
def test_lfsr_length_4_sequence_recovery(t6, vectors):
    data = vectors["lfsr_mod2"]
    generator = t6.LFSR(
        data["length"],
        data["connection_polynomial"],
        data["feedback"],
        data["modulus"],
    )
    sequence = data["initial"] + generator.next_values(
        data["initial"], data["extend"]
    )
    assert len(sequence) == len(data["initial"]) + data["extend"]

    recovered = t6.berlekamp_massey(sequence)
    assert recovered.length == data["length"]
    assert recovered.connection_polynomial == data["connection_polynomial"]
    assert t6.verify_lfsr(sequence, recovered) is True


@pytest.mark.regression
def test_fibonacci_sequence_mod_3(t6, vectors):
    data = vectors["fibonacci_mod3"]
    sequence = list(data["seed"])
    for _ in range(data["extend"]):
        sequence.append((sequence[-1] + sequence[-2]) % 3)
    assert sequence == data["sequence"]

    lfsr = t6.berlekamp_massey(sequence, modulus=3)
    assert lfsr.length == data["length"] == 2
    assert lfsr.connection_polynomial == data["connection_polynomial"]
    assert lfsr.feedback == data["feedback"] == [1, 1]
    assert lfsr.modulus == 3
    assert t6.verify_lfsr(sequence, lfsr) is True
    assert lfsr.next_values(data["seed"], data["extend"]) == sequence[2:]


def test_lfsr_reproduce_and_next_values(t6):
    lfsr = t6.LFSR(2, [1, 1, 1], [1, 1], 2)
    assert lfsr.reproduce([1, 0]) == [1, 0]
    assert lfsr.reproduce([1, 0, 1, 1, 0]) == [1, 0, 1, 1, 0]
    assert lfsr.next_values([1, 0], 5) == [1, 1, 0, 1, 1]
    assert lfsr.next_values([3, 2], 1) == [1]
    with pytest.raises(ValueError):
        lfsr.next_values([1], 3)

    zero_lfsr = t6.LFSR(0, [1], [], 2)
    assert zero_lfsr.reproduce([1, 1, 1]) == [0, 0, 0]
    assert zero_lfsr.next_values([], 4) == [0, 0, 0, 0]


def test_empty_and_constant_sequences(t6):
    empty = t6.berlekamp_massey([])
    assert empty == t6.LFSR(0, [1], [], 2)
    assert t6.verify_lfsr([], empty) is True

    zeros = t6.berlekamp_massey([0] * 7)
    assert zeros.length == 0 and zeros.connection_polynomial == [1]

    ones = t6.berlekamp_massey([1] * 7)
    assert ones.length == 1
    assert ones.connection_polynomial == [1, 1]
    assert ones.feedback == [1]
    assert t6.verify_lfsr([1] * 7, ones) is True


@pytest.mark.parametrize("modulus", [2, 3, 5, 7])
def test_random_sequences_are_reproduced(t6, modulus):
    rng = random.Random(1000 + modulus)
    sequence = [rng.randrange(modulus) for _ in range(40)]
    lfsr = t6.berlekamp_massey(sequence, modulus=modulus)
    assert 0 <= lfsr.length <= len(sequence)
    assert lfsr.modulus == modulus
    assert t6.verify_lfsr(sequence, lfsr) is True


def test_sequence_values_are_reduced_mod_modulus(t6):
    sequence = [3, 1, 2, 0, 3, 1, 2, 0]
    lfsr = t6.berlekamp_massey(sequence, modulus=3)
    assert t6.verify_lfsr(sequence, lfsr) is True
    assert lfsr.reproduce(sequence) == [value % 3 for value in sequence]


@pytest.mark.parametrize("bad_modulus", [-3, 0, 1, 4, 6, 9, 15])
def test_rejects_non_prime_modulus(t6, bad_modulus):
    with pytest.raises(ValueError):
        t6.berlekamp_massey([1, 0, 1], modulus=bad_modulus)
