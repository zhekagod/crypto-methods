"""Задание 1. Модульная арифметика: НОД, степени, обратные элементы, КТО."""

from __future__ import annotations

import math
import random

import pytest

pytestmark = pytest.mark.unit


@pytest.fixture(scope="module")
def t1(task_loader):
    return task_loader(1)


@pytest.mark.parametrize(
    ("a", "b", "expected_g"),
    [
        (240, 46, 2),
        (1071, 462, 21),
        (-48, 18, 6),
        (0, 0, 0),
        (0, 5, 5),
        (17, 0, 17),
        (-24, -18, 6),
        (-7, 13, 1),
    ],
)
def test_extended_gcd_bezout_identity(t1, a, b, expected_g):
    g, x, y = t1.extended_gcd(a, b)
    assert g == expected_g
    assert g >= 0
    assert a * x + b * y == g
    assert math.gcd(a, b) == g


def test_extended_gcd_exact_known_coefficients(t1):
    assert t1.extended_gcd(240, 46) == (2, -9, 47)


@pytest.mark.parametrize(
    ("a", "b", "expected"),
    [(1071, 462, 21), (-48, 18, 6), (0, 0, 0), (0, 5, 5), (17, 0, 17), (-24, -18, 6)],
)
def test_gcd(t1, a, b, expected):
    assert t1.gcd(a, b) == expected


@pytest.mark.parametrize(
    ("a", "exponent", "modulus", "expected"),
    [
        (2, 10, 1000, 24),
        (3, 0, 7, 1),
        (-2, 5, 13, 7),
        (5, 1, 13, 5),
        (7, 0, 2, 1),
        (123456789, 12345, 10**9 + 7, None),
    ],
)
def test_mod_pow(t1, a, exponent, modulus, expected):
    result = t1.mod_pow(a, exponent, modulus)
    reference = pow(a, exponent, modulus)
    assert result == reference
    if expected is not None:
        assert result == expected


@pytest.mark.parametrize(
    ("a", "exponent", "modulus"),
    [(2, -1, 7), (2, 3, 1), (2, 3, 0), (2, 3, -5)],
)
def test_mod_pow_rejects_invalid_arguments(t1, a, exponent, modulus):
    with pytest.raises(ValueError):
        t1.mod_pow(a, exponent, modulus)


@pytest.mark.parametrize(
    ("a", "modulus", "expected"),
    [(3, 11, 4), (7, 15, 13), (1, 2, 1), (-3, 11, 7), (5, 12, 5)],
)
def test_mod_inverse(t1, a, modulus, expected):
    inverse = t1.mod_inverse(a, modulus)
    assert inverse == expected
    assert (a * inverse) % modulus == 1


@pytest.mark.parametrize(
    ("a", "modulus", "expected"),
    [
        (3, 11, True),
        (5, 12, True),
        (6, 12, False),
        (0, 1, False),
        (4, 8, False),
        (-5, 12, True),
    ],
)
def test_has_inverse(t1, a, modulus, expected):
    assert t1.has_inverse(a, modulus) is expected


def test_mod_inverse_rejects_non_invertible_and_bad_modulus(t1):
    with pytest.raises(ValueError):
        t1.mod_inverse(6, 12)
    with pytest.raises(ValueError):
        t1.mod_inverse(2, 1)
    with pytest.raises(ValueError):
        t1.mod_inverse(2, 0)


@pytest.mark.parametrize(
    ("residues", "moduli", "expected"),
    [
        ([2, 3, 2], [3, 5, 7], 23),
        ([1, 3], [4, 6], 9),
        ([1, 2, 3], [2, 3, 5], 23),
        ([0], [5], 0),
        ([5, 2], [7, 3], 5),
    ],
)
def test_crt_known_systems(t1, residues, moduli, expected):
    assert t1.crt(residues, moduli) == expected


def test_crt_satisfies_system_and_minimality(t1):
    rng = random.Random(7)
    moduli = [4, 6, 9, 10, 15]
    for _ in range(25):
        target = rng.randrange(0, 500)
        residues = [target % m for m in moduli]
        solution = t1.crt(residues, moduli)
        modulus = math.lcm(*moduli)
        assert 0 <= solution < modulus
        assert solution == target % modulus
        for residue, m in zip(residues, moduli):
            assert solution % m == residue


def test_crt_rejects_bad_systems(t1):
    with pytest.raises(ValueError):
        t1.crt([1], [2, 3])
    with pytest.raises(ValueError):
        t1.crt([], [])
    with pytest.raises(ValueError):
        t1.crt([1], [1])
    with pytest.raises(ValueError):
        t1.crt([1], [0])
    with pytest.raises(ValueError):
        t1.crt([1, 2], [4, 6])


def test_crt_pairwise_matches_general_crt(t1):
    residues = [2, 3, 2, 5]
    moduli = [3, 5, 7, 11]
    assert t1.crt_pairwise(residues, moduli) == t1.crt(residues, moduli) == 863


def test_crt_pairwise_rejects_bad_input(t1):
    with pytest.raises(ValueError):
        t1.crt_pairwise([1], [2, 3])
    with pytest.raises(ValueError):
        t1.crt_pairwise([], [])
    with pytest.raises(ValueError):
        t1.crt_pairwise([1, 2], [4, 6])
    with pytest.raises(ValueError):
        t1.crt_pairwise([1, 2], [2, 1])
