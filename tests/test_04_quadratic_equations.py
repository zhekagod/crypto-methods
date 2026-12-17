"""Задание 4. Квадратные уравнения в GF(p): Лежандр, Тонелли — Шенкс, Чиполла."""

from __future__ import annotations

import random

import pytest

pytestmark = pytest.mark.unit


@pytest.fixture(scope="module")
def t4(task_loader):
    return task_loader(4)


SQRT_TEST_CASES = [
    (2, 7),
    (3, 7),
    (2, 5),
    (4, 5),
    (0, 11),
    (5, 11),
    (10, 13),
    (2, 17),
    (15, 17),
    (5, 41),
    (12345, 1000003),
    (7, 1000000007),
]


@pytest.mark.parametrize(
    ("a", "p", "expected"),
    [(2, 7, 1), (3, 7, -1), (0, 7, 0), (4, 5, 1), (5, 11, 1), (10, 13, 1)],
)
def test_legendre_symbol(t4, a, p, expected):
    assert t4.legendre_symbol(a, p) == expected


@pytest.mark.parametrize("bad_p", [2, 0, 1, -3, 4, 6])
def test_legendre_rejects_non_odd_prime_field(t4, bad_p):
    with pytest.raises(ValueError):
        t4.legendre_symbol(2, bad_p)


@pytest.mark.parametrize(("n", "p"), SQRT_TEST_CASES)
def test_sqrt_methods_agree_on_existence(t4, n, p):
    root_ts = t4.tonelli_shanks(n, p)
    root_ci = t4.cipolla(n, p)
    expected_exists = t4.legendre_symbol(n, p) >= 0

    assert (root_ts is not None) is expected_exists
    assert (root_ci is not None) is expected_exists
    if root_ts is not None and root_ci is not None:
        assert (root_ts * root_ts) % p == n
        assert (root_ci * root_ci) % p == n
        if n % p != 0:
            assert root_ts % p == root_ci % p or (root_ts + root_ci) % p == 0


@pytest.mark.parametrize("method", ["tonelli-shanks", "tonelli", "shanks", "CIPOLLA"])
@pytest.mark.parametrize(
    ("a", "b", "c", "p", "expected"),
    [
        (1, 0, -4, 7, [2, 5]),
        (1, -2, 1, 7, [1]),
        (2, -2, 1, 5, [2, 4]),
        (1, 0, 1, 3, []),
        (4, 4, 1, 11, [5]),
        (1, 0, -2, 17, [6, 11]),
    ],
)
def test_solve_quadratic_known_cases(t4, method, a, b, c, p, expected):
    assert t4.solve_quadratic(a, b, c, p, method=method) == expected


def test_solve_quadratic_random_comparison(t4):
    rng = random.Random(42)
    p = 1_000_000_007
    for _ in range(100):
        a = rng.randrange(1, p)
        b = rng.randrange(0, p)
        c = rng.randrange(0, p)
        roots_ts = t4.solve_quadratic(a, b, c, p, method="tonelli-shanks")
        roots_ci = t4.solve_quadratic(a, b, c, p, method="cipolla")
        assert roots_ts == roots_ci
        for x in roots_ts:
            assert (a * x * x + b * x + c) % p == 0


def test_solve_quadratic_rejects_invalid_input(t4):
    with pytest.raises(ValueError):
        t4.solve_quadratic(0, 1, 1, 7)
    with pytest.raises(ValueError):
        t4.solve_quadratic(7, 1, 1, 7)
    with pytest.raises(ValueError):
        t4.solve_quadratic(1, 0, -4, 7, method="unknown")
    with pytest.raises(ValueError):
        t4.solve_quadratic(1, 0, -4, 2)
