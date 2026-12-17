"""Задание 5. Вероятностный тест простоты Миллера — Рабина."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

_VECTORS_PATH = (
    Path(__file__).resolve().parents[1] / "data" / "5_miller_rabin" / "vectors.json"
)
_VECTORS = json.loads(_VECTORS_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def t5(task_loader):
    return task_loader(5)


@pytest.fixture(scope="module")
def vectors(json_data):
    return json_data("5_miller_rabin/vectors.json")


@pytest.mark.regression
@pytest.mark.parametrize("prime", _VECTORS["primes"], ids=lambda value: str(value))
def test_primes_are_reported_probably_prime(t5, prime):
    assert t5.miller_rabin(prime, rounds=_VECTORS["rounds"]) == "вероятно простое"
    assert t5.is_probable_prime(prime, rounds=_VECTORS["rounds"]) is True


@pytest.mark.regression
@pytest.mark.parametrize(
    "composite", _VECTORS["composites"], ids=lambda value: str(value)
)
def test_composites_are_reported_composite(t5, composite):
    assert t5.miller_rabin(composite, rounds=_VECTORS["rounds"]) == "составное"
    assert t5.is_probable_prime(composite, rounds=_VECTORS["rounds"]) is False


def test_strong_pseudoprime_depends_on_bases(t5, vectors):
    item = vectors["strong_pseudoprime"]
    n = item["n"]
    assert n == 3215031751
    assert t5.is_probable_prime(n, bases=item["passing_bases"]) is True
    assert t5.miller_rabin(n, bases=item["revealing_bases"]) == "составное"


@pytest.mark.parametrize(
    ("n", "expected"),
    [(2, "вероятно простое"), (3, "вероятно простое"), (4, "составное"), (100, "составное"), (341, "составное")],
)
def test_small_and_even_numbers(t5, n, expected):
    assert t5.miller_rabin(n) == expected


@pytest.mark.parametrize("bad_n", [-5, -1, 0, 1])
def test_rejects_numbers_below_two(t5, bad_n):
    with pytest.raises(ValueError):
        t5.miller_rabin(bad_n)


def test_rejects_non_integer(t5):
    with pytest.raises(TypeError):
        t5.miller_rabin(7.5)


def test_explicit_bases_validation(t5):
    with pytest.raises(ValueError):
        t5.miller_rabin(101, bases=[])
    with pytest.raises(ValueError):
        t5.miller_rabin(101, bases=[0])
    with pytest.raises(ValueError):
        t5.miller_rabin(101, bases=[101])
    assert t5.miller_rabin(17, bases=[2, 3], rounds=0) == "вероятно простое"


def test_rounds_validation(t5):
    with pytest.raises(ValueError):
        t5.miller_rabin(101, rounds=0)
    with pytest.raises(ValueError):
        t5.miller_rabin(101, rounds=-3)


def test_custom_rng_is_used_for_random_bases(t5):
    class FixedRng:
        def __init__(self):
            self.spans = []

        def randbelow(self, span):
            self.spans.append(span)
            return 0

    rng = FixedRng()
    assert t5.miller_rabin(7919, rounds=3, rng=rng) == "вероятно простое"
    assert rng.spans == [7919 - 3] * 3


@pytest.mark.parametrize("rounds", [1, 2, 10, 40])
def test_error_probability_bound(t5, rounds):
    bound = t5.error_probability_bound(rounds)
    assert bound == 4.0 ** (-rounds)
    assert bound == pytest.approx(2.0 ** (-2 * rounds))


def test_error_probability_bound_monotonic_and_validation(t5):
    assert t5.error_probability_bound(40) < t5.error_probability_bound(1)
    assert t5.error_probability_bound(40) == pytest.approx(2.0 ** -80, rel=1e-12)
    assert t5.error_probability_bound(40) == pytest.approx(4.0 ** -40, rel=1e-12)
    with pytest.raises(ValueError):
        t5.error_probability_bound(0)
    with pytest.raises(ValueError):
        t5.error_probability_bound(-1)
