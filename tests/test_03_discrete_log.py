"""Задание 3. Арифметика GF(2^8), расширение GF(2^16) и дискретный логарифм."""

from __future__ import annotations

import random

import pytest

pytestmark = pytest.mark.unit


@pytest.fixture(scope="module")
def t3(task_loader):
    return task_loader(3)


@pytest.fixture(scope="module")
def gf8(t3):
    return t3.GF256Field()


@pytest.fixture(scope="module")
def field(t3):
    return t3.GF65536Field()


@pytest.fixture(scope="module")
def alpha(field):
    return field.alpha


def test_gf256_known_arithmetic(gf8):
    assert gf8.mul(0x02, 0x80) == 0x1D
    assert gf8.pow(0x02, 8) == 0x1D
    assert gf8.pow(0x02, 255) == 1
    assert gf8.trace(0x20) == 1
    assert gf8.mul(gf8.inv(0x53), 0x53) == 1


def test_gf256_field_axioms(gf8):
    rng = random.Random(2026)
    for _ in range(100):
        a = rng.randrange(1, gf8.SIZE)
        b = rng.randrange(1, gf8.SIZE)
        c = rng.randrange(1, gf8.SIZE)
        assert gf8.add(a, b) == gf8.sub(a, b) == (a ^ b)
        assert gf8.add(a, gf8.neg(a)) == 0
        assert gf8.mul(a, gf8.add(b, c)) == gf8.add(gf8.mul(a, b), gf8.mul(a, c))
        assert gf8.mul(a, gf8.inv(a)) == 1
        assert gf8.div(gf8.mul(a, b), b) == a
        assert gf8.pow(a, -3) == gf8.inv(gf8.pow(a, 3))


def test_gf256_zero_and_bad_polynomial(gf8, t3):
    with pytest.raises(ZeroDivisionError):
        gf8.inv(0)
    with pytest.raises(ZeroDivisionError):
        gf8.div(1, 0)
    with pytest.raises(ValueError):
        t3.GF256Field(0x11E)
    with pytest.raises(ValueError):
        t3.GF256Field(0x11B)


def test_gf65536_construction_and_primitive_element(t3, field, gf8, alpha):
    assert field.mul(field.t, field.t) == field.t ^ field.c == 0x120
    assert field.order_of(alpha) == field.ORDER == 65535
    assert field.is_primitive(alpha)
    assert field.pow(alpha, field.ORDER) == 1
    for prime_factor in field.ALPHA_FACTORS:
        assert field.pow(alpha, field.ORDER // prime_factor) != 1
    assert field.gf8.mul(0x02, 0x80) == 0x1D
    assert t3.GF65536Field(gf8).gf8 is gf8

    with pytest.raises(ValueError):
        field.__class__(gf8, c=0)
    with pytest.raises(ValueError):
        field.__class__(gf8, alpha=0)
    with pytest.raises(ValueError):
        field.__class__(gf8, alpha=1)


def test_gf65536_field_axioms(field):
    rng = random.Random(2026)
    for _ in range(200):
        a = rng.randrange(1, field.SIZE)
        b = rng.randrange(1, field.SIZE)
        c = rng.randrange(1, field.SIZE)
        assert field.mul(a, field.add(b, c)) == field.add(field.mul(a, b), field.mul(a, c))
        assert field.mul(a, field.inv(a)) == 1
        assert field.div(field.mul(a, b), b) == a
        assert field.square(a) == field.mul(a, a)


def test_gf65536_zero_errors(field, alpha):
    with pytest.raises(ZeroDivisionError):
        field.inv(0)
    with pytest.raises(ValueError):
        field.order_of(0)


@pytest.mark.parametrize("exponent", [0, 1, 2, 255, 256, 12345, 65534])
def test_discrete_log_of_known_powers(field, alpha, exponent):
    beta = field.pow(alpha, exponent)
    assert field.discrete_log(alpha, beta) == exponent
    assert field.pow(alpha, exponent) == beta


def test_solve_discrete_log_default_field(t3, field, alpha):
    x_secret = 12345
    beta = field.pow(alpha, x_secret)
    assert t3.solve_discrete_log(beta) == x_secret
    cached = t3.default_field()
    assert t3.default_field() is cached
    assert t3.solve_discrete_log(beta, alpha=alpha, field=field) == x_secret


def test_discrete_log_nonprimitive_base(field, alpha):
    alpha0 = field.pow(alpha, 3)
    assert field.order_of(alpha0) == 65535 // 3
    assert field.is_primitive(alpha0) is False

    beta0 = field.pow(alpha0, 100)
    x0 = field.discrete_log(alpha0, beta0)
    assert x0 is not None and field.pow(alpha0, x0) == beta0

    all_logs = field.all_discrete_logs(alpha0, beta0)
    assert len(all_logs) == 3
    assert all(field.pow(alpha0, x) == beta0 for x in all_logs)
    assert all(0 <= x < field.ORDER for x in all_logs)

    beta_outside = field.pow(alpha, 1)
    assert field.discrete_log(alpha0, beta_outside) is None


def test_discrete_log_edge_cases(field, alpha):
    assert field.discrete_log(1, 1) == 0
    assert field.discrete_log(1, alpha) is None
    assert field.discrete_log(alpha, 0) is None
    assert field.discrete_log(0, 1) is None
    assert field.all_discrete_logs(alpha, 0) == []
    beta = field.pow(alpha, 5)
    assert field.all_discrete_logs(alpha, beta) == [5]


def test_minimal_polynomial_of_alpha(field, alpha):
    poly_mask = field.minimal_polynomial(alpha)
    assert poly_mask == 0x11ECF
    assert poly_mask.bit_length() == 17
    assert (poly_mask & 1) == 1

    value = 0
    power = 1
    for index in range(17):
        if (poly_mask >> index) & 1:
            value ^= power
        power = field.mul(power, alpha)
    assert value == 0
    with pytest.raises(ValueError):
        field.minimal_polynomial(0)
