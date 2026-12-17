"""Задание 9. Электронная цифровая подпись: RSA, Эль-Гамаль, ГОСТ Р 34.10-2012."""

from __future__ import annotations

import hashlib
import random

import pytest

pytestmark = pytest.mark.unit


class DeterministicRng:
    """Детерминированный источник случайности с интерфейсом secrets."""

    def __init__(self, seed: int) -> None:
        self._rng = random.Random(seed)

    def getrandbits(self, bits: int) -> int:
        return self._rng.getrandbits(bits)

    def randbelow(self, stop: int) -> int:
        return self._rng.randrange(stop)


@pytest.fixture(scope="module")
def t9(task_loader):
    return task_loader(9)


@pytest.fixture(scope="module")
def vectors(json_data):
    return json_data("9_signatures/signature_vectors.json")


@pytest.fixture(scope="module")
def rsa_demo_keypair(t9):
    return t9.rsa_generate_keypair(modulus_bits=512)


@pytest.fixture(scope="module")
def elgamal_demo_keypair(t9, vectors):
    return t9.elgamal_generate_keypair(
        bits=vectors["elgamal_demo"]["bits"],
        rng=DeterministicRng(2026),
    )


@pytest.fixture(scope="module")
def gost_demo_keypair(t9):
    return t9.gost_generate_keypair(t9.GOST_PARAMSET_A_256)


# ---------------------------------------------------------------------------
# 9.1. Слепая подпись RSA
# ---------------------------------------------------------------------------

@pytest.mark.integration
def test_blind_rsa_small_deterministic_example(t9, vectors):
    data = vectors["rsa_small"]
    pub, priv = t9.rsa_from_primes(data["p"], data["q"], e=data["e"])
    result = t9.blind_rsa_sign(pub, priv, data["message"], r=data["r"])

    assert result.verified is True
    assert result.message_representative == data["message"]
    assert result.blinding_factor == data["r"]
    assert result.blinded_message == (
        data["message"] * pow(data["r"], pub.e, pub.n)
    ) % pub.n
    assert result.signature != result.blinded_signature
    assert result.signature == pow(data["message"], priv.d, pub.n)
    assert t9.rsa_verify_raw(data["message"], result.signature, pub) is True
    assert t9.blind_rsa_verify(pub, data["message"], result.signature) is True
    assert t9.blind_rsa_verify(pub, data["message"] + 1, result.signature) is False


def test_rsa_from_primes_and_encode_message(t9, vectors):
    data = vectors["rsa_small"]
    pub, priv = t9.rsa_from_primes(data["p"], data["q"], e=data["e"])
    assert pub.n == data["p"] * data["q"]
    assert priv.n == pub.n and priv.e == pub.e
    assert t9.rsa_encode_message(42, pub.n) == 42
    with pytest.raises(ValueError):
        t9.rsa_encode_message(0, pub.n)
    with pytest.raises(ValueError):
        t9.rsa_encode_message(pub.n, pub.n)
    with pytest.raises(TypeError):
        t9.rsa_encode_message("not bytes", pub.n)

    message = b"abc"
    expected = int.from_bytes(hashlib.sha256(message).digest(), "big") % pub.n
    assert t9.rsa_encode_message(message, pub.n) == expected
    assert t9.rsa_encode_message(bytearray(message), pub.n) == expected


def test_rsa_from_primes_validation(t9):
    with pytest.raises(ValueError):
        t9.rsa_from_primes(61, 61, e=17)
    with pytest.raises(ValueError):
        t9.rsa_from_primes(60, 53, e=17)
    with pytest.raises(ValueError):
        t9.rsa_from_primes(61, 52, e=17)
    with pytest.raises(ValueError):
        t9.rsa_from_primes(61, 53, e=2)


def test_rsa_generation_limits(t9):
    with pytest.raises(ValueError):
        t9.rsa_generate_prime(15)
    with pytest.raises(ValueError):
        t9.rsa_generate_keypair(modulus_bits=63)
    prime = t9.rsa_generate_prime(64, rounds=20, rng=DeterministicRng(7))
    assert prime.bit_length() == 64
    assert prime % 2 == 1
    assert t9.is_probable_prime(prime, rounds=20) is True


@pytest.mark.integration
def test_blind_rsa_full_keypair_protocol(t9, vectors, rsa_demo_keypair):
    pub, priv = rsa_demo_keypair
    data = vectors["rsa_demo"]
    message = data["message_ascii"].encode("ascii")
    result = t9.blind_rsa_sign(pub, priv, message)

    assert pub.n.bit_length() == data["modulus_bits"] == 512
    assert pub.e == data["e"]
    assert result.verified is True
    assert pow(result.signature, pub.e, pub.n) == result.message_representative
    assert result.blinded_message == (
        result.message_representative * pow(result.blinding_factor, pub.e, pub.n)
    ) % pub.n
    assert t9.blind_rsa_verify(pub, message, result.signature) is True
    assert t9.blind_rsa_verify(pub, message + b"!", result.signature) is False


def test_blind_rsa_validation_errors(t9, vectors):
    data = vectors["rsa_small"]
    pub, priv = t9.rsa_from_primes(data["p"], data["q"], e=data["e"])

    with pytest.raises(ValueError):
        t9.blind_rsa_sign(
            pub,
            t9.RSAPrivateKey(pub.n + 2, priv.d, priv.e),
            data["message"],
            r=data["r"],
        )
    with pytest.raises(ValueError):
        t9.rsa_blind_message(-1, 7, pub)
    with pytest.raises(ValueError):
        t9.rsa_blind_message(pub.n, 7, pub)
    with pytest.raises(ValueError):
        t9.rsa_blind_message(data["message"], 61, pub)
    with pytest.raises(ValueError):
        t9.rsa_sign_raw(-1, priv)
    with pytest.raises(ValueError):
        t9.rsa_sign_raw(pub.n, priv)
    with pytest.raises(ValueError):
        t9.rsa_unblind_signature(1, 61, pub.n)
    with pytest.raises(ValueError):
        t9.blind_rsa_sign(pub, priv, data["message"], r=0)
    with pytest.raises(ValueError):
        t9.blind_rsa_sign(pub, priv, data["message"], r=pub.n)
    assert t9.rsa_verify_raw(pub.n, 0, pub) is False
    assert t9.rsa_verify_raw(1, pub.n, pub) is False
    assert t9.blind_rsa_verify(pub, "not bytes", 1) is False
    assert t9.blind_rsa_verify(pub, 0, 1) is False


# ---------------------------------------------------------------------------
# 9.2. Подпись Эль-Гамаля
# ---------------------------------------------------------------------------

def test_elgamal_keypair_parameters(t9, vectors, elgamal_demo_keypair):
    pub, priv = elgamal_demo_keypair
    bits = vectors["elgamal_demo"]["bits"]
    assert pub.p == 2 * pub.q + 1
    assert pub.p.bit_length() == bits
    assert t9.is_probable_prime(pub.q, rounds=40) is True
    assert t9.is_probable_prime(pub.p, rounds=40) is True
    assert 1 < pub.g < pub.p
    assert pow(pub.g, pub.q, pub.p) == 1
    assert 1 <= priv.x < pub.q
    assert pub.y == pow(pub.g, priv.x, pub.p)
    assert (priv.p, priv.q, priv.g) == (pub.p, pub.q, pub.g)


def test_elgamal_hash_to_exponent(t9, vectors):
    data = vectors["elgamal_demo"]
    message = data["message_ascii"].encode("ascii")
    q = 101
    expected = int.from_bytes(hashlib.sha256(message).digest(), "big") % q
    assert t9.hash_to_exponent(message, q) == expected


@pytest.mark.integration
def test_elgamal_sign_and_verify_with_fixed_k(t9, vectors, elgamal_demo_keypair):
    pub, priv = elgamal_demo_keypair
    data = vectors["elgamal_demo"]
    message = data["message_ascii"].encode("ascii")
    k = data["fixed_k"]

    signature = t9.elgamal_sign(priv, message, k=k)
    assert signature == t9.elgamal_sign(priv, message, k=k)
    r, s = signature
    assert r == pow(pub.g, k, pub.p)
    m = t9.hash_to_exponent(message, pub.q)
    assert pow(pub.g, m, pub.p) == (
        pow(pub.y, r, pub.p) * pow(r, s, pub.p)
    ) % pub.p
    assert t9.elgamal_verify(pub, message, signature) is True
    assert t9.elgamal_verify(pub, message + b"!", signature) is False
    assert t9.elgamal_verify(pub, message, ((r + 1) % pub.p, s)) is False


def test_elgamal_verify_bounds_and_bad_signature(t9, vectors, elgamal_demo_keypair):
    pub, priv = elgamal_demo_keypair
    message = vectors["elgamal_demo"]["message_ascii"].encode("ascii")
    r, s = t9.elgamal_sign(priv, message, k=vectors["elgamal_demo"]["fixed_k"])
    assert t9.elgamal_verify(pub, message, (0, s)) is False
    assert t9.elgamal_verify(pub, message, (r, 0)) is False
    assert t9.elgamal_verify(pub, message, (r, pub.q)) is False
    assert t9.elgamal_verify(pub, message, (r,)) is False
    assert t9.elgamal_verify(pub, message, (r, s, 1)) is False


def test_elgamal_input_validation(t9, vectors, elgamal_demo_keypair):
    pub, priv = elgamal_demo_keypair
    message = vectors["elgamal_demo"]["message_ascii"].encode("ascii")
    with pytest.raises(ValueError):
        t9.elgamal_sign(priv, message, k=0)
    with pytest.raises(ValueError):
        t9.elgamal_sign(priv, message, k=pub.q)
    bad_priv = t9.ElGamalPrivateKey(priv.p, priv.q, priv.g, 0)
    with pytest.raises(ValueError):
        t9.elgamal_sign(bad_priv, message, k=12345)
    with pytest.raises(ValueError):
        t9.generate_safe_prime(bits=15)


# ---------------------------------------------------------------------------
# 9.3. ГОСТ Р 34.10-2012 на эллиптических кривых
# ---------------------------------------------------------------------------

def test_gost_curve_arithmetic(t9):
    curve = t9.GOST_PARAMSET_A_256
    assert curve.is_on_curve(curve.P) is True
    assert curve.is_on_curve(None) is True
    assert curve.is_on_curve((0, 0)) is False
    assert curve.mul(curve.q, curve.P) is None
    assert curve.mul(0, curve.P) is None

    negative = curve.neg(curve.P)
    assert curve.is_on_curve(negative) is True
    assert curve.add(curve.P, negative) is None
    assert curve.mul(-1, curve.P) == negative
    assert curve.sub(curve.P, curve.P) is None
    assert curve.mul(2, curve.P) == curve.add(curve.P, curve.P)

    triple = curve.mul(3, curve.P)
    assert curve.is_on_curve(triple) is True
    assert curve.add(triple, curve.neg(triple)) is None
    assert curve.add(None, curve.P) == curve.P
    assert curve.add(curve.P, None) == curve.P
    assert curve.neg(None) is None
    with pytest.raises(TypeError):
        curve.mul("3", curve.P)


def test_gost_keygen_and_sign_verify(t9, vectors, gost_demo_keypair):
    priv, pub = gost_demo_keypair
    curve = t9.GOST_PARAMSET_A_256
    assert 1 <= priv.d < curve.q
    assert pub.Q == curve.mul(priv.d, curve.P)
    assert curve.is_on_curve(pub.Q) is True

    message = vectors["gost_demo"]["message_ascii"].encode("ascii")
    signature = t9.gost_sign(priv, message)
    assert t9.gost_verify(pub, message, signature) is True
    assert t9.gost_verify(pub, message + b"!", signature) is False

    fixed_first = t9.gost_sign(priv, message, k=12345)
    fixed_second = t9.gost_sign(priv, message, k=12345)
    assert fixed_first == fixed_second
    assert t9.gost_verify(pub, message, fixed_first) is True

    r, s = signature
    assert t9.gost_verify(pub, message, ((r + 1) % curve.q, s)) is False
    assert t9.gost_verify(pub, message, (0, s)) is False
    assert t9.gost_verify(pub, message, (r, 0)) is False
    assert t9.gost_verify(pub, message, (r,)) is False


def test_gost_hash_exponent(t9, vectors):
    curve = t9.GOST_PARAMSET_A_256
    message = vectors["gost_demo"]["message_ascii"].encode("ascii")
    digest = t9.streebog256(message)
    expected = int.from_bytes(digest, "big") % curve.q
    expected = 1 if expected == 0 else expected
    assert t9.gost_hash_exponent(message, curve) == expected
    assert 1 <= expected < curve.q


def test_gost_keygen_validation(t9):
    curve = t9.GOST_PARAMSET_A_256
    with pytest.raises(ValueError):
        t9.gost_generate_keypair(curve, d=0)
    with pytest.raises(ValueError):
        t9.gost_generate_keypair(curve, d=curve.q)
    bad_curve = t9.GostCurve(curve.p, curve.a, curve.b, curve.q, (0, 0))
    with pytest.raises(ValueError):
        t9.gost_generate_keypair(bad_curve, d=1)

    priv, pub = t9.gost_generate_keypair(curve, d=12345)
    bad_priv = t9.GostPrivateKey(curve, 0)
    message = b"message"
    with pytest.raises(ValueError):
        t9.gost_sign(bad_priv, message)
    assert t9.gost_verify(t9.GostPublicKey(curve, None), message, (1, 1)) is False


@pytest.mark.regression
def test_gost_rfc7091_vector(t9, vectors):
    data = vectors["rfc7091"]
    cdata = data["curve"]
    curve = t9.GostCurve(
        p=int(cdata["p"], 16),
        a=int(cdata["a"], 16),
        b=int(cdata["b"], 16),
        q=int(cdata["q"], 16),
        P=(int(cdata["P"][0], 16), int(cdata["P"][1], 16)),
    )
    d = int(data["d"], 16)
    k = int(data["k"], 16)
    e = int(data["e"], 16)
    expected = (int(data["expected_r"], 16), int(data["expected_s"], 16))

    assert curve.is_on_curve(curve.P) is True
    assert curve.mul(curve.q, curve.P) is None
    public_point = curve.mul(d, curve.P)
    signature = t9._gost_sign_exponent(curve, d, e, k=k)
    assert signature == expected
    assert t9._gost_verify_exponent(curve, public_point, e, signature) is True
    assert t9._gost_verify_exponent(
        curve, public_point, e, ((signature[0] + 1) % curve.q, signature[1])
    ) is False
