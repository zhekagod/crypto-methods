"""Задание 9. Электронная цифровая подпись.

В модуле три схемы подписи:

1. Слепая подпись на основе RSA (схема Чаума).
   Генерация ключей RSA с простыми числами, проверенными тестом
   Миллера — Рабина. Для сообщения-представителя m:
       m' = m * r^e mod n,   s' = (m')^d mod n,
       s  = s' * r^{-1} mod n,   проверка: s^e = m (mod n),
   где r — случайный обратимый множитель (НОД(r, n) = 1).
   Сообщение произвольной длины отображается в m = SHA-256(message) mod n.

2. Подпись на основе сложности дискретного логарифмирования в F_p*
   (схема Эль-Гамаля в подгруппе простого порядка q).
   Параметры: безопасное простое p = 2q + 1 (q простое), g порядка q,
   секретный ключ x, открытый y = g^x mod p. Для сообщения M:
       m = SHA-256(M) mod q,  k случайно из [1, q-1],
       r = g^k mod p,  s = (m - x*r) * k^{-1} mod q.
   Подпись (r, s), проверка:
       0 < r < p, 0 < s < q,
       g^m = y^r * r^s (mod p).

3. Подпись на эллиптических кривых по ГОСТ Р 34.10-2012 (256 бит).
   Кривая y^2 = x^3 + a*x + b над F_p с параметрами
   id-tc26-gost-3410-2012-256-paramSetA (RFC 7836), хеш «Стрибог-256».
   Для сообщения M:
       alpha = int(H(M), 256), e = alpha mod q (e=0 -> e=1),
       C = k*P, r = x_C mod q, s = (r*d + k*e) mod q.
   Проверка:
       v = e^{-1} mod q, z1 = s*v mod q, z2 = -r*v mod q,
       C = z1*P + z2*Q, R = x_C mod q; подпись верна <=> R = r.
"""

from __future__ import annotations

import hashlib
import importlib.util
import math
import secrets
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional, Union


# ---------------------------------------------------------------------------
# Загрузка соседних модулей заданий 5 и 8
# ---------------------------------------------------------------------------

def _load_sibling(filename: str, module_name: str):
    path = Path(__file__).with_name(filename)
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Не удалось загрузить модуль {filename}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_MR = _load_sibling("5_miller_rabin.py", "crypto_tasks_miller_rabin")
_HASH = _load_sibling("8_hashing.py", "crypto_tasks_hashing")

is_probable_prime = _MR.is_probable_prime
streebog256 = _HASH.streebog256


# ===========================================================================
# 9.1. Слепая подпись на основе RSA
# ===========================================================================

@dataclass(frozen=True)
class RSAPublicKey:
    n: int
    e: int


@dataclass(frozen=True)
class RSAPrivateKey:
    n: int
    d: int
    e: int


@dataclass(frozen=True)
class BlindSignatureResult:
    """Все промежуточные значения протокола слепой подписи RSA."""
    message_representative: int
    blinding_factor: int
    blinded_message: int
    blinded_signature: int
    signature: int
    verified: bool


def _randbits(source, bits: int) -> int:
    if hasattr(source, "getrandbits"):
        return source.getrandbits(bits)
    if hasattr(source, "randbits"):
        return source.randbits(bits)
    raise TypeError("Источник случайности должен иметь getrandbits или randbits")


def rsa_generate_prime(bits: int, rounds: int = 40, rng=None) -> int:
    """Генерирует вероятно простое число заданной битовой длины."""
    if bits < 16:
        raise ValueError("Для генерации простого нужно не менее 16 бит")
    source = secrets if rng is None else rng
    while True:
        candidate = _randbits(source, bits) | (1 << (bits - 1)) | 1
        if is_probable_prime(candidate, rounds=rounds):
            return candidate


def rsa_from_primes(p: int, q: int, e: int = 65537) -> tuple[RSAPublicKey, RSAPrivateKey]:
    """Строит ключевую пару RSA по известным простым p и q (для тестов)."""
    if p == q:
        raise ValueError("Простые p и q должны различаться")
    if not (is_probable_prime(p) and is_probable_prime(q)):
        raise ValueError("p и q должны быть вероятно простыми")
    n = p * q
    phi = (p - 1) * (q - 1)
    if math.gcd(e, phi) != 1:
        raise ValueError("e должно быть взаимно простым с phi(n)")
    d = pow(e, -1, phi)
    return RSAPublicKey(n, e), RSAPrivateKey(n, d, e)


def rsa_generate_keypair(
    modulus_bits: int = 512,
    e: int = 65537,
    rounds: int = 40,
    rng=None,
) -> tuple[RSAPublicKey, RSAPrivateKey]:
    """Генерирует ключи RSA: p, q проверяются тестом Миллера — Рабина."""
    if modulus_bits < 64:
        raise ValueError("Слишком малая длина модуля RSA")
    source = secrets if rng is None else rng
    p_bits = modulus_bits // 2
    q_bits = modulus_bits - p_bits
    while True:
        p = rsa_generate_prime(p_bits, rounds=rounds, rng=source)
        q = rsa_generate_prime(q_bits, rounds=rounds, rng=source)
        if p == q:
            continue
        n = p * q
        if n.bit_length() != modulus_bits:
            continue
        phi = (p - 1) * (q - 1)
        if math.gcd(e, phi) != 1:
            continue
        d = pow(e, -1, phi)
        return RSAPublicKey(n, e), RSAPrivateKey(n, d, e)


def rsa_encode_message(message: Union[bytes, bytearray, int], n: int) -> int:
    """Отображает сообщение в представителя m из [1, n-1].

    Для bytes используется m = SHA-256(message) как big-endian целое mod n.
    Для int число проверяется и возвращается как есть (0 < m < n).
    """
    if isinstance(message, int):
        m = message
        if not 0 < m < n:
            raise ValueError("Целое сообщение должно удовлетворять 0 < m < n")
        return m
    if isinstance(message, (bytes, bytearray)):
        digest = hashlib.sha256(bytes(message)).digest()
        m = int.from_bytes(digest, "big") % n
        if m == 0:
            raise ValueError("Хеш сообщения дал нулевого представителя mod n")
        return m
    raise TypeError("Сообщение должно быть bytes или целым числом")


def rsa_blind_message(m: int, r: int, pub: RSAPublicKey) -> int:
    """Ослепление: m' = m * r^e mod n."""
    if not 0 <= m < pub.n:
        raise ValueError("m вне диапазона [0, n-1]")
    if not 1 <= r < pub.n or math.gcd(r, pub.n) != 1:
        raise ValueError("Множитель ослепления r должен быть обратим по модулю n")
    return (m * pow(r, pub.e, pub.n)) % pub.n


def rsa_sign_raw(m: int, priv: RSAPrivateKey) -> int:
    """«Сырая» подпись RSA без padding: s = m^d mod n."""
    if not 0 <= m < priv.n:
        raise ValueError("m вне диапазона [0, n-1]")
    return pow(m, priv.d, priv.n)


def rsa_unblind_signature(blinded_signature: int, r: int, n: int) -> int:
    """Снятие ослепления: s = s' * r^{-1} mod n."""
    if math.gcd(r, n) != 1:
        raise ValueError("r необратим по модулю n")
    return (blinded_signature * pow(r, -1, n)) % n


def rsa_verify_raw(m: int, signature: int, pub: RSAPublicKey) -> bool:
    """Проверка «сырой» подписи RSA: s^e = m (mod n)."""
    if not (0 <= signature < pub.n) or not (0 <= m < pub.n):
        return False
    return pow(signature, pub.e, pub.n) == m % pub.n


def blind_rsa_sign(
    pub: RSAPublicKey,
    priv: RSAPrivateKey,
    message: Union[bytes, bytearray, int],
    r: Optional[int] = None,
) -> BlindSignatureResult:
    """Полный протокол слепой подписи RSA для сообщения message.

    r=None — случайный обратимый множитель; иначе используется заданный r.
    Возвращает BlindSignatureResult со всеми шагами и результатом проверки.
    """
    if pub.n != priv.n or pub.e != priv.e:
        raise ValueError("Открытый и закрытый ключи не согласованы")
    m = rsa_encode_message(message, pub.n)

    if r is None:
        while True:
            candidate = secrets.randbelow(pub.n - 3) + 2
            if math.gcd(candidate, pub.n) == 1:
                r = candidate
                break
    else:
        if not 1 <= r < pub.n or math.gcd(r, pub.n) != 1:
            raise ValueError("r должно быть обратимо и лежать в [1, n-1]")

    blinded_message = rsa_blind_message(m, r, pub)
    blinded_signature = rsa_sign_raw(blinded_message, priv)
    signature = rsa_unblind_signature(blinded_signature, r, pub.n)
    verified = rsa_verify_raw(m, signature, pub)
    return BlindSignatureResult(
        message_representative=m,
        blinding_factor=r,
        blinded_message=blinded_message,
        blinded_signature=blinded_signature,
        signature=signature,
        verified=verified,
    )


def blind_rsa_verify(
    pub: RSAPublicKey,
    message: Union[bytes, bytearray, int],
    signature: int,
) -> bool:
    """Проверка подписи, полученной в схеме слепой подписи RSA."""
    try:
        m = rsa_encode_message(message, pub.n)
    except (ValueError, TypeError):
        return False
    return rsa_verify_raw(m, signature, pub)


# ===========================================================================
# 9.2. Подпись Эль-Гамаля в мультипликативной группе F_p*
# ===========================================================================

@dataclass(frozen=True)
class ElGamalPublicKey:
    p: int
    q: int
    g: int
    y: int


@dataclass(frozen=True)
class ElGamalPrivateKey:
    p: int
    q: int
    g: int
    x: int


def hash_to_exponent(message: Union[bytes, bytearray], q: int) -> int:
    """Хеш SHA-256 сообщения, приведённый по модулю q (big-endian)."""
    digest = hashlib.sha256(bytes(message)).digest()
    return int.from_bytes(digest, "big") % q


def generate_safe_prime(bits: int = 128, rounds: int = 40, rng=None) -> tuple[int, int]:
    """Генерирует безопасное простое p = 2q + 1, где q также простое.

    Возвращает (p, q), p имеет длину bits бит.
    """
    if bits < 16:
        raise ValueError("Слишком малая длина безопасного простого")
    source = secrets if rng is None else rng
    q_bits = bits - 1
    while True:
        q = _randbits(source, q_bits) | (1 << (q_bits - 1)) | 1
        if not is_probable_prime(q, rounds=rounds):
            continue
        p = 2 * q + 1
        if p.bit_length() == bits and is_probable_prime(p, rounds=rounds):
            return p, q


def elgamal_generate_keypair(
    bits: int = 128,
    rounds: int = 40,
    rng=None,
) -> tuple[ElGamalPublicKey, ElGamalPrivateKey]:
    """Генерирует параметры и ключи подписи Эль-Гамаля в подгруппе порядка q."""
    p, q = generate_safe_prime(bits, rounds=rounds, rng=rng)
    # g = h^2 mod p имеет порядок q (если g != 1); q простое.
    h = 2
    while True:
        g = pow(h, 2, p)
        if g != 1 and pow(g, q, p) == 1:
            break
        h += 1
    source = secrets if rng is None else rng
    x = source.randbelow(q - 1) + 1
    y = pow(g, x, p)
    return ElGamalPublicKey(p, q, g, y), ElGamalPrivateKey(p, q, g, x)


def elgamal_sign(
    priv: ElGamalPrivateKey,
    message: Union[bytes, bytearray],
    k: Optional[int] = None,
) -> tuple[int, int]:
    """Формирует подпись (r, s) Эль-Гамаля для сообщения message.

    k — необязательное случайное число (для тестов); по умолчанию secrets.
    """
    p, q, g, x = priv.p, priv.q, priv.g, priv.x
    if not (1 <= x < q):
        raise ValueError("Секретный ключ x вне диапазона [1, q-1]")
    m = hash_to_exponent(message, q)

    while True:
        if k is None:
            kk = secrets.randbelow(q - 1) + 1
        else:
            kk = k
        if not (1 <= kk < q):
            raise ValueError("Одноразовое число k должно быть в [1, q-1]")
        if math.gcd(kk, q) != 1:
            raise ValueError("k должно быть взаимно простым с q")
        r = pow(g, kk, p)
        s = ((m - x * r) % q) * pow(kk, -1, q) % q
        if s == 0:
            if k is not None:
                raise ValueError("При заданном k получено s = 0; выберите другое k")
            continue
        return r, s


def elgamal_verify(
    pub: ElGamalPublicKey,
    message: Union[bytes, bytearray],
    signature: tuple[int, int],
) -> bool:
    """Проверяет подпись (r, s): g^m = y^r * r^s (mod p)."""
    try:
        r, s = signature
    except (TypeError, ValueError):
        return False
    p, q, g, y = pub.p, pub.q, pub.g, pub.y
    if not (0 < r < p and 0 < s < q):
        return False
    if pow(g, q, p) != 1 or not (1 <= y < p):
        return False
    m = hash_to_exponent(message, q)
    left = pow(g, m, p)
    right = (pow(y, r, p) * pow(r, s, p)) % p
    return left == right


# ===========================================================================
# 9.3. Эллиптическая кривая и ГОСТ Р 34.10-2012 (256 бит)
# ===========================================================================

Point = Optional[tuple[int, int]]


@dataclass(frozen=True)
class GostCurve:
    """Эллиптическая кривая y^2 = x^3 + a*x + b над F_p с точкой P порядка q."""
    p: int
    a: int
    b: int
    q: int
    P: Point

    def is_on_curve(self, point: Point) -> bool:
        if point is None:
            return True
        x, y = point
        if not (0 <= x < self.p and 0 <= y < self.p):
            return False
        return (y * y - (x * x * x + self.a * x + self.b)) % self.p == 0

    def neg(self, point: Point) -> Point:
        if point is None:
            return None
        return (point[0], (-point[1]) % self.p)

    def add(self, point1: Point, point2: Point) -> Point:
        """Сложение точек в аффинных координатах (None — бесконечно удалённая)."""
        if point1 is None:
            return point2
        if point2 is None:
            return point1
        x1, y1 = point1
        x2, y2 = point2
        p = self.p
        if (x1 - x2) % p == 0:
            if (y1 + y2) % p == 0:
                return None
            # Удвоение точки P = Q: lambda = (3*x1^2 + a) / (2*y1).
            numerator = (3 * x1 * x1 + self.a) % p
            denominator = (2 * y1) % p
        else:
            numerator = (y2 - y1) % p
            denominator = (x2 - x1) % p
        if denominator == 0:
            return None
        lam = numerator * pow(denominator, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def sub(self, point1: Point, point2: Point) -> Point:
        return self.add(point1, self.neg(point2))

    def mul(self, k: int, point: Optional[Point] = None) -> Point:
        """Скалярное произведение k*point (по умолчанию k*P)."""
        if point is None:
            point = self.P
        if point is None:
            return None
        if not isinstance(k, int):
            raise TypeError("Скаляр k должен быть целым")
        if k < 0:
            return self.mul(-k, self.neg(point))
        result: Point = None
        addend: Point = point
        while k > 0:
            if k & 1:
                result = self.add(result, addend)
            addend = self.add(addend, addend)
            k >>= 1
        return result


# Параметры id-tc26-gost-3410-2012-256-paramSetA (RFC 7836, Appendix A.2).
GOST_PARAMSET_A_256 = GostCurve(
    p=int("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFD97", 16),
    a=int("C2173F1513981673AF4892C23035A27CE25E2013BF95AA33B22C656F277E7335", 16),
    b=int("295F9BAE7428ED9CCC20E7C359A9D41A22FCCD9108E17BF7BA9337A6F8AE9513", 16),
    q=int("400000000000000000000000000000000FD8CDDFC87B6635C115AF556C360C67", 16),
    P=(
        int("91E38443A5E82C0D880923425712B2BB658B9196932E02C78B2582FE742DAA28", 16),
        int("32879423AB1A0375895786C4BB46E9565FDE0B5344766740AF268ADB32322E5C", 16),
    ),
)


@dataclass(frozen=True)
class GostPrivateKey:
    curve: GostCurve
    d: int


@dataclass(frozen=True)
class GostPublicKey:
    curve: GostCurve
    Q: Point


def gost_generate_keypair(
    curve: GostCurve = GOST_PARAMSET_A_256,
    d: Optional[int] = None,
) -> tuple[GostPrivateKey, GostPublicKey]:
    """Генерация ключей ГОСТ Р 34.10-2012: d из [1, q-1], Q = d*P."""
    if not curve.is_on_curve(curve.P):
        raise ValueError("Точка P не лежит на кривой")
    if curve.mul(curve.q, curve.P) is not None:
        raise ValueError("Точка P не имеет порядок q")
    if d is None:
        d = secrets.randbelow(curve.q - 1) + 1
    if not (1 <= d < curve.q):
        raise ValueError("Секретный ключ d должен лежать в [1, q-1]")
    Q = curve.mul(d, curve.P)
    if Q is None:
        raise ValueError("Открытый ключ не может быть бесконечно удалённой точкой")
    return GostPrivateKey(curve, d), GostPublicKey(curve, Q)


def gost_hash_exponent(message: Union[bytes, bytearray], curve: GostCurve) -> int:
    """e = alpha mod q, где alpha — целое из хеша Стрибог-256; e=0 -> e=1."""
    digest = streebog256(bytes(message))
    alpha = int.from_bytes(digest, "big")
    e = alpha % curve.q
    return 1 if e == 0 else e


def _gost_sign_exponent(
    curve: GostCurve,
    d: int,
    e: int,
    k: Optional[int] = None,
) -> tuple[int, int]:
    """Ядро подписи ГОСТ по заданному e (удобно для контрольных примеров)."""
    q = curve.q
    while True:
        if k is None:
            kk = secrets.randbelow(q - 1) + 1
        else:
            kk = k
        if not (1 <= kk < q):
            raise ValueError("Одноразовое число k должно быть в [1, q-1]")
        C = curve.mul(kk, curve.P)
        if C is None:
            if k is not None:
                raise ValueError("k*P = O; выберите другое k")
            continue
        r = C[0] % q
        if r == 0:
            if k is not None:
                raise ValueError("r = 0; выберите другое k")
            continue
        s = (r * d + kk * e) % q
        if s == 0:
            if k is not None:
                raise ValueError("s = 0; выберите другое k")
            continue
        return r, s


def _gost_verify_exponent(
    curve: GostCurve,
    Q: Point,
    e: int,
    signature: tuple[int, int],
) -> bool:
    """Ядро проверки ГОСТ по заданному e."""
    r, s = signature
    q = curve.q
    if Q is None or not curve.is_on_curve(Q):
        return False
    if not (0 < r < q and 0 < s < q):
        return False
    if not (0 < e < q):
        return False
    v = pow(e, -1, q)
    z1 = (s * v) % q
    z2 = (-r * v) % q
    C = curve.add(curve.mul(z1, curve.P), curve.mul(z2, Q))
    if C is None:
        return False
    R = C[0] % q
    return R == r


def gost_sign(
    priv: GostPrivateKey,
    message: Union[bytes, bytearray],
    k: Optional[int] = None,
) -> tuple[int, int]:
    """Формирует подпись ГОСТ Р 34.10-2012 (r, s) для сообщения message."""
    curve = priv.curve
    if not (1 <= priv.d < curve.q):
        raise ValueError("Секретный ключ d вне диапазона [1, q-1]")
    e = gost_hash_exponent(message, curve)
    return _gost_sign_exponent(curve, priv.d, e, k)


def gost_verify(
    pub: GostPublicKey,
    message: Union[bytes, bytearray],
    signature: tuple[int, int],
) -> bool:
    """Проверяет подпись ГОСТ Р 34.10-2012 для сообщения message."""
    try:
        r, s = signature
    except (TypeError, ValueError):
        return False
    if not (0 < r < pub.curve.q and 0 < s < pub.curve.q):
        return False
    e = gost_hash_exponent(message, pub.curve)
    return _gost_verify_exponent(pub.curve, pub.Q, e, (r, s))


# ===========================================================================
# Демонстрация и самопроверка
# ===========================================================================

def _demo() -> None:
    print("Задание 9. Электронная цифровая подпись.")

    # ---------- 9.1 Слепая подпись RSA ----------
    # Небольшой детерминированный пример протокола.
    pub_small, priv_small = rsa_from_primes(61, 53, e=17)
    res_small = blind_rsa_sign(pub_small, priv_small, 42, r=7)
    assert res_small.verified
    assert res_small.blinded_message == (42 * pow(7, 17, pub_small.n)) % pub_small.n
    assert res_small.signature != res_small.blinded_signature
    assert blind_rsa_verify(pub_small, 42, res_small.signature)
    assert not blind_rsa_verify(pub_small, 43, res_small.signature)

    # Полная генерация ключей (512 бит) и подпись сообщения.
    rsa_pub, rsa_priv = rsa_generate_keypair(modulus_bits=512)
    rsa_message = b"Blind RSA signature: laboratory work 9"
    rsa_result = blind_rsa_sign(rsa_pub, rsa_priv, rsa_message)
    assert rsa_result.verified
    assert blind_rsa_verify(rsa_pub, rsa_message, rsa_result.signature)
    assert not blind_rsa_verify(rsa_pub, rsa_message + b"!", rsa_result.signature)
    print("  9.1 Слепая подпись RSA:")
    print(f"      n: {rsa_pub.n.bit_length()} бит, e = {rsa_pub.e}")
    print(f"      m = 0x{rsa_result.message_representative:064x}")
    print(f"      проверка подписи: {rsa_result.verified}")

    # ---------- 9.2 Подпись Эль-Гамаля в F_p* ----------
    eg_pub, eg_priv = elgamal_generate_keypair(bits=128)
    eg_message = b"ElGamal signature in F_p^*: laboratory work 9"
    eg_signature = elgamal_sign(eg_priv, eg_message)
    assert elgamal_verify(eg_pub, eg_message, eg_signature)
    assert not elgamal_verify(eg_pub, eg_message + b"!", eg_signature)
    r_bad, s_bad = eg_signature
    assert not elgamal_verify(eg_pub, eg_message, ((r_bad + 1) % eg_pub.p, s_bad))
    # Проверка с фиксированным k (детерминированно).
    sig_k1 = elgamal_sign(eg_priv, eg_message, k=12345)
    sig_k2 = elgamal_sign(eg_priv, eg_message, k=12345)
    assert sig_k1 == sig_k2 and elgamal_verify(eg_pub, eg_message, sig_k1)
    print("  9.2 Подпись Эль-Гамаля в F_p*:")
    print(f"      p = {eg_pub.p} ({eg_pub.p.bit_length()} бит), q = {eg_pub.q}")
    print(f"      r = {eg_signature[0]}, s = {eg_signature[1]}")
    print("      проверка и обнаружение искажения: OK")

    # ---------- 9.3 ГОСТ Р 34.10-2012 ----------
    curve = GOST_PARAMSET_A_256
    assert curve.is_on_curve(curve.P)
    assert curve.mul(curve.q, curve.P) is None

    gost_priv, gost_pub = gost_generate_keypair(curve)
    gost_message = b"GOST R 34.10-2012 signature: laboratory work 9"
    gost_sig = gost_sign(gost_priv, gost_message)
    assert gost_verify(gost_pub, gost_message, gost_sig)
    assert not gost_verify(gost_pub, gost_message + b"!", gost_sig)
    gr, gs = gost_sig
    assert not gost_verify(gost_pub, gost_message, ((gr + 1) % curve.q, gs))

    # Контрольный пример из RFC 7091 (тестовая кривая и заданные e, k).
    rfc_curve = GostCurve(
        p=0x8000000000000000000000000000000000000000000000000000000000000431,
        a=7,
        b=0x5FBFF498AA938CE739B8E022FBAFEF40563F6E6A3472FC2A514C0CE9DAE23B7E,
        q=0x8000000000000000000000000000000150FE8A1892976154C59CFC193ACCF5B3,
        P=(
            2,
            0x8E2A8A0E65147D4BD6316030E16D19C85C97F0A9CA267122B96ABBCEA7E8FC8,
        ),
    )
    rfc_d = 0x7A929ADE789BB9BE10ED359DD39A72C11B60961F49397EEE1D19CE9891EC3B28
    rfc_k = 0x77105C9B20BCD3122823C8CF6FCC7B956DE33814E95B7FE64FED924594DCEAB3
    rfc_e = 0x2DFBC1B372D89A1188C09C52E0EEC61FCE52032AB1022E8E67ECE6672B043EE5
    rfc_Q = rfc_curve.mul(rfc_d, rfc_curve.P)
    rfc_sig = _gost_sign_exponent(rfc_curve, rfc_d, rfc_e, k=rfc_k)
    assert rfc_sig == (
        0x41AA28D2F1AB148280CD9ED56FEDA41974053554A42767B83AD043FD39DC0493,
        0x1456C64BA4642A1653C235A98A60249BCD6D3F746B631DF928014F6C5BF9C40,
    )
    assert _gost_verify_exponent(rfc_curve, rfc_Q, rfc_e, rfc_sig)

    print("  9.3 Подпись ГОСТ Р 34.10-2012 (paramSetA, 256 бит):")
    print(f"      r = 0x{gost_sig[0]:064x}")
    print(f"      s = 0x{gost_sig[1]:064x}")
    print("      проверка подписи и контрольный пример RFC 7091: OK")
    print("  Все проверки задания 9 пройдены.")


if __name__ == "__main__":
    _demo()
