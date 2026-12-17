"""Задание 7. Блочный шифр AES (Rijndael) с длиной блока 128 бит.

Внешние криптобиблиотеки не используются:
* арифметика GF(2^8) с неприводимым многочленом x^8 + x^4 + x^3 + x + 1
  (0x11B), вычисление S-бокса и обратного S-бокса;
* развёртывание ключа для AES-128 (Nk=4, Nr=10), AES-192 (Nk=6, Nr=12)
  и AES-256 (Nk=8, Nr=14);
* зашифрование и расшифрование одного 128-битного блока.

Состояние хранится как 16 байт в порядке столбцов (column-major):
state[4*c + r] — элемент в строке r и столбце c, что совпадает с порядком
байтов входного блока по FIPS 197.
"""

from __future__ import annotations

from typing import Sequence


# ---------------------------------------------------------------------------
# Арифметика GF(2^8) по модулю AES-многочлена 0x11B
# ---------------------------------------------------------------------------

def gf_mul(a: int, b: int) -> int:
    """Умножение в GF(2^8) по модулю x^8 + x^4 + x^3 + x + 1 (0x11B)."""
    a &= 0xFF
    b &= 0xFF
    result = 0
    for _ in range(8):
        if b & 1:
            result ^= a
        high_bit = a & 0x80
        a = (a << 1) & 0xFF
        if high_bit:
            a ^= 0x1B
        b >>= 1
    return result


def gf_pow(base: int, exponent: int) -> int:
    """Возведение в степень в GF(2^8)."""
    result = 1
    base &= 0xFF
    e = exponent
    while e > 0:
        if e & 1:
            result = gf_mul(result, base)
        base = gf_mul(base, base)
        e >>= 1
    return result


def gf_inv(a: int) -> int:
    """Обратный элемент в GF(2^8); для 0 возвращает 0 (соглашение AES)."""
    a &= 0xFF
    return 0 if a == 0 else gf_pow(a, 254)


def _rotl8(x: int, shift: int) -> int:
    return ((x << shift) | (x >> (8 - shift))) & 0xFF


def _build_sbox() -> tuple[list[int], list[int]]:
    sbox = [0] * 256
    for x in range(256):
        inv = gf_inv(x)
        # Аффинное преобразование AES:
        # b_i = inv_i ^ inv_{i+4} ^ inv_{i+5} ^ inv_{i+6} ^ inv_{i+7} ^ c_i
        s = (inv ^ _rotl8(inv, 1) ^ _rotl8(inv, 2) ^
             _rotl8(inv, 3) ^ _rotl8(inv, 4) ^ 0x63)
        sbox[x] = s
    inv_sbox = [0] * 256
    for x, y in enumerate(sbox):
        inv_sbox[y] = x
    return sbox, inv_sbox


SBOX, INV_SBOX = _build_sbox()

_MUL2 = [gf_mul(x, 2) for x in range(256)]
_MUL3 = [gf_mul(x, 3) for x in range(256)]
_MUL9 = [gf_mul(x, 9) for x in range(256)]
_MUL11 = [gf_mul(x, 11) for x in range(256)]
_MUL13 = [gf_mul(x, 13) for x in range(256)]
_MUL14 = [gf_mul(x, 14) for x in range(256)]


# ---------------------------------------------------------------------------
# Развёртывание ключа
# ---------------------------------------------------------------------------

def expand_key(key: bytes) -> list[bytes]:
    """Развёртывает ключ AES-128/192/256 в список 16-байтных раундовых ключей.

    Для ключа длины 16/24/32 байта возвращается соответственно 11/13/15
    раундовых ключей (включая начальный AddRoundKey).
    """
    key = bytes(key)
    if len(key) not in (16, 24, 32):
        raise ValueError("Длина ключа AES должна быть 16, 24 или 32 байта")
    nk = len(key) // 4
    nr = nk + 6

    words: list[list[int]] = [list(key[4 * i:4 * i + 4]) for i in range(nk)]
    rcon = 0x01
    total_words = 4 * (nr + 1)

    for i in range(nk, total_words):
        temp = words[i - 1][:]
        if i % nk == 0:
            temp = temp[1:] + temp[:1]                 # RotWord
            temp = [SBOX[b] for b in temp]             # SubWord
            temp[0] ^= rcon                            # Rcon
            rcon = gf_mul(rcon, 2)
        elif nk > 6 and i % nk == 4:
            temp = [SBOX[b] for b in temp]             # SubWord для AES-256
        prev = words[i - nk]
        words.append([prev[j] ^ temp[j] for j in range(4)])

    round_keys: list[bytes] = []
    for r in range(nr + 1):
        block: list[int] = []
        for w in words[4 * r:4 * r + 4]:
            block.extend(w)
        round_keys.append(bytes(block))
    return round_keys


# ---------------------------------------------------------------------------
# Раундовые преобразования состояния
# ---------------------------------------------------------------------------

def _add_round_key(state: list[int], round_key: bytes) -> list[int]:
    return [a ^ b for a, b in zip(state, round_key)]


def _sub_bytes(state: list[int]) -> list[int]:
    return [SBOX[b] for b in state]


def _inv_sub_bytes(state: list[int]) -> list[int]:
    return [INV_SBOX[b] for b in state]


def _shift_rows(state: list[int]) -> list[int]:
    out = [0] * 16
    for r in range(4):
        for c in range(4):
            out[4 * c + r] = state[4 * ((c + r) % 4) + r]
    return out


def _inv_shift_rows(state: list[int]) -> list[int]:
    out = [0] * 16
    for r in range(4):
        for c in range(4):
            out[4 * c + r] = state[4 * ((c - r) % 4) + r]
    return out


def _mix_columns(state: list[int]) -> list[int]:
    out = state[:]
    for c in range(4):
        a0, a1, a2, a3 = state[4 * c:4 * c + 4]
        out[4 * c + 0] = _MUL2[a0] ^ _MUL3[a1] ^ a2 ^ a3
        out[4 * c + 1] = a0 ^ _MUL2[a1] ^ _MUL3[a2] ^ a3
        out[4 * c + 2] = a0 ^ a1 ^ _MUL2[a2] ^ _MUL3[a3]
        out[4 * c + 3] = _MUL3[a0] ^ a1 ^ a2 ^ _MUL2[a3]
    return out


def _inv_mix_columns(state: list[int]) -> list[int]:
    out = state[:]
    for c in range(4):
        a0, a1, a2, a3 = state[4 * c:4 * c + 4]
        out[4 * c + 0] = _MUL14[a0] ^ _MUL11[a1] ^ _MUL13[a2] ^ _MUL9[a3]
        out[4 * c + 1] = _MUL9[a0] ^ _MUL14[a1] ^ _MUL11[a2] ^ _MUL13[a3]
        out[4 * c + 2] = _MUL13[a0] ^ _MUL9[a1] ^ _MUL14[a2] ^ _MUL11[a3]
        out[4 * c + 3] = _MUL11[a0] ^ _MUL13[a1] ^ _MUL9[a2] ^ _MUL14[a3]
    return out


# ---------------------------------------------------------------------------
# Класс AES
# ---------------------------------------------------------------------------

class AES:
    """Шифр AES с поддержкой ключей 128, 192 и 256 бит."""

    BLOCK_SIZE = 16

    def __init__(self, key: bytes) -> None:
        key = bytes(key)
        if len(key) not in (16, 24, 32):
            raise ValueError("Длина ключа AES должна быть 16, 24 или 32 байта")
        self.key = key
        self.round_keys = expand_key(key)
        self.rounds = len(self.round_keys) - 1

    @staticmethod
    def _check_block(block: bytes) -> bytes:
        block = bytes(block)
        if len(block) != 16:
            raise ValueError("Блок AES должен иметь длину 16 байт")
        return block

    def encrypt_block(self, block: bytes) -> bytes:
        """Зашифровывает один 16-байтный блок."""
        block = self._check_block(block)
        state = list(block)
        state = _add_round_key(state, self.round_keys[0])

        for rnd in range(1, self.rounds):
            state = _sub_bytes(state)
            state = _shift_rows(state)
            state = _mix_columns(state)
            state = _add_round_key(state, self.round_keys[rnd])

        state = _sub_bytes(state)
        state = _shift_rows(state)
        state = _add_round_key(state, self.round_keys[self.rounds])
        return bytes(state)

    def decrypt_block(self, block: bytes) -> bytes:
        """Расшифровывает один 16-байтный блок."""
        block = self._check_block(block)
        state = list(block)
        state = _add_round_key(state, self.round_keys[self.rounds])

        for rnd in range(self.rounds - 1, 0, -1):
            state = _inv_shift_rows(state)
            state = _inv_sub_bytes(state)
            state = _add_round_key(state, self.round_keys[rnd])
            state = _inv_mix_columns(state)

        state = _inv_shift_rows(state)
        state = _inv_sub_bytes(state)
        state = _add_round_key(state, self.round_keys[0])
        return bytes(state)


def aes_encrypt_block(key: bytes, block: bytes) -> bytes:
    """Короткая обёртка: зашифровать один блок AES указанным ключом."""
    return AES(key).encrypt_block(block)


def aes_decrypt_block(key: bytes, block: bytes) -> bytes:
    """Короткая обёртка: расшифровать один блок AES указанным ключом."""
    return AES(key).decrypt_block(block)


# Контрольные примеры из FIPS 197, Appendix C.
_FIPS_VECTORS = [
    (
        "AES-128",
        "000102030405060708090a0b0c0d0e0f",
        "00112233445566778899aabbccddeeff",
        "69c4e0d86a7b0430d8cdb78070b4c55a",
    ),
    (
        "AES-192",
        "000102030405060708090a0b0c0d0e0f1011121314151617",
        "00112233445566778899aabbccddeeff",
        "dda97ca4864cdfe06eaf70a0ec0d7191",
    ),
    (
        "AES-256",
        "000102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f",
        "00112233445566778899aabbccddeeff",
        "8ea2b7ca516745bfeafc49904b496089",
    ),
]


def _demo() -> None:
    # Проверка S-бокса по известным значениям FIPS 197.
    assert SBOX[0x00] == 0x63 and SBOX[0x01] == 0x7C
    assert SBOX[0x53] == 0xED and SBOX[0xFF] == 0x16
    assert all(INV_SBOX[SBOX[x]] == x for x in range(256))

    print("Задание 7: AES (FIPS 197), контрольные примеры:")
    for name, key_hex, pt_hex, expected_hex in _FIPS_VECTORS:
        cipher = AES(bytes.fromhex(key_hex))
        pt = bytes.fromhex(pt_hex)
        ct = cipher.encrypt_block(pt)
        recovered = cipher.decrypt_block(ct)
        assert ct.hex() == expected_hex, (name, ct.hex(), expected_hex)
        assert recovered == pt
        print(f"  {name}: {ct.hex()}  (совпадает с FIPS 197)")

    # Дополнительная проверка обратимости на случайных блоках.
    import random
    rng = random.Random(12345)
    for key_len in (16, 24, 32):
        cipher = AES(bytes(rng.randrange(256) for _ in range(key_len)))
        for _ in range(20):
            block = bytes(rng.randrange(256) for _ in range(16))
            assert cipher.decrypt_block(cipher.encrypt_block(block)) == block
    print("  Проверка обратимости encrypt/decrypt пройдена.")


if __name__ == "__main__":
    _demo()
