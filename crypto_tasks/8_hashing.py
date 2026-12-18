"""Задание 8. Криптографическое хеширование.

Часть 1. Хеш-функция на 128 бит на основе AES-128 (схема Дэвиса — Мейера,
Davies–Meyer):
    H_0 = IV = 6a09e667f3bcc908bb67ae8584caa73b  (128 бит),
    H_i = AES_{M_i}(H_{i-1}) XOR H_{i-1},  i = 1..n,
где M_i — очередной 16-байтный блок сообщения (он же ключ AES-128),
а H_{i-1} — 16-байтный блок, который шифруется как открытый текст.
Результат — H_n (16 байт = 128 бит).

Сообщение дополняется по схеме MD-strengthening:
    message || 0x80 || 0x00...0x00 || <длина message в битах, 64 бита BE>
так, чтобы итоговая длина стала кратной 16 байтам. Длина до дополнения
должна помещаться в 64 бита (на практике всегда).

Часть 2. «Стрибог» по ГОСТ Р 34.11-2012 (RFC 6986).

Есть «Стрибог-256» и «Стрибог-512»: подстановка Pi, перестановка Tau,
линейное преобразование L с матрицей A, итерационные константы C[1..12],
раундовая функция g_N и хеширование с финальным преобразованием.
Таблица Pi, матрица A и константы C вынесены в
data/8_hashing/streebog_constants.json. Результат сверяется с контрольными
примерами RFC 6986 (примеры 1 и 2).
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path


# ===========================================================================
# Часть 1. AES-128 Davies–Meyer, 128 бит
# ===========================================================================

def _load_aes_module():
    """Загружает соседний файл 7_aes.py (имя начинается с цифры)."""
    path = Path(__file__).with_name("7_aes.py")
    spec = importlib.util.spec_from_file_location("crypto_tasks_aes_for_hash", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Не удалось загрузить модуль AES из {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_AES_MODULE = _load_aes_module()
AES = _AES_MODULE.AES

AES_DM_IV = bytes.fromhex("6a09e667f3bcc908bb67ae8584caa73b")
AES_DM_BLOCK_SIZE = 16


def md_strengthen(message: bytes, block_size: int = 16) -> bytes:
    """Дополняет сообщение по MD-strengthening: 0x80, нули и 64-битная длина в битах (BE)."""
    if block_size < 8 or block_size % 16 != 0:
        raise ValueError("block_size должен быть кратен 16 и не меньше 8")
    message = bytes(message)
    bit_length = len(message) * 8
    if bit_length >= 1 << 64:
        raise ValueError("Длина сообщения не помещается в 64 бита")
    zero_count = (block_size - (len(message) + 1 + 8) % block_size) % block_size
    return (
        message
        + b"\x80"
        + b"\x00" * zero_count
        + bit_length.to_bytes(8, "big")
    )


def aes_davies_meyer_hash(message: bytes) -> bytes:
    """Хеш AES-128 Davies–Meyer длиной 128 бит (16 байт).

    H_i = AES_{M_i}(H_{i-1}) XOR H_{i-1}: ключ блока — M_i (16 байт),
    открытый текст — предыдущее состояние H_{i-1} (16 байт).
    """
    padded = md_strengthen(message, AES_DM_BLOCK_SIZE)
    h = AES_DM_IV
    for offset in range(0, len(padded), AES_DM_BLOCK_SIZE):
        block = padded[offset:offset + AES_DM_BLOCK_SIZE]
        cipher = AES(block)  # блок сообщения используется как ключ AES-128
        encrypted = cipher.encrypt_block(h)
        h = bytes(a ^ b for a, b in zip(encrypted, h))
    return h


def aes_dm_hash_hex(message: bytes) -> str:
    """Тот же хеш в виде шестнадцатеричной строки."""
    return aes_davies_meyer_hash(message).hex()


# ===========================================================================
# Часть 2. «Стрибог» — ГОСТ Р 34.11-2012 (RFC 6986)
# ===========================================================================

# Константы «Стрибога» (Pi, A, C) лежат отдельно: data/8_hashing/streebog_constants.json.
_STREEBOG_DATA_PATH = (
    Path(__file__).resolve().parents[1] / "data" / "8_hashing" / "streebog_constants.json"
)


def _load_streebog_constants() -> tuple[tuple[int, ...], tuple[int, ...], tuple[bytes, ...]]:
    """Читает таблицу Pi, матрицу A и константы C из data/8_hashing/streebog_constants.json."""
    raw = json.loads(_STREEBOG_DATA_PATH.read_text(encoding="utf-8"))
    pi = tuple(raw["pi"])
    a = tuple(int(value, 16) for value in raw["a"])
    c = tuple(bytes.fromhex(value) for value in raw["c"])
    if len(pi) != 256 or len(a) != 64 or len(c) != 12:
        raise ValueError("Повреждены константы «Стрибога» в data/8_hashing/streebog_constants.json")
    return pi, a, c


PI, A, C = _load_streebog_constants()


def _xor_bytes(a: bytes, b: bytes) -> bytes:
    return bytes(x ^ y for x, y in zip(a, b))


def _build_l_byte_tables() -> tuple[tuple[int, ...], ...]:
    """Таблицы для быстрого вычисления l(b): вклад каждого байта 64-битного слова.

    Байт p (0 — старший) соответствует строкам матрицы A с номерами 8*p .. 8*p+7.
    Бит 7 байта (старший) выбирает строку 8*p, бит 0 — строку 8*p+7.
    """
    tables: list[tuple[int, ...]] = []
    for p in range(8):
        rows = A[8 * p:8 * p + 8]
        table = [0] * 256
        for value in range(256):
            result = 0
            for k in range(8):
                if value & (1 << (7 - k)):
                    result ^= rows[k]
            table[value] = result
        tables.append(tuple(table))
    return tuple(tables)


_L_BYTE_TABLES = _build_l_byte_tables()


def streebog_s(data: bytes) -> bytes:
    """Преобразование S: побайтовая подстановка Pi."""
    return bytes(PI[b] for b in data)


def streebog_p(data: bytes) -> bytes:
    """Преобразование P: перестановка байтов Tau (транспонирование 8x8)."""
    return bytes(data[8 * (i % 8) + i // 8] for i in range(64))


def streebog_l(data: bytes) -> bytes:
    """Преобразование L: линейное преобразование l каждого из 8 слов по 64 бита."""
    out = bytearray()
    for offset in range(0, 64, 8):
        value = 0
        chunk = data[offset:offset + 8]
        for pos in range(8):
            value ^= _L_BYTE_TABLES[pos][chunk[pos]]
        out.extend(value.to_bytes(8, "big"))
    return bytes(out)


def streebog_lps(data: bytes) -> bytes:
    """Композиция LPS = L(P(S(data)))."""
    return streebog_l(streebog_p(streebog_s(data)))


def _g(h: bytes, m: bytes, n: bytes) -> bytes:
    """Раундовая функция g_N(h, m) = E(LPS(h xor N), m) xor h xor m."""
    k = streebog_lps(_xor_bytes(h, n))
    state = m
    for i in range(12):
        state = streebog_lps(_xor_bytes(state, k))
        k = streebog_lps(_xor_bytes(k, C[i]))
    state = _xor_bytes(state, k)
    return _xor_bytes(_xor_bytes(state, h), m)


def _streebog_display(message_display: bytes, size: int) -> bytes:
    """Ядро «Стрибога» в ориентации векторов RFC 6986 (старший байт слева).

    message_display — сообщение в том порядке байтов, как в контрольных
    примерах RFC 6986. Возвращается хеш-вектор в той же ориентации.
    """
    if size not in (256, 512):
        raise ValueError("Поддерживаются только размеры хеша 256 и 512 бит")

    message_display = bytes(message_display)
    h = b"\x00" * 64 if size == 512 else b"\x01" * 64
    n_value = 0
    sigma_value = 0
    mod = 1 << 512

    # Шаг 2: обрабатываем полные 512-битные блоки, начиная с конца вектора
    # (в обозначениях RFC: M = M' || m, где |m| = 512).
    remaining = message_display
    while len(remaining) >= 64:
        m = remaining[-64:]
        h = _g(h, m, n_value.to_bytes(64, "big"))
        n_value = (n_value + 512) % mod
        sigma_value = (sigma_value + int.from_bytes(m, "big")) % mod
        remaining = remaining[:-64]

    # Шаг 3: дополнение m = 0^(511-|M|) || 1 || M.
    m = b"\x00" * (63 - len(remaining)) + b"\x01" + remaining
    h = _g(h, m, n_value.to_bytes(64, "big"))
    n_value = (n_value + 8 * len(remaining)) % mod
    sigma_value = (sigma_value + int.from_bytes(m, "big")) % mod
    zero = b"\x00" * 64
    h = _g(h, n_value.to_bytes(64, "big"), zero)
    h = _g(h, sigma_value.to_bytes(64, "big"), zero)

    return h[:32] if size == 256 else h


def streebog_hash(message: bytes, size: int = 256) -> bytes:
    """Хеш «Стрибог» (ГОСТ Р 34.11-2012), size = 256 или 512 бит.

    message — обычная последовательность байтов (первый байт сообщения —
    первый в памяти). Внутри байты подаются в порядке RFC 6986 (младший
    байт первым, как принято в ГОСТ), а результат возвращается в ориентации
    хеш-вектора RFC/теории: старший байт первым.

    Поэтому для ASCII-строки b"0123456789...012" (63 байта) получается
    ровно контрольный хеш 00557be5... / 486f64c1... из примера 1
    ГОСТ Р 34.11-2012. Возвращаются 32 байта (256 бит) или 64 байта
    (512 бит); при чтении как целого alpha = int.from_bytes(hash, "big")
    соответствует двоичному вектору H = (alpha[l-1], ..., alpha[0]).
    """
    if size not in (256, 512):
        raise ValueError("Поддерживаются только размеры хеша 256 и 512 бит")
    message = bytes(message)
    # В ГОСТ сообщение обрабатывается начиная с младших байтов; в RFC
    # контрольные векторы записаны в обратном порядке следования байтов.
    return _streebog_display(message[::-1], size)


def streebog256(message: bytes) -> bytes:
    """Хеш «Стрибог-256» (32 байта)."""
    return streebog_hash(message, 256)


def streebog512(message: bytes) -> bytes:
    """Хеш «Стрибог-512» (64 байта)."""
    return streebog_hash(message, 512)



