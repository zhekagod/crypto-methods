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
from pathlib import Path
from typing import Sequence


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

# Таблица подстановки Pi (RFC 6986, п. 6.2), 256 значений.
PI: tuple[int, ...] = (
    252, 238, 221,  17, 207, 110,  49,  22, 251, 196, 250, 218,  35, 197,   4,  77,
    233, 119, 240, 219, 147,  46, 153, 186,  23,  54, 241, 187,  20, 205,  95, 193,
    249,  24, 101,  90, 226,  92, 239,  33, 129,  28,  60,  66, 139,   1, 142,  79,
      5, 132,   2, 174, 227, 106, 143, 160,   6,  11, 237, 152, 127, 212, 211,  31,
    235,  52,  44,  81, 234, 200,  72, 171, 242,  42, 104, 162, 253,  58, 206, 204,
    181, 112,  14,  86,   8,  12, 118,  18, 191, 114,  19,  71, 156, 183,  93, 135,
     21, 161, 150,  41,  16, 123, 154, 199, 243, 145, 120, 111, 157, 158, 178, 177,
     50, 117,  25,  61, 255,  53, 138, 126, 109,  84, 198, 128, 195, 189,  13,  87,
    223, 245,  36, 169,  62, 168,  67, 201, 215, 121, 214, 246, 124,  34, 185,   3,
    224,  15, 236, 222, 122, 148, 176, 188, 220, 232,  40,  80,  78,  51,  10,  74,
    167, 151,  96, 115,  30,   0,  98,  68,  26, 184,  56, 130, 100, 159,  38,  65,
    173,  69,  70, 146,  39,  94,  85,  47, 140, 163, 165, 125, 105, 213, 149,  59,
      7,  88, 179,  64, 134, 172,  29, 247,  48,  55, 107, 228, 136, 217, 231, 137,
    225,  27, 131,  73,  76,  63, 248, 254, 141,  83, 170, 144, 202, 216, 133,  97,
     32, 113, 103, 164,  45,  43,   9,  91, 203, 155,  37, 208, 190, 229, 108,  82,
     89, 166, 116, 210, 230, 244, 180, 192, 209, 102, 175, 194,  57,  75,  99, 182,
)

# Матрица A линейного преобразования l (RFC 6986, п. 6.4), 64 строки.
A: tuple[int, ...] = (
    0x8e20faa72ba0b470, 0x47107ddd9b505a38, 0xad08b0e0c3282d1c, 0xd8045870ef14980e,
    0x6c022c38f90a4c07, 0x3601161cf205268d, 0x1b8e0b0e798c13c8, 0x83478b07b2468764,
    0xa011d380818e8f40, 0x5086e740ce47c920, 0x2843fd2067adea10, 0x14aff010bdd87508,
    0x0ad97808d06cb404, 0x05e23c0468365a02, 0x8c711e02341b2d01, 0x46b60f011a83988e,
    0x90dab52a387ae76f, 0x486dd4151c3dfdb9, 0x24b86a840e90f0d2, 0x125c354207487869,
    0x092e94218d243cba, 0x8a174a9ec8121e5d, 0x4585254f64090fa0, 0xaccc9ca9328a8950,
    0x9d4df05d5f661451, 0xc0a878a0a1330aa6, 0x60543c50de970553, 0x302a1e286fc58ca7,
    0x18150f14b9ec46dd, 0x0c84890ad27623e0, 0x0642ca05693b9f70, 0x0321658cba93c138,
    0x86275df09ce8aaa8, 0x439da0784e745554, 0xafc0503c273aa42a, 0xd960281e9d1d5215,
    0xe230140fc0802984, 0x71180a8960409a42, 0xb60c05ca30204d21, 0x5b068c651810a89e,
    0x456c34887a3805b9, 0xac361a443d1c8cd2, 0x561b0d22900e4669, 0x2b838811480723ba,
    0x9bcf4486248d9f5d, 0xc3e9224312c8c1a0, 0xeffa11af0964ee50, 0xf97d86d98a327728,
    0xe4fa2054a80b329c, 0x727d102a548b194e, 0x39b008152acb8227, 0x9258048415eb419d,
    0x492c024284fbaec0, 0xaa16012142f35760, 0x550b8e9e21f7a530, 0xa48b474f9ef5dc18,
    0x70a6a56e2440598e, 0x3853dc371220a247, 0x1ca76e95091051ad, 0x0edd37c48a08a6d8,
    0x07e095624504536c, 0x8d70c431ac02a736, 0xc83862965601dd1b, 0x641c314b2b8ee083,
)

# Итерационные константы C[1], ..., C[12] (RFC 6986, п. 6.5).
C: tuple[bytes, ...] = tuple(
    bytes.fromhex(value) for value in (
        "b1085bda1ecadae9ebcb2f81c0657c1f2f6a76432e45d016714eb88d7585c4fc"
        "4b7ce09192676901a2422a08a460d31505767436cc744d23dd806559f2a64507",
        "6fa3b58aa99d2f1a4fe39d460f70b5d7f3feea720a232b9861d55e0f16b50131"
        "9ab5176b12d699585cb561c2db0aa7ca55dda21bd7cbcd56e679047021b19bb7",
        "f574dcac2bce2fc70a39fc286a3d843506f15e5f529c1f8bf2ea7514b1297b7b"
        "d3e20fe490359eb1c1c93a376062db09c2b6f443867adb31991e96f50aba0ab2",
        "ef1fdfb3e81566d2f948e1a05d71e4dd488e857e335c3c7d9d721cad685e353f"
        "a9d72c82ed03d675d8b71333935203be3453eaa193e837f1220cbebc84e3d12e",
        "4bea6bacad4747999a3f410c6ca923637f151c1f1686104a359e35d7800fffbd"
        "bfcd1747253af5a3dfff00b723271a167a56a27ea9ea63f5601758fd7c6cfe57",
        "ae4faeae1d3ad3d96fa4c33b7a3039c02d66c4f95142a46c187f9ab49af08ec6"
        "cffaa6b71c9ab7b40af21f66c2bec6b6bf71c57236904f35fa68407a46647d6e",
        "f4c70e16eeaac5ec51ac86febf240954399ec6c7e6bf87c9d3473e33197a93c9"
        "0992abc52d822c3706476983284a05043517454ca23c4af38886564d3a14d493",
        "9b1f5b424d93c9a703e7aa020c6e41414eb7f8719c36de1e89b4443b4ddbc49a"
        "f4892bcb929b069069d18d2bd1a5c42f36acc2355951a8d9a47f0dd4bf02e71e",
        "378f5a541631229b944c9ad8ec165fde3a7d3a1b258942243cd955b7e00d0984"
        "800a440bdbb2ceb17b2b8a9aa6079c540e38dc92cb1f2a607261445183235adb",
        "abbedea680056f52382ae548b2e4f3f38941e71cff8a78db1fffe18a1b336103"
        "9fe76702af69334b7a1e6c303b7652f43698fad1153bb6c374b4c7fb98459ced",
        "7bcd9ed0efc889fb3002c6cd635afe94d8fa6bbbebab07612001802114846679"
        "8a1d71efea48b9caefbacd1d7d476e98dea2594ac06fd85d6bcaa4cd81f32d1b",
        "378ee767f11631bad21380b00449b17acda43c32bcdf1d77f82012d430219f9b"
        "5d80ef9d1891cc86e71da4aa88e12852faf417d5d9b21b9948bc924af11bd720",
    )
)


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


# Контрольные векторы RFC 6986.
_RFC_M1 = bytes.fromhex(
    "32313039383736353433323130393837"
    "36353433323130393837363534333231"
    "30393837363534333231303938373635"
    "343332313039383736353433323130"
)
_RFC_M2 = bytes.fromhex(
    "fbe2e5f0eee3c820fbeafaebef20fffb"
    "f0e1e0f0f520e0ed20e8ece0ebe5f0f2"
    "f120fff0eeec20f120faf2fee5e2202c"
    "e8f6f3ede220e8e6eee1e8f0f2d1202c"
    "e8f0f2e5e220e5d1"
)


def _demo() -> None:
    # --- Часть 1: AES Davies–Meyer ---
    h_empty = aes_davies_meyer_hash(b"")
    assert len(h_empty) == 16
    # Детерминированность и лавинный эффект.
    assert aes_davies_meyer_hash(b"abc") == aes_davies_meyer_hash(b"abc")
    assert aes_davies_meyer_hash(b"abc") != aes_davies_meyer_hash(b"abd")
    # Проверка дополнения: длина всегда кратна 16.
    for msg_len in [0, 1, 7, 8, 9, 15, 16, 17, 31, 32, 33, 100]:
        msg = bytes((i * 11 + 3) & 0xFF for i in range(msg_len))
        padded = md_strengthen(msg)
        assert len(padded) % 16 == 0
        assert padded.endswith((msg_len * 8).to_bytes(8, "big"))

    print("Задание 8, часть 1: AES-128 Davies–Meyer (128 бит).")
    print("  IV =", AES_DM_IV.hex())
    print("  H('') =", h_empty.hex())
    print("  H('abc') =", aes_davies_meyer_hash(b"abc").hex())

    # --- Часть 2: «Стрибог» ---
    # Проверка промежуточного шага примера 1:
    # K = LPS(IV) = LPS(0x01 * 64) = 23c5ee40b07b5f15... (RFC 6986).
    k256 = [streebog_lps(b"\x01" * 64)]
    assert k256[0].hex() == ("23c5ee40b07b5f15" * 8), k256[0].hex()

    # Внутреннее ядро в ориентации RFC 6986 (M1, M2 — как напечатано в RFC).
    assert _streebog_display(_RFC_M1, 512).hex() == (
        "486f64c1917879417fef082b3381a4e2"
        "11c324f074654c38823a7b76f830ad00"
        "fa1fbae42b1285c0352f227524bc9ab1"
        "6254288dd6863dccd5b9f54a1ad0541b"
    )
    assert _streebog_display(_RFC_M1, 256).hex() == (
        "00557be5e584fd52a449b16b0251d05d"
        "27f94ab76cbaa6da890b59d8ef1e159d"
    )
    assert _streebog_display(_RFC_M2, 512).hex() == (
        "28fbc9bada033b1460642bdcddb90c3f"
        "b3e56c497ccd0f62b8a2ad4935e85f03"
        "7613966de4ee00531ae60f3b5a47f8da"
        "e06915d5f2f194996fcabf2622e6881e"
    )
    assert _streebog_display(_RFC_M2, 256).hex() == (
        "508f7e553c06501d749a66fc28c6cac0"
        "b005746d97537fa85d9e40904efed29d"
    )

    # Публичный интерфейс: обычные байты сообщения (ASCII-строка из примера 1
    # и обращённые байты сообщения M2 из примера 2).
    ascii_msg = b"012345678901234567890123456789012345678901234567890123456789012"
    assert streebog256(ascii_msg).hex() == (
        "00557be5e584fd52a449b16b0251d05d"
        "27f94ab76cbaa6da890b59d8ef1e159d"
    )
    assert streebog512(ascii_msg).hex() == (
        "486f64c1917879417fef082b3381a4e2"
        "11c324f074654c38823a7b76f830ad00"
        "fa1fbae42b1285c0352f227524bc9ab1"
        "6254288dd6863dccd5b9f54a1ad0541b"
    )
    m2_actual = _RFC_M2[::-1]
    assert streebog256(m2_actual).hex() == (
        "508f7e553c06501d749a66fc28c6cac0"
        "b005746d97537fa85d9e40904efed29d"
    )
    assert streebog512(m2_actual).hex() == (
        "28fbc9bada033b1460642bdcddb90c3f"
        "b3e56c497ccd0f62b8a2ad4935e85f03"
        "7613966de4ee00531ae60f3b5a47f8da"
        "e06915d5f2f194996fcabf2622e6881e"
    )

    print("  Стрибог-256(ASCII 0123...012) =", streebog256(ascii_msg).hex())
    print("  Стрибог-512(ASCII 0123...012) =", streebog512(ascii_msg).hex())
    print("  Стрибог-256(M2) =", streebog256(m2_actual).hex())
    print("  Стрибог-512(M2) =", streebog512(m2_actual).hex())
    print("  Задание 8, часть 2: контрольные примеры RFC 6986 пройдены.")


if __name__ == "__main__":
    _demo()
