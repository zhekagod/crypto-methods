"""Задание 10. Режим CBC для блочного шифра AES.

Используется AES из задания 7 (файл 7_aes.py).

Шифрование:
    C_0 = IV,
    C_i = E_K(P_i xor C_{i-1}),  i = 1..n.
Расшифрование:
    P_i = D_K(C_i) xor C_{i-1},  C_0 = IV.

Дополнение по умолчанию — PKCS#7 (для блока 16 байт): добавляется k байт
со значением k, где 1 <= k <= 16, так чтобы длина стала кратной 16.
При use_padding=False сообщение должно иметь длину, кратную 16 байтам
(удобно для контрольных примеров NIST SP 800-38A).
"""

from __future__ import annotations

import importlib.util
import secrets
from pathlib import Path
from typing import Optional


def _load_aes_module():
    """Загружает соседний файл 7_aes.py (имя начинается с цифры)."""
    path = Path(__file__).with_name("7_aes.py")
    spec = importlib.util.spec_from_file_location("crypto_tasks_aes", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Не удалось загрузить модуль AES из {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_AES_MODULE = _load_aes_module()
AES = _AES_MODULE.AES

BLOCK_SIZE = 16


def pkcs7_pad(data: bytes, block_size: int = BLOCK_SIZE) -> bytes:
    """Дополняет данные по PKCS#7 до длины, кратной block_size."""
    if not 1 <= block_size <= 255:
        raise ValueError("block_size должен быть в диапазоне 1..255")
    data = bytes(data)
    pad_len = block_size - (len(data) % block_size)
    if pad_len == 0:
        pad_len = block_size
    return data + bytes([pad_len]) * pad_len


def pkcs7_unpad(data: bytes, block_size: int = BLOCK_SIZE) -> bytes:
    """Снимает дополнение PKCS#7 со строгой проверкой корректности."""
    if not 1 <= block_size <= 255:
        raise ValueError("block_size должен быть в диапазоне 1..255")
    data = bytes(data)
    if len(data) == 0 or len(data) % block_size != 0:
        raise ValueError("Длина данных с дополнением PKCS#7 должна быть "
                         "ненулевой и кратной размеру блока")
    pad_len = data[-1]
    if pad_len < 1 or pad_len > block_size:
        raise ValueError("Некорректная длина дополнения PKCS#7")
    if data[-pad_len:] != bytes([pad_len]) * pad_len:
        raise ValueError("Некорректное дополнение PKCS#7")
    return data[:-pad_len]


def _validate_iv(iv: bytes) -> bytes:
    iv = bytes(iv)
    if len(iv) != BLOCK_SIZE:
        raise ValueError("Вектор инициализации IV должен быть длиной 16 байт")
    return iv


def cbc_encrypt(
    key: bytes,
    plaintext: bytes,
    iv: Optional[bytes] = None,
    use_padding: bool = True,
) -> bytes:
    """Шифрует данные в режиме CBC.

    Если iv=None, генерируется случайный 16-байтный IV (os.urandom/secrets).
    При use_padding=True применяется PKCS#7; иначе длина plaintext должна
    быть кратна 16. IV функция не возвращает — его нужно сохранить или
    передать отдельно.
    """
    cipher = AES(key)
    if iv is None:
        iv = secrets.token_bytes(BLOCK_SIZE)
    iv = _validate_iv(iv)

    data = pkcs7_pad(plaintext) if use_padding else bytes(plaintext)
    if len(data) == 0:
        return b""
    if len(data) % BLOCK_SIZE != 0:
        raise ValueError("При use_padding=False длина plaintext должна быть "
                         "кратна 16 байтам")

    out = bytearray()
    previous = iv
    for offset in range(0, len(data), BLOCK_SIZE):
        block = data[offset:offset + BLOCK_SIZE]
        xored = bytes(a ^ b for a, b in zip(block, previous))
        encrypted = cipher.encrypt_block(xored)
        out.extend(encrypted)
        previous = encrypted
    return bytes(out)


def cbc_decrypt(
    key: bytes,
    ciphertext: bytes,
    iv: bytes,
    use_padding: bool = True,
) -> bytes:
    """Расшифровывает данные в режиме CBC.

    IV обязателен. Длина ciphertext должна быть ненулевой и кратной 16.
    При use_padding=True проверяет и снимает PKCS#7, а при некорректном
    дополнении выбрасывает ValueError.
    """
    cipher = AES(key)
    iv = _validate_iv(iv)
    ciphertext = bytes(ciphertext)
    if len(ciphertext) == 0 or len(ciphertext) % BLOCK_SIZE != 0:
        raise ValueError("Длина ciphertext должна быть ненулевой и кратной 16 байтам")

    out = bytearray()
    previous = iv
    for offset in range(0, len(ciphertext), BLOCK_SIZE):
        block = ciphertext[offset:offset + BLOCK_SIZE]
        decrypted = cipher.decrypt_block(block)
        out.extend(a ^ b for a, b in zip(decrypted, previous))
        previous = block

    result = bytes(out)
    return pkcs7_unpad(result) if use_padding else result


# Контрольный пример NIST SP 800-38A, F.2.1 (AES-128-CBC, без дополнения).
_NIST_KEY = bytes.fromhex("2b7e151628aed2a6abf7158809cf4f3c")
_NIST_IV = bytes.fromhex("000102030405060708090a0b0c0d0e0f")
_NIST_PT = bytes.fromhex(
    "6bc1bee22e409f96e93d7e117393172a"
    "ae2d8a571e03ac9c9eb76fac45af8e51"
    "30c81c46a35ce411e5fbc1191a0a52ef"
    "f69f2445df4f9b17ad2b417be66c3710"
)
_NIST_CT = bytes.fromhex(
    "7649abac8119b246cee98e9b12e9197d"
    "5086cb9b507219ee95db113a917678b2"
    "73bed6b8e3c1743b7116e69e22229516"
    "3ff1caa1681fac09120eca307586e1a7"
)


def _demo() -> None:
    # 1. Контрольный пример NIST без дополнения.
    ct = cbc_encrypt(_NIST_KEY, _NIST_PT, _NIST_IV, use_padding=False)
    assert ct == _NIST_CT, (ct.hex(), _NIST_CT.hex())
    pt = cbc_decrypt(_NIST_KEY, ct, _NIST_IV, use_padding=False)
    assert pt == _NIST_PT

    # 2. Проверка дополнения PKCS#7 и обратимости для разных длин.
    key = bytes.fromhex("000102030405060708090a0b0c0d0e0f")
    iv = bytes.fromhex("101112131415161718191a1b1c1d1e1f")
    for length in [0, 1, 15, 16, 17, 31, 32, 33, 100]:
        message = bytes((i * 37 + 11) & 0xFF for i in range(length))
        encrypted = cbc_encrypt(key, message, iv)
        assert len(encrypted) == ((length // 16) + 1) * 16
        assert cbc_decrypt(key, encrypted, iv) == message

    # 3. Некорректное дополнение и неверные параметры должны отклоняться.
    bad = bytearray(encrypted)
    bad[-1] ^= 0x01
    try:
        cbc_decrypt(key, bytes(bad), iv)
    except ValueError:
        pass
    else:
        raise AssertionError("Повреждённое дополнение должно отклоняться")

    for bad_args in [
        lambda: cbc_encrypt(key, b"abc", iv, use_padding=False),
        lambda: cbc_decrypt(key, b"abc", iv, use_padding=False),
        lambda: cbc_encrypt(key, b"abc", b"short"),
    ]:
        try:
            bad_args()
        except ValueError:
            pass
        else:
            raise AssertionError("Ожидалась ошибка ValueError")

    print("Задание 10: CBC для AES, проверки пройдены.")
    print("  NIST SP 800-38A F.2.1:", ct.hex()[:32] + "...")
    print("  PKCS#7 и обратимость: OK")


if __name__ == "__main__":
    _demo()
