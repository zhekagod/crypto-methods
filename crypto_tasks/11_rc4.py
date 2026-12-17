"""Задание 11. Генератор RC4, случайный байт из [0, n-1] и перестановки.

Что внутри:
* классический шифр и генератор RC4 (KSA + PRGA);
* равномерное случайное число из диапазона [0, n-1], 1 <= n <= 256,
  методом отклонения выборки (rejection sampling);
* случайная перестановка множества {0, 1, ..., n-1} перемешиванием
  Фишера — Йетса на основе RC4;
* функции rc4_crypt и rc4_keystream (RC4 симметричен: шифрование и
  расшифрование — это XOR с гаммой).

Метод отклонения: если нужно число из [0, n-1], берётся очередной байт
гаммы b в [0, 255]. Порог threshold = 256 - (256 mod n) = (256 // n) * n.
Значения b < threshold принимаются и дают b mod n; остальные отбрасываются.
Так все n значений получаются равновероятно (без смещения).
"""

from __future__ import annotations

import secrets
from typing import Optional


class RC4:
    """Генератор RC4; состояние можно сбросить методом reset()."""

    def __init__(self, key: bytes) -> None:
        key = bytes(key)
        if not key:
            raise ValueError("Ключ RC4 не должен быть пустым")
        if len(key) > 256:
            raise ValueError("Длина ключа RC4 не должна превышать 256 байт")
        self.key = key
        self._initial_s = self._ksa(key)
        self.reset()

    @staticmethod
    def _ksa(key: bytes) -> list[int]:
        """Key Scheduling Algorithm: начальная перестановка S по ключу."""
        s = list(range(256))
        j = 0
        key_len = len(key)
        for i in range(256):
            j = (j + s[i] + key[i % key_len]) & 0xFF
            s[i], s[j] = s[j], s[i]
        return s

    def reset(self) -> None:
        """Возвращает генератор к начальному состоянию после KSA."""
        self._s = self._initial_s[:]
        self._i = 0
        self._j = 0

    def next_byte(self) -> int:
        """Очередной байт псевдослучайной гаммы (PRGA)."""
        self._i = (self._i + 1) & 0xFF
        self._j = (self._j + self._s[self._i]) & 0xFF
        self._s[self._i], self._s[self._j] = self._s[self._j], self._s[self._i]
        return self._s[(self._s[self._i] + self._s[self._j]) & 0xFF]

    def keystream(self, length: int) -> bytes:
        """Возвращает length байт гаммы."""
        if length < 0:
            raise ValueError("Длина гаммы не может быть отрицательной")
        return bytes(self.next_byte() for _ in range(length))

    def crypt(self, data: bytes) -> bytes:
        """Шифрует/расшифровывает данные: XOR с гаммой (продолжает поток)."""
        return bytes(b ^ self.next_byte() for b in bytes(data))

    def random_below(self, n: int) -> int:
        """Равномерное случайное целое из [0, n-1], 1 <= n <= 256.

        Использует отклонение выборки, чтобы устранить смещение 256 mod n.
        """
        if not isinstance(n, int):
            raise TypeError("n должно быть целым числом")
        if not 1 <= n <= 256:
            raise ValueError("n должно удовлетворять условию 1 <= n <= 256")
        if n == 1:
            return 0
        if n == 256:
            return self.next_byte()
        threshold = (256 // n) * n
        while True:
            b = self.next_byte()
            if b < threshold:
                return b % n

    def random_permutation(self, n: int) -> list[int]:
        """Случайная перестановка {0, 1, ..., n-1}, 1 <= n <= 256.

        Алгоритм Фишера — Йетса: для i = n-1, ..., 1 выбираем j из [0, i]
        с помощью random_below(i + 1) и меняем элементы i и j.
        """
        if not isinstance(n, int):
            raise TypeError("n должно быть целым числом")
        if not 1 <= n <= 256:
            raise ValueError("n должно удовлетворять условию 1 <= n <= 256")
        permutation = list(range(n))
        for i in range(n - 1, 0, -1):
            j = self.random_below(i + 1)
            permutation[i], permutation[j] = permutation[j], permutation[i]
        return permutation


def rc4_crypt(key: bytes, data: bytes) -> bytes:
    """Шифрует/расшифровывает data шифром RC4 с ключом key (с начала потока)."""
    return RC4(key).crypt(data)


def rc4_keystream(key: bytes, length: int) -> bytes:
    """Первые length байт гаммы RC4 для ключа key."""
    return RC4(key).keystream(length)


def random_below(rc4: RC4, n: int) -> int:
    """Функциональная обёртка над RC4.random_below."""
    return rc4.random_below(n)


def random_permutation(rc4: RC4, n: int) -> list[int]:
    """Функциональная обёртка над RC4.random_permutation."""
    return rc4.random_permutation(n)


def _demo() -> None:
    # Известные контрольные векторы RC4.
    # Основной общеизвестный вектор для ключа "Key":
    assert rc4_keystream(b"Key", 10) == bytes.fromhex("EB9F7781B734CA72A719")
    assert rc4_keystream(b"Wiki", 6) == bytes.fromhex("6044DB6D41B7")
    assert rc4_keystream(b"Secret", 6) == bytes.fromhex("04D46B053CA8")

    # Шифрование/расшифрование RC4.
    message = b"RC4 symmetric stream cipher"
    ciphertext = rc4_crypt(b"Key", message)
    assert ciphertext != message
    assert rc4_crypt(b"Key", ciphertext) == message

    # Генератор байта из [0, n-1]: проверяем диапазон и статистику.
    rng = RC4(b"range-seed")
    for n in [1, 2, 3, 5, 7, 16, 100, 255, 256]:
        values = [rng.random_below(n) for _ in range(2000)]
        assert all(0 <= v < n for v in values)
        if n <= 7:
            # Равномерность с грубым допуском (2000 испытаний).
            expected = 2000 / n
            for v in range(n):
                count = values.count(v)
                assert abs(count - expected) < 5 * (expected ** 0.5) + 20

    # Случайная перестановка: проверяем, что это перестановка.
    for n in [1, 2, 5, 16, 32, 100, 256]:
        perm = RC4(b"perm-seed-" + str(n).encode()).random_permutation(n)
        assert sorted(perm) == list(range(n))
        assert all(0 <= x < n for x in perm)

    # Детерминированность при одинаковом ключе.
    p1 = RC4(b"Key").random_permutation(10)
    p2 = RC4(b"Key").random_permutation(10)
    assert p1 == p2

    for bad_n in [0, 257, -1]:
        try:
            rng.random_below(bad_n)
        except ValueError:
            pass
        else:
            raise AssertionError("Недопустимое n должно давать ValueError")

    demo_rng = RC4(b"Key")
    demo_values = [demo_rng.random_below(10) for _ in range(5)]
    print("Задание 11: RC4 и генераторы, проверки пройдены.")
    print("  RC4(Key) первые 10 байт:", rc4_keystream(b"Key", 10).hex().upper())
    print("  Перестановка 10 элементов (ключ Key):", p1)
    print("  Случайные числа [0, 9] (ключ Key):", demo_values)


if __name__ == "__main__":
    _demo()
