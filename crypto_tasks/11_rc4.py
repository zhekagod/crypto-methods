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
