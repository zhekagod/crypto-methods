"""Задание 1. Алгоритмы модульной арифметики.

Реализованы без использования встроенных функций pow(a, b, m) и math.gcd:
* расширенный алгоритм Евклида и НОД;
* быстрое возведение в степень по модулю (square-and-multiply);
* обратный элемент по модулю с проверкой существования;
* решение системы сравнений по китайской теореме об остатках (КТО),
  в том числе для не взаимно простых модулей.
"""

from __future__ import annotations

from typing import Iterable, Sequence


def extended_gcd(a: int, b: int) -> tuple[int, int, int]:
    """Возвращает (g, x, y), где g = НОД(a, b) >= 0 и a*x + b*y = g."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t

    # Для отрицательных аргументов floor-деление может дать old_r < 0.
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def gcd(a: int, b: int) -> int:
    """Наибольший общий делитель двух целых чисел (алгоритм Евклида)."""
    return extended_gcd(a, b)[0]


def mod_pow(a: int, exponent: int, modulus: int) -> int:
    """Вычисляет a**exponent (mod modulus) быстрым возведением в степень.

    Требования: exponent >= 0, modulus > 1. Основание может быть отрицательным.
    """
    if exponent < 0:
        raise ValueError("Показатель степени должен быть неотрицательным")
    if modulus <= 1:
        raise ValueError("Модуль должен быть больше 1")

    result = 1 % modulus
    base = a % modulus
    k = exponent
    while k > 0:
        if k & 1:
            result = (result * base) % modulus
        base = (base * base) % modulus
        k >>= 1
    return result


def mod_inverse(a: int, modulus: int) -> int:
    """Возвращает a^{-1} mod modulus или выбрасывает ValueError.

    Обратный элемент существует тогда и только тогда, когда НОД(a, modulus) = 1.
    """
    if modulus <= 1:
        raise ValueError("Модуль должен быть больше 1")
    g, x, _ = extended_gcd(a % modulus, modulus)
    if g != 1:
        raise ValueError(f"Обратного элемента нет: НОД({a}, {modulus}) = {g}")
    return x % modulus


def has_inverse(a: int, modulus: int) -> bool:
    """Проверяет, существует ли a^{-1} mod modulus."""
    return modulus > 1 and gcd(a % modulus, modulus) == 1


def crt(residues: Sequence[int], moduli: Sequence[int]) -> int:
    """Решает систему сравнений x = a_i (mod m_i).

    Поддерживаются как взаимно простые, так и не взаимно простые модули.
    Возвращает наименьшее неотрицательное решение по модулю НОК(m_i).
    Если система несовместна, выбрасывает ValueError.
    """
    if len(residues) != len(moduli):
        raise ValueError("Количество остатков и модулей должно совпадать")
    if not residues:
        raise ValueError("Система сравнений пуста")

    x = 0          # текущее решение: x = x (mod M)
    M = 1          # текущий модуль (НОК уже обработанных)
    for index, (a, m) in enumerate(zip(residues, moduli), start=1):
        if m <= 1:
            raise ValueError(f"Модуль m_{index} должен быть больше 1")

        a %= m
        g, s, _ = extended_gcd(M, m)
        difference = a - x
        if difference % g != 0:
            raise ValueError(
                f"Система несовместна на шаге {index}: "
                f"{difference} не делится на {g}"
            )

        # M*s + m*t = g  =>  (M/g)*s = 1 (mod m/g)
        reduced_m = m // g
        t = ((difference // g) * s) % reduced_m
        x += M * t
        M *= reduced_m
        x %= M

    return x


def crt_pairwise(residues: Sequence[int], moduli: Sequence[int]) -> int:
    """КТО для попарно взаимно простых модулей (частный случай crt)."""
    if len(residues) != len(moduli):
        raise ValueError("Количество остатков и модулей должно совпадать")
    if not moduli:
        raise ValueError("Система сравнений пуста")
    if any(m <= 1 for m in moduli):
        raise ValueError("Все модули должны быть больше 1")
    for i in range(len(moduli)):
        for j in range(i + 1, len(moduli)):
            if gcd(moduli[i], moduli[j]) != 1:
                raise ValueError("Модули не являются попарно взаимно простыми")

    product = 1
    for m in moduli:
        product *= m
    result = 0
    for a, m in zip(residues, moduli):
        part = product // m
        result += (a % m) * part * mod_inverse(part, m)
    return result % product


def _demo() -> None:
    assert extended_gcd(240, 46) == (2, -9, 47)
    assert gcd(1071, 462) == 21
    assert gcd(-48, 18) == 6
    assert gcd(0, 0) == 0

    assert mod_pow(2, 10, 1000) == 24
    assert mod_pow(3, 0, 7) == 1
    assert mod_pow(-2, 5, 13) == 7
    assert mod_pow(123456789, 12345, 10**9 + 7) == pow(123456789, 12345, 10**9 + 7)

    assert mod_inverse(3, 11) == 4
    assert (3 * mod_inverse(3, 11)) % 11 == 1
    assert has_inverse(5, 12) and not has_inverse(6, 12)
    try:
        mod_inverse(6, 12)
    except ValueError:
        pass
    else:
        raise AssertionError("Для 6 mod 12 обратного элемента быть не должно")

    # Классический пример: x = 2 (mod 3), x = 3 (mod 5), x = 2 (mod 7) -> 23.
    assert crt([2, 3, 2], [3, 5, 7]) == 23
    assert crt_pairwise([2, 3, 2], [3, 5, 7]) == 23
    # Не взаимно простые модули: x = 1 (mod 4), x = 3 (mod 6) -> 9 (mod 12).
    assert crt([1, 3], [4, 6]) == 9
    try:
        crt([1, 2], [4, 6])
    except ValueError:
        pass
    else:
        raise AssertionError("Несовместная система должна давать ошибку")

    print("Задание 1: все проверки пройдены.")
    print("  НОД(1071, 462) =", gcd(1071, 462))
    print("  2^10 mod 1000 =", mod_pow(2, 10, 1000))
    print("  3^{-1} mod 11 =", mod_inverse(3, 11))
    print("  КТО([2,3,2], [3,5,7]) =", crt([2, 3, 2], [3, 5, 7]))


if __name__ == "__main__":
    _demo()
