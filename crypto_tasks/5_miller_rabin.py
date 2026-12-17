"""Задание 5. Вероятностный тест простоты Миллера — Рабина.

Результат проверки:
* «составное» — число точно составное (найден свидетель простоты);
* «вероятно простое» — число прошло все раунды.

Выбор оснований.
По умолчанию основания выбираются независимо и равномерно случайно из
диапазона [2, n - 2] с помощью модуля secrets (криптостойкий генератор).
Для нечётного составного n, не являющегося степенью простого, вероятность
того, что случайное основание окажется «лжесвидетелем», не превосходит 1/4.
Поэтому после t независимых раундов вероятность ошибки (назвать составное
число вероятно простым) не превосходит 4^{-t}. При t = 40 это меньше 2^{-80}.

При необходимости можно передать собственный список оснований bases
(например, для детерминированной проверки в тестах). В этом случае раунды
не являются вероятностными, и оценка 4^{-t} относится именно к случайным
равномерным основаниям.

Малые простые и чётные числа обрабатываются до запуска теста.
"""

from __future__ import annotations

import secrets
from typing import Iterable, Optional, Sequence


# Небольшие простые числа для быстрой предварительной проверки.
_SMALL_PRIMES: tuple[int, ...] = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
    53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
)


def _decompose(n_minus_one: int) -> tuple[int, int]:
    """Представляет n - 1 = d * 2^s, где d нечётно, s >= 1."""
    d = n_minus_one
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    return d, s


def _is_strong_witness(a: int, n: int, d: int, s: int) -> bool:
    """Возвращает True, если a — свидетель того, что n составное.

    Иными словами, False означает, что n проходит раунд Миллера — Рабина
    по основанию a.
    """
    a %= n
    if a in (0, 1):
        return False
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return False
    for _ in range(s - 1):
        x = (x * x) % n
        if x == n - 1:
            return False
    return True


def miller_rabin(
    n: int,
    rounds: int = 40,
    bases: Optional[Iterable[int]] = None,
    rng: Optional[object] = None,
) -> str:
    """Возвращает «составное» или «вероятно простое» для n >= 2.

    Параметры:
    * rounds — число случайных раундов (по умолчанию 40, ошибка <= 4^-40);
    * bases — явный список оснований; если задан, случайные основания не
      используются, а число раундов равно числу оснований;
    * rng — необязательный объект с методом randbelow(k) (например,
      secrets или random.Random); используется только без bases.

    Для n < 2 выбрасывается ValueError.
    """
    if n < 2:
        raise ValueError("Тест Миллера — Рабина определён для n >= 2")
    if not isinstance(n, int):
        raise TypeError("n должно быть целым числом")

    # Чётные числа и малые простые обрабатываются отдельно.
    if n == 2:
        return "вероятно простое"
    if n % 2 == 0:
        return "составное"
    if n in _SMALL_PRIMES:
        return "вероятно простое"
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return "составное"

    d, s = _decompose(n - 1)

    if bases is not None:
        base_list = list(bases)
        if not base_list:
            raise ValueError("Список оснований не должен быть пустым")
        for a in base_list:
            if not 1 <= a <= n - 1:
                raise ValueError(f"Основание {a} вне диапазона [1, {n - 1}]")
            if _is_strong_witness(a, n, d, s):
                return "составное"
        return "вероятно простое"

    if rounds < 1:
        raise ValueError("Количество раундов должно быть не меньше 1")
    source = secrets if rng is None else rng
    # Диапазон [2, n - 2] содержит n - 3 чисел; randbelow(n - 3) + 2.
    span = n - 3
    for _ in range(rounds):
        a = source.randbelow(span) + 2
        if _is_strong_witness(a, n, d, s):
            return "составное"
    return "вероятно простое"


def is_probable_prime(
    n: int,
    rounds: int = 40,
    bases: Optional[Iterable[int]] = None,
    rng: Optional[object] = None,
) -> bool:
    """Логическая обёртка над miller_rabin: True для «вероятно простое»."""
    return miller_rabin(n, rounds=rounds, bases=bases, rng=rng) == "вероятно простое"


def error_probability_bound(rounds: int) -> float:
    """Верхняя оценка вероятности ошибки при случайных равномерных основаниях."""
    if rounds < 1:
        raise ValueError("Количество раундов должно быть не меньше 1")
    return 4.0 ** (-rounds)


def _demo() -> None:
    # Простые числа и классические псевдопростые/составные.
    primes = [2, 3, 5, 17, 97, 101, 7919, 104729, 2**61 - 1,
              170141183460469231731687303715884105727]
    for p in primes:
        assert miller_rabin(p, rounds=40) == "вероятно простое", p
        assert is_probable_prime(p, rounds=40), p

    composites = [4, 6, 9, 15, 21, 25, 341, 561, 1105, 1729, 2465,
                  2821, 6601, 3215031751, 3825123056546413051]
    for c in composites:
        assert miller_rabin(c, rounds=40) == "составное", c
        assert not is_probable_prime(c, rounds=40), c

    # 3215031751 — сильный псевдопростой по основаниям 2, 3, 5, 7,
    # но основание 11 его разоблачает.
    assert is_probable_prime(3215031751, bases=[2, 3, 5, 7])
    assert miller_rabin(3215031751, bases=[11]) == "составное"

    assert error_probability_bound(40) == 4.0 ** -40

    print("Задание 5: все проверки пройдены.")
    print("  7919:", miller_rabin(7919))
    print("  561:", miller_rabin(561))
    print("  3215031751 (основания 2,3,5,7):",
          miller_rabin(3215031751, bases=[2, 3, 5, 7]))
    print(f"  Оценка ошибки при 40 раундах: <= 4^-40 = {error_probability_bound(40):.3e}")


if __name__ == "__main__":
    _demo()
