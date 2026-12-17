"""Задание 4. Решение квадратных уравнений в полях нечётной характеристики.

Для уравнения a*x^2 + b*x + c = 0 (a != 0) над простым полем GF(p), p > 2:
    D = b^2 - 4ac (mod p).
Корни выражаются через квадратный корень из дискриминанта:
    x = (-b +- sqrt(D)) * (2a)^{-1} (mod p).

Для извлечения квадратного корня есть два метода из списка задания:
1) метод Тонелли — Шенкса (tonelli_shanks);
2) метод Чиполлы (cipolla), с вычислениями в квадратичном расширении.

Символ Лежандра (критерий Эйлера) показывает, является ли число квадратичным
вычетом. Отдельно обработаны случаи D = 0 (один корень) и D — невычет
(корней нет).
"""

from __future__ import annotations

from typing import Callable, Optional


def _check_odd_prime_field(p: int) -> None:
    if not isinstance(p, int) or p <= 2 or p % 2 == 0:
        raise ValueError("Характеристика p должна быть нечётным простым числом > 2")


def legendre_symbol(a: int, p: int) -> int:
    """Символ Лежандра (a/p): 0, 1 или -1 (p — нечётное простое)."""
    _check_odd_prime_field(p)
    a %= p
    if a == 0:
        return 0
    value = pow(a, (p - 1) // 2, p)
    return -1 if value == p - 1 else value


def tonelli_shanks(n: int, p: int) -> Optional[int]:
    """Метод Тонелли — Шенкса: квадратный корень из n по модулю p.

    Возвращает один из корней r (r^2 = n mod p) или None, если n —
    квадратичный невычет. Для n = 0 возвращает 0.
    """
    _check_odd_prime_field(p)
    n %= p
    if n == 0:
        return 0
    if legendre_symbol(n, p) != 1:
        return None

    # Быстрые частные случаи.
    if p % 4 == 3:
        r = pow(n, (p + 1) // 4, p)
        assert (r * r) % p == n
        return r

    # p - 1 = q * 2^s, q нечётно, s >= 1.
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1

    # Ищем квадратичный невычет z.
    z = 2
    while legendre_symbol(z, p) != -1:
        z += 1

    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)

    while t != 1:
        # Ищем наименьшее i (1 <= i < m), такое что t^(2^i) = 1.
        i = 0
        t2 = t
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
            if i >= m:
                return None   # теоретически недостижимо при квадратичном n
        # b = c^(2^(m-i-1))
        b = pow(c, 1 << (m - i - 1), p)
        r = (r * b) % p
        c = (b * b) % p
        t = (t * c) % p
        m = i

    assert (r * r) % p == n
    return r


def cipolla(n: int, p: int) -> Optional[int]:
    """Метод Чиполлы: квадратный корень из n по модулю p.

    Ищем a, для которого d = a^2 - n — квадратичный невычет. В расширении
    F_p[w]/(w^2 - d) вычисляем (a + w)^((p+1)/2); коэффициент при w
    обнуляется, а свободный член даёт искомый корень.
    """
    _check_odd_prime_field(p)
    n %= p
    if n == 0:
        return 0
    if legendre_symbol(n, p) != 1:
        return None
    if p % 4 == 3:
        r = pow(n, (p + 1) // 4, p)
        assert (r * r) % p == n
        return r

    # Подбираем a, пока d = a^2 - n не станет квадратичным невычетом.
    a = 0
    while True:
        d = (a * a - n) % p
        if d != 0 and legendre_symbol(d, p) == -1:
            break
        a += 1

    def mul_pair(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
        """Умножение в F_p[w]/(w^2 - d): (x0+x1*w)(y0+y1*w)."""
        x0, x1 = x
        y0, y1 = y
        return (
            (x0 * y0 + x1 * y1 * d) % p,
            (x0 * y1 + x1 * y0) % p,
        )

    # Быстрое возведение (a + w) в степень (p + 1) / 2.
    result = (1, 0)
    base = (a, 1)
    exponent = (p + 1) // 2
    while exponent > 0:
        if exponent & 1:
            result = mul_pair(result, base)
        base = mul_pair(base, base)
        exponent >>= 1

    root, imaginary = result
    if imaginary != 0 or (root * root) % p != n:
        raise ArithmeticError("Метод Чиполлы не дал корня (проверьте простоту p)")
    return root


def _resolve_sqrt_method(method: str) -> Callable[[int, int], Optional[int]]:
    key = method.lower().replace("_", "-")
    if key in ("tonelli-shanks", "tonelli", "shanks"):
        return tonelli_shanks
    if key == "cipolla":
        return cipolla
    raise ValueError("Неизвестный метод. Используйте 'tonelli-shanks' или 'cipolla'")


def solve_quadratic(
    a: int,
    b: int,
    c: int,
    p: int,
    method: str = "tonelli-shanks",
) -> list[int]:
    """Находит все различные корни a*x^2 + b*x + c = 0 в GF(p).

    a не должно делиться на p (a != 0 в поле). Возвращает отсортированный
    список корней: пустой список, если корней нет; один элемент при D = 0;
    два элемента при ненулевом квадратичном вычете D.
    """
    _check_odd_prime_field(p)
    a %= p
    b %= p
    c %= p
    if a == 0:
        raise ValueError("Коэффициент a должен быть ненулевым в GF(p)")

    sqrt_method = _resolve_sqrt_method(method)
    discriminant = (b * b - 4 * a * c) % p
    if discriminant == 0:
        root = (-b * pow(2 * a, -1, p)) % p
        return [root]

    root_d = sqrt_method(discriminant, p)
    if root_d is None:
        return []

    inv_2a = pow(2 * a, -1, p)
    x1 = ((-b + root_d) * inv_2a) % p
    x2 = ((-b - root_d) * inv_2a) % p
    roots = sorted({x1, x2})
    # Самопроверка найденных корней.
    for x in roots:
        assert (a * x * x + b * x + c) % p == 0
    return roots


def _demo() -> None:
    # Символ Лежандра.
    assert legendre_symbol(2, 7) == 1
    assert legendre_symbol(3, 7) == -1
    assert legendre_symbol(0, 7) == 0
    assert legendre_symbol(4, 5) == 1

    # Квадратные корни: сравнение методов Тонелли — Шенкса и Чиполлы.
    test_cases = [
        (2, 7), (3, 7), (2, 5), (4, 5), (0, 11),
        (5, 11), (10, 13), (2, 17), (15, 17), (5, 41),
        (12345, 1000003), (7, 1000000007),
    ]
    for n, p in test_cases:
        r1 = tonelli_shanks(n, p)
        r2 = cipolla(n, p)
        expected_exists = legendre_symbol(n, p) >= 0
        assert (r1 is not None) == expected_exists
        assert (r2 is not None) == expected_exists
        if r1 is not None:
            assert (r1 * r1) % p == n
            assert (r2 * r2) % p == n

    # Уравнения: два корня, D = 0, отсутствие корней.
    assert solve_quadratic(1, 0, -4, 7) == [2, 5]          # x^2 = 4 mod 7
    assert solve_quadratic(1, 0, -4, 7, method="cipolla") == [2, 5]
    assert solve_quadratic(1, -2, 1, 7) == [1]             # (x-1)^2 = 0
    assert solve_quadratic(2, -2, 1, 5) == [2, 4]          # D = 1 mod 5
    # Уравнение без корней: x^2 + 1 = 0 mod 3.
    assert solve_quadratic(1, 0, 1, 3) == []
    assert solve_quadratic(1, 0, 1, 3, method="cipolla") == []
    # D = 0: 4x^2 + 4x + 1 = (2x+1)^2 mod 11 -> x = 5.
    assert solve_quadratic(4, 4, 1, 11) == [5]

    # Случайная проверка на большом простом p: оба метода дают одинаковые корни.
    import random
    rng = random.Random(42)
    p = 1_000_000_007
    for _ in range(100):
        a = rng.randrange(1, p)
        b = rng.randrange(0, p)
        c = rng.randrange(0, p)
        roots_ts = solve_quadratic(a, b, c, p, method="tonelli-shanks")
        roots_ci = solve_quadratic(a, b, c, p, method="cipolla")
        assert roots_ts == roots_ci
        for x in roots_ts:
            assert (a * x * x + b * x + c) % p == 0

    try:
        solve_quadratic(0, 1, 1, 7)
    except ValueError:
        pass
    else:
        raise AssertionError("a = 0 должно отклоняться")

    print("Задание 4: квадратные уравнения в GF(p), проверки пройдены.")
    print("  x^2 - 4 = 0 mod 7:",
          solve_quadratic(1, 0, -4, 7), "(Тонелли — Шенкса)")
    print("  x^2 - 4 = 0 mod 7:",
          solve_quadratic(1, 0, -4, 7, method="cipolla"), "(Чиполла)")
    print("  x^2 + 1 = 0 mod 3:", solve_quadratic(1, 0, 1, 3), "(корней нет)")
    print("  (x - 1)^2 = 0 mod 7:", solve_quadratic(1, -2, 1, 7), "(D = 0)")
    print(f"  x^2 = 12345 mod 1000003: корень {tonelli_shanks(12345, 1000003)}")


if __name__ == "__main__":
    _demo()
