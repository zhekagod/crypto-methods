"""Задание 6. Алгоритм Берлекэмпа — Мэсси.

По заданной конечной последовательности над конечным полем строится
линейный регистр сдвига (LFSR) минимальной длины, воспроизводящий её.

Соглашение о многочлене связи:
    C(x) = 1 + C_1 x + ... + C_L x^L  (mod p)
    s_n = c_1 s_{n-1} + ... + c_L s_{n-L},  c_i = -C_i (mod p).

Для двоичных последовательностей (p = 2) знак несущественен, и
C(x) = 1 + c_1 x + ... + c_L x^L.  Поддерживается любое простое p
(например, 3, 5, 7, ...), так что алгоритм не привязан к GF(2).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence


@dataclass(frozen=True)
class LFSR:
    """Результат работы алгоритма Берлекэмпа — Мэсси."""

    length: int                      # L — минимальная длина регистра
    connection_polynomial: list[int] # [1, C_1, ..., C_L] по возрастанию степеней
    feedback: list[int]              # [c_1, ..., c_L], c_i = -C_i mod p
    modulus: int                     # характеристика поля p

    def reproduce(self, sequence: Sequence[int]) -> list[int]:
        """Воспроизводит первые len(sequence) членов по найденному LFSR.

        Проверка корректности: для входной последовательности результат
        должен совпадать с ней. Для L = 0 (нулевая последовательность)
        возвращаются нули.
        """
        n = len(sequence)
        values = [x % self.modulus for x in sequence]
        if self.length == 0:
            return [0] * n
        if n <= self.length:
            return values[:]
        out = values[:self.length]
        while len(out) < n:
            nxt = 0
            for i, c in enumerate(self.feedback, start=1):
                nxt = (nxt + c * out[-i]) % self.modulus
            out.append(nxt)
        return out

    def next_values(self, initial: Sequence[int], count: int) -> list[int]:
        """Продолжает последовательность initial на count членов вперёд."""
        if len(initial) < self.length:
            raise ValueError("Начальных значений меньше, чем длина регистра L")
        if self.length == 0:
            return [0] * count
        state = [x % self.modulus for x in initial[-self.length:]]
        result: list[int] = []
        for _ in range(count):
            nxt = sum(c * state[-i] for i, c in enumerate(self.feedback, start=1)) % self.modulus
            result.append(nxt)
            state.append(nxt)
            state.pop(0)
        return result


def _is_prime(n: int) -> bool:
    """Простая пробная проверка для небольших характеристик поля."""
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def berlekamp_massey(sequence: Iterable[int], modulus: int = 2) -> LFSR:
    """Строит LFSR минимальной длины для sequence над полем GF(modulus).

    modulus должно быть простым числом (по умолчанию 2).
    Элементы последовательности приводятся по модулю modulus.
    """
    if modulus < 2 or not _is_prime(modulus):
        raise ValueError("modulus должен быть простым числом")
    s = [int(x) % modulus for x in sequence]
    n_total = len(s)
    if n_total == 0:
        return LFSR(0, [1], [], modulus)

    # Стандартная реализация BM с многочленами C(x), B(x).
    C = [0] * (n_total + 1)
    B = [0] * (n_total + 1)
    C[0] = 1
    B[0] = 1
    L = 0
    m = 1
    b = 1

    for n in range(n_total):
        # d = s_n + sum_{i=1..L} C_i * s_{n-i}
        discrepancy = s[n]
        for i in range(1, L + 1):
            discrepancy = (discrepancy + C[i] * s[n - i]) % modulus
        if discrepancy == 0:
            m += 1
            continue

        T = C[:]
        coef = discrepancy * pow(b, -1, modulus) % modulus  # b^{-1} в GF(p)
        # C(x) -= coef * x^m * B(x)
        for j in range(0, n_total + 1 - m):
            C[j + m] = (C[j + m] - coef * B[j]) % modulus

        if 2 * L <= n:
            L = n + 1 - L
            B = T
            b = discrepancy
            m = 1
        else:
            m += 1

    connection = C[:L + 1]
    # Убеждаемся, что старший коэффициент действительно не равен нулю.
    while len(connection) > 1 and connection[-1] == 0:
        connection.pop()
    L = len(connection) - 1
    feedback = [(-connection[i]) % modulus for i in range(1, L + 1)]
    return LFSR(L, connection, feedback, modulus)


def verify_lfsr(sequence: Sequence[int], lfsr: LFSR) -> bool:
    """Проверяет, что LFSR воспроизводит всю заданную последовательность."""
    return lfsr.reproduce(sequence) == [int(x) % lfsr.modulus for x in sequence]


def _demo() -> None:
    # Чередующаяся последовательность 1,0,1,0,...: s_n = s_{n-2}, L = 2.
    alt = [1, 0, 1, 0, 1, 0, 1, 0]
    r = berlekamp_massey(alt)
    assert r.length == 2 and r.connection_polynomial == [1, 0, 1]
    assert verify_lfsr(alt, r)

    # Нулевая последовательность: L = 0, C(x) = 1.
    zeros = berlekamp_massey([0] * 10)
    assert zeros.length == 0 and zeros.connection_polynomial == [1]
    assert verify_lfsr([0] * 10, zeros)

    # Последовательность Фибоначчи по модулю 2: 1,1,0,1,1,0,... (период 3).
    # Она порождается регистром длины 2: s_n = s_{n-1} + s_{n-2} (mod 2).
    fib2 = [1, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1, 0]
    rf = berlekamp_massey(fib2)
    assert verify_lfsr(fib2, rf)
    assert rf.length == 2 and rf.connection_polynomial == [1, 1, 1]

    # Проверка на последовательности, порождённой регистром длины 4:
    # s_n = s_{n-1} + s_{n-4} (mod 2).
    gen = LFSR(4, [1, 0, 0, 1], [1, 0, 0, 1], 2)
    initial = [1, 0, 1, 1]
    seq = initial + gen.next_values(initial, 40)
    recovered = berlekamp_massey(seq)
    assert recovered.length == 4
    assert verify_lfsr(seq, recovered)

    # Пример над GF(3): s_n = s_{n-1} + s_{n-2} (mod 3).
    f3 = [1, 1] + []
    for _ in range(20):
        f3.append((f3[-1] + f3[-2]) % 3)
    r3 = berlekamp_massey(f3, modulus=3)
    assert r3.length == 2 and r3.feedback == [1, 1] and verify_lfsr(f3, r3)

    print("Задание 6: все проверки пройдены.")
    print("  [1,0,1,0,...]: L =", r.length, ", C(x) =", r.connection_polynomial)
    print("  [1,1,0,1,1,0,...]: L =", rf.length, ", C(x) =", rf.connection_polynomial)
    print("  Восстановленный LFSR длины 4:", recovered.connection_polynomial)


if __name__ == "__main__":
    _demo()
