"""Задание 3. Дискретное логарифмирование в GF(2^16).

1. Реализована арифметика GF(2^8) по примитивному многочлену
       f(x) = x^8 + x^4 + x^3 + x^2 + 1   (0x11D).
   Элемент x = 0x02 является примитивным (имеет порядок 255), поэтому
   по нему строятся таблицы степеней и логарифмов.

2. GF(2^16) строится как квадратичное расширение GF(2^8):
       GF(2^16) = GF(2^8)[t] / (t^2 + t + c),
   где c = 0x20 — элемент GF(2^8) с абсолютным следом
   Tr_{GF(2^8)/GF(2)}(c) = c + c^2 + ... + c^128 = 1. Для многочлена
   x^2 + x + c над GF(2^8) это необходимо и достаточно для
   неприводимости. Элемент a + b*t кодируется целым числом (b << 8) | a.
   Проверка: t^2 = t + 0x20.

3. В мультипликативной группе GF(2^16)* порядка N = 2^16 - 1 = 65535
   выбран примитивный элемент alpha = 2*t (код 0x200). По нему построены
   полные таблицы степеней и логарифмов. Дискретное логарифмирование
   alpha0^x = beta решается через таблицу логарифмов и линейное сравнение
   a*x = b (mod N), где alpha0 = g^a, beta = g^b для примитивного g.

Для произвольного alpha0 != 0:
    g = НОД(a, N).
    Решение существует <=> g делит b; тогда x = x0 (mod N/g), где
    x0 = (b/g) * (a/g)^{-1} mod (N/g).
Возвращается наименьшее неотрицательное x (если решений несколько, все
они сравнимы с x0 по модулю N/g).
"""

from __future__ import annotations

import math
from typing import Optional, Sequence


# ---------------------------------------------------------------------------
# GF(2^8)
# ---------------------------------------------------------------------------

def _gf8_mul_poly(a: int, b: int, modulus: int) -> int:
    """Умножение в GF(2)[x]/(modulus), modulus — многочлен степени 8."""
    result = 0
    a &= 0xFF
    b &= 0xFF
    for _ in range(8):
        if b & 1:
            result ^= a
        high = a & 0x80
        a = (a << 1) & 0xFF
        if high:
            a ^= modulus & 0xFF
        b >>= 1
    return result


class GF256Field:
    """Конечное поле GF(2^8) с заданным примитивным многочленом."""

    SIZE = 256
    ORDER = 255

    def __init__(self, primitive_poly: int = 0x11D) -> None:
        if not (0x100 <= primitive_poly < 0x200) or (primitive_poly & 1) == 0:
            raise ValueError("Нужен многочлен степени 8 с ненулевым свободным членом")
        self.primitive_poly = primitive_poly
        self.modulus = primitive_poly

        # Строим таблицы по элементу x = 0x02 и проверяем его примитивность.
        exp = [0] * self.ORDER
        log = [-1] * self.SIZE
        value = 1
        for i in range(self.ORDER):
            if log[value] != -1:
                raise ValueError("Многочлен не является примитивным: x имеет меньший порядок")
            exp[i] = value
            log[value] = i
            value = _gf8_mul_poly(value, 2, primitive_poly)
        if value != 1 or any(v == -1 for v in log[1:]):
            raise ValueError("Многочлен не является примитивным")
        self.exp = exp
        self.log = log

    def add(self, a: int, b: int) -> int:
        return (a ^ b) & 0xFF

    def sub(self, a: int, b: int) -> int:
        return (a ^ b) & 0xFF

    def neg(self, a: int) -> int:
        return a & 0xFF

    def mul(self, a: int, b: int) -> int:
        a &= 0xFF
        b &= 0xFF
        if a == 0 or b == 0:
            return 0
        return self.exp[(self.log[a] + self.log[b]) % self.ORDER]

    def pow(self, a: int, exponent: int) -> int:
        a &= 0xFF
        if exponent < 0:
            return self.pow(self.inv(a), -exponent)
        if a == 0:
            if exponent == 0:
                return 1
            return 0
        return self.exp[(self.log[a] * exponent) % self.ORDER]

    def inv(self, a: int) -> int:
        a &= 0xFF
        if a == 0:
            raise ZeroDivisionError("Обратного элемента для 0 в GF(2^8) нет")
        return self.exp[(self.ORDER - self.log[a]) % self.ORDER]

    def div(self, a: int, b: int) -> int:
        return self.mul(a, self.inv(b))

    def trace(self, a: int) -> int:
        """Абсолютный след Tr_{GF(2^8)/GF(2)}(a) = a + a^2 + ... + a^128."""
        result = 0
        x = a & 0xFF
        for _ in range(8):
            result ^= x
            x = self.mul(x, x)
        return result & 1


# ---------------------------------------------------------------------------
# GF(2^16) как квадратичное расширение GF(2^8)
# ---------------------------------------------------------------------------

class GF65536Field:
    """Поле GF(2^16) = GF(2^8)[t] / (t^2 + t + c)."""

    SIZE = 65536
    ORDER = 65535          # 3 * 5 * 17 * 257
    ALPHA_FACTORS = (3, 5, 17, 257)

    def __init__(
        self,
        gf8: Optional[GF256Field] = None,
        c: int = 0x20,
        alpha: int = 0x200,
    ) -> None:
        self.gf8 = gf8 if gf8 is not None else GF256Field()
        c &= 0xFF
        if self.gf8.trace(c) != 1:
            raise ValueError(
                "Для неприводимости t^2 + t + c необходимо Tr_{GF(2^8)/GF(2)}(c) = 1"
            )
        self.c = c
        self.t = 0x100      # элемент t = 0 + 1*t
        # Быстрые ссылки на таблицы GF(2^8).
        self._exp8 = self.gf8.exp
        self._log8 = self.gf8.log

        # alpha должен быть примитивным элементом GF(2^16)*.
        alpha &= 0xFFFF
        if alpha == 0:
            raise ValueError("Примитивный элемент не может быть нулём")
        self.alpha = alpha
        self.exp, self.log = self._build_log_tables(alpha)
        self._check_primitive(alpha)

    # ----- арифметика GF(2^8) внутри расширения (для скорости) -----

    def _mul8(self, a: int, b: int) -> int:
        if a == 0 or b == 0:
            return 0
        return self._exp8[(self._log8[a] + self._log8[b]) % 255]

    # ----- арифметика GF(2^16) -----

    def add(self, x: int, y: int) -> int:
        return (x ^ y) & 0xFFFF

    def sub(self, x: int, y: int) -> int:
        return (x ^ y) & 0xFFFF

    def neg(self, x: int) -> int:
        return x & 0xFFFF

    def mul(self, x: int, y: int) -> int:
        """Умножение (a + b*t)(d + e*t) по модулю t^2 + t + c.

        t^2 = t + c (характеристика 2), поэтому
          (a+bt)(d+et) = (a*d + b*e*c) + (a*e + b*d + b*e)*t.
        """
        x &= 0xFFFF
        y &= 0xFFFF
        a, b = x & 0xFF, x >> 8
        d, e = y & 0xFF, y >> 8
        mul8 = self._mul8
        bd = mul8(b, e)
        low = mul8(a, d) ^ mul8(bd, self.c)
        high = mul8(a, e) ^ mul8(b, d) ^ bd
        return low | (high << 8)

    def square(self, x: int) -> int:
        return self.mul(x, x)

    def _build_log_tables(self, alpha: int) -> tuple[list[int], list[int]]:
        order = self.ORDER
        exp = [0] * (2 * order)
        log = [-1] * self.SIZE
        value = 1
        for i in range(order):
            if log[value] != -1:
                raise ValueError("Элемент alpha не является примитивным")
            exp[i] = value
            log[value] = i
            value = self.mul(value, alpha)
        if value != 1 or any(v == -1 for v in log[1:]):
            raise ValueError("Элемент alpha не порождает GF(2^16)*")
        exp[order:] = exp[:order]
        return exp, log

    def _check_primitive(self, alpha: int) -> None:
        if not self.is_primitive(alpha):
            raise ValueError(f"Элемент 0x{alpha:04x} не является примитивным")

    def pow(self, a: int, exponent: int) -> int:
        a &= 0xFFFF
        if exponent < 0:
            return self.pow(self.inv(a), -exponent)
        if a == 0:
            if exponent == 0:
                return 1
            return 0
        return self.exp[(self.log[a] * exponent) % self.ORDER]

    def inv(self, a: int) -> int:
        a &= 0xFFFF
        if a == 0:
            raise ZeroDivisionError("Обратного элемента для 0 в GF(2^16) нет")
        return self.exp[(self.ORDER - self.log[a]) % self.ORDER]

    def div(self, a: int, b: int) -> int:
        return self.mul(a, self.inv(b))

    def order_of(self, a: int) -> int:
        """Порядок ненулевого элемента в мультипликативной группе."""
        a &= 0xFFFF
        if a == 0:
            raise ValueError("Порядок нуля не определён")
        return self.ORDER // math.gcd(self.ORDER, self.log[a])

    def is_primitive(self, a: int) -> bool:
        a &= 0xFFFF
        if a == 0:
            return False
        # a примитивен <=> a^(N/p) != 1 для всех простых p | N.
        return all(self.pow(a, self.ORDER // p) != 1 for p in self.ALPHA_FACTORS)

    # ----- дискретное логарифмирование -----

    def discrete_log(self, alpha: int, beta: int) -> Optional[int]:
        """Наименьшее x >= 0, такое что alpha^x = beta, или None.

        alpha, beta — ненулевые элементы GF(2^16), заданные целыми кодами.
        Все решения (если их несколько) сравнимы с ответом по модулю
        N / НОД(log_g(alpha), N).
        """
        alpha &= 0xFFFF
        beta &= 0xFFFF
        if alpha == 0 or beta == 0:
            return None
        if alpha == 1:
            return 0 if beta == 1 else None
        if beta == 1:
            return 0

        a = self.log[alpha]
        b = self.log[beta]
        N = self.ORDER
        g = math.gcd(a, N)
        if b % g != 0:
            return None
        modulus = N // g
        if modulus == 1:
            return 0
        # a1*x = b1 (mod modulus), НОД(a1, modulus) = 1.
        a1 = a // g
        b1 = b // g
        x0 = (b1 * pow(a1, -1, modulus)) % modulus
        assert self.pow(alpha, x0) == beta
        return x0

    def all_discrete_logs(self, alpha: int, beta: int) -> list[int]:
        """Все x в диапазоне [0, N-1], удовлетворяющие alpha^x = beta."""
        x0 = self.discrete_log(alpha, beta)
        if x0 is None:
            return []
        a = self.log[alpha & 0xFFFF]
        g = math.gcd(a, self.ORDER)
        step = self.ORDER // g
        return [x0 + k * step for k in range(g)]

    # ----- производный примитивный многочлен -----

    def minimal_polynomial(self, alpha: int) -> int:
        """Минимальный многочлен элемента над GF(2) в виде битовой маски.

        Для примитивного alpha степени 16: произведение
            prod_{i=0}^{15} (X + alpha^(2^i)).
        Коэффициенты (по возрастанию степеней) должны лежать в GF(2).
        """
        alpha &= 0xFFFF
        if alpha == 0:
            raise ValueError("Нулевой элемент не имеет такого минимального многочлена")
        poly = [1]  # многочлен от X, коэффициенты — элементы GF(2^16)
        root = alpha
        for _ in range(16):
            new_poly = [0] * (len(poly) + 1)
            for j, coefficient in enumerate(poly):
                new_poly[j] ^= self.mul(coefficient, root)
                new_poly[j + 1] ^= coefficient
            poly = new_poly
            root = self.mul(root, root)
        if any(coef not in (0, 1) for coef in poly):
            raise ValueError("Минимальный многочлен не лежит в GF(2)")
        mask = 0
        for i, coef in enumerate(poly):
            if coef:
                mask |= 1 << i
        return mask


# ---------------------------------------------------------------------------
# Удобные функции уровня модуля
# ---------------------------------------------------------------------------

_DEFAULT_FIELD: Optional[GF65536Field] = None


def default_field() -> GF65536Field:
    """Возвращает (кэшированное) поле GF(2^16) с параметрами по умолчанию."""
    global _DEFAULT_FIELD
    if _DEFAULT_FIELD is None:
        _DEFAULT_FIELD = GF65536Field()
    return _DEFAULT_FIELD


def solve_discrete_log(
    beta: int,
    alpha: Optional[int] = None,
    field: Optional[GF65536Field] = None,
) -> Optional[int]:
    """Решает alpha^x = beta в GF(2^16)*.

    По умолчанию поле — GF65536Field() (c=0x20, примитивный alpha=0x200),
    а alpha равен примитивному элементу поля.
    """
    field = field if field is not None else default_field()
    if alpha is None:
        alpha = field.alpha
    return field.discrete_log(alpha, beta)


def _demo() -> None:
    gf8 = GF256Field()
    # 0x02 * 0x80 = x^8 = x^4 + x^3 + x^2 + 1 = 0x1D по модулю 0x11D.
    assert gf8.mul(0x02, 0x80) == 0x1D
    assert gf8.pow(0x02, 8) == 0x1D
    assert gf8.pow(0x02, 255) == 1
    assert gf8.trace(0x20) == 1
    assert gf8.mul(gf8.inv(0x53), 0x53) == 1

    field = GF65536Field()
    # t^2 = t + c
    assert field.mul(field.t, field.t) == field.t ^ field.c == 0x120
    assert field.mul(field.t, field.t) == 0x120
    # alpha = 2t примитивен, его порядок 65535.
    alpha = field.alpha
    assert field.order_of(alpha) == field.ORDER
    assert field.is_primitive(alpha)
    assert field.pow(alpha, field.ORDER) == 1
    for p in field.ALPHA_FACTORS:
        assert field.pow(alpha, field.ORDER // p) != 1

    # Проверка поля: дистрибутивность и обратные элементы на выборке.
    import random
    rng = random.Random(2026)
    for _ in range(200):
        a = rng.randrange(1, field.SIZE)
        b = rng.randrange(1, field.SIZE)
        c = rng.randrange(1, field.SIZE)
        assert field.mul(a, field.add(b, c)) == field.add(field.mul(a, b), field.mul(a, c))
        assert field.mul(a, field.inv(a)) == 1
        assert field.div(field.mul(a, b), b) == a

    # Дискретное логарифмирование.
    x_secret = 12345
    beta = field.pow(alpha, x_secret)
    assert solve_discrete_log(beta) == x_secret
    for x in [0, 1, 2, 255, 256, 12345, 65534]:
        b = field.pow(alpha, x)
        assert field.discrete_log(alpha, b) == x

    # Произвольное основание (не примитивное): alpha0 = alpha^3 имеет порядок 21845.
    alpha0 = field.pow(alpha, 3)
    assert field.order_of(alpha0) == 65535 // 3
    beta0 = field.pow(alpha0, 100)
    x0 = field.discrete_log(alpha0, beta0)
    assert x0 is not None and field.pow(alpha0, x0) == beta0
    assert len(field.all_discrete_logs(alpha0, beta0)) == 3
    # Если beta не лежит в подгруппе <alpha0>, решения нет.
    beta_bad = field.pow(alpha, 1)
    assert field.discrete_log(alpha0, beta_bad) is None

    # Краевые случаи.
    assert field.discrete_log(1, 1) == 0
    assert field.discrete_log(1, alpha) is None
    assert field.discrete_log(alpha, 0) is None
    assert field.discrete_log(0, 1) is None

    # Производный примитивный многочлен степени 16.
    poly_mask = field.minimal_polynomial(alpha)
    assert poly_mask.bit_length() == 17 and (poly_mask & 1) == 1
    # Проверяем, что alpha — корень: подставляем в многочлен в GF(2^16).
    value = 0
    power = 1
    for i in range(17):
        if (poly_mask >> i) & 1:
            value ^= power
        power = field.mul(power, alpha)
    assert value == 0

    print("Задание 3: GF(2^8), GF(2^16) и дискретное логарифмирование.")
    print(f"  GF(2^16): t^2 = t + 0x{field.c:02x}, alpha = 0x{alpha:04x} (2t), порядок = {field.order_of(alpha)}")
    print(f"  alpha^{x_secret} = 0x{beta:04x}; логарифм = {solve_discrete_log(beta)}")
    print(f"  Производный примитивный многочлен alpha: 0x{poly_mask:x}")
    print("  Все проверки пройдены.")


if __name__ == "__main__":
    _demo()
