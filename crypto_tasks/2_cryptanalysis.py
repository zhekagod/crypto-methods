"""Задание 2. Криптоанализ шифра простой подстановки и шифра Виженера.

Все функции сначала нормализуют текст: остаются только строчные латинские
буквы a-z, остальное отбрасывается (normalize_text).

Шифр простой подстановки
------------------------
Ключ подстановки — строка из 26 различных латинских букв: key[i] — буква
шифротекста, в которую переходит i-я буква алфавита a..z.
Криптоанализ (frequency_analysis_attack):
1. Частотный анализ: буквы шифротекста упорядочиваются по убыванию частоты
   и ставятся в соответствие буквам английского алфавита в порядке убывания
   частот (e, t, a, o, i, n, ...). Получается начальная таблица расшифрования.
2. Уточнение: локальный поиск по перестановкам (обменам) букв, максимизирующий
   сумму логарифмических вероятностей тетраграмм (4-буквенных сочетаний)
   расшифрованного текста. Используются несколько детерминированных
   рестартов из частотного приближения.

Шифр Виженера
-------------
Ключ — непустая строка латинских букв; шифрование:
    C_i = (P_i + K_{i mod m}) mod 26,  m = len(K).
Криптоанализ (vigenere_crack):
1. Длина ключа оценивается по индексу совпадений (IC): для каждого m
   считаем средний IC столбцов letters[i::m] и выбираем наименьшее m,
   близкое к лучшему значению и к IC английского языка (~0.0667).
2. Относительные сдвиги delta_j = (K_j - K_0) mod 26 находятся по взаимному
   индексу совпадений (MIC): столбец j сдвигается на s букв влево и
   сравнивается со столбцом 0; максимум MIC достигается при s = delta_j.
3. После фиксации относительных сдвигов остаётся 26 возможных ключей,
   отличающихся общим сдвигом base = K_0. Перебираются все 26 ключей
   (bruteforce_base_keys), для каждого расшифровывается текст и оценивается
   по тетраграммам; выбирается лучший.

Тетраграммная таблица (топ-2000 тетраграмм английского языка) получена из
пяти общедоступных текстов Project Gutenberg (Pride and Prejudice, Moby Dick,
Alice in Wonderland, The Adventures of Sherlock Holmes, Frankenstein) и
хранится в data/2_cryptanalysis/quadgrams.txt в виде строк
«грамма log10(частота)».
"""

from __future__ import annotations

import collections
import random
from pathlib import Path
from typing import Optional

ALPHABET = "abcdefghijklmnopqrstuvwxyz"

# Английский алфавит в порядке убывания частот (частотный анализ).
ENGLISH_ORDER = "etaoinshrdlcumwfgypbvkjxqz"

# Оценка IC для равномерного случайного текста: 1/26 ~ 0.0385.
# Для осмысленного английского текста IC ~ 0.0667.
ENGLISH_IC = 0.0667
RANDOM_IC = 1.0 / 26.0


def normalize_text(text: str) -> str:
    """Оставляет только строчные латинские буквы a-z."""
    return "".join(ch for ch in text.lower() if "a" <= ch <= "z")


_QUADGRAMS_FILE = (
    Path(__file__).resolve().parent.parent
    / "data"
    / "2_cryptanalysis"
    / "quadgrams.txt"
)


def _load_quadgrams() -> tuple[dict[str, float], float]:
    """Загружает таблицу тетраграмм из data/2_cryptanalysis/quadgrams.txt."""
    raw = _QUADGRAMS_FILE.read_text(encoding="ascii")
    table: dict[str, float] = {}
    for line in raw.splitlines():
        gram, score = line.split()
        table[gram] = float(score)
    floor = min(table.values()) - 0.5
    return table, floor


_QUADGRAMS, _QUADGRAM_FLOOR = _load_quadgrams()


def quadgram_score(text: str) -> float:
    """Оценка текста по тетраграммам: сумма log10 вероятностей."""
    text = normalize_text(text)
    if len(text) < 4:
        return 0.0
    table = _QUADGRAMS
    floor = _QUADGRAM_FLOOR
    return sum(table.get(text[i:i + 4], floor) for i in range(len(text) - 3))


def letter_frequency(text: str) -> dict[str, float]:
    """Относительные частоты букв a-z в нормализованном тексте (сумма = 1)."""
    text = normalize_text(text)
    total = len(text)
    counts = collections.Counter(text)
    if total == 0:
        return {ch: 0.0 for ch in ALPHABET}
    return {ch: counts.get(ch, 0) / total for ch in ALPHABET}


# ===========================================================================
# Шифр простой подстановки
# ===========================================================================

def _validate_substitution_key(key: str) -> str:
    key = key.lower()
    if len(key) != 26 or sorted(key) != list(ALPHABET):
        raise ValueError("Ключ подстановки должен быть перестановкой 26 букв a-z")
    return key


def substitution_encrypt(plaintext: str, key: str) -> str:
    """Шифрует текст простой подстановкой.

    key[i] — буква шифротекста для i-й буквы алфавита a..z.
    Входной текст предварительно нормализуется.
    """
    key = _validate_substitution_key(key)
    text = normalize_text(plaintext)
    return "".join(key[ord(ch) - 97] for ch in text)


def substitution_decrypt(ciphertext: str, key: str) -> str:
    """Расшифровывает текст простой подстановкой с тем же ключом."""
    key = _validate_substitution_key(key)
    inverse = {cipher_ch: plain_ch for plain_ch, cipher_ch in zip(ALPHABET, key)}
    text = normalize_text(ciphertext)
    return "".join(inverse[ch] for ch in text)


def _decryption_to_encryption_key(dec: list[int]) -> str:
    """Преобразует таблицу dec[код шифробуквы] = код открытой буквы в ключ."""
    enc = [0] * 26
    for cipher_index, plain_index in enumerate(dec):
        enc[plain_index] = cipher_index
    return "".join(chr(97 + x) for x in enc)


def _frequency_initial_decryption(ciphertext: str) -> list[int]:
    """Частотный анализ: начальная таблица расшифрования dec[шифр] = открытая.

    Буквы шифротекста сортируются по убыванию частоты (при равенстве — по
    алфавиту) и сопоставляются буквам ENGLISH_ORDER.
    """
    cipher = normalize_text(ciphertext)
    counts = collections.Counter(cipher)
    cipher_order = sorted(ALPHABET, key=lambda ch: (-counts.get(ch, 0), ch))
    dec = [0] * 26
    for cipher_ch, plain_ch in zip(cipher_order, ENGLISH_ORDER):
        dec[ord(cipher_ch) - 97] = ord(plain_ch) - 97
    return dec


class _SubstitutionScorer:
    """Быстрая инкрементальная оценка перестановок букв по тетраграммам.

    При обмене расшифровок двух букв шифротекста меняются только тетраграммы,
    содержащие позиции этих букв, поэтому дельту оценки можно вычислить
    без полного пересчёта текста.
    """

    def __init__(self, ciphertext: str) -> None:
        cipher = normalize_text(ciphertext)
        self.c = [ord(ch) - 97 for ch in cipher]
        self.n = len(self.c)
        self.positions: list[list[int]] = [[] for _ in range(26)]
        for index, symbol in enumerate(self.c):
            self.positions[symbol].append(index)

    def full_score(self, dec: list[int]) -> float:
        if self.n < 4:
            return 0.0
        pbytes = bytes(97 + dec[symbol] for symbol in self.c)
        table = _QUADGRAMS
        floor = _QUADGRAM_FLOOR
        return sum(
            table.get(pbytes[i:i + 4].decode("ascii"), floor)
            for i in range(self.n - 3)
        )

    def swap_delta(self, dec: list[int], x: int, y: int, apply: bool = False) -> float:
        """Изменение оценки при обмене dec[x] и dec[y]; apply=True применяет обмен."""
        ax, ay = dec[x], dec[y]
        if ax == ay:
            return 0.0

        c = self.c
        n = self.n
        affected: set[int] = set()
        for positions in (self.positions[x], self.positions[y]):
            for position in positions:
                lo = max(0, position - 3)
                hi = min(position, n - 4)
                for start in range(lo, hi + 1):
                    affected.add(start)

        if not affected:
            if apply:
                dec[x], dec[y] = ay, ax
            return 0.0

        table = _QUADGRAMS
        floor = _QUADGRAM_FLOOR
        old_score = 0.0
        new_score = 0.0
        for start in affected:
            old_chars = []
            new_chars = []
            for offset in range(4):
                symbol = c[start + offset]
                plain_old = dec[symbol]
                if symbol == x:
                    plain_new = ay
                elif symbol == y:
                    plain_new = ax
                else:
                    plain_new = plain_old
                old_chars.append(97 + plain_old)
                new_chars.append(97 + plain_new)
            old_score += table.get(bytes(old_chars).decode("ascii"), floor)
            new_score += table.get(bytes(new_chars).decode("ascii"), floor)

        if apply:
            dec[x], dec[y] = ay, ax
        return new_score - old_score


def _substitution_hill_climb(
    scorer: _SubstitutionScorer,
    dec: list[int],
    max_iterations: int = 200,
) -> tuple[float, list[int]]:
    """Локальный поиск: на каждом шаге выбирается лучший обмен двух букв."""
    dec = dec[:]
    score = scorer.full_score(dec)
    for _ in range(max_iterations):
        best_delta = 1e-9
        best_pair: Optional[tuple[int, int]] = None
        for x in range(26):
            for y in range(x + 1, 26):
                delta = scorer.swap_delta(dec, x, y)
                if delta > best_delta:
                    best_delta = delta
                    best_pair = (x, y)
        if best_pair is None:
            break
        scorer.swap_delta(dec, best_pair[0], best_pair[1], apply=True)
        score += best_delta
    return score, dec


def frequency_analysis_attack(
    ciphertext: str,
    *,
    restarts: int = 4,
    seed: int = 0,
) -> str:
    """Криптоанализ простой подстановки; возвращает ключ шифрования (26 букв).

    Частотный анализ даёт начальную таблицу; затем выполняются restarts
    попыток локального улучшения по тетраграммам (первая — из частотной
    таблицы, остальные — из небольших случайных возмущений её перестановок).
    Детерминированность обеспечивается фиксированным seed.
    """
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    if restarts < 1:
        raise ValueError("restarts должно быть не меньше 1")

    scorer = _SubstitutionScorer(cipher)
    initial_dec = _frequency_initial_decryption(cipher)
    best_score, best_dec = _substitution_hill_climb(scorer, initial_dec)

    rng = random.Random(seed)
    for _ in range(restarts - 1):
        candidate = initial_dec[:]
        # Небольшое возмущение частотной таблицы: 2-4 случайных обмена.
        for _ in range(rng.randint(2, 4)):
            x, y = rng.sample(range(26), 2)
            candidate[x], candidate[y] = candidate[y], candidate[x]
        score, improved = _substitution_hill_climb(scorer, candidate)
        if score > best_score:
            best_score, best_dec = score, improved

    return _decryption_to_encryption_key(best_dec)


# ===========================================================================
# Шифр Виженера
# ===========================================================================

def _prepare_vigenere_key(key: str) -> str:
    prepared = normalize_text(key)
    if not prepared:
        raise ValueError("Ключ Виженера должен содержать латинские буквы")
    return prepared


def _vigenere_process(text: str, key: str, encrypt: bool) -> str:
    text = normalize_text(text)
    key = _prepare_vigenere_key(key)
    m = len(key)
    key_shifts = [ord(ch) - 97 for ch in key]
    result = []
    for index, ch in enumerate(text):
        shift = key_shifts[index % m]
        if not encrypt:
            shift = -shift
        result.append(chr(97 + (ord(ch) - 97 + shift) % 26))
    return "".join(result)


def vigenere_encrypt(plaintext: str, key: str) -> str:
    """Шифрует нормализованный текст шифром Виженера."""
    return _vigenere_process(plaintext, key, encrypt=True)


def vigenere_decrypt(ciphertext: str, key: str) -> str:
    """Расшифровывает текст шифра Виженера."""
    return _vigenere_process(ciphertext, key, encrypt=False)


# ---------------------------------------------------------------------------
# Индекс совпадений и оценка длины ключа
# ---------------------------------------------------------------------------

def index_of_coincidence(text: str) -> float:
    """Индекс совпадений (IC) = sum f_i(f_i-1) / (n(n-1)).

    Для n < 2 возвращает 0.0. Текст предварительно нормализуется.
    """
    text = normalize_text(text)
    n = len(text)
    if n < 2:
        return 0.0
    counts = collections.Counter(text)
    numerator = sum(count * (count - 1) for count in counts.values())
    return numerator / (n * (n - 1))


def ic_by_key_length(ciphertext: str, max_key_length: int = 20) -> dict[int, float]:
    """Средний IC столбцов letters[i::m] для m = 1..min(max_key_length, len)."""
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    if max_key_length < 1:
        raise ValueError("max_key_length должно быть не меньше 1")
    limit = min(max_key_length, len(cipher))
    result: dict[int, float] = {}
    for m in range(1, limit + 1):
        columns = [cipher[i::m] for i in range(m)]
        result[m] = sum(index_of_coincidence(column) for column in columns) / m
    return result


def estimate_key_length(
    ciphertext: str,
    max_key_length: int = 20,
    *,
    tolerance: float = 0.006,
    min_ic: float = 0.055,
) -> int:
    """Оценивает длину ключа Виженера по индексу совпадений.

    Вычисляется средний IC для каждого m. Порог = max(min_ic, best_ic - tolerance),
    где best_ic — максимальный средний IC. Возвращается наименьшее m,
    преодолевшее порог (это отсекает кратные длины вроде 2m, 3m); если таких
    нет, возвращается m с максимальным IC.
    """
    ics = ic_by_key_length(ciphertext, max_key_length)
    best_ic = max(ics.values())
    threshold = max(min_ic, best_ic - tolerance)
    for m in sorted(ics):
        if ics[m] >= threshold:
            return m
    return max(ics, key=ics.get)


# ---------------------------------------------------------------------------
# Взаимный индекс совпадений и относительные сдвиги
# ---------------------------------------------------------------------------

def mutual_index_of_coincidence(column_a: str, column_b: str) -> float:
    """Взаимный индекс совпадений: sum f_i(a) g_i(b) / (n_a n_b).

    Равен вероятности того, что случайно выбранная буква первого столбца
    совпадёт со случайно выбранной буквой второго столбца.
    """
    a = normalize_text(column_a)
    b = normalize_text(column_b)
    if not a or not b:
        return 0.0
    counts_a = collections.Counter(a)
    counts_b = collections.Counter(b)
    numerator = sum(counts_a[ch] * counts_b[ch] for ch in ALPHABET)
    return numerator / (len(a) * len(b))


def mutual_ic_by_shift(column_a: str, column_b: str) -> list[float]:
    """MIC(column_a, column_b - s) для s = 0..25 (сдвиг букв влево на s)."""
    a = normalize_text(column_a)
    b = normalize_text(column_b)
    if not a or not b:
        return [0.0] * 26
    b_indices = [ord(ch) - 97 for ch in b]
    result = []
    for shift in range(26):
        shifted = "".join(chr(97 + (value - shift) % 26) for value in b_indices)
        result.append(mutual_index_of_coincidence(a, shifted))
    return result


def relative_shift(column_a: str, column_b: str) -> int:
    """Находит s из 0..25, максимизирующий MIC(column_a, column_b - s).

    Для столбцов 0 и j шифротекста Виженера максимум достигается при
    s = (K_j - K_0) mod 26, то есть даёт относительный сдвиг ключа.
    """
    values = mutual_ic_by_shift(column_a, column_b)
    best_shift = 0
    best_value = values[0]
    for shift in range(1, 26):
        if values[shift] > best_value:
            best_value = values[shift]
            best_shift = shift
    return best_shift


def recover_vigenere_relative_shifts(ciphertext: str, key_length: int) -> list[int]:
    """Возвращает deltas[j] = (K_j - K_0) mod 26, deltas[0] = 0."""
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    if not 1 <= key_length <= len(cipher):
        raise ValueError("Длина ключа должна быть от 1 до длины шифротекста")
    columns = [cipher[i::key_length] for i in range(key_length)]
    deltas = [0]
    for j in range(1, key_length):
        deltas.append(relative_shift(columns[0], columns[j]))
    return deltas


# ---------------------------------------------------------------------------
# Перебор ключей с фиксированными относительными сдвигами
# ---------------------------------------------------------------------------

def _key_from_base(base: int, deltas: list[int]) -> str:
    return "".join(chr(97 + (base + delta) % 26) for delta in deltas)


def bruteforce_base_keys(ciphertext: str, deltas: list[int]) -> list[dict[str, object]]:
    """Перебирает все 26 ключей, согласованных с относительными сдвигами.

    Ключ-кандидат для base = K_0: K_j = (base + deltas[j]) mod 26.
    Возвращает все 26 кандидатов, отсортированных по убыванию тетраграммной
    оценки расшифрованного текста.
    """
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    if not deltas or deltas[0] % 26 != 0:
        raise ValueError("deltas[0] должен быть равен 0")

    candidates: list[dict[str, object]] = []
    for base in range(26):
        key = _key_from_base(base, deltas)
        plaintext = vigenere_decrypt(cipher, key)
        score = quadgram_score(plaintext)
        candidates.append({
            "base": chr(97 + base),
            "key": key,
            "plaintext": plaintext,
            "score": score,
        })
    candidates.sort(key=lambda item: float(item["score"]), reverse=True)
    return candidates


def vigenere_crack(ciphertext: str, max_key_length: int = 20) -> dict[str, object]:
    """Криптоанализ шифра Виженера.

    Возвращает словарь:
      key               — восстановленный ключ;
      plaintext         — расшифрованный текст;
      key_length        — оценённая длина ключа;
      deltas            — относительные сдвиги (K_j - K_0) mod 26;
      ic_by_length      — средние IC для длин 1..max_key_length;
      base_key_scores   — оценки всех 26 ключей-кандидатов (base -> score);
      best_candidates   — первые 5 кандидатов (словари base/key/score/plaintext);
      candidates_tested — число перебранных ключей (26).
    """
    cipher = normalize_text(ciphertext)
    if not cipher:
        raise ValueError("Шифротекст не содержит латинских букв")
    ics = ic_by_key_length(cipher, max_key_length)
    key_length = estimate_key_length(cipher, max_key_length)
    deltas = recover_vigenere_relative_shifts(cipher, key_length)
    candidates = bruteforce_base_keys(cipher, deltas)

    base_key_scores: dict[str, float] = {}
    for candidate in candidates:
        base_key_scores[str(candidate["base"])] = float(candidate["score"])

    best = candidates[0]
    return {
        "key": best["key"],
        "plaintext": best["plaintext"],
        "key_length": key_length,
        "deltas": deltas,
        "ic_by_length": ics,
        "base_key_scores": base_key_scores,
        "best_candidates": candidates[:5],
        "candidates_tested": len(candidates),
    }
