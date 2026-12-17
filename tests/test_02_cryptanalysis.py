"""Задание 2. Криптоанализ простой подстановки и шифра Виженера."""

from __future__ import annotations

import pytest

pytestmark = pytest.mark.unit


@pytest.fixture(scope="module")
def t2(task_loader):
    return task_loader(2)


@pytest.fixture(scope="module")
def demo_plaintext(t2, text_data):
    return text_data("2_cryptanalysis/demo_plaintext.txt", encoding="ascii").strip()


@pytest.fixture(scope="module")
def substitution_key():
    return "qwertyuiopasdfghjklzxcvbnm"


@pytest.fixture(scope="module")
def substitution_ciphertext(t2, demo_plaintext, substitution_key):
    return t2.substitution_encrypt(demo_plaintext, substitution_key)


@pytest.fixture(scope="module")
def vigenere_key():
    return "cryptography"


@pytest.fixture(scope="module")
def vigenere_ciphertext(t2, demo_plaintext, vigenere_key):
    return t2.vigenere_encrypt(demo_plaintext, vigenere_key)


def test_demo_plaintext_is_1000_lowercase_letters(demo_plaintext):
    assert len(demo_plaintext) == 1000
    assert demo_plaintext.isascii() and demo_plaintext.isalpha() and demo_plaintext.islower()


def test_quadgram_table_loaded_from_data_file(t2, text_data):
    raw = text_data("2_cryptanalysis/quadgrams.txt", encoding="ascii")
    lines = raw.splitlines()
    assert len(lines) == 2000
    assert len(t2._QUADGRAMS) == 2000
    gram, score = lines[0].split()
    assert len(gram) == 4
    assert t2._QUADGRAMS[gram] == pytest.approx(float(score))
    assert t2._QUADGRAM_FLOOR == pytest.approx(min(t2._QUADGRAMS.values()) - 0.5)


@pytest.mark.parametrize(
    ("source", "expected"),
    [
        ("Hello, World! 123 — Привет!", "helloworld"),
        ("ABC xyz", "abcxyz"),
        ("", ""),
        ("---123!!!", ""),
        ("a_b-c", "abc"),
    ],
)
def test_normalize_text(t2, source, expected):
    assert t2.normalize_text(source) == expected


def test_letter_frequency(t2):
    empty = t2.letter_frequency("123!")
    assert set(empty) == set(t2.ALPHABET)
    assert all(value == 0.0 for value in empty.values())

    frequencies = t2.letter_frequency("aaab")
    assert frequencies["a"] == pytest.approx(0.75)
    assert frequencies["b"] == pytest.approx(0.25)
    assert sum(frequencies.values()) == pytest.approx(1.0)


def test_quadgram_score(t2):
    english = "thequickbrownfoxjumpsoverthelazydog"
    random_like = "qzxvbnmplkjhgfdsawertyuiop"
    english_average = t2.quadgram_score(english) / (len(english) - 3)
    random_average = t2.quadgram_score(random_like) / (len(random_like) - 3)
    assert english_average > random_average
    assert t2.quadgram_score("abc") == 0.0


@pytest.mark.parametrize(
    "bad_key",
    ["", "abc", "a" * 26, "abcdefghijklmnopqrstuvwxy1", "abcdefghijklmnopqrstuvwxy"],
)
def test_substitution_rejects_bad_keys(t2, bad_key):
    with pytest.raises(ValueError):
        t2.substitution_encrypt("abc", bad_key)
    with pytest.raises(ValueError):
        t2.substitution_decrypt("abc", bad_key)


def test_substitution_known_shift_and_case_insensitive_key(t2):
    key = "BCDEFGHIJKLMNOPQRSTUVWXYZA"
    ciphertext = t2.substitution_encrypt("Abc, xyz!", key)
    assert ciphertext == "bcdyza"
    assert t2.substitution_decrypt(ciphertext, key) == "abcxyz"


def test_substitution_roundtrip_on_demo_text(
    t2, demo_plaintext, substitution_key, substitution_ciphertext
):
    assert len(substitution_ciphertext) == len(demo_plaintext)
    assert substitution_ciphertext != demo_plaintext
    assert t2.substitution_decrypt(substitution_ciphertext, substitution_key) == demo_plaintext


@pytest.mark.slow
@pytest.mark.integration
def test_frequency_analysis_recovers_substitution(
    t2, demo_plaintext, substitution_ciphertext
):
    recovered_key = t2.frequency_analysis_attack(substitution_ciphertext)
    assert len(recovered_key) == 26
    assert sorted(recovered_key) == list(t2.ALPHABET)
    recovered_plaintext = t2.substitution_decrypt(substitution_ciphertext, recovered_key)
    assert recovered_plaintext == demo_plaintext


def test_frequency_analysis_rejects_bad_input(t2):
    with pytest.raises(ValueError):
        t2.frequency_analysis_attack("12345")
    with pytest.raises(ValueError):
        t2.frequency_analysis_attack("abc", restarts=0)


@pytest.mark.parametrize(
    ("plaintext", "key", "expected"),
    [
        ("ATTACK AT DAWN!", "LEMON", "lxfopvefrnhr"),
        ("attack at dawn!", "lemon", "lxfopvefrnhr"),
        ("abcxyz", "a", "abcxyz"),
    ],
)
def test_vigenere_known_vectors(t2, plaintext, key, expected):
    ciphertext = t2.vigenere_encrypt(plaintext, key)
    assert ciphertext == expected
    assert t2.vigenere_decrypt(ciphertext, key) == t2.normalize_text(plaintext)


def test_vigenere_full_alphabet_with_key_abc(t2):
    plaintext = t2.ALPHABET
    expected = "".join(
        chr(97 + (index + index % 3) % 26) for index in range(26)
    )
    ciphertext = t2.vigenere_encrypt(plaintext, "abc")
    assert ciphertext == expected
    assert t2.vigenere_decrypt(ciphertext, "abc") == plaintext


@pytest.mark.parametrize("key", ["key", "cryptography", "abc", "Z"])
def test_vigenere_roundtrip(t2, demo_plaintext, key):
    ciphertext = t2.vigenere_encrypt(demo_plaintext, key)
    assert t2.vigenere_decrypt(ciphertext, key) == demo_plaintext


def test_vigenere_rejects_empty_key(t2):
    with pytest.raises(ValueError):
        t2.vigenere_encrypt("abc", "123!")
    with pytest.raises(ValueError):
        t2.vigenere_decrypt("abc", "")


def test_index_of_coincidence_basics(t2, demo_plaintext):
    assert t2.index_of_coincidence("") == 0.0
    assert t2.index_of_coincidence("a") == 0.0
    assert t2.index_of_coincidence("aaaa") == pytest.approx(1.0)
    assert t2.index_of_coincidence("abcd") == pytest.approx(0.0)
    assert t2.index_of_coincidence(demo_plaintext) > t2.RANDOM_IC


def test_ic_by_key_length_and_estimate(t2, vigenere_ciphertext):
    ics = t2.ic_by_key_length(vigenere_ciphertext, max_key_length=20)
    assert sorted(ics) == list(range(1, 21))
    assert t2.estimate_key_length(vigenere_ciphertext, max_key_length=20) == 12

    constant_columns = t2.ic_by_key_length("abc" * 100, max_key_length=5)
    assert constant_columns[3] == pytest.approx(1.0)

    with pytest.raises(ValueError):
        t2.ic_by_key_length("12345")
    with pytest.raises(ValueError):
        t2.ic_by_key_length("abc", max_key_length=0)


def test_mutual_index_of_coincidence(t2, demo_plaintext):
    assert t2.mutual_index_of_coincidence("", "abc") == 0.0
    assert t2.mutual_index_of_coincidence("abc", "") == 0.0
    assert t2.mutual_index_of_coincidence("a" * 10, "b" * 10) == pytest.approx(0.0)

    plain_ic = t2.index_of_coincidence(demo_plaintext)
    expected_mic = (plain_ic * (len(demo_plaintext) - 1) + 1.0) / len(demo_plaintext)
    mutual = t2.mutual_index_of_coincidence(demo_plaintext, demo_plaintext)
    assert mutual == pytest.approx(expected_mic, abs=1e-12)


@pytest.mark.parametrize("delta", [0, 1, 5, 13, 25])
def test_relative_shift_recovers_known_shift(t2, demo_plaintext, delta):
    column = demo_plaintext[:500]
    shifted = "".join(
        chr(97 + (ord(ch) - 97 + delta) % 26) for ch in column
    )
    assert t2.relative_shift(column, shifted) == delta


def test_mutual_ic_by_shift_empty_columns(t2):
    assert t2.mutual_ic_by_shift("", "abc") == [0.0] * 26
    assert t2.mutual_ic_by_shift("abc", "") == [0.0] * 26


def test_recover_vigenere_relative_shifts(t2, vigenere_ciphertext, vigenere_key):
    shifts = t2.recover_vigenere_relative_shifts(vigenere_ciphertext, len(vigenere_key))
    expected = [0] + [
        (ord(key_ch) - ord(vigenere_key[0])) % 26 for key_ch in vigenere_key[1:]
    ]
    assert shifts == expected
    assert shifts[0] == 0

    with pytest.raises(ValueError):
        t2.recover_vigenere_relative_shifts("", 3)
    with pytest.raises(ValueError):
        t2.recover_vigenere_relative_shifts("abc", 0)
    with pytest.raises(ValueError):
        t2.recover_vigenere_relative_shifts("abc", 4)


def test_bruteforce_base_keys(t2, demo_plaintext, vigenere_ciphertext, vigenere_key):
    shifts = t2.recover_vigenere_relative_shifts(vigenere_ciphertext, len(vigenere_key))
    candidates = t2.bruteforce_base_keys(vigenere_ciphertext, shifts)
    assert len(candidates) == 26
    assert {item["base"] for item in candidates} == set(t2.ALPHABET)
    scores = [float(item["score"]) for item in candidates]
    assert scores == sorted(scores, reverse=True)
    assert candidates[0]["key"] == vigenere_key
    assert candidates[0]["plaintext"] == demo_plaintext
    for item in candidates:
        assert len(item["key"]) == len(vigenere_key)
        assert item["key"][0] == item["base"]
        assert t2.vigenere_decrypt(vigenere_ciphertext, item["key"]) == item["plaintext"]

    with pytest.raises(ValueError):
        t2.bruteforce_base_keys("", shifts)
    with pytest.raises(ValueError):
        t2.bruteforce_base_keys(vigenere_ciphertext, [1, 2])
    with pytest.raises(ValueError):
        t2.bruteforce_base_keys(vigenere_ciphertext, [])


@pytest.mark.integration
def test_vigenere_crack_pipeline(t2, demo_plaintext, vigenere_ciphertext, vigenere_key):
    result = t2.vigenere_crack(vigenere_ciphertext, max_key_length=20)
    assert result["key_length"] == len(vigenere_key) == 12
    assert result["key"] == vigenere_key
    assert result["plaintext"] == demo_plaintext
    assert result["candidates_tested"] == 26
    assert result["deltas"][0] == 0
    assert len(result["deltas"]) == 12
    assert len(result["ic_by_length"]) == 20
    assert len(result["base_key_scores"]) == 26
    assert len(result["best_candidates"]) == 5
    assert result["best_candidates"][0]["key"] == vigenere_key


def test_vigenere_crack_rejects_empty_ciphertext(t2):
    with pytest.raises(ValueError):
        t2.vigenere_crack("12345")
