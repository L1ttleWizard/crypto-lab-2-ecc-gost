# -*- coding: utf-8 -*-
"""
Шифрование и расшифрование текста по схеме Эль-Гамаля
на эллиптических кривых.
"""

from point_ops import point_add, point_mul, mod_inv


# Соответствие букв русского алфавита числам (п.3.2, табл.1).
ALPHABET = "абвгдежзийклмнопрстуфхцчшщъыьэюя"
LETTER_TO_NUM = {ch: i + 1 for i, ch in enumerate(ALPHABET)}
LETTER_TO_NUM[" "] = 33
LETTER_TO_NUM["-"] = 35
LETTER_TO_NUM[","] = 34

NUM_TO_LETTER = {v: k for k, v in LETTER_TO_NUM.items()}


def text_to_nums(text):
    """Перевод текста в массив чисел согласно табл. 1."""
    text = text.lower().replace("ё", "е")
    return [LETTER_TO_NUM[ch] for ch in text]


def nums_to_text(nums):
    """Обратный перевод массива чисел в текст."""
    return "".join(NUM_TO_LETTER[n] for n in nums)


def elgamal_encrypt(text, A, n, P, Q, k_list):
    """
    Шифрование текста алгоритмом Эль-Гамаля.
      text   — шифруемый текст (русские буквы, пробелы, запятые, тире)
      A, n   — параметр и модуль эллиптической кривой
      P, Q   — точка-генератор и открытый ключ (точки кривой)
      k_list — массив случайных чисел k_i (длиной с текст)
    Возвращает: список кортежей (Pk_i, c_i).
    """
    nums = text_to_nums(text)
    assert len(k_list) >= len(nums), "Не хватает случайных чисел"
    cipher = []
    for t, k in zip(nums, k_list):
        Pk = point_mul(k, P, A, n)   # Pk = k*P
        Qk = point_mul(k, Q, A, n)   # Qk = k*Q
        c = (t * Qk[0]) % n
        cipher.append((Pk, c))
    return cipher


def elgamal_decrypt(cipher_xpk, cipher_ypk, cipher_c, d, A, n):
    """
    Расшифрование по Эль-Гамалю.
      cipher_xpk, cipher_ypk — массивы координат точек Pk_i = k_i*P
      cipher_c               — массив чисел c_i
      d                      — закрытый ключ получателя
      A, n                   — параметр и модуль эллиптической кривой
    Возвращает: расшифрованный текст.
    """
    nums = []
    chars = []
    for x, y, c in zip(cipher_xpk, cipher_ypk, cipher_c):
        D = point_mul(d, (x, y), A, n)            # D = d * Pk
        if D is None:
            # d*Pk = O — расшифрование данного символа невозможно
            # (порядок точки Pk делит d). Метим как '?'.
            nums.append(None)
            chars.append("?")
            continue
        xd_inv = mod_inv(D[0], n)
        t = (c * xd_inv) % n
        nums.append(t)
        chars.append(NUM_TO_LETTER.get(t, "?"))
    return "".join(chars), nums
