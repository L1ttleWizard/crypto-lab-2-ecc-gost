# -*- coding: utf-8 -*-
"""
ЭЦП по ГОСТ Р 34.10-2012 на эллиптической кривой.
"""
from point_ops import point_add, point_mul, mod_inv


def gost_sign(h, A, n, q, G, k, xA):
    """
    Формирование подписи ГОСТ Р 34.10-2012.

      h  — значение хэш-функции
      A  — параметр эллиптической кривой y^2 = x^3 + A*x + B (mod n)
      n  — модуль кривой
      q  — порядок подгруппы точек кривой
      G  — точка-генератор подгруппы
      k  — случайное число отправителя, 1 <= k <= q-1
      xA — закрытый ключ отправителя, 1 <= xA <= q-1

    Возвращает кортеж (Y, r, s):
      Y      — открытый ключ Y = xA * G
      (r, s) — собственно цифровая подпись.
    """
    # Открытый ключ
    Y = point_mul(xA, G, A, n)

    # 1) e = h mod q; если e = 0, то e = 1
    e = h % q
    if e == 0:
        e = 1

    # 2) C = k * G; r = xC mod q
    C = point_mul(k, G, A, n)
    r = C[0] % q

    # 3) s = (r * xA + k * e) mod q
    s = (r * xA + k * e) % q

    return Y, r, s


def gost_verify(h, A, n, q, G, Y, r, s):
    """
    Проверка подписи ГОСТ Р 34.10-2012.

    Возвращает 1, если подпись верна, иначе 0.
    """
    # Проверка диапазона
    if not (0 < r < q and 0 < s < q):
        return 0

    # 1) e = h mod q (e = 1, если 0)
    e = h % q
    if e == 0:
        e = 1

    # 2) v = e^(-1) mod q
    v = mod_inv(e, q)

    # 3) z1 = s * v mod q, z2 = -r * v mod q
    z1 = (s * v) % q
    z2 = (-r * v) % q

    # 4) C = z1 * G + z2 * Y; R = xC mod q
    P1 = point_mul(z1, G, A, n)
    P2 = point_mul(z2, Y, A, n)
    C = point_add(P1, P2, A, n)
    if C is None:
        return 0
    R = C[0] % q

    # 5) R == r ?
    return 1 if R == r else 0
