# -*- coding: utf-8 -*-
"""
Операции над точками эллиптической кривой y^2 = x^3 + A*x + B (mod n).
"""


def mod_inv(a, m):
    """Мультипликативное обратное a по модулю m (расширенный алгоритм Евклида)."""
    a = a % m
    g, x, _ = ext_gcd(a, m)
    if g != 1:
        raise ValueError("Обратного элемента не существует: gcd(%d, %d) = %d" % (a, m, g))
    return x % m


def ext_gcd(a, b):
    if b == 0:
        return a, 1, 0
    g, x1, y1 = ext_gcd(b, a % b)
    return g, y1, x1 - (a // b) * y1


def point_add(P, Q, A, n):
    """
    Сложение двух точек P, Q эллиптической кривой y^2 = x^3 + A*x + B (mod n).
    P, Q — точки в виде кортежей (x, y) или None (точка в бесконечности O).
    """
    if P is None:
        return Q
    if Q is None:
        return P

    x1, y1 = P
    x2, y2 = Q

    if x1 == x2 and (y1 + y2) % n == 0:
        return None  # P + (-P) = O

    if P != Q:
        lam = ((y2 - y1) * mod_inv(x2 - x1, n)) % n
    else:
        lam = ((3 * x1 * x1 + A) * mod_inv(2 * y1, n)) % n

    x3 = (lam * lam - x1 - x2) % n
    y3 = (lam * (x1 - x3) - y1) % n
    return (x3, y3)


def point_mul(k, P, A, n):
    """
    Умножение точки P на целое число k:
    k * P = P + P + ... + P (k раз).
    Реализовано через алгоритм «удвоение–сложение» (double-and-add).
    """
    if k % n == 0 or P is None:
        return None
    if k < 0:
        return point_mul(-k, (P[0], (-P[1]) % n), A, n)

    R = None       # точка в бесконечности O
    Q = P
    while k > 0:
        if k & 1:
            R = point_add(R, Q, A, n)
        Q = point_add(Q, Q, A, n)
        k >>= 1
    return R


if __name__ == "__main__":
    # Самопроверка по примерам из методички (п. 3.1)
    A, n = 3, 41
    print("Сложение точек (A=%d, n=%d):" % (A, n))
    print("  P1+Q1 =", point_add((37, 7),  (37, 34), A, n), "ожидается (6, 21) либо O")
    print("  P2+Q2 =", point_add((2, 4),   (28, 29), A, n), "ожидается (32, 5)")
    print("  P3+Q3 =", point_add((4, 23),  (17, 28), A, n), "ожидается (25, 32)")

    print("\nУмножение точки на число (A=%d, n=%d):" % (A, n))
    print("  5*(8,13)  =", point_mul(5,  (8, 13),  A, n), "ожидается (33, 9)")
    print("  18*(28,12)=", point_mul(18, (28, 12), A, n), "ожидается (24, 9)")
    print("  29*(23,15)=", point_mul(29, (23, 15), A, n), "ожидается (16, 13)")
