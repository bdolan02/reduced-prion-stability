"""Independent high-side check for t >= 3, with 1/11 <= a <= 1/10.
Use python3 -I -B high_review_tail.py. Integer arithmetic except for exact fractions.
"""

from math import isqrt
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

S = 10**14
S2 = S * S
S3 = S * S2


def ceil(a, b):
    assert b > 0
    return -(-a // b)


def up(r):
    return ceil(S * r.numerator, r.denominator)


def down(r):
    return S * r.numerator // r.denominator


def root(n):
    return 1 + isqrt(n - 1) if n else 0


@lru_cache(65536)
def integrals(X, w, N):
    # Weighted chord sums against v dv for I1 and I2. If w=1,
    # ordinary trapezoids suffice for x/(1-Xv) and I2 vanishes.
    assert 0 <= X < S and 0 <= w <= S
    x, u = S - X, S - w
    cap = root(S * x)
    if not u:
        T = sum(
            (1 if i in (0, N) else 2) * ceil(x * N * S, S * N - X * i)
            for i in range(N + 1)
        )
        return min(cap, ceil(T, 2 * N)), 0
    k = x * S2 * N * N
    a = b = 0
    for i in range(N + 1):
        weight = 1 if i == 0 else 3 * N - 1 if i == N else 6 * i
        m = k * weight
        h = u * N + w * i
        den = (S * N - X * i) * h
        a += ceil(m, den)
        b += ceil(m * u * N, den * h)
    return min(cap, ceil(a, 6 * N * N)), min(cap, root(S * u), ceil(b, 6 * N * N))


def tail():
    assert Q(86, 21) + Q(11, 80) > 4
    assert 2 * Q(3 - 1, 3 + 1) >= 1
    stack = [(0, S, 0, S)]
    count = area = 0
    while stack:
        X, U, w, W = stack.pop()
        n = 24 if max(U - X, W - w) > S // 32 else 96
        A = integrals(X, W, n)[0] + 10 * integrals(X, w, n)[1]
        L = A + 12 * S
        E = 12 * S3 // (11 * W * U)
        if A <= S or 4 * (S - U) * L * E > S * (A - S) * (4 * E + L):
            count += 1
            area += (U - X) * (W - w)
            continue
        if count > 50000 or max(U - X, W - w) < S // 100000:
            raise ArithmeticError((X, U, w, W))
        if U - X >= W - w:
            h = (X + U) // 2
            stack.extend([(X, h, w, W), (h, U, w, W)])
        else:
            h = (w + W) // 2
            stack.extend([(X, U, w, h), (X, U, h, W)])
    assert area == S2
    print("Tail t>=3", count, flush=True)


if __name__ == "__main__":
    tail()
