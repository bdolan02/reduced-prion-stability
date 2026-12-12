"""Exact rational checks for the added energy term on D <= x < 1, y >= 1.

Run with Python 3 and one argument, the plain-text high-side input table.
No other checker imports are needed. See low_review_tilt.md for the proof.
"""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions required")


def read(path):
    text = Path(path).read_bytes()
    print("input SHA256", sha256(text).hexdigest())
    lines = [tuple(map(int, s.split())) for s in text.splitlines() if s.strip()]
    assert lines
    stop = 0
    previous = None
    for row in lines:
        a, b, left, right, c, M, *psi = row
        assert 0 <= a < b <= 1000 and 0 <= left
        assert right == 0 or right > left
        if previous is None:
            assert left == 0 and a == stop
        else:
            assert previous == (a, b, left)
        previous = (a, b, right) if right else None
        stop = b
        assert c > 0 and 0 < M <= 10000
        assert psi and psi[0] == psi[-1] == 0 and min(psi) >= 0
        if left == 0:
            assert not any(psi)
    assert previous is None and stop == 1000
    return lines


def test(rows):
    n = active = tilted = 0
    first = second = (Q(0), -1, -1)
    for j, row in enumerate(rows):
        a, _, L, _, C, M0, *knots = row
        c, M, alpha = Q(C, 10000), Q(M0, 10000), Q(a, 1000)
        tilted += bool(any(knots))
        for i, (p, q) in enumerate(zip(knots, knots[1:])):
            n += 1
            if p == q == 0:
                continue
            active += 1
            assert L > 0
            l, T = Q(100 + i, 100), Q(101 + i, 100)
            psi = Q(max(p, q), 10000)
            slope = Q(q - p, 100)
            plus = T * max(slope, Q(0)) / 13
            A = plus / M + psi / (4 * L * M**2)
            # Bound H=(y-1)/U by the increasing logarithmic mean
            # and a lower bound on the first gamma correction.
            correction = 1 + 13 * alpha * (l - 1) / (l + 1)
            H = (T**13 - 1) * (T + 1) / (26 * (T - 1) * correction)
            B = psi * H * (13 * H / (c * l * L) + Q(1, 4)) / (4 * M**3 * L)
            assert 0 <= A < 1 and 0 <= B < 1, (j, i, A, B)
            first = max(first, (A, j, i))
            second = max(second, (B, j, i))
    print("rows", len(rows), "with nonzero correction", tilted)
    print("segments", n, "active", active, "zero", n - active)
    for name, (value, j, i) in [("first", first), ("second", second)]:
        print(name, "maximum", value, "row", j, "segment", i)
        bound = value.numerator * 10**6 // value.denominator + 1
        print(name, "strict upper bound", str(bound) + "/1000000")


if __name__ == "__main__":
    assert len(sys.argv) == 2
    test(read(sys.argv[1]))
