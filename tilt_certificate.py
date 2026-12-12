"""Exact estimates for x < 1, y >= 1, D <= x and the profile boundaries.
Read high_rows.txt in the same directory. No external dependencies.
"""

import ast
from fractions import Fraction as R
from pathlib import Path

root = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions")


def log_lower(t):
    v = (t - 1) / (t + 1)
    return 2 * (v + v**3 / 3 + v**5 / 5)


def check(data):
    a, b, l, h, c, M, *values = data
    assert 0 <= a < b <= 1000 and 0 <= l and (l < h or h == 0)
    assert 35000 <= c <= 70000 and 0 < M < 10000
    assert len(values) <= 301 and values[0] == values[-1] == min(values) == 0
    c, M = R(c, 10000), R(M, 10000)
    cert = []
    for i, (p, r) in enumerate(zip(values, values[1:])):
        if max(p, r) == 0:
            continue
        assert l > 0 and b <= 250 and i > 0
        P = R(max(p, r), 10000)
        t = 1 + R(i, 100)
        u = t + R(1, 100)
        q = u * max(0, r - p) / 1300
        H = q / M + P / (4 * l * M * M)
        assert H < 1
        J = 13 * log_lower(t)
        g = c * t * log_lower(u) / (u**13 - 1)
        D = 4 / (1 + t**3 + t**6 + t**9)
        for j in range(12):
            X, U = j * M / 12, (j + 1) * M / 12
            L = P * (u**13 - 1) * (1 - X) / (4 * l * M**3)
            B = 1 - D / (1 + l * X * g) + J * l * g / (1 + l * U * g)
            assert L < B, (a, l, i, j, float(L), float(B))
            cert.append((H, L / B))
    return cert


def read_profiles():
    rows = [
        list(map(int, line.split()))
        for line in (root / "high_rows.txt").read_text().splitlines()
    ]
    prev = (0, 0, 0)
    for a, b, l, h, *_ in rows:
        if prev[2] == 0:
            assert prev[1] == a and l == 0
        else:
            assert prev == (a, b, l)
        prev = (a, b, h)
    assert prev[1:] == (1000, 0)
    return rows


def joins(rows):
    tree = ast.parse((root / "low_thirteenth.py").read_text())
    low = next(
        ast.literal_eval(v.value)
        for v in tree.body
        if isinstance(v, ast.Assign) and getattr(v.targets[0], "id", None) == "ROWS"
    )
    n = 0
    # The low checker separately verifies its partition.
    for a, b, l, h, c, *_ in rows:
        for A, B, L, H, p in low:
            if a < B and A < b and (not h or L < h) and (not H or l < H):
                assert c == p[-1]
                n += 1
    return n


if __name__ == "__main__":
    rows = read_profiles()
    pairs = [pair for line in rows for pair in check(line)]
    print("High profiles", len(rows), "join cells", joins(rows))
    print("Active segments", len(pairs) // 12, "rectangles", len(pairs))
    for i in range(2):
        v = max(p[i] for p in pairs)
        print(
            "Strict upper bound on cost ratio",
            i + 1,
            "in thousandths",
            int(v * 1000) + 1,
        )
