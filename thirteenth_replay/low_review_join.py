"""Check knot data and equality at y=1 over the full parameter grid.

Run python3 -IB low_review_join.py low_review.py high_rows.txt [low_thirteenth.py].
The low-side input(s) contain a literal ROWS assignment. Each nonempty line
of the high-side input begins with gamma and lambda endpoints, then 10000*F(1).
The high-side final lambda endpoint is encoded by zero.
"""

import ast
from collections import Counter
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions required")


def profiles(f):
    body = ast.parse(Path(f).read_text()).body
    nodes = [
        s.value
        for s in body
        if isinstance(s, ast.Assign)
        and isinstance(s.targets[0], ast.Name)
        and s.targets[0].id == "ROWS"
    ]
    assert len(nodes) == 1
    rows = ast.literal_eval(nodes[0])
    assert all(
        len(r) == 5
        and all(type(x) == int for x in (*r[:3], *r[-1]))
        and (r[3] is None or type(r[3]) == int)
        and len(r[-1]) == 33
        for r in rows
    )
    return tuple((*r[:4], tuple(r[-1])) for r in rows)


def match(low, high):
    for side in (low, high):
        assert all(
            0 <= k < K <= 1000 and l >= 0 and (not r or r > l) and e > 0
            for k, K, l, r, e in side
        )
    table = low + high
    exp = sorted({0, 1000} | {x for row in table for x in row[:2]})
    ratios = sorted({0} | {x for row in table for x in row[2:4] if x})
    ratios.append(None)
    count = 0
    for k, K in zip(exp, exp[1:]):
        for l, r in zip(ratios, ratios[1:]):

            def candidates(rows):
                return [
                    f
                    for a, b, c, d, f in rows
                    if a <= k
                    and b >= K
                    and c <= l
                    and (d is None or (r is not None and r <= d))
                ]

            p, q = candidates(low), candidates(high)
            assert len(p) == len(q) == 1 and p == q, (k, K, l, r, p, q)
            count += 1
    return count


rows = profiles(sys.argv[1])
if len(sys.argv) == 4:
    assert rows == profiles(sys.argv[3])
    print("Equal low-side profiles", len(rows), "knots", sum(len(r[-1]) for r in rows))
low = tuple((a, b, c, d, p[-1]) for a, b, c, d, p in rows)
high = []
for line in Path(sys.argv[2]).read_text().splitlines():
    if line.strip():
        a, b, c, d, e, *rest = map(int, line.split())
        assert d == 0 or d > c
        assert len(rest) >= 2 and rest[1] == 0  # First knot of the added term.
        high.append((a, b, c, d or None, e))
print(
    "Low rows",
    len(low),
    "high rows",
    len(high),
    "matching closed cells",
    match(low, tuple(high)),
)
print("Low rows per exponent interval")
for (k, K), n in sorted(Counter(row[:2] for row in low).items()):
    print(k, K, n)
