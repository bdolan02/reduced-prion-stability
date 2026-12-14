"""Check the same interval with a different time variable. No network or cached boxes."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import subprocess
import sys

if not __debug__:
    raise SystemExit("Use Python with assertions enabled")

HERE = Path(__file__).resolve().parent
JOBS = [(i, j) for i in range(1) for j in range(10)]


def exp_hi(x):
    x = F(x)
    assert 0 <= x <= 3
    a = b = F(1)
    for n in range(1, 65):
        b *= x/n
        a += b
    return a+b*x/65/(1-x/66)


def scalar():
    # Analytic upper bound and coordinate comparison used in this variant.
    low, high = F(1, 1250), F(13, 16000)
    assert F('.00079') < low < high < F('.000829') < F(1, 1200)
    assert 40000*high == F(65, 2) and 40000*low == 32
    c = -F(79, 16)
    assert low*142**2/2+low**2*142**3/6 > (76*(c+18)+52*F(17, 16))/128
    log2 = 2*sum(F(1, (2*j+1)*3**(2*j+1)) for j in range(6))
    assert 16384*(1-log2) < 5028 and 8*log2 > F('5.545')
    assert sum(F(16384,i)*F(76,128)**i for i in range(2,65)) > 5028

    def lower(x):
        x = F(x)
        return sum(x**j/factorial(j) for j in range(145))

    assert lower('8.525') > F('9.525')+5029
    assert lower('.625')*140 > 257 and F(3, 4000) <= low
    assert exp_hi(3)-4 < 17-F(128,500)
    assert lower('5.55') > 257 and F('8.53125')+F('5.55') < F('14.1')
    assert exp_hi(F('.000829')*F('14.1')) < F('1.02')
    t = F('.6')
    assert t**2/4-t**4/96 > F('1.02')*F('.000829')*F('14.1')**2/2
    assert t-8*log2 < c
    assert lower(-c) > F(32768,236) > 64 and 1+256/lower(-c) < lower(F(17,16))
    assert 128*exp_hi(30*F('.000829')) < 132
    assert lower('.695') > 2 and F('1.39') < F(89,64)
    assert exp_hi('.5') < F('1.66') and 2*(exp_hi('.5')-1) < F('1.41')
    assert exp_hi(1)/24 < F('.12')
    assert 128*exp_hi(F(1,4)+F('72.5')*F('.000829')) < 179
    dyn = (HERE/'dynamics.hpp').read_text()
    rows = re.findall(r'if\(x<=(-\d+)\)\{s=([^;]+);c=([^;]+);\}', dyn)
    assert len(rows) == 6
    for x, s, cap in rows:
        assert 0 < F(s) <= 72 and lower(-F(x)-F(s))*F(cap) > 1
    cpp = (HERE/'recheck.cpp').read_text()
    grids = [('q8', [256,260]),
             ('borders8', [-5,8,16,24,32,40,48,72]), ('heights', [-52,-8,9,128])]
    for name, values in grids:
        digits, = re.findall(name+r'\[\]=\{([^}]+)\}', cpp)
        assert list(map(int, digits.split(','))) == values
    assert 160*2**42 < 2**53
    assert 128*exp_hi(F(1, 4))/4**15/factorial(15) < F('1e-18')
    assert sum(F(48**j, factorial(j)) for j in range(129)) > 1/F('2e-21')
    d = F(3, 8)
    u = F(1, 2**53)
    e = exp_hi(d)
    before = (2*u*(1+3*d)+d**19/factorial(19))*e+F('1e-300')
    after = (1+e*before)**128*(1+u)**127-1
    assert after < F('1e-12')
    Q, V, P = [1], [1], [1]
    for n in range(1, 14):
        Q.append(1+max(Q[i]+P[n-1-i] for i in range(n)))
        V.append(1+max(P[n-1], Q[n]))
        P.append(1+max(P[n-1], Q[n], V[n],
                       max(Q[i]+V[n-i] for i in range(n+1)),
                       max(Q[i]+Q[n-i] for i in range(n+1))))
    assert P[-1] == 66 and (1+F('1e-11'))**66 < F('1.000001')
    print("Rescaled arithmetic bounds passed", flush=True)


def inspect(job, line):
    tag, *strings = line.decode("ascii").split()
    assert tag == "PASS" and len(strings) == 16 and all(s.isdecimal() for s in strings)
    i, j, leaves, steps, depth, splits, *codes = map(int, strings)
    assert (i, j) == job and 0 < leaves == splits+1 == sum(codes)
    assert depth <= 38 and leaves <= 2**depth and steps <= 100_000_000
    assert codes[6] == 0
    if j >= 7:
        assert codes[0] == codes[9] == 0
    else:
        assert codes[8] == 0 and (j <= 2 or codes[9] == 0)
    return leaves, steps, depth, codes[9]


def summarize(data):
    lines = data.splitlines()
    assert len(lines) == len(JOBS) == 10
    results = [inspect(job, line) for job, line in zip(JOBS, lines)]
    leaves, steps, depth, transfers = zip(*results)
    print(f"10 roots, {sum(leaves)} leaves, {sum(steps)} attempted steps, "
          f"maximum depth {max(depth)}, {sum(transfers)} transfers")
    print("Transcript SHA-256", sha256(data).hexdigest())


def execute(folder, workers):
    scalar()
    for name in ["cubic.hpp", "dynamics.hpp", "criteria.hpp", "recheck.cpp"]:
        (folder/name).write_bytes((HERE/name).read_bytes())
    binary = folder/"recheck"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++20", "-O3", "-Wall",
                    "-Wextra", "-fno-fast-math", "-ffp-contract=off", "recheck.cpp",
                    "-o", binary], cwd=folder, check=True)

    def one(job):
        line = subprocess.check_output([binary, *map(str, job)], cwd=folder)
        assert line.count(b"\n") == 1 and line.endswith(b"\n")
        inspect(job, line)
        print(line.decode("ascii").strip(), flush=True)
        return job, line

    order = [(i, j) for j in [9, 2, 8, 3, 1, 4, 0, 5, 6, 7] for i in range(1)]
    assert sorted(order) == JOBS
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = dict(pool.map(one, order))
    return b"".join(rows[job] for job in JOBS)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, choices=range(1, 4))
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        data = execute(Path(tmp).resolve(), args.jobs)
    summarize(data)
    assert data == (HERE/"cover.txt").read_bytes()
    print("Rescaled transcript reproduced byte for byte")
