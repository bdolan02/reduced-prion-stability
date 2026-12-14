"""Check the same interval with a different time variable. No network or cached boxes."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

if not __debug__:
    raise SystemExit("Use Python with assertions enabled")

HERE = Path(__file__).resolve().parent
MAIN = HERE.parent
JOBS = [(i, j) for i in range(4) for j in range(9)]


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
    low, high = F(1, 10000), F(71, 320000)
    log2 = 2*sum(F(1, (2*j+1)*3**(2*j+1)) for j in range(4))
    assert 16384*(1-log2) < 5028 and 8*log2 > F('5.54')
    x = F(341, 40)
    assert sum(x**j/factorial(j) for j in range(2, 22)) > 5029
    assert x < F('8.53125') and x+F('5.57') < F('14.1')
    assert sum(F('5.57')**j/factorial(j) for j in range(13)) > 257
    assert exp_hi(high*F('14.1')) < F('1.02')
    t = F('.31')
    assert t**2/4-t**4/96 > F('1.02')*high*F('14.1')**2/2
    assert t-F('5.54') < F('-5.2') < F('-5.1875')
    assert low*502**2/2+low**2*502**3/6 > F('12.8')
    assert high < F(1, 4400)
    assert exp_hi('.5') < F('1.66') and 2*(exp_hi('.5')-1) < F('1.41')
    assert exp_hi(3) < F('21.5') and exp_hi(1)/24 < F('.12')
    for r, c in [(F('.5'), F('.041')), (F(3), F('.145'))]:
        a = (r+F(1, 2))/4400
        assert 128*exp_hi(F(1, 4)+a)*a < c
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
    assert depth <= 38 and leaves <= 2**depth and steps <= 90_000_000
    assert codes[6] == 0
    if 4 <= j <= 7:
        assert codes[0] == codes[9] == 0
    else:
        assert codes[8] == 0 and (j in [0, 1, 8] or codes[9] == 0)
    return leaves, steps, depth, codes[9]


def summarize(data):
    lines = data.splitlines()
    assert len(lines) == len(JOBS) == 36
    results = [inspect(job, line) for job, line in zip(JOBS, lines)]
    leaves, steps, depth, transfers = zip(*results)
    print(f"36 roots, {sum(leaves)} leaves, {sum(steps)} attempted steps, "
          f"maximum depth {max(depth)}, {sum(transfers)} transfers")
    print("Transcript SHA-256", sha256(data).hexdigest())


def execute(folder, workers):
    scalar()
    for name in ["bounds.py", "levels.hpp"]:
        (folder/name).write_bytes((MAIN/name).read_bytes())
    out = subprocess.check_output([sys.executable, "-I", "-B", "bounds.py"], cwd=folder)
    assert out == (MAIN/"bounds.txt").read_bytes()
    print("Shared scalar comparisons agreed", flush=True)
    for name in ["cubic.hpp", "dynamics.hpp", "recheck.cpp"]:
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

    order = [(i, j) for j in [3, 6, 0, 2, 5, 1, 7, 4, 8] for i in [3, 2, 1, 0]]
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

