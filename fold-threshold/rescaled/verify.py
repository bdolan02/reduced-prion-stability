"""Recalculate the upper interval using time multiplied by 1+mK."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import runpy
import subprocess
import sys

if not __debug__:
    raise SystemExit("use Python with assertions enabled")

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
PRIOR = BASE/'upper-strip'/'rescaled'
JOBS = [(k, i) for k in range(2) for i in range(10)]


def check_inputs():
    inputs = (HERE.parent/'inputs.sha256').read_text().splitlines()
    assert len(inputs) == 24
    for line in inputs:
        digest, name = line.split()
        assert sha256((BASE/name).read_bytes()).hexdigest() == digest, name
    runpy.run_path(str(PRIOR/'verify.py'))['scalar']()
    result = subprocess.check_output([sys.executable, '-I', '-B', HERE.parent/'bounds.py'])
    assert result == (HERE.parent/'bounds.txt').read_bytes()
    earlier = (PRIOR/'dynamics.hpp').read_text().split('inline void transport(')[0]
    assert (HERE/'dynamics.hpp').read_text().startswith(earlier)
    code = (HERE/'recheck.cpp').read_text()
    for name, expected in [('heights', [-52, -8, 9, 128]),
                           ('borders8', [-5, 8, 16, 24, 32, 40, 48, 72]),
                           ('lines', [-84,-76,-70,-66,-64,-62,-60,-56,-52,-48,-40])]:
        data, = re.findall(name+r'\[\]=\{([^}]+)\}', code)
        assert list(map(int, data.split(','))) == expected
    assert F(1061,32)-F(65,2) == F(21,32)
    assert 'q0=65*(scale/2),q1=1061*(scale/32)' in code
    assert 160*2**44 < 2**53 and 44 >= 38+5+1
    print("PASS pinned inputs, time-majorant coefficients, bounds and grids", flush=True)


def parse(job, line):
    tag, *nums = line.decode('ascii').split()
    assert tag == 'PASS' and len(nums) == 20 and all(x.isdecimal() for x in nums)
    k, i, leaves, attempts, depth, splits, *codes = map(int, nums)
    assert (k,i) == job and 0 < leaves == splits+1 == sum(codes)
    assert depth <= 38 and leaves <= 2**depth and attempts <= 100000000
    assert codes[6] == 0
    if k == 0:
        assert codes[12:] == [0, 0]
        if i >= 7:
            assert codes[0] == 0 and not any(codes[9:])
        else:
            assert codes[8] == 0 and (i <= 2 or not any(codes[9:]))
    else:
        assert codes[8] == 0
    return leaves, attempts, depth, codes


def run(folder, workers):
    check_inputs()
    for name in ['criteria.hpp', 'cubic.hpp']:
        (folder/name).write_bytes((PRIOR/name).read_bytes())
    for name in ['dynamics.hpp', 'recheck.cpp', 'extra.hpp']:
        (folder/name).write_bytes((HERE/name).read_bytes())
    binary = folder/'recheck'
    subprocess.run([os.environ.get('CXX','c++'), '-std=c++20', '-O3', '-Wall', '-Wextra',
                    '-fno-fast-math', '-ffp-contract=off', 'recheck.cpp', '-o', binary],
                   cwd=folder, check=True)

    def one(job):
        line = subprocess.check_output([binary, *map(str, job)], cwd=folder)
        assert line.endswith(b'\n') and line.count(b'\n') == 1
        result = parse(job, line)
        print('PASS', *job, result[0], 'leaves', flush=True)
        return job, (line, result)

    order = [(k, i) for i in (3, 8, 2, 1, 4, 9, 0, 5, 6, 7) for k in range(2)]
    assert sorted(order) == JOBS
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = dict(pool.map(one, order))
    data = b''.join(rows[j][0] for j in JOBS)
    assert data == (HERE/'cover.txt').read_bytes(), 'transcript'
    for k, label in enumerate(('outer','marked')):
        group = [rows[k,i][1] for i in range(10)]
        leaves, steps, depth, stats = zip(*group)
        print(f'PASS {label}, {sum(leaves)} leaves, {sum(steps)} step attempts, '
              f'greatest depth {max(depth)}, codes', *map(sum, zip(*stats)))
    print('Rescaled transcript reproduced', sha256(data).hexdigest())


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1, choices=(1, 2, 3))
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        run(Path(tmp).resolve(), args.jobs)
