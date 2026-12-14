"""Rebuild all five primary covers and check the joins for 0 < gamma <= 1/1250."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import subprocess
import sys

if not __debug__:
    raise SystemExit('assertions required')

HERE = Path(__file__).resolve().parent
NEW = 'lower-gap'
PREVIOUS = ('ten-thousand', 'lower-extension', 'lower-band', 'first-loss')
PROGRAM = [sys.executable, '-I', '-B']


def prepare(base):
    # Only these 55 files from the previous revision may enter the build.
    entries = (HERE/'previous.sha256').read_text().splitlines()
    assert len(entries) == 55
    for entry in entries:
        digest, name = entry.split()
        assert re.fullmatch(r'[a-z-]+/[A-Za-z0-9_.$-]+', name)
        data = (HERE.parent/name).read_bytes()
        assert sha256(data).hexdigest() == digest, name
        path = base/name
        path.parent.mkdir(exist_ok=True)
        with path.open('xb') as stream:
            stream.write(data)
    (base/NEW).mkdir()
    for name in ('verify.py', 'inputs.sha256', 'advance.hpp', 'dynamic.hpp', 'cover.cpp',
                 'bounds.py', 'bounds.txt', 'cover.txt', 'rate.py', 'rate.txt'):
        (base/NEW/name).write_bytes((HERE/name).read_bytes())
    print('PASS 55 pinned prior inputs', flush=True)


def exact(folder, stem):
    data = subprocess.check_output([*PROGRAM, stem+'.py'], cwd=folder)
    assert data == (folder/(stem+'.txt')).read_bytes(), stem
    print('PASS', folder.name, stem, flush=True)


def run(base, name, workers):
    print('Starting', name, 'with', workers, 'worker(s)', flush=True)
    here = base/name
    if name == 'first-loss':
        # Global cover only. The separate local fold passage is not a premise.
        assert workers == 1
        for stem in ('trap', 'bounds'):
            exact(here, stem)
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++20', '-O3', '-Wall',
                        '-Wextra', '-fno-fast-math', '-ffp-contract=off', 'cover.cpp',
                        '-o', here/'cover'], cwd=here, check=True)
        data = subprocess.check_output([here/'cover'], cwd=here)
        assert data == (here/'cover.txt').read_bytes()
        print(data.decode('ascii').splitlines()[-1], flush=True)
    else:
        subprocess.run([*PROGRAM, 'verify.py', '--jobs', str(workers)], cwd=here, check=True)
    print('Reproduced', name, sha256((here/'cover.txt').read_bytes()).hexdigest(), flush=True)


def join(base):
    # Check the panels in the reproduced transcripts using rational endpoints.
    roots = leaves = steps = 0
    intervals = []
    for name, n, p in [(NEW, 10, 9), ('ten-thousand', 9, 4), ('lower-extension', 8, 4),
                       ('lower-band', 8, 7), ('first-loss', 8, 1)]:
        rows = (base/name/'cover.txt').read_text().splitlines()
        found = {}
        if name == 'first-loss':
            assert len(rows) == 9
            assert rows[-1] == 'PASS 30 <= 40000 gamma <= 32, 82102 leaves, 50683861 step attempts'
            found[(F(30, 40000), F(32, 40000))] = list(range(8))
            lines = rows[:-1]
        elif name == NEW:
            lines = rows
            for index, line in enumerate(rows):
                tag, i, j, a, b, c, d, q, t = line.split()[:9]
                assert tag == 'PASS' and (int(i), int(j)) == divmod(index, n)
                found.setdefault((F(q)/131328, F(t)/131328), []).append(int(j))
        else:
            assert len(rows) == 2*n*p
            lines = rows[::2]
            for line in rows[1::2]:
                m = re.match(r'PASS root (\d+), ([.\d]+) <= 40000 gamma <= ([.\d]+), ', line)
                assert m
                j, q, t = m.groups()
                found.setdefault((F(q)/40000, F(t)/40000), []).append(int(j))
        assert len(found) == p and len(lines) == n*p
        assert all(sorted(ids) == list(range(n)) for ids in found.values())
        intervals.extend(found)
        for row in lines:
            fields = row.split()
            leaves += int(fields[fields.index('leaves')+1])
            steps += int(fields[fields.index('steps')+1])
            roots += 1

    end = F(1, 131328)  # positive interval from periodic-fold/ENERGY.md
    for lo, hi in sorted(intervals):
        assert 0 < lo <= end < hi
        end = hi
    assert end == F(1, 1250) and len(intervals) == 25
    assert (roots, leaves, steps) == (222, 2612485, 548644456)
    print('PASS endpoint joins through', end, 'from the energy interval (0, 1/131328]')
    print('Primary covers:', len(intervals), 'closed panels,', roots, 'roots,',
          leaves, 'leaves,', steps, 'step attempts')


def replay(base, jobs):
    prepare(base)
    exact(base/'periodic-fold', 'energy')
    exact(base/'ten-thousand', 'rate')
    exact(base/NEW, 'rate')
    run(base, NEW, jobs)
    if jobs == 1:
        for name in PREVIOUS:
            run(base, name, 1)
    else:
        with ThreadPoolExecutor(max_workers=2) as pool:
            for x, y in [('first-loss', 'ten-thousand'), ('lower-extension', 'lower-band')]:
                first = pool.submit(run, base, x, 1)
                run(base, y, jobs-1)
                first.result()
    join(base)
    print('All five primary calculations reproduced')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=(1, 2, 3), default=1)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        replay(Path(tmp).resolve(), args.jobs)
