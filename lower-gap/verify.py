"""Regenerate the whole finite cover and check every subdivision, offline."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
# All entries are exact dyadics. The subdivisions are checked with integers.
Q = (1, 1.375, 1.875, 2.625, 3.625, 4.875, 6.5, 8, 10, 13.25)
X = (-4.25, -1, 2, 3, 4, 6, 7.5, 9)
B = (-52, -5, 10, 128)
S = 2**42
JOBS = [(i, j) for i in range(9) for j in range(10)]


def check(test, context):
    if not test:
        raise ValueError('failed check for ' + str(context))


def region(i, j):
    if j < 7:
        return X[j], X[j+1], -18, -5.5, Q[i], Q[i+1]
    return -1848, -18, B[j-7], B[j-6], Q[i], Q[i+1]


def parse(job, data):
    """Rebuild the closed tree independently of the floating point traversal."""
    i, j = job
    label, tree, end = data.split(b'\n')
    check(end == b'', job)
    prefix = 'PASS ' + ' '.join(map(str, (i, j, *region(i, j))))
    pattern = re.escape(prefix) + r' leaves (\d+) steps (\d+) depth (\d+) codes((?: \d+){10})'
    match = re.fullmatch(pattern, label.decode('ascii'))
    check(match, job)
    leaves, steps, depth = map(int, match.groups()[:3])
    counts = list(map(int, match.group(4).split()))
    check(1 <= leaves == sum(counts) <= 2**38 and len(tree) == 2*leaves-1, job)
    check(0 <= depth <= 38 and steps <= 10**8, job)
    a, b, c, d, q, t = (int(x*S) for x in region(i, j))
    stack = [(0, (a, c, q), (b, d, t))]
    hist = [0]*10
    volume = weight = maxseen = 0
    for token in tree:
        check(stack, job)
        level, lo, hi = stack.pop()
        if 48 <= token <= 50:
            axis = token - 48
            mid, odd = divmod(lo[axis]+hi[axis], 2)
            check(not odd and lo[axis] < mid < hi[axis] and level < 38, job)
            left, right = list(hi), list(lo)
            left[axis] = right[axis] = mid
            stack.append((level+1, tuple(right), hi))
            stack.append((level+1, lo, tuple(left)))
        else:
            code = token - 64
            check(1 <= code <= 10 and code != 7, job)
            check(code != 1 or j < 7, job)
            check(code != 9 or j >= 7, job)
            check(code != 10 or (j < 7 and hi[0] <= 3*S), job)
            hist[code-1] += 1
            weight += 1 << (38-level)
            volume += (hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])
            maxseen = max(maxseen, level)
    check(not stack and hist == counts and maxseen == depth, job)
    check(weight == 2**38 and volume == (b-a)*(d-c)*(t-q), job)
    line = label + b' tree ' + sha256(tree).hexdigest().encode() + b'\n'
    return line, leaves, steps, depth, counts, volume


def combine(blocks):
    check(len(blocks) == 90 and set(blocks) == set(JOBS), '90 roots')
    rows = [blocks[j] for j in JOBS]
    volume = Fraction(sum(r[-1] for r in rows), S**3)
    check(volume == (Fraction(53, 4)-1)*(Fraction(53, 4)*Fraction(25, 2)+1830*180),
          'volume of the two starting surfaces times the scaled interval')
    leaves, steps, depth = (sum(r[1] for r in rows), sum(r[2] for r in rows),
                            max(r[3] for r in rows))
    counts = [sum(r[4][k] for r in rows) for k in range(10)]
    summary = (f'PASS 90 roots, 1 <= 131328 gamma <= 13.25, {leaves} leaves, '
               f'{steps} step attempts, greatest depth {depth}\n'
               f'PASS total scaled volume {volume}, terminal counts ' +
               ' '.join(map(str, counts)))
    return b''.join(r[0] for r in rows), summary


def prepare(work):
    deps = {}
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        digest, name = line.split()
        data = (HERE.parent/name).read_bytes()
        check(sha256(data).hexdigest() == digest, name)
        deps[name] = data
    check(len(deps) == 14, 'prior files')
    peak = deps['first-loss/peak.hpp']
    check(peak.count(b'40000') == 2, 'scale occurrences')
    (work/'peak.hpp').write_bytes(peak.replace(b'40000', b'131328'))
    for name in ('exit_check.hpp', 'trap.py', 'trap.txt'):
        (work/name).write_bytes(deps['first-loss/'+name])
    for name in ('advance.hpp', 'dynamic.hpp', 'cover.cpp', 'bounds.py', 'bounds.txt'):
        (work/name).write_bytes((HERE/name).read_bytes())
    for stem in ('trap', 'bounds'):
        result = subprocess.check_output([sys.executable, '-I', '-B', stem+'.py'], cwd=work)
        check(result == (work/(stem+'.txt')).read_bytes(), stem)
    print('PASS 14 prior inputs and both rational checks', flush=True)
    binary = work/'cover'
    subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++20', '-O3', '-Wall', '-Wextra',
                    '-fno-fast-math', '-ffp-contract=off', 'cover.cpp', '-o', binary],
                   cwd=work, check=True)
    return binary


def replay(work, workers):
    binary = prepare(work)

    def run(job):
        out = subprocess.check_output([binary, *map(str, job)], cwd=work)
        result = parse(job, out)
        print('Checked', *job, result[1], 'leaves', flush=True)
        return job, result

    order = [(i, j) for j in [9, 4, 8, 3, 1, 2, 5, 6, 0, 7] for i in range(9)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        transcript, summary = combine(dict(pool.map(run, order)))
    check(transcript == (HERE/'cover.txt').read_bytes(), 'transcript')
    print(summary)
    print('Reproduced all counts and SHA-256 digests of the 90 trees')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=(1, 2, 3), default=1)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        replay(Path(tmp).resolve(), args.jobs)
