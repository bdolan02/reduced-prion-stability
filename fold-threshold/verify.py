"""Rebuild the two stages and check every subdivision, offline."""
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
Q = (32.5, 33.15625)
H = (-5.25, -4.625, -4.25, -4.125, -4, -3.875, -3.625, -3.375, -3.125, -2.875, -2.5)
X = (-0.625, 1, 2, 3, 4, 5, 6, 9)
B = (-52, -8, 9, 128)
S = 2**44
JOBS = [(i, j) for i in range(2) for j in range(10)]


def check(test, context):
    if not test:
        raise ValueError('failed check for ' + str(context))


def region(i, j):
    if i == 1:
        return H[j], H[j+1], -.75, .25, *Q
    if j < 7:
        return X[j], X[j+1], -18, -5.5, *Q
    return -160, -18, B[j-7], B[j-6], *Q


def parse(job, data):
    """Rebuild the closed tree independently of the floating point traversal."""
    i, j = job
    label, tree, end = data.split(b'\n')
    check(end == b'', job)
    prefix = 'PASS ' + ' '.join(map(str, (i, j, *region(i, j))))
    pattern = re.escape(prefix) + r' leaves (\d+) steps (\d+) depth (\d+) codes((?: \d+){14})'
    match = re.fullmatch(pattern, label.decode('ascii'))
    check(match, job)
    leaves, steps, depth = map(int, match.groups()[:3])
    counts = list(map(int, match.group(4).split()))
    check(1 <= leaves == sum(counts) <= 2**38 and len(tree) == 2*leaves-1, job)
    check(0 <= depth <= 38 and steps <= 10**8, job)
    a, b, c, d, q, t = (int(x*S) for x in region(i, j))
    stack = [(0, (a, c, q), (b, d, t))]
    hist = [0]*14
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
            check(1 <= code <= 14 and code != 7, job)
            if i == 0:
                check(code <= 12, job)
                check(code != 9 or j >= 7, job)
                check(code not in (1, 10, 11, 12) or j < 7, job)
                if code in (10, 12):
                    check(hi[0] <= 3*S, job)
                if code == 11:
                    check(hi[0] <= 95*(S//32), job)
            else:
                check(code != 9, job)
                if code == 11:
                    check(lo[2] > 525*(S//16), job)
                if code == 14:
                    check(lo[2]*100000 > 3315065*S, job)
            hist[code-1] += 1
            weight += 1 << (38-level)
            volume += (hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])
            maxseen = max(maxseen, level)
    check(not stack and hist == counts and maxseen == depth, job)
    check(weight == 2**38 and volume == (b-a)*(d-c)*(t-q), job)
    line = label + b' tree ' + sha256(tree).hexdigest().encode() + b'\n'
    return line, leaves, steps, depth, counts, volume


def combine(blocks):
    check(len(blocks) == 20 and set(blocks) == set(JOBS), '20 roots')
    summaries = []
    for i, name in enumerate(('outer', 'marked')):
        rows = [blocks[i, j] for j in range(10)]
        volume = Fraction(sum(r[-1] for r in rows), S**3)
        area = Fraction(77, 8)*Fraction(25, 2)+142*180 if i == 0 else Fraction(11, 4)
        check(volume == Fraction(21, 32)*area, name+' domain volume')
        leaves, steps = sum(r[1] for r in rows), sum(r[2] for r in rows)
        depth = max(r[3] for r in rows)
        counts = [sum(r[4][k] for r in rows) for k in range(14)]
        summaries.append(f'PASS {name}, 10 roots, {leaves} leaves, {steps} step attempts, '
                         f'greatest depth {depth}, volume {volume}, codes ' +
                         ' '.join(map(str, counts)))
    return b''.join(blocks[j][0] for j in JOBS), '\n'.join(summaries)


def prepare(work):
    deps = {}
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        digest, name = line.split()
        data = (HERE.parent/name).read_bytes()
        check(sha256(data).hexdigest() == digest, name)
        deps[name] = data
    check(len(deps) == 24, 'pinned inputs')
    for name in ('peak.hpp', 'exit_check.hpp'):
        (work/name).write_bytes(deps['first-loss/'+name])
    (work/'dynamic.hpp').write_bytes(deps['upper-strip/dynamic.hpp'])
    for name in ('advance.hpp', 'mark.hpp', 'descent.hpp', 'cover.cpp'):
        (work/name).write_bytes((HERE/name).read_bytes())
    for path in [HERE.parent/'upper-strip', HERE]:
        result = subprocess.check_output([sys.executable, '-I', '-B', path/'bounds.py'])
        check(result == (path/'bounds.txt').read_bytes(), str(path.name)+' bounds')
    print('PASS 24 inputs and both rational checks', flush=True)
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

    order = [(i, j) for j in (3, 8, 2, 1, 4, 9, 0, 5, 6, 7) for i in range(2)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        transcript, summary = combine(dict(pool.map(run, order)))
    check(transcript == (HERE/'cover.txt').read_bytes(), 'transcript')
    print(summary)
    print('Reproduced all counts and SHA-256 digests of the 20 trees')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=(1, 2, 3), default=1)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        replay(Path(tmp).resolve(), args.jobs)
