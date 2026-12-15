"""Rebuild the analytical checks, return graphs, geometry and two closed covers offline."""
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
Q = (85.2109375, 85.5)
QPAIR = (85.2109375, 85.21875)
H = (-7, -6.75, -6.5, -6.25, -6, -5.75, -5.5, -5.25, -5, -4.75, -4.5)
X = (-0.625, 1, 2, 3, 4, 5, 6, 9)
B = (-52, -8, 9, 128)
S = 2**44
JOBS = [(i, j) for i in range(2) for j in range(10)]


def check(test, context):
    if not test:
        raise ValueError('failed check for ' + str(context))


def region(i, j, pair=False):
    qrange = QPAIR if pair else Q
    check(not pair or i == 1, (i, j))
    if i == 1:
        return H[j], H[j+1], -2, .5, *qrange
    if j < 7:
        return X[j], X[j+1], -28, -5.5, *qrange
    return -143, -28, B[j-7], B[j-6], *qrange


def valid(i, j, code):
    check(1 <= code <= 14 and code != 7, (i, j, code))
    if i == 1:
        check(code not in (9, 14), (i, j, code))
    elif j >= 7:
        check(code in (2, 3, 4, 5, 6, 8, 9), (i, j, code))
    else:
        check(code not in (9, 13), (i, j, code))
        check(j <= 3 or code not in (10, 11, 12), (i, j, code))
        check(j >= 3 or code != 14, (i, j, code))


def parse(job, data, pair=False):
    """Rebuild the closed tree independently of the floating point traversal."""
    i, j = job
    label, tree, end = data.split(b'\n')
    check(end == b'', job)
    prefix = 'PASS ' + ' '.join(map(str, (i, j, *region(i, j, pair))))
    pattern = re.escape(prefix) + r' leaves (\d+) steps (\d+) depth (\d+) codes((?: \d+){14})'
    match = re.fullmatch(pattern, label.decode('ascii'))
    check(match, job)
    leaves, steps, depth = map(int, match.groups()[:3])
    counts = list(map(int, match.group(4).split()))
    check(1 <= leaves == sum(counts) <= 2**36 and len(tree) == 2*leaves-1, job)
    check(0 <= depth <= 36 and steps <= 10**8, job)
    a, b, c, d, q, t = (int(x*S) for x in region(i, j, pair))
    stack = [(0, (a, c, q), (b, d, t))]
    hist = [0]*14
    volume = weight = maxseen = 0
    for token in tree:
        check(stack, job)
        level, lo, hi = stack.pop()
        if 48 <= token <= 50:
            axis = token - 48
            mid, odd = divmod(lo[axis]+hi[axis], 2)
            check(not odd and lo[axis] < mid < hi[axis] and level < 36, job)
            left, right = list(hi), list(lo)
            left[axis] = right[axis] = mid
            stack.append((level+1, tuple(right), hi))
            stack.append((level+1, lo, tuple(left)))
        else:
            code = token - 64
            check(1 <= code <= 14 and code != 7, job)
            valid(i, j, code)
            check(all((y-x) % 2 == 0 and x < y for x, y in zip(lo, hi)), job)
            if i == 0 and code in (10, 11, 12):
                check(hi[0] <= 27*(S//8), job)
            if i == 0 and code == 14:
                check(hi[0] > 27*(S//8), job)
            hist[code-1] += 1
            weight += 1 << (36-level)
            volume += (hi[0]-lo[0])*(hi[1]-lo[1])*(hi[2]-lo[2])
            maxseen = max(maxseen, level)
    check(not stack and hist == counts and maxseen == depth, job)
    check(weight == 2**36 and volume == (b-a)*(d-c)*(t-q), job)
    line = label + b' tree ' + sha256(tree).hexdigest().encode() + b'\n'
    return line, leaves, steps, depth, counts, volume


def combine(blocks, pair=False):
    jobs = JOBS[10:] if pair else JOBS
    qrange = QPAIR if pair else Q
    check(len(blocks) == len(jobs) and set(blocks) == set(jobs), 'root set')
    summaries = []
    for i, name in enumerate(('outer', 'marked')):
        if pair and not i:
            continue
        if pair:
            name = "pair marks"
        rows = [blocks[i, j] for j in range(10)]
        volume = Fraction(sum(r[-1] for r in rows), S**3)
        area = Fraction(77, 8)*Fraction(45, 2)+115*180 if i == 0 else Fraction(25, 4)
        check(volume == (Fraction(qrange[1])-Fraction(qrange[0]))*area, name+' domain volume')
        leaves, steps = sum(r[1] for r in rows), sum(r[2] for r in rows)
        depth = max(r[3] for r in rows)
        counts = [sum(r[4][k] for r in rows) for k in range(14)]
        summaries.append(f'PASS {name}, 10 roots, {leaves} leaves, {steps} step attempts, '
                         f'greatest depth {depth}, volume {volume}, codes ' +
                         ' '.join(map(str, counts)))
    return b''.join(blocks[j][0] for j in jobs), '\n'.join(summaries)


def alternate(job, data, pair=False):
    """The second executable checks its traversal on the signed integer grid."""
    i, j = job
    match = re.fullmatch(rb"PASS((?: \d+){20})\n", data)
    check(match, job)
    panel, index, leaves, calls, depth, splits, *counts = map(int, match[1].split())
    check((panel, index) == job and 0 < leaves == splits+1 == sum(counts), job)
    check(depth <= 36 and leaves <= 2**depth and calls <= 100_000_000, job)
    for n, c in enumerate(counts, start=1):
        if c:
            valid(i, j, n)
    a, b, c, d, q, t = (int(x*S) for x in region(i, j, pair))
    if i == 1:
        borders = [-112, -107, -104, -99, -96, -93, -89, -84, -82, -77, -72]
        a, b = (k*(S//16) for k in borders[j:j+2])
    volume = (b-a)*(d-c)*(t-q)
    return data, leaves, calls, depth, counts, volume


ORIGIN = ('periodic-fold/interval.hpp', 'periodic-fold/flow.hpp',
          'periodic-fold/validate.hpp', 'periodic-fold/models.hpp',
          'first-loss/passage/model3.hpp', 'first-loss/peak.hpp',
          'first-loss/exit_check.hpp', 'upper-strip/rescaled/cubic.hpp')
PRIMARY = ('advance.hpp', 'dynamic.hpp', 'mark.hpp', 'descent.hpp', 'cover.cpp')
RESCALED = ('criteria.hpp', 'dynamics.hpp', 'extra.hpp', 'recheck.cpp')
COMMON = ('central.cpp', 'delay.cpp', 'sensitivity.cpp', 'right.txt', 'bounds.py', 'algebra.py',
          'section.hpp', 'pair.cpp', 'pair_bounds.py', 'trap19.py', 'central.sha256', 'prior.sha256',
          'profile.cpp', 'lower.cpp', 'cubic_time.cpp', 'disk_bounds.py', 'profile.txt', 'profile_lower.txt')


def snapshot():
    pins = (HERE/'prior.sha256').read_text().splitlines(keepends=True)
    check(len(pins) == len(ORIGIN), 'eight inputs')
    check(''.join(pins[:5]) == (HERE/'central.sha256').read_text(), 'five local inputs')
    snap = {}
    for item, expected in zip(pins, ORIGIN):
        digest, name = item.split()
        check(name == expected, expected)
        data = (HERE.parent/name).read_bytes()
        check(sha256(data).hexdigest() == digest, name)
        snap[Path(name).name] = data
    for item in PRIMARY+COMMON:
        snap[item] = (HERE/item).read_bytes()
    for item in RESCALED:
        snap['rescaled/'+item] = (HERE/'rescaled'/item).read_bytes()
    return snap


def inputs(work):
    snap = snapshot()
    (work/'rescaled').mkdir()
    for name, data in snap.items():
        (work/name).write_bytes(data)
    print('PASS eight pinned headers', flush=True)
    for script, opt, expected in [
        ('trap19.py', [], 'main.out'), ('trap19.py', ['--extended'], 'extended.out'),
        ('algebra.py', [], 'algebra.out'), ('bounds.py', [], 'bounds.txt'),
        ('pair_bounds.py', [], 'pair_bounds.txt'), ('disk_bounds.py', [], 'disk_bounds.txt')
    ]:
        result = subprocess.check_output([sys.executable, '-I', '-B', script, *opt], cwd=work)
        check(result == (HERE/expected).read_bytes(), expected)
        print('PASS', expected, flush=True)
    return snap


def build(work, name, gmp, pair=False):
    binary = work/(name+'_pair' if pair else name)
    flags = [os.environ.get('CXX', 'c++'), '-std=c++20', '-O3', '-Wall', '-Wextra',
             '-fno-fast-math', '-ffp-contract=off', '-I.']
    if pair:
        flags.append('-DPAIR_TEST')
    lib = []
    if name in ('central', 'pair', 'delay', 'sensitivity', 'profile', 'lower', 'cubic_time'):
        if gmp:
            flags.extend(['-isystem', str(gmp/'include'), '-L'+str(gmp/'lib')])
        lib = ['-lgmpxx', '-lgmp']
    source = ('rescaled/' if name == 'recheck' else '')+name+'.cpp'
    subprocess.run([*flags, source, *lib, '-o', binary], cwd=work, check=True)
    return binary


def local(work, gmp, window):
    for name in ('central', 'pair', 'delay', 'sensitivity', 'profile', 'cubic_time'):
        binary = build(work, name, gmp)
        if name in ('central', 'pair', 'profile'):
            data = subprocess.check_output([binary], input=(work/'right.txt').read_bytes(), cwd=work)
        else:
            data = subprocess.check_output([binary, 'right.txt'], cwd=work)
        check(data == (HERE/(name+'.txt')).read_bytes(), name)
        print('PASS', name+'.txt', flush=True)

    if window:
        ref = (HERE/'window.sha256').read_text().splitlines()[1].split()
        check(ref[1]=='periodic-fold/seeds/fold.txt', 'lower seed name')
        seed = (HERE.parent/ref[1]).read_bytes()
        check(sha256(seed).hexdigest()==ref[0], 'lower seed digest')
        for cmd, expected in [([build(work,'lower',gmp)],'lower.txt'),
                              ([work/'profile','lower'],'profile_lower.txt')]:
            data = subprocess.check_output(cmd, input=seed, cwd=work)
            check(data == (HERE/expected).read_bytes(), expected)
            print('PASS', expected, flush=True)


def cover(work, workers, rescaled, pair=False, save=None):
    name, decoder = ('recheck', alternate) if rescaled else ('cover', parse)
    title = name+('_pair' if pair else '')
    out = 'pair_marked.txt' if pair else 'cover.txt'
    expected = (HERE/'rescaled' if rescaled else HERE)/out
    baseline = expected.read_bytes()
    binary = build(work, name, None, pair)

    def run(job):
        proc = subprocess.run([binary, *map(str, job)], cwd=work, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE)
        if proc.returncode:
            sys.stderr.buffer.write(proc.stderr)
            proc.check_returncode()
        row = decoder(job, proc.stdout, pair)
        if save is not None and not rescaled:
            with (save/f'{2 if pair else job[0]}{job[1]}').open('xb') as f:
                f.write(proc.stdout.splitlines()[1])
        print('Checked', title, *job, row[1], 'leaves', flush=True)
        return job, row

    order = [(0, 3), (0, 8), (1, 6), (1, 7), (1, 5), (1, 3),
             (1, 4), (1, 2), (0, 2)]
    order.extend(j for j in JOBS if j not in order)
    if pair:
        order = [j for j in order if j[0] == 1]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        text, summary = combine(dict(pool.map(run, order)), pair)
    check(text == baseline == expected.read_bytes(), str(expected.name))
    print(summary, flush=True)
    print('PASS', title, len(order), 'roots and transcript', flush=True)


def main():
    if not __debug__:
        raise SystemExit('Run Python with assertions enabled')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=(1, 2, 3), default=1)
    parser.add_argument('--gmp-prefix', type=Path)
    parser.add_argument('--with-window', action='store_true',
                        help='also check the comparison to the two earlier results')
    parser.add_argument('--scope', default='all', choices=('all', 'local', 'primary', 'alternate', 'pair'))
    parser.add_argument('--save-trees', type=Path,
                        help='create a fresh directory of suggestions for fixed/verify.py with scope all')
    args = parser.parse_args()
    trees = args.save_trees.resolve() if args.save_trees is not None else None
    if trees is not None:
        check(args.scope == 'all', '--save-trees requires --scope all')
        trees.mkdir()
    gmp = args.gmp_prefix.resolve() if args.gmp_prefix else None
    with TemporaryDirectory() as tmp:
        work = Path(tmp).resolve()
        before = inputs(work)
        if args.scope in ('all', 'local'):
            local(work, gmp, args.with_window)
        if args.scope in ('all', 'primary'):
            cover(work, args.jobs, False, save=trees)
        if args.scope in ('all', 'alternate'):
            cover(work, args.jobs, True)
        if args.scope in ('all', 'pair'):
            cover(work, args.jobs, False, True, trees)
            cover(work, args.jobs, True, True)
        if args.with_window:
            data = subprocess.check_output([sys.executable, '-I', '-B', HERE/'window.py'], cwd=work)
            check(data == (HERE/'window.txt').read_bytes(), 'combined interval comparison')
            print('PASS window.txt', flush=True)
            data = subprocess.check_output([sys.executable, '-I', '-B', HERE/'transition.py'], cwd=work)
            check(data == (HERE/'transition.txt').read_bytes(), 'directional passage coefficients')
            print('PASS transition.txt', flush=True)
            data = subprocess.check_output([sys.executable, '-I', '-B', HERE/'figure.py'], cwd=work)
            check(data == (HERE/'recovery.svg').read_bytes(), 'two-scale diagram')
            print('PASS recovery.svg', flush=True)
            data = subprocess.check_output([sys.executable, '-I', '-B', HERE/'topology.py'], cwd=work)
            check(data == (HERE/'topology.svg').read_bytes(), 'attractor schematic')
            print('PASS topology.svg', flush=True)
        check(snapshot() == before, 'source files changed')
        for name, data in before.items():
            check((work/name).read_bytes() == data, name)
        print('PASS clean replay', args.scope, flush=True)


if __name__ == '__main__':
    main()
