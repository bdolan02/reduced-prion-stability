"""Reproduce both local first-return bounds with the pinned headers and GMP."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
INPUTS = (
    'periodic-fold/interval.hpp',
    'periodic-fold/flow.hpp',
    'periodic-fold/validate.hpp',
    'periodic-fold/models.hpp',
    'first-loss/passage/model3.hpp',
    'right-recovery/section.hpp',
    'periodic-fold/seeds/start.txt',
    'periodic-fold/seeds/return.txt',
)


def check(ok, label):
    if not ok:
        raise ValueError(label)


def constants():
    check(Q(125, 2) / 40000 == Q(1, 640), 'central gamma')
    check(Q(6400, 40000 * 512) == Q(1, 3200), 'r radius')
    check(Q('.15') < Q('.24') and Q('.012') < Q('.03'), 'A image')
    check(max(Q('.59') + Q('.98') / 6, 6 * Q('.1') + Q('.26')) < Q('.87'), 'A contraction')
    check(Q('1.704') * Q('.04') - Q('.013') > Q('.04'), 'S faces')
    check(Q('.002') < Q('.004') and Q('.04') < Q('.09'), 'S exit')
    check(Q('1.67') - Q('2.88') / 6 > Q('1.18'), 'S horizontal cone')
    check(6 * Q('.027') + Q('.084') < Q('.25'), 'S vertical estimate')
    check((Q('1.67') - 1) * (1 - Q('.084')) > Q('2.88') * Q('.027'), 'S eigenvalues')


def replay(root, gmp):
    constants()
    lines = (HERE / 'charts.sha256').read_text().splitlines()
    check(len(lines) == len(INPUTS), 'input count')
    with TemporaryDirectory() as d:
        work = Path(d).resolve()
        for line, name in zip(lines, INPUTS):
            data = (root / name).read_bytes()
            check(line == sha256(data).hexdigest() + '  ' + name, name)
            (work / Path(name).name).write_bytes(data)
        (work / 'charts.cpp').write_bytes((HERE / 'charts.cpp').read_bytes())
        compiler = [os.environ.get('CXX', 'c++'), '-std=c++20', '-O3', '-Wall', '-Wextra']
        if gmp:
            prefix = Path(gmp).resolve()
            compiler.extend(['-isystem', str(prefix / 'include'), '-L' + str(prefix / 'lib')])
        subprocess.run(compiler + ['charts.cpp', '-lgmpxx', '-lgmp', '-o', 'charts'],
                       cwd=work, check=True)
        result = subprocess.check_output([work / 'charts'], cwd=work)
    check(result == (HERE / 'charts.txt').read_bytes(), 'chart transcript')
    sys.stdout.buffer.write(result)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=HERE.parent)
    parser.add_argument('--gmp-prefix', type=Path, default=os.environ.get('GMP_PREFIX') or None)
    args = parser.parse_args()
    replay(args.root.resolve(), args.gmp_prefix)
