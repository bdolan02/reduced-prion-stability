"""Check the tilted charts on both closed parameter intervals."""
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
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def constants():
    r_lower = Q('5.304101705')
    r_upper = Q('13.634851848')
    r_of_q = Q(4, 25)
    left = Q(67897, 2048)
    right = Q(10907, 128)
    require(Q('.0003') < r_of_q * left - r_lower
            < Q('.015') < r_of_q * Q('33.25') - r_lower < Q('.016'),
            'lower parameter endpoints')
    require(Q('.001') < r_upper - r_of_q * right
            < Q('.049') < r_upper - r_of_q * Q('84.90625') < Q('.05'),
            'upper parameter endpoints')
    require(left / 40000 == Q(67897, 81920000), 'lower overlap')
    require(right / 40000 == Q(10907, 5120000), 'upper overlap')
    require(Q('.09') + Q('.11') == 2 * Q('.10') == Q('.2'), 'separation')
    for row in (
        ('.908','1.091','2.70','3.32','.00063','.214','.247',
         '.17','.251','.00075','3','5.1'),
        ('.84','1.16','.90','1.22','.003','.013','.017',
         '.5','.023','.0025','.78','1.5'),
    ):
        a,A,b,B,c,d,D,s,k,w,low,high = map(Q, row)
        require(a* d - B*c > 0 and A*D + B*c < 1, 'determinant bounds')
        require(a > D and (a-D)**2 > 4*B*c, 'real eigenvalues')
        require(c/s + D <= k < a-s*B, 'cone')
        require(A*D+B*c < a-s*B, 'stable eigendirection')
        require(Q('.00022') < w < s*Q('.006') - Q('.00022'), 'side bands')
        require(Q('.007') > Q('.006') == Q('.146')-Q('.14'), 'root gaps')
        require(b > D/s and d > c/s and a > c/s, 'graph chord signs')
        require(0 < low < high < 1/s, 'graph slope range')
        require(c*low**2 + (A-d)*low - b < 0, 'lower graph slope')
        require((a-D)*high - c*high**2 - B > 0, 'upper graph slope')
        require(a-D > 2*c/s, 'quadratic increasing on slope range')


def replay(root, gmp):
    constants()
    rows = (HERE / 'inputs.sha256').read_text().splitlines()
    require(len(rows) == len(INPUTS), 'pinned input count')
    with TemporaryDirectory() as folder:
        work = Path(folder).resolve()
        for name, row in zip(INPUTS, rows):
            data = (root / name).read_bytes()
            require(row == sha256(data).hexdigest() + '  ' + name, name)
            (work / Path(name).name).write_bytes(data)
        (work / 'bridge.cpp').write_bytes((HERE / 'bridge.cpp').read_bytes())
        cmd = [os.environ.get('CXX', 'c++'), '-std=c++20', '-O3', '-Wall',
               '-Wextra', '-fno-fast-math', '-ffp-contract=off']
        if gmp:
            prefix = Path(gmp).resolve()
            cmd.extend(['-isystem', str(prefix / 'include'), '-L' + str(prefix / 'lib')])
        subprocess.run(cmd + ['bridge.cpp', '-lgmpxx', '-lgmp', '-o', 'bridge'],
                       cwd=work, check=True)
        data = subprocess.check_output([work / 'bridge'], cwd=work)
    require(data == (HERE / 'bridge.txt').read_bytes(), 'return transcript')
    sys.stdout.buffer.write(data)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=HERE.parent)
    parser.add_argument('--gmp-prefix', type=Path, default=os.environ.get('GMP_PREFIX') or None)
    options = parser.parse_args()
    replay(options.root.resolve(), options.gmp_prefix)
