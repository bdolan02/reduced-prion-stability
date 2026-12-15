"""Check the endpoint and period Jacobian. Python 3, a C++20 compiler and GMP with gmpxx."""
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
import os
import subprocess as sp
import sys

here=Path(__file__).resolve().parent
root=here.parent


def check(ok,error):
    if not ok:
        raise ValueError(error)


def run(work,prefix):
    for line in (here/'inputs.sha256').read_text().splitlines():
        h,name=line.split('  ')
        s=(root/name).read_bytes()
        check(sha256(s).hexdigest()==h,name)
        if name.endswith('/sensitivity.txt'):
            continue
        p=work/Path(name).name
        check(not p.exists(),'duplicate')
        p.write_bytes(s)
    (work/'periods.cpp').write_bytes((here/'periods.cpp').read_bytes())
    cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-ffp-contract=off','-fno-fast-math']
    if prefix:
        cmd.extend(['-isystem',str(prefix/'include'),'-L'+str(prefix/'lib')])
    sp.run(cmd+['periods.cpp','-lgmpxx','-lgmp','-o','periods'],cwd=work,check=True)
    output=sp.check_output([work/'periods','fold.txt','right.txt'],cwd=work)
    check(output==(here/'periods.txt').read_bytes(),'period derivatives')
    print(output.decode('ascii'),end='',flush=True)
    output=sp.check_output([sys.executable,'-I','-B',here/'minors.py'],cwd=work)
    check(output==(here/'minors.txt').read_bytes(),'minor enclosures')
    print(output.decode('ascii'),end='',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--gmp-prefix',type=Path)
    args=parser.parse_args()
    with TemporaryDirectory() as tmp:
        run(Path(tmp).resolve(),args.gmp_prefix.resolve() if args.gmp_prefix else None)
