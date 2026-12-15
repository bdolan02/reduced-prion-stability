"""Build the untrusted numerical proposals and the separate fixed-point verifier."""
from hashlib import sha256
from pathlib import Path
import os
import subprocess

HERE=Path(__file__).resolve().parent
files=('proposal-grid.hpp','hints.hpp','proposal-flow.hpp','proposal-bounds.hpp',
       'suggest.cpp','flow.hpp','bounds.hpp','check.cpp')


def stage(work):
    source='right-recovery/fixed/grid.hpp'
    data=(HERE.parent/source).read_bytes()
    if (HERE/'inputs.sha256').read_bytes()!=(sha256(data).hexdigest()+'  '+source+'\n').encode():
        raise RuntimeError(source)
    (work/'grid.hpp').write_bytes(data)
    for name in files:
        (work/name).write_bytes((HERE/name).read_bytes())


def compile_one(work,name):
    cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-fno-fast-math',
         '-ffp-contract=off',str(work/(name+'.cpp')),'-o',str(work/name)]
    subprocess.run(cmd,check=True,cwd=work)


def build(work):
    stage(work)
    for name in ('suggest','check'):
        compile_one(work,name)
