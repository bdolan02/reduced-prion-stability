"""Check the extra ten marked boxes. No parameter discards are allowed."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import runpy
import struct
import subprocess
import sys

if not __debug__:
    raise SystemExit('assertions required')

here = Path(__file__).resolve().parent
search = runpy.run_path(str(here.parent/'fixed/export.py'))


def transform(folder):
    path = folder/'export.cpp'
    change = search['change']
    src = change(path.read_text(), '32.5,33.15625', '33.150390625,33.15283203125')
    path.write_text(change(src, 'if(parameter.lo()>33.15065)return 14;', ''))


def negative_controls(binary, plan):
    # In the last root the original tree also certifies the low half in q.
    # Try to discard the high half by a rule valid only for the earlier theorem.
    valid = plan.read_bytes()
    def single(code, steps=0):
        return struct.pack('=BqqqqI',64+code,0,0,0,0,steps)
    cases = [(valid[:-1],b'truncated hint'), (valid+b'X',b'trailing bytes'),
             (b'0'*39,b'depth'), (single(7),b'decision'), (single(2,12001),b'number of steps'),
             (single(2,1)+bytes([2]),b'duration format'),
             (b'2'+valid+single(14),b'forbidden parameter discard')]
    for payload, reason in cases:
        plan.write_bytes(payload)
        rejection = subprocess.run([binary,'9',plan],capture_output=True)
        assert rejection.returncode == 2 and not rejection.stdout
        assert rejection.stderr.startswith(reason+b' root '),rejection.stderr
    print('PASS all',len(cases),'negative checks, including forbidden parameter discard')


def run(folder, workers):
    for path, stem in [(here,'bounds'), (here.parent/'fixed','bounds'),(here.parent,'bounds')]:
        assert subprocess.check_output([sys.executable, '-I', '-B', path/(stem+'.py')]) == \
            (path/(stem+'.txt')).read_bytes()
    search['build'](folder, 1, transform)
    binary = folder/'check'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-Wall','-Wextra','-std=c++20',
                    here/'check.cpp','-o',binary], cwd=folder, check=True)

    def one(j):
        plan = folder/(j+'.plan')
        subprocess.run([folder/'export','1',j,plan], cwd=folder, check=True,
                       stdout=subprocess.DEVNULL)
        result = subprocess.check_output([binary,j,plan],cwd=folder)
        if j == '9':
            negative_controls(binary,plan)
        plan.unlink()
        fields = result.decode('ascii').split()
        assert len(fields) == 23 and fields[:2] == ['PASS', j]
        assert fields[2:9:2] == ['leaves','steps','depth','codes']
        a,b,c = map(int,fields[3:8:2])
        counts = list(map(int,fields[9:]))
        assert 0 < a == sum(counts) <= 2**c and c <= 38 and 0 <= b <= 12000*a
        assert min(counts) >= 0 and counts[6] == counts[8] == counts[13] == 0
        return result,a,b,c,counts[10],counts[11]

    with ThreadPoolExecutor(max_workers=workers) as pool:
        entries = list(pool.map(one,'0123456789'))
    totals = [sum(x[k] for x in entries) for k in (1,2,4,5)]
    print('PASS 10 roots, leaves, steps, central predecessors, direct comparisons',*totals,
          'greatest depth', max(x[3] for x in entries))
    return b''.join(x[0] for x in entries)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=(1,2,3), default=1)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        data = run(Path(tmp).resolve(),args.jobs)
    assert data == (here/'cover.txt').read_bytes()
    print('Reproduced the extra marked transcript',sha256(data).hexdigest())
