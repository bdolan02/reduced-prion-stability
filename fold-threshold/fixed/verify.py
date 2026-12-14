"""Generate suggestions from the two partition builders, then check with integers alone."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import runpy
import subprocess
import sys

if not __debug__:
    raise SystemExit("assertions required")

here = Path(__file__).resolve().parent
root = here.parents[1]
JOBS = [f'{p}{i}{j}' for p in range(2) for i in range(p+1) for j in range(10)]
EXPORT = runpy.run_path(str(here/'export.py'))


def scalar():
    for name in ['upper-strip', 'fold-threshold']:
        path = root/name
        for line in (path/'inputs.sha256').read_text().splitlines():
            digest, item = line.split()
            assert sha256((root/item).read_bytes()).hexdigest() == digest, item
        data = subprocess.check_output([sys.executable, '-I', '-B', path/'bounds.py'])
        assert data == (path/'bounds.txt').read_bytes()
    data = subprocess.check_output([sys.executable, '-I', '-B', here/'bounds.py'])
    assert data == (here/'bounds.txt').read_bytes()
    print('PASS earlier inputs, bounds and fixed-point margins', flush=True)


def run(work, workers):
    scalar()
    for p in (0, 1):
        EXPORT['build'](work/str(p), p)
    checker = work/'check'
    subprocess.run([os.environ.get('CXX','c++'), '-O3', '-std=c++20', '-Wall', '-Wextra',
                    here/'check.cpp', '-o', checker], check=True, cwd=work)

    def one(job):
        p, i, j = map(int, job)
        plan = EXPORT['export'](work, p, i, j)
        data = subprocess.check_output([checker, job, plan], cwd=work)
        fields = data.decode('ascii').split()
        assert len(fields) == 23 and fields[:2] == ['PASS', job]
        assert fields[2:9:2] == ['leaves','steps','depth','codes']
        a, b, c = map(int, fields[3:8:2])
        stats = list(map(int, fields[9:]))
        assert a == sum(stats) and c <= 38 and stats[6] == 0
        reference = root/('fold-threshold' if p else 'upper-strip')/'cover.txt'
        prior = reference.read_text().splitlines()[i*10+j].split()
        assert (a,c) == (int(prior[10]),int(prior[14]))
        assert stats == list(map(int, prior[16:-2]))+([0]*4 if not p else [])
        plan.unlink()
        print(job, 'checked', a, 'terminal boxes and', b, 'propagations', flush=True)
        return job, (data, a, b, c)

    order = [f'{p}{i}{j}' for j in (3,8,2,1,4,9,5,0,6,7)
             for p,i in ((1,0),(0,0),(1,1))]
    assert sorted(order) == JOBS
    with ThreadPoolExecutor(max_workers=workers) as pool:
        result = dict(pool.map(one, order))
    data = b''.join(result[j][0] for j in JOBS)
    for tag in ['00','10','11']:
        group = [result[j] for j in JOBS if j.startswith(tag)]
        print('PASS', tag, sum(x[1] for x in group), 'leaves,', sum(x[2] for x in group),
              'propagations, greatest depth', max(x[3] for x in group))
    return data


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=(1,2,3), default=1)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        data = run(Path(tmp).resolve(), args.jobs)
    assert data == (here/'cover.txt').read_bytes()
    print('Reproduced the integer transcript', sha256(data).hexdigest())
