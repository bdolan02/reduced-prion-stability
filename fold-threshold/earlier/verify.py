"""Check the earlier parameter range using 160 integer trees."""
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
    raise SystemExit('assertions required')

here = Path(__file__).resolve().parent
program = [sys.executable, '-I', '-B']
exporter = runpy.run_path(str(here/'propose.py'))
jobs = [f'{band:02d}{j}' for band in range(16) for j in range(10)]


def build(folder):
    for directory, stem in [(here, 'flight'), (here.parent/'fixed', 'bounds'),
                            (here.parents[1]/'upper-strip','bounds'),
                            (here.parents[1]/'first-loss','trap'),
                            (here.parents[1]/'periodic-fold','energy')]:
        data = subprocess.check_output([*program, stem+'.py'], cwd=directory)
        assert data == (directory/(stem+'.txt')).read_bytes(), stem
    print('PASS energy, local region, tube, integer and flight bounds', flush=True)
    exporter['build'](folder)
    subprocess.run([os.environ.get('CXX','c++'), '-std=c++20', '-O3', '-Wall', '-Wextra',
                    here/'check.cpp', '-o', folder/'check'], check=True, cwd=folder)


def check(folder, key):
    assert key in jobs
    plan = exporter['export'](folder, key)
    data = subprocess.check_output([folder/'check', key, plan], cwd=folder)
    plan.unlink()
    parse(key, data)
    return data


def parse(key, data):
    parts = data.decode('ascii').split()
    assert len(parts) == 23 and parts[:2] == ['PASS', key]
    assert parts[2:9:2] == ['leaves', 'steps', 'depth', 'codes']
    leaves, steps, depth = map(int, parts[3:8:2])
    counts = list(map(int, parts[9:]))
    assert 0 < leaves == sum(counts) <= 2**depth and depth <= 38
    assert 0 <= steps <= 24000*leaves and min(counts) >= 0
    assert counts[6] == 0 and not any(counts[10:])
    if int(key[2]) >= 7:
        assert counts[0] == counts[9] == 0
    else:
        assert counts[8] == 0 and (int(key[2]) <= 2 or counts[9] == 0)
    return leaves, steps, depth


def finish(result):
    assert sorted(result) == jobs
    sizes = [parse(k, result[k]) for k in jobs]
    data = b''.join(result[k] for k in jobs)
    print('PASS',len(jobs),'roots,',sum(x[0] for x in sizes),'leaves,',
          sum(x[1] for x in sizes),'propagations, greatest depth', max(x[2] for x in sizes))
    return data


def run(folder, workers):
    build(folder)
    order = [f'{band:02d}{j}' for j in (3,8,4,2,1,5,7,9,0,6) for band in range(15,-1,-1)]
    assert sorted(order) == jobs

    def one(key):
        data = check(folder, key)
        print('Checked',key, *parse(key, data), flush=True)
        return key, data

    with ThreadPoolExecutor(max_workers=workers) as pool:
        return finish(dict(pool.map(one, order)))


if __name__ == '__main__':
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('--jobs', type=int, choices=(1,2,3), default=1)
    args = ap.parse_args()
    with TemporaryDirectory() as tmp:
        data = run(Path(tmp).resolve(), args.jobs)
    assert data == (here/'cover.txt').read_bytes()
    print('Reproduced the earlier integer transcript', sha256(data).hexdigest())
