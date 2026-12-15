"""Rebuild and check the fold connection, its continuation and the surface."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

if not __debug__:
    raise SystemExit('enable assertions')
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PYTHON = [sys.executable, '-I', '-B']


def prior():
    inputs = {}
    allowed = {'periodic-fold/'+x+'.hpp' for x in ('flow','models','validate','interval')}
    allowed.update({'periodic-fold/seeds/fold.txt','fold-threshold/incidence/fold.txt'})
    for line in (HERE/'prior.sha256').read_text().splitlines():
        digest, name = line.split()
        assert name in allowed and name not in inputs
        data = (ROOT/name).read_bytes()
        assert sha256(data).hexdigest() == digest, name
        inputs[name] = data
    assert set(inputs) == allowed
    return inputs


def match(name, data):
    if data != (HERE/name).read_bytes():
        raise RuntimeError('transcript mismatch for '+name)
    print('Matched',name,sha256(data).hexdigest()[:16],flush=True)


def capture(args, data=None):
    return subprocess.check_output(args, input=data, cwd=HERE, timeout=600)


def compile_program(tmp, name, sources):
    cxx = os.environ.get('CXX','c++')
    path = tmp/Path(name).stem
    args = [cxx,'-std=c++20','-O3','-Wall','-Wextra','-I'+str(tmp)]
    prefix = os.environ.get('GMP_PREFIX')
    if not prefix and Path('/opt/homebrew/include/gmpxx.h').is_file():
        prefix = '/opt/homebrew'
    if prefix:
        args.extend(['-isystem',str(Path(prefix)/'include'),'-L'+str(Path(prefix)/'lib')])
    for local in [HERE,HERE/'surface',HERE/'periods']:
        assert not (local/'models.hpp').exists()
    for key, data in sources.items():
        if key.endswith('.hpp'):
            if key.endswith('models.hpp') and name == 'curve':
                old = b'static constexpr int K=6;'
                assert data.count(old)==1
                data = data.replace(old,b'static constexpr int K=10;')
            (tmp/Path(key).name).write_bytes(data)
    subprocess.run([*args,str(HERE/(name+'.cpp')),'-lgmpxx','-lgmp','-o',str(path)],
                   check=True, timeout=180)
    return path


def batch(exe, source, transcript, jobs):
    lines = (HERE/source).read_bytes().splitlines(keepends=True)
    expected = (HERE/transcript).read_bytes().splitlines(keepends=True)
    assert lines and len(lines)==len(expected) and all(s.endswith(b'\n') for s in lines)
    def one(i):
        result = capture([exe], lines[i])
        if result!=expected[i] or not result.endswith(b' PASS\n'):
            raise RuntimeError(f'{source} row {i+1} failed to reproduce')
        return result
    result = bytearray()
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for i,data in enumerate(pool.map(one,range(len(lines))),1):
            result.extend(data)
            if i%(50 if len(lines)>100 else 20)==0 or i==len(lines):
                print(source, i,'of',len(lines),flush=True)
    match(transcript,bytes(result))


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--scope',choices=['connection','cap','curve','disk','periods','alternate','all'],default='all')
    cli.add_argument('--jobs',choices=[1,2,3],type=int,default=1)
    args = cli.parse_args()
    scope = args.scope
    sources = prior()
    print('Checked six earlier inputs',flush=True)
    with TemporaryDirectory() as d:
        tmp=Path(d)
        if scope in ('connection','cap','curve','all'):
            extended = scope in ('curve','all')
            match('joins.out',capture([*PYTHON,'joins.py']))
            if extended:
                match('extended.out',capture([*PYTHON,'joins.py','extended']))
                match('powers.out',capture([*PYTHON,'powers.py']))
                match('folds.svg',capture([*PYTHON,'figure.py']))
            points=compile_program(tmp,'anchors',sources)
            match('anchors.out',capture([points]))
            if extended:
                for name in ('right','power'):
                    match(name+'.out',capture([points,name]))
                match('geometry.out',capture([*PYTHON,'geometry.py']))
            curve=compile_program(tmp,'curve',sources)
            batch(curve,'curve.txt','curve.out',args.jobs)
            if extended:
                batch(curve,'descending.txt','descending.out',args.jobs)
        if scope in ('cap','curve','disk','all'):
            tiles=compile_program(tmp,'surface/tiles',sources)
            if scope!='disk':
                match('surface/cap_links.out',capture([*PYTHON,'surface/links.py','cap']))
                match('surface/cap.out',capture([tiles,'cap'],(HERE/'surface/cap.txt').read_bytes()))
            if scope in ('disk','all'):
                match('surface/links.out',capture([*PYTHON,'surface/links.py','disk']))
                batch(tiles,'surface/tiles.txt','surface/tiles.out',args.jobs)
        if scope in ('periods','all'):
            match('periods/range.out',capture([*PYTHON,'periods/range.py']))
            match('periods/periods.csv',capture([*PYTHON,'periods/samples.py']))
            match('periods/loops.svg',capture([*PYTHON,'periods/loops.py']))
            shots=compile_program(tmp,'periods/stationary',sources)
            rows=(HERE/'surface/tiles.txt').read_bytes().splitlines(keepends=True)
            seeds=(HERE/'periods/seeds.txt').read_bytes().splitlines(keepends=True)
            assert len(rows)==693 and len(seeds)==2
            payload=rows[83]+seeds[0]+rows[672]+seeds[1]
            match('periods/stationary.out',capture([shots],payload))
        if scope in ('alternate','all'):
            subprocess.run([*PYTHON,'alternate/verify.py'],cwd=HERE,check=True,timeout=600)
    assert prior()==sources
    print('PASS',scope,flush=True)
    if scope!='all':
        print('Partial replay only. See VERIFICATION.md for its scope.')


if __name__=='__main__':
    main()
