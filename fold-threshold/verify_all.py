"""Rebuild the first-loss proof locally. No network, installs or prebuilt executables."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import subprocess
import sys

if not __debug__:
    raise SystemExit('enable assertions')

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FOLD = ROOT/'periodic-fold'
PASSAGE = ROOT/'first-loss/passage'
UPPER = ROOT/'upper-strip'
PY = [sys.executable, '-I', '-B']


def prior():
    hashes = (HERE/'prior.sha256').read_text().splitlines()
    assert len(hashes) == 163
    seen = set()
    for line in hashes:
        digest, name = line.split()
        assert re.fullmatch(r'[a-z-]+/[a-zA-Z0-9_./-]+',name)
        assert '..' not in Path(name).parts and name not in seen
        seen.add(name)
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    print('Verified',len(seen),'earlier inputs', flush=True)


def output(args, directory, data=None):
    return subprocess.check_output(args, cwd=directory, input=data, timeout=3600)


def match(data, file):
    if data != file.read_bytes():
        raise ValueError('transcript mismatch for '+str(file.relative_to(ROOT)))
    print('Matched',file.relative_to(ROOT),sha256(data).hexdigest()[:16], flush=True)


def exact(folder):
    # Recalculate the model and branch statements needed here. The historical
    # identity of another proof's tube is not an assumption of this theorem.
    for directory, stem in [(FOLD,'energy'),(FOLD,'sturm'),(FOLD,'joins'),
                            (ROOT/'first-loss','trap'),(ROOT/'lower-gap','robust'),
                            (UPPER,'bounds'),(HERE,'bounds'),(HERE/'fixed','bounds'),
                            (HERE/'earlier','flight'), (HERE/'above','bounds')]:
        match(output([*PY,stem+'.py'],directory),directory/(stem+'.txt'))
    match(output([*PY,'figure.py'],HERE),HERE/'threshold.svg')
    inc = ['-I',str(FOLD)]
    prefix = os.environ.get('GMP_PREFIX')
    if not prefix and Path('/opt/homebrew/include/gmpxx.h').is_file():
        prefix = '/opt/homebrew'
    if prefix:
        prefix = Path(prefix).resolve()
        inc += ['-isystem',str(prefix/'include'),'-L'+str(prefix/'lib')]
    for source,name,target in [(FOLD,'verify','point'),(FOLD,'disk','disk'),
                               (FOLD,'chain','chain'),(PASSAGE,'passage','passage'),
                               (HERE,'delay','delay'),(HERE,'profile','profile'),
                               (HERE,'sensitivity','sensitivity')]:
        binary = folder/name
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++20','-Wall','-Wextra',
                        *inc,source/(name+'.cpp'),'-lgmpxx','-lgmp','-o',binary],
                       check=True, cwd=folder)
        if name == 'verify':
            data = b''
            for seed in ('start','return','stable','saddle','left','right','fold'):
                dim = '4' if seed == 'fold' else '3'
                data += (seed+'\n').encode()
                data += output([binary,'seeds/'+seed+'.txt',dim,'288','40','22'],FOLD)
        elif name in ('delay','profile','sensitivity'):
            data = output([binary,FOLD/'seeds/fold.txt'],folder)
        else:
            arg = (FOLD/'segments.txt').read_bytes() if name in ('chain','passage') else None
            data = output([binary],source,arg)
        match(data,source/(target+'.txt'))
        if name == 'verify':
            rows = data.decode().split('\nfold\n')[1].splitlines()
            assert rows[0] == 'dimension 4 panels 288 order 40 radius 10^-22'
            for i, line in enumerate(rows[3:7],1):
                assert line.startswith('row '+str(i)+' |C F(center)|/radius + defect [')
                assert F(line.rsplit(',',1)[-1][:-1]) <= F(1,10**12)
            assert F(1,10**22)*F(1,10**12) < F(1,10**30)
            print('PASS tighter fold cube for cubic coefficient',flush=True)


def replay(path, jobs):
    print('Starting',path.relative_to(ROOT),flush=True)
    subprocess.run([*PY,path,'--jobs',str(jobs)],cwd=ROOT,check=True)


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('--jobs', type=int, choices=(1,2,3), default=1)
    ap.add_argument('--route', choices=('update','primary','integer','all','core'), default='update')
    args = ap.parse_args()
    route = args.route
    prior()
    with TemporaryDirectory() as tmp:
        exact(Path(tmp).resolve())
    subprocess.run([*PY,HERE/'incidence/verify.py'],cwd=ROOT,check=True)
    if route in ('primary','all'):
        replay(ROOT/'lower-gap/verify_interval.py',args.jobs)
    if route in ('integer','all'):
        replay(HERE/'earlier/verify.py',args.jobs)
    if route in ('update','primary','all'):
        for directory in (UPPER,HERE):
            replay(directory/'verify.py',args.jobs)
            if route != 'primary':
                replay(directory/'rescaled/verify.py',args.jobs)
    if route in ('update','integer','all'):
        replay(HERE/'fixed/verify.py',args.jobs)
    if route != 'core':
        replay(HERE/'above/verify.py',args.jobs)
    prior()
    assert F(19,2560000) < F(1,131328) < F(1,1250) == F(32,40000)
    assert F(13,16000) == F(65,2*40000)
    assert F(13,16000) < F('0.000828765891437608503154')
    assert F('0.000828765891437608503155') < F(1061,32*40000) < F('.000829')
    assert F('12.6649200694') * F('0.0789582559161') < 1
    assert F('12.6649200695') * F('0.0789582559160') > 1
    print('PASS',route,'with exact interval joins and reciprocal slope bounds')
    if route in ('update','core'):
        print('This option does not replay the older global exclusions up to 1/1250.')


if __name__ == '__main__':
    main()
