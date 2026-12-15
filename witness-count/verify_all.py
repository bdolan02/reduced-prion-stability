"""Recheck the witness interval, local maps and six whole-space covers."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
PY=[sys.executable,'-I','-B']


def check(ok,message):
    if not ok:
        raise ValueError(message)


def inputs():
    out={}
    for name in ('inputs.sha256','charts.sha256','earlier.sha256'):
        for line in (HERE/name).read_text().splitlines():
            digest,file=line.split('  ')
            p=Path(file)
            check(not p.is_absolute() and '..' not in p.parts and p.as_posix()==file,file)
            check(file not in out and sha256((ROOT/file).read_bytes()).hexdigest()==digest,file)
            out[file]=digest
    for p in HERE.iterdir():
        if p.is_file():
            out['witness-count/'+p.name]=sha256(p.read_bytes()).hexdigest()
    return out


def compare(src,dest,*args):
    result=subprocess.check_output(PY+[ROOT/src,*args],cwd=ROOT)
    check(result==(ROOT/dest).read_bytes(),src)
    print('PASS',src,flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,choices=(1,2,3),default=1)
    args=parser.parse_args()
    start=inputs()
    compare('right-recovery/trap19.py','right-recovery/main.out')
    compare('longer-recovery/identities.py','longer-recovery/identities.txt')
    compare('witness-count/bounds.py','witness-count/bounds.txt')
    compare('witness-count/charts.py','witness-count/charts.txt')
    subprocess.run(PY+[HERE/'verify.py','--jobs',str(args.jobs)],cwd=ROOT,check=True)
    check(start==inputs(),'changed inputs')
    print('PASS all witness calculations and unchanged inputs')


if __name__=='__main__':
    main()
