"""Replay the enclosure of phase lengths, averages and coverage times."""
from pathlib import Path
from argparse import ArgumentParser
from tempfile import TemporaryDirectory
from subprocess import run,PIPE
from hashlib import sha256
import os,sys

src=Path(__file__).resolve().parents[1]

def stage(base,listing,target):
    names=set()
    for line in listing.read_text().splitlines():
        key,path=line.split('  ')
        rel=Path(path)
        if rel in names or rel.is_absolute() or '..' in rel.parts:raise ValueError(path)
        names.add(rel)
        data=(base/rel).read_bytes()
        if sha256(data).hexdigest()!=key:raise ValueError('changed '+path)
        dst=target/rel
        dst.parent.mkdir(parents=True,exist_ok=True)
        with dst.open('xb') as f:f.write(data)
    print('PASS',listing.name,len(names),flush=True)

def compare(w,d,name,cmd):
    data=run(cmd,cwd=w,check=True,stdout=PIPE).stdout
    if data!=(d/(name+'.out')).read_bytes():raise ArithmeticError('transcript mismatch '+name)
    print('MATCH',name,sha256(data).hexdigest(),flush=True)

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,default=src.parent)
    p.add_argument('--full',action='store_true')
    p.add_argument('--ubsan',action='store_true')
    a=p.parse_args()
    if not __debug__:raise RuntimeError('do not disable assertions')
    if a.ubsan and not a.full:p.error('--ubsan requires --full')
    os.umask(0o077)
    with TemporaryDirectory() as td:
        w=Path(td); s=w/'study'; d=s/'decision'; b=w/'ref'
        stage(src,src/'decision/length-pins.sha256',s)
        stage(src,d/'checks.sha256',s)
        stage(a.base,s/'inputs/baseline.sha256',b)
        if a.full:
            flags=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra']
            if a.ubsan:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
            if os.environ.get('GMP_PREFIX'):
                g=Path(os.environ['GMP_PREFIX']).resolve()
                flags+=['-isystem',str(g/'include'),'-L'+str(g/'lib')]
            front,end=(s/'phase.cpp').read_bytes().split(b'\nint main(')
            if not end.startswith(b'int argc,char**argv)'):raise ValueError('cover entry')
            (s/'cover.hpp').write_bytes(front+b'\n')
            run(flags+['-I',s,'-I',b/'periodic-fold',d/'fractions.cpp','-lgmpxx','-lgmp','-o',w/'probe'],cwd=w,check=True)
            compare(w,d,'fractions',[w/'probe',b/'periodic-fold/seeds/return.txt'])
        for name in ['phase_length','durations','mean']:
            compare(w,d,name,[sys.executable,'-I','-B',d/(name+'.py')])
        for role,stem in [('analytic','bounds'),('max','check')]:
            path=s/'review'/role/'length'
            compare(s,path,stem,[sys.executable,'-I','-B',path/(stem+'.py')])
        print('PASS',('full with UBSan' if a.ubsan else 'full') if a.full else 'archival checks only')
if __name__=='__main__':main()
