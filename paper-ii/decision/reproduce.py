"""Verify finite observation claims. Add --full to recompile the seven flows."""
import argparse
import os
from hashlib import sha256
from pathlib import Path
from subprocess import run,PIPE
from tempfile import TemporaryDirectory
import sys

here=Path(__file__).resolve().parent
src=here.parent
jobs='record lower upper displacement growth shadow uniform'.split()
def check_list(root,file,destination):
    seen=set()
    for entry in file.read_text().splitlines():
        key,name=entry.split('  ')
        rel=Path(name)
        if rel.is_absolute() or '..' in rel.parts or rel in seen:raise ValueError(name)
        data=(root/rel).read_bytes()
        if sha256(data).hexdigest()!=key:raise ValueError('input mismatch '+name)
        seen.add(rel)
        dst=destination/rel
        dst.parent.mkdir(parents=True,exist_ok=True)
        with dst.open('xb') as stream:stream.write(data)
    print('PASS',file.name,len(seen),flush=True)
def compare(name,cmd,w):
    data=run(cmd,check=True,stdout=PIPE,cwd=w).stdout
    if data!=(here/(name+'.out')).read_bytes():raise ValueError(name+' transcript mismatch')
    (w/'study/decision'/(name+'.out')).write_bytes(data)
    print('MATCH',name,sha256(data).hexdigest(),flush=True)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    parser.add_argument('--ubsan',action='store_true')
    parser.add_argument('--base',type=Path,default=src.parent)
    a=parser.parse_args()
    if not __debug__:raise RuntimeError('do not disable assertions')
    if a.ubsan and not a.full:parser.error('--ubsan requires --full')
    os.umask(0o077)
    with TemporaryDirectory() as td:
        w=Path(td)
        s=w/'study'
        d=s/'decision'
        b=w/'ref'
        check_list(src,here/'checks.sha256',s)
        check_list(a.base,s/'inputs/baseline.sha256',b)
        check_list(a.base,d/'extras.sha256',b)
        if a.full:
            flags=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra']
            if a.ubsan:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
            if os.environ.get('GMP_PREFIX'):
                g=Path(os.environ['GMP_PREFIX']).resolve()
                flags+=['-isystem',str(g/'include'),'-L'+str(g/'lib')]
            flags+=['-I',str(s),'-I',str(b/'periodic-fold'),'-I',str(b/'first-loss/passage')]
            # Reuse the exact cover and its tests without the command-line entry.
            pre,post=(s/'phase.cpp').read_bytes().split(b'\nint main(')
            if not post.startswith(b'int argc,char**argv)'):raise ValueError('cover entry')
            (s/'cover.hpp').write_bytes(pre+b'\n')
            for name in jobs:
                run(flags+[d/(name+'.cpp'),'-lgmpxx','-lgmp','-o',w/name],cwd=w,check=True)
                cmd=[w/name,b/'periodic-fold/seeds/return.txt']
                if name in ['lower','upper']:cmd.append(d/'record.out')
                compare(name,cmd,w)
        compare('margins',[sys.executable,'-I','-B',d/'margins.py'],w)
        print('PASS',('full with UBSan' if a.ubsan else 'full') if a.full else 'archival checks only')
if __name__=='__main__':main()
