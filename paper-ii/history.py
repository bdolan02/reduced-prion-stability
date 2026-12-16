"""Bound signed times and the low-branch y envelope in the public covering proof."""
import argparse,runpy,subprocess,hashlib,sys,os
from pathlib import Path
from tempfile import TemporaryDirectory
HERE=Path(__file__).resolve().parent
def verify(b,h):
    if hashlib.sha256(b).hexdigest()!=h: raise ValueError('hash failure '+h)
    return b
def rep(s,a,b):
    if s.count(a)!=1: raise ValueError(a)
    return s.replace(a,b)
def build(root,w):
    wc=root/'witness-count'
    def pinned(f,h):return verify((wc/f).read_bytes(),h)
    pinned('inputs.sha256','c64f65847c01b5733971a1d0c368d9ff9ad0a33984c20ac24cd3410268fcd608')
    pinned('build.py','24d202a376ba7fcf7568fc99e4c39815d5ad1350e84a469313fe3e7cc103040c')
    m=runpy.run_path(str(wc/'build.py'))
    m['stage'](w)
    data=pinned('check.cpp','329d1b460d0b609982fca1191ead2254a0e1eb058abffb4cb93f63fb62d0db54').decode()
    # Keep the flow calls in their original order. Sum the affine durations
    # and check the extrema of each full transfer on the entire input box.
    code='for(uint32_t i=0;i<n;i++)run(s,gamma,duration());'
    if data.count(code)!=2:raise ValueError('step locations')
    data=data.replace(code,r'''
    Poly elapsed;
    for(uint32_t i=0;i<n;i++){
        Poly delta=duration();
        elapsed+=delta;
        if(family==0||family==1)ensure(s.y.hi()< -7*one,"y initial");
        run(s,gamma,delta);
    }
    if(family>=0) {
        ensure(elapsed.hi()< -8*one,"strip later time");
        if(family<=1)ensure(s.y.hi()< -7*one,"y end");
    } else {
        ensure(elapsed.hi()<33*one,"history");
        if(code==5||code==6||code==8)ensure(elapsed.hi()<6*one,"barrier history");
    }
''')
    (w/'check.cpp').write_text(data)
    (w/'suggest.cpp').write_bytes(pinned('suggest.cpp','e2b0adcc3e8cbdfe229cb2e28e190985a72599bff63b4f55dd0839f904536313'))
    m['compile_one'](w,'check')
    table=pinned('cover.txt','a96b290f326f96743cae50db3c67189769fcdadca43872b5108dbf8df2c0393d')
    return m, {line.split()[1]:line.split() for line in table.decode().splitlines()}
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--base',type=Path,default=HERE.parent)
    p.add_argument('--cache',type=Path)
    p.add_argument('--trees',type=Path)
    p.add_argument('--roots',default='0123NP')
    args=p.parse_args()
    with TemporaryDirectory() as tmp:
        w=Path(tmp)
        m,table=build(args.base.resolve(),w)
        if not args.cache:m['compile_one'](w,'suggest')
        for r in args.roots:
            row=table[r]
            if args.cache:
                b=(args.cache/(r+'.bin')).read_bytes()
            else:
                if args.trees:
                    tree=(args.trees/(r+'.tree')).read_bytes()
                else:
                    tree=subprocess.check_output([w/'suggest',r],cwd=w)
                verify(tree,row[-1])
                b=subprocess.check_output([w/'suggest',r,''],input=tree,cwd=w)
            a=subprocess.check_output([w/'check',r,''],input=b,cwd=w).decode().strip().split()
            if a!=row[:2]+['-']+row[2:-2]:raise ValueError((a,row))
            print(' '.join(a[:9]),'histogram OK',hashlib.sha256(b).hexdigest(),flush=True)
        if args.roots=='0123NP':
            print('PASS all six roots; strip times >8 before projection, negative-strip panel starts and ends y < -7')
            print('PASS maximum checks; reverse endpoint time <33, barrier endpoint time <6')
if __name__=='__main__':main()
