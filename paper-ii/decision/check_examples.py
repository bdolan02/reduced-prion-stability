"""Verify the all-phase example table. Use --full to recompute the trajectories."""
from pathlib import Path
from fractions import Fraction as F
from argparse import ArgumentParser
from collections import Counter
from tempfile import TemporaryDirectory
from subprocess import run, PIPE
from hashlib import sha256
from csv import DictReader
from itertools import product
import os
import re

src=Path(__file__).resolve().parents[1]
def pin(root,listing,output):
    names=set()
    for line in listing.read_text().splitlines():
        key,path=line.split('  ')
        rel=Path(path)
        if rel in names or rel.is_absolute() or '..' in rel.parts:raise ValueError(path)
        names.add(rel)
        data=(root/rel).read_bytes()
        if sha256(data).hexdigest()!=key:raise ValueError('changed '+path)
        dst=output/rel
        if dst.exists():
            if dst.read_bytes()!=data:raise ValueError('staged '+path)
            continue
        dst.parent.mkdir(parents=True,exist_ok=True)
        with dst.open('xb') as out:out.write(data)
    print('PASS',listing.name,len(names),flush=True)
def vals(data,pattern):
    return [tuple(map(F,pair)) for pair in re.findall(pattern+r'\[([0-9.]+), ([0-9.]+)\]',data)]
def audit(s):
    def read(p):return (s/p).read_text()
    def table(p):
        with (s/'tables'/p).open() as f:return list(DictReader(f))
    def pair(row,field):return tuple(F(row[field+'_'+i]) for i in ('lo','hi'))
    P,=vals(read('results/seed.out'),r'period ')
    measurements=read('results/phase.out')
    lam,=vals(measurements,'Lambda ')
    roots=vals(measurements,r'root panel \d+ time ')
    assert len(roots)==2 and lam==(F('1.7039641251746908242'),F('1.7039641251746908243'))
    c=(F('1.452')*F('1.7')**2+2*F('3.552')*F('1.7')+F('4.501'))/(2*(lam[0]-F('.054')**2))
    assert c < 7
    bands={(int(r['n']),int(r['band'])):r for r in table('intervals.csv')}
    assert len(bands)==8
    tags=['root1','root2']+[f'{i}/128' for i in range(128)]
    rows=table('decision_examples.csv')
    assert len(rows)==2080
    cuts=list(map(F,['1.02','1.13','1.31','1.41','1.752']))
    times=[(1335,2850),(1215,2790),(1165,2725),(1065,1495)]
    counts=Counter()
    demonstrated={}
    for r,(tag,n,j,m) in zip(rows,product(tags,range(6,10),(1,-1),(1,2))):
        assert (r['start'],int(r['exponent']),int(r['sign']),int(r['m']))==(tag,n,j,m)
        if tag.startswith('root'):
            h=int(tag[-1])
            th=roots[h-1]
            band=bands[n,h]
            assert pair(band,'hidden_left')[1]<th[0]<=th[1]<pair(band,'hidden_right')[0]
            assert r['label']=='A'
        else:
            f=F(tag)
            th=(f*P[0],f*P[1])
            a,b=bands[n,1],bands[n,2]
            if th[1]<pair(a,'basin_left')[0] or pair(b,'basin_right')[1]<th[0]:eq=1
            else:
                assert pair(a,'basin_right')[1]<th[0] and th[1]<pair(b,'basin_left')[0]
                eq=-1
            assert r['label']==('e' if j==eq else 'A')
        a,b=pair(r,'phase')
        assert a<=th[0]<=th[1]<=b and b-a<=F('1e-12')
        d0,d1=pair(r,'D0')
        assert 0<d0<=d1<192*F(10)**(-n)
        if m==1:prior=(d0,d1)
        else:assert prior==(d0,d1)
        k=int(r['index'])
        assert 4<=k<110
        # Recompute from the printed D0 interval, ignoring the solver's z.
        t0=1000*d0*lam[0]**k/m
        t1=1000*d1*lam[1]**k/m
        assert t1/lam[1]<cuts[0]<=t0
        z0,z1=pair(r,'z')
        assert max(z0,t0)<=min(z1,t1)
        h=int(r['row_lo'])
        assert 1<=h<=4 and int(r['row_hi'])==h
        assert cuts[h-1]<=min(z0,t0) and max(z1,t1)<cuts[h]
        counts[h]+=1
        v,w=times[h-1]
        low=(k+1)*P[0]-th[1]+v
        high=(k+1)*P[1]-th[0]+w
        l,u=pair(r,'time')
        assert l<=low<high<=u and w-v<=u-l<=w-v+F('.000002')<P[0]
        assert low-l<=F('.000001') and u-high<=F('.000001')
        if tag=='0/128' and n==6:assert l<(9216 if m==1 else 10880)<=u
        if tag.startswith('root') and n==6:
            if j==1:demonstrated[tag,m]=(r['time_lo'],r['time_hi'])
            else:assert demonstrated[tag,m]==(r['time_lo'],r['time_hi'])
    print('PASS graph remainder, signs and visibility, index, bin and outward times',len(rows),sorted(counts.items()))
    for (tag,m),ends in demonstrated.items():print(tag,m,*ends)
def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    parser.add_argument('--ubsan',action='store_true')
    parser.add_argument('--base',type=Path,default=src.parent)
    a=parser.parse_args()
    if not __debug__:raise RuntimeError('do not disable assertions')
    if a.ubsan and not a.full:parser.error('--ubsan requires --full')
    os.umask(0o077)
    with TemporaryDirectory() as td:
        w=Path(td); s=w/'study'; ref=w/'base'
        pin(src,src/'decision/example-pins.sha256',s)
        pin(src,s/'decision/checks.sha256',s)
        pin(a.base,s/'inputs/baseline.sha256',ref)
        audit(s)
        if a.full:
            flags=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra']
            if a.ubsan:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
            if os.environ.get('GMP_PREFIX'):
                g=Path(os.environ['GMP_PREFIX']).resolve()
                flags+=['-isystem',str(g/'include'),'-L'+str(g/'lib')]
            run(flags+['-I',ref/'periodic-fold',s/'decision/examples.cpp','-lgmpxx','-lgmp','-o',w/'probe'],check=True,cwd=w)
            out=run([w/'probe',ref/'periodic-fold/seeds/return.txt'],stdout=PIPE,check=True,cwd=w).stdout
            if out!=(s/'tables/decision_examples.csv').read_bytes():raise ValueError('different CSV')
            print('MATCH decision_examples.csv',sha256(out).hexdigest())
        print('PASS',('full with UBSan' if a.ubsan else 'full') if a.full else 'archival checks only')
if __name__=='__main__':main()
