"""Check the endpoint slope and curvature data for parameter profiles."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import re

if not __debug__:
    raise RuntimeError('Enable assertions.')
here=Path(__file__).resolve().parent
files=['periodic-fold/seeds/fold.txt','fold-threshold/sensitivity.txt',
       'fold-connection/curve.out','fold-connection/descending.out',
       'fold-connection/right.txt','fold-connection/right.out']
pins=(here/'profiles.sha256').read_text().splitlines()
assert len(files)==len(pins)
contents=[]
for name,line in zip(files,pins):
    raw=(here.parent/name).read_bytes()
    assert sha256(raw).hexdigest()+'  '+name==line
    contents.append(raw.decode('ascii'))
lo,deriv,left,right,hi,test=contents


def pair(line,name):
    pattern=re.escape(name)+r' \[(-?[0-9.]+), (-?[0-9.]+)\]'
    row,=re.findall(pattern,line)
    a,b=map(Q,row)
    assert a<b
    return a,b


slopes=[pair(s,'d gamma / d p') for s in deriv.splitlines() if s.startswith('d gamma / d p ')]
assert len(slopes)==2 and slopes[0]==slopes[1]
a,b=slopes[0]
cmin,cmax=1/b,1/a
assert Q('12.6649200694')<cmin<cmax<Q('12.6649200695')
a,b=pair(test,'  slope')
dmin,dmax=-10*b,-10*a
assert Q('24.24830654637')<=dmin<dmax<=Q('24.24830654638')
print('Lower inward slope in (12.6649200694,12.6649200695)')
print('Upper inward slope in [24.24830654637,24.24830654638]')

rho=Q(1,10**22)
r1,r2=Q(lo.split()[-1]),Q(hi.split()[-1])
assert len(lo.split())==4 and len(hi.split())==5 and Q(hi.split()[3])==0
d=Q(1,200000)
dr=6400*d
assert 0<r1-rho<r1+rho+dr<10<r2-rho-dr<r2+rho<6400*Q(171,80000)
for row,base,span,low,high,word in [
        (left.splitlines()[0],53000,(r1-rho,r1+rho+dr),14460,20127,'lower'),
        (right.splitlines()[-1],136000,(r2-rho-dr,r2+rho),-48759,-27981,'upper')]:
    assert row.split()[:2]==[str(base),str(base+1000)] and row.endswith(' PASS')
    assert Q(base,10000)<span[0]<span[1]<Q(base+1000,10000)
    f,g=pair(row,'curvature')
    assert low<64000*f<64000*g<high
    print(word,'curvature on inward [0,1/200000] between',low,'and',high)

assert cmin>12 and dmin>24
assert 14460//2==7230 and 20127<2*10064
assert dmin-48759*Q(1,400000)>24+(dmin-24)/2
print('PASS input hashes, scaling, signs and endpoint bounds')
