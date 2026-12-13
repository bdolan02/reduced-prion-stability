"""Exact rational inclusion of the start seed in the interior of Taprooted's chart 00.

Run python3 row00.py pinned-data.lean start.txt.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from sys import argv
from re import findall

if not __debug__:
    raise RuntimeError("Enable assertions")
data=Path(argv[1]).read_bytes()
assert sha256(data).hexdigest()=="a1068d06904870fb14d74c3111c4a2c57fc0c7313d5c20a466dc4f6a558c09dc"
raw=Path(argv[2]).read_bytes()
assert sha256(raw).hexdigest()=="8a64aa8a276e9fc38a27bc4dd011df83334c1c3ceeee70d9dd721f7d3930407d"
H,y,L,r=map(F,raw.decode().split())
assert r==10
t=data.decode().split('def row00 : Row :=')[1].split('def row01 : Row :=')[0]
a=[[F(int(x),2**48) for x in w.split(',')] for w in findall(r'dataP \[([-0-9, ]+)\]',t)[:9]]
assert len(a)==9

class I:
    def __init__(self,l,h=None):
        self.lo=F(l)
        self.hi=self.lo if h is None else F(h)
        assert self.lo<=self.hi
    def __neg__(self):
        return I(-self.hi,-self.lo)
    def __add__(self,b):
        return I(self.lo+b.lo,self.hi+b.hi)
    def __sub__(self,b):
        return self+(-b)
    def __mul__(self,b):
        a=[i*j for i in (self.lo,self.hi) for j in (b.lo,b.hi)]
        return I(min(a),max(a))
    def mag(self):
        return max(abs(self.lo),abs(self.hi))

rad=F(1,10**22)
z=[I(-1),I(H-rad,H+rad),I(y-rad,y+rad)]
def horner(p,s):
    v=I(0)
    for c in reversed(p):
        v=v*s+I(c)
    return v
def minors(s):
    vals=[horner(p,s) for p in a]
    d=[t-q for t,q in zip(z,vals)]
    u=vals[3:6]
    v=vals[6:9]
    J=u[1]*v[2]-u[2]*v[1]
    X=d[1]*v[2]-d[2]*v[1]
    Y=u[1]*d[2]-u[2]*d[1]
    residual=d[0]*J-u[0]*X-v[0]*Y
    return J,X,Y,residual

lo=F('.126131387')
hi=F('.126131388')
assert minors(I(lo))[3].hi< -F(1,10**13)
assert minors(I(hi))[3].lo> F(1,10**13)
J,X,Y,_=minors(I(lo,hi))
assert J.lo>F(3,1000)
assert X.mag()<F(3,256)*J.lo/10**5
assert Y.mag()<F(3,1024)*J.lo/10**5
print("PASS row 00 start-seed containment at gamma=1/640")
print("Residual at left < -1e-13, right > 1e-13, H,y minor > 3/1000")
print("0.126131387 < s < 0.126131388 and |xi|, |eta| < 1e-5")
