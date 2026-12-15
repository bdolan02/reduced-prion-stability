"""Proof of REGION (5) using the 23 polynomials in SHORT_REGION.md."""
from fractions import Fraction as F
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('enable assertions')
xi = F(513,512)
M = 2*xi
cuts = list(map(F,['.01','.45','.47','.48','.49','.498','.5']))
W = [[], [], [10000,9768,9589,9473,8698], [10000,9762,9578,9458,8640],
     [10000,9757,9567,9444,8579], [10000,9752,9559,9432,8526]]
bound = F('.927')
q = F('.77')
assert bound == F('.93')-F('.003') and bound > F('6.16')/7
assert F(17,20)**10 < F(1,5) == 1-F(8,9)*F(1,2)*F(9,5)
assert F('1.7')**20/F('.7')**2 > M**16
assert 1+3+F(9,2)+F(27,6) > 12
assert xi*(F(63,8)+3)/30 < F('.4')
arg = F(1,4)
assert 2*arg*(1+arg*arg/(3*(1-arg*arg))) == F(23,45)


def add(acc,scale,*terms):
    """Accumulate one product after removing the common (1+t)^(-5)."""
    assert len(terms) <= 5
    poly = [F(scale)]
    for v,w in list(terms)+[(1,1)]*(5-len(terms)):
        poly = [v*a+w*b for a,b in zip(poly+[0],[0]+poly)]
    for i,t in enumerate(poly):
        acc[i] += t


def check(l,h,a,b,z1,z2):
    def affine(k,d=0):
        return k+a*d,k+b*d
    assert 0 <= a < b <= F(9,5) and not a < 1 < b
    g = h if a >= 1 else l
    rb = affine(1,-g)
    rl = affine(1,-l)
    price = F(30,2**23)/(1-h)
    m = xi/(1-h)
    if h <= F('.47'):
        price *= (m**20-1-20*(m-1))/(m-1)**2
        Z = j = (F(1),F(1))
    else:
        factor = F(2) if m <= 2 else F('2.005')
        j = affine(1,-F(8,9)*l)
        for w,y in zip((z1,z2),j):
            assert 5000 < w <= 10000 and F(w,10000)**10 <= y
        Z = tuple(factor*F(w,10000)-1 for w in (z1,z2))
        price *= factor**20
    x = affine(0,1)
    loss = price*(1-F('1.8')*g)/2
    row = [F(0)]*6
    if b <= F(1,2):
        add(row,bound,affine(8,-2),rb,Z,Z)
        add(row,-F('6.16')*F(8,7),affine(1,-2),rl,rb,Z,Z)
        add(row,-7*price*xi/30,x,affine(8,-F(1,4)),rb,j,j)
        add(row,-loss*7/2,affine(q**6/7,12/(7*q)),affine(1,-1),j,j)
    else:
        assert a >= F(1,2)
        add(row,bound,rb,Z,Z)
        add(row,-price*xi/30,x,affine(F(63,8)-F(22,45),F(6,5)),rb,j,j)
        add(row,-loss,x,affine(1,-1),j,j)
    assert min(row)>0
    return row


lines = []
for i,(l,h) in enumerate(zip(cuts,cuts[1:])):
    assert l<h
    nodes = [F(0),F(1,2),F(1),F(9,5)]
    if i:
        nodes.insert(3 if i==1 else 2,F(5,4) if i==1 else F(41,50))
    w = W[i] or [0]*len(nodes)
    assert len(w)==len(nodes)
    for k,(a,b) in enumerate(zip(nodes,nodes[1:])):
        row = check(l,h,a,b,w[k],w[k+1])
        values = [int(10**6*c) for c in row]
        assert min(values)>0
        lines.append(' '.join(map(str,[l,h,a,b,min(values)]+values)))
assert len(lines)==23
lines.append('PASS 138 positive coefficient floors and margin above 3/1000')
data = ('\n'.join(lines)+'\n').encode()
if sys.argv[1:] == ['--check']:
    assert data == Path(__file__).with_name('short_region.txt').read_bytes()
elif sys.argv[1:]:
    raise SystemExit('only optional argument is --check')
sys.stdout.buffer.write(data)
