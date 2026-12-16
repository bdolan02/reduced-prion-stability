"""Exact rotation bounds for the two marked cycles. No float input or decisions."""
from fractions import Fraction as F
from pathlib import Path
from math import floor, ceil
import re

if not __debug__:
    raise RuntimeError('assertions required')
base=Path(__file__).resolve().parent/'results'
raw=(base/'returns.out').read_text().splitlines()
assert raw[-1]=='PASS product cover and diagonal folds'
def box(line,k=0):
    a,b=map(F,re.findall(r'\[(-?[.0-9]+), (-?[.0-9]+)\]',line)[k])
    assert a<=b
    return a,b
def fmt(x,n,up=False):
    m=(ceil if up else floor)(x*10**n)
    s=str(abs(m)).rjust(n+1,'0')
    return ('-' if m<0 else '')+s[:-n]+'.'+s[-n:]
def show(a,b,n):
    assert a<=b
    return f'[{fmt(a,n)}, {fmt(b,n,True)}]'
def lines(tag):
    selected=[line for line in raw if line.startswith(tag)]
    assert len(selected)==1
    return selected[0]
p,P=box(lines('S tiles 397 period'))
t,T=box(lines('A tiles 460 period'))
assert F(1587)<p<P<1588 and 1839<t<T<1840
lam,Lam=box(next(l for l in (base/'phase.out').read_text().splitlines() if l.startswith('Lambda ')))
assert F('1.7')<lam<Lam<F('1.71')
alpha0,alpha1=p/T,P/t
# Two rational neighbors of determinant 1. Any rational strictly between
# has denominator at least the sum by the integer inverse matrix.
a,b,c,d=4356335566969177924281,5049680396119128111814,8635797506193670079299,10010252126242865114585
assert b*c-a*d==1 and F(a,b)<alpha0<=alpha1<F(c,d)
q=b+d
print('PASS rotation denominator at least',q,'if rational')
# Offsets w in time units. Omitted arcs in turns of A.
arcs=[]
total_lo=total_hi=F(0)
for level in (-1,0,1):
    k=raw.index(f'level {level}')
    assert raw[k+1].startswith('fall t') and raw[k+2].startswith('rise t')
    l,L=box(raw[k+1],2)
    u,U=box(raw[k+2],2)
    assert 7<l<L<11<100<311<u<U<313
    lo,hi=1-(U-l)/t,1-(u-L)/T
    s,S=box(raw[k+3])
    assert lo<=S and hi>=s and F('.83')<lo<hi<F('.84')
    if level:
        arcs.append(((l/T,L/t),(u/T,U/t)))
        total_lo+=lo
        total_hi+=hi
        print('level',level,'fraction',show(lo,hi,24))
assert arcs[0][0][1]<arcs[1][0][0] and arcs[1][1][1]<arcs[0][1][0]
s,S=box(lines('sum '))
assert total_lo<=S and total_hi>=s
print('mean under uniform initial phase',show(total_lo,total_hi,24))
lower,upper=total_lo-F(2,q),total_hi+F(2,q)
print('all limiting rates per S turn',show(lower,upper,21))
print('all limiting rates per original unit',show(lower/P,upper/p,24))

# ln x = 2 atanh((x-1)/(x+1)). Bound the tail by its first
# coefficient times a geometric series.
def ln(x):
    assert 1<x<=2
    z=(x-1)/(x+1)
    assert isinstance(z,F)
    m=32
    u=2*sum(z**(2*j+1)/(2*j+1) for j in range(m))
    return u,u+2*z**(2*m+1)/((2*m+1)*(1-z*z))
lo10,hi10=[3*y+x for y,x in zip(ln(F(2)),ln(F(5,4)))]
per_lo=lower*lo10/ln(Lam)[1]
per_hi=upper*hi10/ln(lam)[0]
print('all limiting rates per log10(1+d/r)',show(per_lo,per_hi,17))
print('all limiting rates per natural logarithm',show(lower/ln(Lam)[1],upper/ln(lam)[0],17))

def count(n):
    # Pull each wall back to the start of the block. Neither endpoint of
    # the interval for a wall can coincide with another or the zero seam.
    value=2*n
    events=[]
    for j in range(n):
        for left,right in arcs:
            cuts=[]
            for side,(u,U) in enumerate((left,right)):
                x,X=u-j*alpha1,U-j*alpha0
                a=floor(x)
                assert a<x<X<a+1
                cuts.append(x-a)
                events.append((x-a,X-a,2*side-1))
            if cuts[0]>cuts[1]:
                value-=1
    start=value
    low=high=value
    last=F(0)
    margin=F(1)
    for a,b,step in sorted(events):
        assert last<a
        margin=min(margin,a-last)
        value+=step
        low=min(low,value)
        high=max(high,value)
        last=b
    margin=min(margin,1-last)
    assert start==value and margin>F(1,10**10) and len(events)==4*n
    # At a boundary just one summand changes, and its value is the lower.
    print('block',n,'minimum',low,'maximum',high,'endpoint clearance >',fmt(margin,10))
    return low,high
for n in (1,2,3,7,22,51,73,100,365,1000,4096):
    lo,hi=count(n)
    if n==51:assert (lo,hi)==(84,86)
print('PASS exact block counts and rate bounds')
