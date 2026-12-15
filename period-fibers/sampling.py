"""Exact comparisons for fold sampling and a finite resonance count."""
from fractions import Fraction as Q
from hashlib import sha256
from math import floor,gcd
from pathlib import Path
import csv
import re

if not __debug__:
    raise RuntimeError('enable assertions')
root=Path(__file__).resolve().parent.parent
pins={
    'fold-threshold/delay.txt':'776d9e55051982714c29bb69e3c759c8d7b60e56c2163f56679421a27f0ed9a4',
    'right-recovery/delay.txt':'4e491457263e9da112e981f9a24f1384e3b795cb7892c4da22539371b054f98f',
    'fold-connection/periods/periods.csv':'90de01edfa50cac22f139f9bbb4accf6ca612ae159a5d0f6c5c216fdc37ded9d',
    'fold-connection/periods/stationary.out':'c6953fd21274cc5b9e0fa02f45e4d75c7ad5ce520bb92f6688437c32ce47d987'
}


def rows(key):
    data=(root/key).read_bytes()
    assert sha256(data).hexdigest()==pins[key]
    return data.decode('ascii').splitlines()


def intervals(key,tag):
    data=[]
    for row in rows(key):
        if row.strip().startswith(tag+' '):
            l,h=map(Q,re.fullmatch(re.escape(tag)+r' \[(\d+\.\d+), (\d+\.\d+)\]',row.strip()).groups())
            assert 0<l<h
            data.append((l,h))
    assert len(data)==2
    return data


def atan(d):
    partial=sum(Q((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(20))
    return partial,partial+Q(1,41*d**41)


l,h=atan(5)
u,v=atan(239)
pi0,pi1=16*l-4*v,16*h-4*u
assert 3<pi0<pi1<4
examples=csv.DictReader(rows('fold-connection/periods/periods.csv'))
edges=[]
for a in examples:
    if a['level']=='zero' and a['fold']=='1':
        b=[]
        for label in ('lo','hi'):
            values=[int(a[t+'_'+label+'_1e7']) for t in ('saddle','attracting')]
            assert values[0]==values[1]
            b.append(Q(values[0],10**7))
        edges.append(tuple(b))
assert len(edges)==2
small,large=intervals('fold-connection/periods/stationary.out','period')
periods=[small,*edges,large]
assert all(0<t<u for t,u in periods)
assert all(u<v for (_,u),(v,_) in zip(periods,periods[1:]))
for (a,b),(file,x,y) in zip(edges,[('fold-threshold',45153410,45153412),('right-recovery',58140908,58140910)]):
    data=intervals(file+'/delay.txt','logarithmic drift')
    d0,d1=max(t for t,_ in data),min(u for _,u in data)
    assert 0<d0<=d1
    assert Q(x,10**8)**2*(1+(2*pi1*d1/a)**2)<1
    assert Q(y,10**8)**2*(1+(2*pi0*d0/b)**2)>1
    print('PASS',file,'first harmonic amplitude strictly between',x,'and',y,'times 10^-8')

# The cadence is exactly 1700. Bound each scaled reciprocal interval strictly between
# two consecutive integers before counting coprime numerators.
d=1700
counts=[0,0,0]
for q in range(1,1001):
    vec=[]
    for lo,hi in reversed(periods):
        a,b=q*d/hi,q*d/lo
        k=floor(a)
        assert k<a<=b<k+1
        vec.append(k)
    for j,(a,b) in enumerate(zip(vec,vec[1:])):
        assert 0<=a<=b
        counts[j]+=sum(gcd(m,q)==1 for m in range(a+1,b+1))
    if q in (1,10,100,1000):
        print('denominator through',q,'ratios AA AS SS',*counts,'pairs',2*sum(counts))
print('PASS 4000 strict endpoint tests')
lo=6*d*(1/small[1]-1/large[0])/pi1**2
hi=6*d*(1/small[0]-1/large[1])/pi0**2
assert Q(1577495515,10**10)<lo<hi<Q(1577495516,10**10)
print('PASS quadratic coefficient strictly between .1577495515 and .1577495516')

# On the signed circle, changing angle from t to -t swaps the periods.
# Codes 102+k use the swapped order for row k. Monomials of degree at
# most three in each variable use the centered periods (T-1700)/200.
zero={int(z['index']):z for z in csv.DictReader(rows('fold-connection/periods/periods.csv'))
      if z['level']=='zero'}
assert sorted(zero)==list(range(102))
chosen=(101,128,28,173,70,0,152,50,83,184,140,39,162,60,17,146)
exps=[(a,b) for a in range(4) for b in range(4)]
idx=range(len(exps))


def centered(row,kind):
    l,h=(int(row[kind+'_'+s+'_1e7']) for s in ('lo','hi'))
    assert 0<l<=h
    return Q(l+h-34*10**9,4*10**9),Q(h-l,4*10**9)


def test_rank():
    M=[]
    error=[]
    for k in chosen:
        z=zero[k%102]
        (x,dx),(y,dy)=(centered(z,s) for s in ('attracting','saddle'))
        if k>=102:
            x,dx,y,dy=y,dy,x,dx
        M.append([x**a*y**b for a,b in exps])
        error.append(sum((abs(x)+dx)**a*(abs(y)+dy)**b-abs(x)**a*abs(y)**b for a,b in exps))
    identity=[[int(i==j) for j in idx] for i in idx]
    R=[row+unit for row,unit in zip(M,identity)]
    for k in idx:
        r=next(i for i in range(k,len(R)) if R[i][k])
        R[k],R[r]=R[r],R[k]
        R[k]=[x/R[k][k] for x in R[k]]
        for i in idx:
            if i!=k:
                R[i]=[x-R[i][k]*u for x,u in zip(R[i],R[k])]
    B=[row[len(exps):] for row in R]
    assert [[sum(x*r[j] for x,r in zip(row,M)) for j in idx] for row in B]==identity
    upper=max(sum(abs(x)*e for x,e in zip(row,error)) for row in B)
    ceiling=-floor(-upper*10**8)
    assert ceiling==47733582
    print('PASS periods rank 16, inverse times perturbation norm at most',ceiling,'times 10^-8')


test_rank()
