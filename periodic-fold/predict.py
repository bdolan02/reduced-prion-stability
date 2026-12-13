"""Nonrigorous predictors from the arclength trace. Exact joins after rounding."""
from fractions import Fraction as F
import csv, subprocess, sys
from pathlib import Path
scale=10**15
# q=(H0,y0,L,r) with r=6400 gamma
def predictor(vals):
    def mul(p,v):
        return [a*v+b for a,b in zip(p+[0],[0]+p)]
    coeff=[F(0)]*7
    for i,value in enumerate(vals):
        p=[F(1)]
        for j in range(7):
            if j!=i:
                p=[x*F(3,i-j) for x in mul(p,F(3-j,3))]
        coeff=[a+b*value for a,b in zip(coeff,p)]
    v=[round(scale*x) for x in coeff]
    # Endpoints on an even grid.
    L,R=(2*round(vals[j]*scale/2) for j in [0,-1])
    v[0]=(L+R)//2-sum(v[2::2])
    v[1]=(R-L)//2-sum(v[3::2])
    assert sum(v)==R and sum((-1)**i*w for i,w in enumerate(v))==L
    return v
def points(rows,kind,left,right):
    h=kind=='turn'
    j=0 if h else 3
    if kind=='stable': rs=rows[:107]
    elif kind=='saddle': rs=rows[108:213]
    elif kind=='turn': rs=rows[70:122]
    else: raise ValueError(kind)
    labels=[left+(right-left)*F(i,6) for i in range(7)]
    args=[]
    for x in labels:
        q=min(rs,key=lambda u:abs(u[j]-float(x)))
        args.append(f'{q[0]} {q[1]} {q[3]} {0 if h else 2} {float(x)}')
    lines=subprocess.check_output([sys.argv[1]],input='\n'.join(args)+'\n',text=True).splitlines()
    data=list(zip(*[list(map(F,line.split())) for line in lines]))
    data[j]=labels
    assert len(lines)==7
    return [predictor(v) for v in data]
def readtrace():
    with open(sys.argv[2]) as f:
        return [[float(a['H']),float(a['y']),float(a['T'])/128,float(a['gamma'])*6400] for a in csv.DictReader(f)]
if __name__=='__main__':
    rows=readtrace()
    for line in sys.stdin:
        kind,a,b=line.split()
        p=points(rows,kind,F(a),F(b))
        print(kind,*[v for u in p for v in u],flush=True)
