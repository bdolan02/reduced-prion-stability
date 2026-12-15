"""Derivatives along a graph of closing solutions. All arithmetic outward, rational."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from argparse import ArgumentParser
from hashlib import sha256
from tempfile import TemporaryDirectory
import os
import re
import subprocess

if not __debug__:
    raise RuntimeError("Enable assertions")

# bdolan02, AI-assisted with OpenAI Codex (GPT-6).
# Read prior folds and consistency data, never precomputed variational output.
HERE = Path(__file__).resolve().parent
SEEDS = ('periodic-fold/seeds/fold.txt','right-recovery/right.txt')
SLOPES = ('fold-threshold/sensitivity.txt','right-recovery/sensitivity.txt')
REPORT = 'observables/periods.txt'
PINS = {
    'periodic-fold/seeds/fold.txt': '7260c5f798fca526d9b209fb29c93141ee69e87ed308388651848eeaaea6141e',
    'right-recovery/right.txt': '3a3a77598efbbca9f95f683ea8b6fe15004add11ba8246fdffbe5436340c23de',
    'fold-threshold/sensitivity.txt': '5cbe6742a36a913dc1f0de7e81ec9ee5eeb9a251c42f50bafa068fb6466f64df',
    'right-recovery/sensitivity.txt': '4813cd8abd6b982239f1ef57cf437673dbadb18230a57e2d4bf14894a85928d6',
    'observables/periods.txt': 'ffb6422cc936eafd224c1d90228893b87a49aaa4b75119b3086d79a28ae418d4',
}
def load(root):
    data={}
    for name,pin in PINS.items():
        content=(root/name).read_bytes()
        if sha256(content).hexdigest()!=pin:
            raise ValueError("Input digest mismatch for "+name)
        data[name]=content.decode("ascii").splitlines()
    return data

def build(work,prefix):
    flags=[os.environ.get("CXX","c++"),"-std=c++20","-O3","-fno-fast-math","-ffp-contract=off"]
    if prefix:
        flags.extend(["-isystem",str(prefix/"include"),"-L"+str(prefix/"lib")])
    exe=work/"nonshear"
    subprocess.run(flags+[str(HERE/"nonshear.cpp"),"-lgmpxx","-lgmp","-o",str(exe)],
                   cwd=work,check=True)
    return exe

def fresh(work,exe,data,k):
    coords=" ".join(data[SEEDS[k]]).split()
    if k:
        assert len(coords)==5 and F(coords.pop(3))==0
    assert len(coords)==4
    path=work/"seed"
    path.write_text("\n".join(coords)+"\n",encoding="ascii")
    payload=subprocess.check_output([str(exe),str(path)],cwd=work)
    return list(map(F,coords)),payload.decode("ascii").splitlines()

BASE=10**82
def down(x):return F((F(x)*BASE)//1,BASE)
def up(x):return -down(-F(x))
def decimal(n,places):
    a,b=divmod(abs(n),10**places)
    return ('-' if n<0 else '')+str(a)+'.'+str(b).zfill(places)
class R:
    def __init__(self,l,h=None):
        h=l if h is None else h
        assert F(l)<=F(h)
        self.lo=down(l);self.hi=up(h)
    def zero(self):assert self.lo<=0<=self.hi,self
    def sg(self):return 1 if self.lo>0 else -1 if self.hi<0 else 0
    def meets(self,r):
        assert max(self.lo,r.lo)<=min(self.hi,r.hi),(self,r)
        return self
    def inside(self,r):return r.lo<=self.lo<=self.hi<=r.hi
    def show(self,n=19):
        return '['+decimal((10**n*self.lo)//1,n)+', '+decimal(-((-10**n*self.hi)//1),n)+']'
    def __repr__(self):return self.show()
    def __add__(a,b):
        b=asr(b)
        return R(a.lo+b.lo,a.hi+b.hi)
    __radd__=__add__
    def __neg__(a):return R(-a.hi,-a.lo)
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        b=asr(b)
        p=[x*y for x in (a.lo,a.hi) for y in (b.lo,b.hi)]
        return R(min(p),max(p))
    __rmul__=__mul__
    def reciprocal(a):
        assert a.sg()
        return R(1/a.hi,1/a.lo)
    def __truediv__(a,b):return a*asr(b).reciprocal()
    def __rtruediv__(a,b):return asr(b)*a.reciprocal()
def asr(v):return v if isinstance(v,R) else R(v)
def det(A):
    if not A:return R(1)
    return sum((-1)**j*t*det([row[:j]+row[j+1:] for row in A[1:]]) for j,t in enumerate(A[0]))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):
    return [x[j-2]*y[j-1]-x[j-1]*y[j-2] for j in range(3)]
def readrows(s):
    return [R(a,b) for a,b in re.findall(r'\[(-?\d+\.\d+), (-?\d+\.\d+)\]',s)]
def interval(s):
    a,=readrows(s)
    return a
def seedtest(k,seed,output):
    records=iter(output)
    bits,panels,order,prec=map(int,next(records).split())
    assert (bits,panels,order,prec)==(252,400,38,22)
    assert 2*F(1,4)**49/factorial(49)<F(1,2**bits)
    def get():
        center,err=map(int,next(records).split())
        assert err>=0
        return R(F(center-err,2**bits),F(center+err,2**bits))
    q=[get() for _ in range(4)]
    radius=F(1,10**prec)
    for z,a in zip(q,seed):assert R(a-radius,a+radius).inside(z)
    X0=get()
    alt=sum(F((-1)**k,factorial(k)) for k in range(81))
    e=R(alt-F(1,factorial(81)),alt)
    assert (R(seed[0]-radius,seed[0]+radius)-e/128).inside(X0)
    Y,F1,F2=[[[get() for t in range(21)] for i in range(3)] for j in range(3)]
    assert not list(records)
    for i,b in enumerate([-1,X0,q[1]]):(Y[i][0]-b).zero()
    speed=F1[0][0];assert speed.hi<0
    print('Cycle',k,'scaled time L',q[2],'mu T',q[2]*128,'gamma',(q[3]/6400).show(24),'section speed',speed)
    return q,e,Y,F1,F2
NAMES=('A','B','beta','p')
def graph(k,seed,output):
    q,em1,Y,F1,F2=seedtest(k,seed,output)
    # G=(x(L)+1,X(L)-X0,y(L)-y0). Labels 0=L,1=X0,2=y0,3=r,...
    C=[[F1[i][0] if j==0 else Y[i][j]-int(j==i and 1<=j<=2) for i in range(3)] for j in range(8)]
    def Hess(i,j):
        if i==0 and j==0:return [2*z[0] for z in F2]
        if 0 in (i,j):return [z[max(i,j)] for z in F1]
        i,j=sorted([i,j]);assert i in [1,2] and i<=j<=7
        slot=(7+j if i==1 else 13+j)
        return [z[slot]*(2 if i==j else 1) for z in Y]
    K=[C[2],C[0],C[3]] # y,L,r
    rows=[cross(K[i-2],K[i-1]) for i in range(3)]
    B=dot(rows[2],C[3])
    assert B.sg()==(1 if k else -1)
    dual=[[v/B for v in w] for w in rows]
    for i in range(3):
        for j in range(3):(dot(dual[i],K[j])-int(i==j)).zero()
    def first(j):
        # Hold X0 fixed when varying a parameter. For j=1, vary X0 itself.
        return {j:R(1),2:-dot(dual[0],C[j]),0:-dot(dual[1],C[j]),3:-dot(dual[2],C[j])}
    def check_closure(direction):
        for i in range(3):sum(v*C[j][i] for j,v in direction.items()).zero()
    tangent=first(1)
    tangent.pop(3).zero() # At the inherited certified fold r_X=0 exactly.
    check_closure(tangent)
    def mixed(b):
        # Return r_XZ on the solution graph, Z=X or an external parameter at fixed X.
        rhs=[R(0) for i in range(3)]
        for i,x in tangent.items():
            for j,y in b.items():
                pair=Hess(i,j)
                for t in range(3):rhs[t]+=x*y*pair[t]
        return -dot(dual[2],rhs)
    curvature=mixed(tangent)
    J=B*B*curvature
    assert J.sg()==(-1 if k else 1)
    print('Graph det',B,'r_XX',curvature,'equivalent J',J)
    print('dy/dX',tangent[2],'dL/dX',tangent[0])
    values=[]
    for j,name in enumerate(NAMES,4):
        v=first(j)
        check_closure(v)
        # Along the fold, differentiate r_X(X,theta)=0.
        xprime=-mixed(v)/curvature
        hprime=xprime+(em1/128 if name=='B' else 0)
        total={h:v.get(h,0)+xprime*tangent.get(h,0) for h in (0,1,2,3,j)}
        check_closure(total)
        mixed(total).zero()
        vals=[total[3]/6400,total[0]*128,hprime,total[2]]
        assert all(a.sg() for a in vals)
        print(name,'gamma',vals[0],'mu T',vals[1],'H',vals[2],'y',vals[3])
        values.append(vals)
    return J,values
def compare(data,calcs,full):
    lines=data[REPORT]
    assert len(lines)==23 and lines[-1]=='PASS boundary and period derivatives'
    names=['lower','upper']
    for t,(steps,n) in enumerate(((288,40),(320,42))):
        for k,lab in enumerate(names):
            old=data[SLOPES[k]]
            lines0=lines[t*11+5*k:t*11+5*k+5]
            assert lines0[0].startswith(f'{lab} panels {steps} order {n} determinant ')
            J,coeff=calcs[k]
            J.meets(interval(lines0[0]))
            for j,name in enumerate(NAMES):
                prev=[interval(text) for text in old if text.startswith('d gamma / d '+name+' ')]
                assert len(prev)==2
                line=lines0[j+1]
                assert line.startswith(f'axis {name} gamma ') and ' period ' in line
                row=readrows(line); assert len(row)==4
                assert ' H ' in line and ' y ' in line
                for z in prev:
                    row[0].meets(z)
                    coeff[j][0].meets(z)
                for i,z in enumerate(row):
                    v=coeff[j][i]
                    v.meets(z)
                    assert v.sg()==z.sg()
        assert lines[t*11+10].startswith('boundary and period determinant ')
        full.meets(interval(lines[t*11+10]))

def run(root,prefix):
    data=load(root)
    with TemporaryDirectory() as temp:
        work=Path(temp).resolve()
        exe=build(work,prefix)
        values=[graph(k,*fresh(work,exe,data,k)) for k in range(2)]
    M=[[v[col] for v in result] for col in range(2) for J,result in values]
    full=det(M)
    print('Independent 4 x 4 determinant',full)
    assert full.lo>0
    compare(data,values,full)
    print('PASS two 3 x 3 graph projections, 32 derivatives and 4 x 4 determinant')

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path.cwd(),help='repository root')
    parser.add_argument('--gmp-prefix',type=Path)
    args=parser.parse_args()
    run(args.root.resolve(),args.gmp_prefix.resolve() if args.gmp_prefix else None)
