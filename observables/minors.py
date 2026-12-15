"""Exact rational signs and local inverse bounds for the two-fold outputs."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from pathlib import Path
from math import prod, factorial, comb
from hashlib import sha256
import re

if not __debug__:
    raise SystemExit("enable assertions")
here=Path(__file__).resolve().parent
root=here.parent


def verify_inputs():
    for row in (here/'inputs.sha256').read_text().splitlines():
        h,f=row.split('  ')
        assert sha256((root/f).read_bytes()).hexdigest()==h


class Box:
    def __init__(self,a,b=None):
        self.a=Q(a)
        self.b=self.a if b is None else Q(b)
        assert self.a<=self.b

    def maxabs(self):return max(abs(self.a),abs(self.b))
    def minabs(self):
        assert self.a>0 or self.b<0
        return min(abs(self.a),abs(self.b))

    def __mul__(self,t):
        if not isinstance(t,Box):t=Box(t)
        v=(self.a*t.a,self.b*t.a,self.a*t.b,self.b*t.b)
        return Box(min(v),max(v))
    __rmul__=__mul__

    def __truediv__(self,t):
        if not isinstance(t,Box):t=Box(t)
        assert t.a>0
        return self*Box(1/t.b,1/t.a)

    def __neg__(self):return Box(-self.b,-self.a)
    def __add__(self,t):
        if not isinstance(t,Box):t=Box(t)
        return Box(self.a+t.a,self.b+t.b)
    __radd__=__add__
    def __sub__(self,t):return self+(-t)

    def meets(self,t):return max(self.a,t.a)<=min(self.b,t.b)
    def display(self,n=13):
        def one(x,down):
            v=x*10**n
            k=v//1 if down else -((-v)//1)
            a,b=divmod(abs(k),10**n)
            return ('-' if k<0 else '')+str(a)+'.'+str(b).zfill(n)
        return '['+one(self.a,True)+', '+one(self.b,False)+']'


def minor(M,R,C):
    assert len(R)==len(C)
    ans=Box(0)
    for p in permutations(C):
        inversions=sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        term=prod(M[i][j] for i,j in zip(R,p))
        ans=ans+(-term if inversions%2 else term)
    return ans


def inverse_limit(M,R,C):
    d=minor(M,R,C).minabs()
    def delete(A,x):return tuple(z for z in A if z!=x)
    rowmax=max(sum(minor(M,delete(R,i),delete(C,j)).maxabs()
                   for i in R) for j in C)
    return (rowmax/d)//1+1


def intervals(line):
    return [Box(a,b) for a,b in re.findall(r'\[(-?\d+\.\d+), (-?\d+\.\d+)\]',line)]


def read():
    axes=['A','B','beta','p']
    names=['lower','upper']
    paths=['fold-threshold/sensitivity.txt','right-recovery/sensitivity.txt']
    old=[]
    for path in paths:
        lines=(root/path).read_text().splitlines()
        rows=[]
        for k in axes:
            z=[intervals(t)[0] for t in lines if t.startswith('d gamma / d '+k+' ')]
            assert len(z)==2
            rows.append(z)
        old.append(rows)
    lines=(here/'periods.txt').read_text().splitlines()
    assert len(lines)==23 and lines[-1]=='PASS boundary and period derivatives'
    results=[]
    for iteration,(panels,order) in enumerate([(288,40),(320,42)]):
        M=[[] for _ in range(8)]
        for k,name in enumerate(names):
            start=iteration*11+5*k
            assert lines[start].startswith(f'{name} panels {panels} order {order} determinant ')
            intervals(lines[start])[0].minabs()
            for j,axis in enumerate(axes):
                line=lines[start+1+j]
                assert line.startswith('axis '+axis+' gamma ')
                g,t,h,y=intervals(line)
                assert all(g.meets(o) for o in old[k][j])
                M[k].append(g)
                M[2+k].append(t)
                M[4+k].append(h)
                M[6+k].append(y)
        line=lines[iteration*11+10]
        assert line.startswith('boundary and period determinant ')
        val=intervals(line)[0]
        val.minabs()
        assert val.meets(minor(M,range(4),range(4)))
        results.append(M)
    for i in range(8):
        for j in range(4):
            assert results[0][i][j].meets(results[1][i][j])
    return results[0]


def seed(path):
    vals=list(map(Q,(root/path).read_text().split()))
    assert len(vals)==4 or (len(vals)==5 and vals[3]==0)
    radius=Q(1,10**21)   # strictly wider than the certified cube radius
    def bound(x):return Box(x-radius,x+radius)
    return bound(vals[2])*128,bound(vals[-1])/6400


def evaluate(M,axes,L,U):
    print('Raw gamma, gamma, mu T, mu T determinant',minor(M,range(4),range(4)).display(18))
    scales=[6400,6400,Q(1,128),Q(1,128),1,1,1,1]
    A=[[v*scales[j] for v in row] for j,row in enumerate(M)]
    # Marked X = H - B exp(-1)/128. Alternating odd and even partial sums.
    def partial(n):return sum(Q((-1)**i,factorial(i)) for i in range(n+1))
    shift=Box(partial(31),partial(32))/128
    for j in [4,5]:
        A[j][1]=A[j][1]-shift
    print('Rows l u s t c d e f are r-, r+, L-, L+, X-, X+, y-, y+')
    print('Columns in order',*axes,'with S = beta')
    ratio=[(L*v-U*w)/(L*L) for w,v in zip(M[2],M[3])]
    print('Upper to lower period ratio',(U/L).display())
    print('Ratio derivatives',*(v.display(17) for v in ratio))
    C=A[:2]+[ratio]+A[4:]
    print('Rows l u q c d e f replace the periods by the ratio')
    return A,C


def affine(F,J,names):
    """All square submatrices. The last two columns give p0 and kappa."""
    assert len(F)==len(J)==len(names)
    for a,b in zip(F,J):
        assert all(x.a==y.a and x.b==y.b for x,y in zip(a[:3],b[:3]))
    M=[a+[b[3]] for a,b in zip(F,J)]
    n=len(M)
    print('Affine incidence p = p0 + kappa gamma, rows',names,'columns ABSpk')
    valid=[]
    exceptions=[]
    four=[]
    for k in range(1,6):
        signs=[]
        bounds=[]
        fixed=[]
        power=[]
        orientation={}
        for R in combinations(range(n),k):
            rows=''.join(names[i] for i in R)
            one_side=set(rows)<=set('lsce') or set(rows)<=set('utdf')
            for C in combinations(range(5),k):
                cols=''.join('ABSpk'[j] for j in C)
                d=minor(M,R,C)
                if one_side and 3 in C and 4 in C:
                    assert d.a<=0<=d.b
                    signs.append('0')
                    continue
                d.minabs()
                signs.append('+' if d.a>0 else '-')
                bound=inverse_limit(M,R,C)
                bounds.append((bound,rows,cols))
                if 4 not in C:fixed.append(bound)
                if 3 not in C:power.append(bound)
                if k==4 and cols in ('ABSp','ABSk'):
                    orientation[rows,cols]=(signs[-1],bound)
                if (rows in ['lu','luq','lust','lucd','luef','luqc','luqd','luqe','luqf','cdef']
                        or (k==5 and rows in ['lustc','luste','luqcd','luqef','lucde','ludef'])):
                    print('minor',rows,cols,d.display(18),'local inverse bound',bound)
            if k==4:
                sp,bp=orientation[rows,'ABSp']
                sk,bk=orientation[rows,'ABSk']
                if sp!=sk:four.append(rows+'='+str(max(bp,bk)))
        assert len(signs)==comb(n,k)*comb(5,k)
        valid.append(len(bounds))
        exceptions.append(signs.count('0'))
        assert valid[-1]+exceptions[-1]==len(signs)
        print('size',k,'valid',len(bounds),'forced zero',signs.count('0'),'signs',''.join(signs))
        print('uniform affine inverse bound and witness',*max(bounds))
        if k<=4:
            assert len(fixed)==len(power)==comb(n,k)*comb(4,k)
            print('uniform bounds for fixed p and fixed kappa',max(fixed),max(power))
    print('Opposite orientations',len(four),'of',comb(n,4),'and local bounds',*four)
    assert 'lucd' in [s.split('=')[0] for s in four]
    assert not any(s.startswith('lust=') for s in four)
    return valid,exceptions,len(four)


if __name__=='__main__':
    verify_inputs()
    M=read()
    print('PASS both discretizations, four old slope columns at each fold')
    L,lo=seed('periodic-fold/seeds/fold.txt')
    U,hi=seed('right-recovery/right.txt')
    assert 0<lo.a<lo.b<hi.a<hi.b
    print('Fixed p')
    P,R=evaluate(M,'ABSp',L,U)
    # At kappa=0 the derivative in the new parameter for each endpoint
    # is its own gamma times the derivative in p, including for the period.
    print('Fixed kappa with p = kappa gamma')
    gamma=[lo,hi]
    K=[row[:3]+[row[3]*gamma[i%2]] for i,row in enumerate(M)]
    S,T=evaluate(K,'ABSk',L,U)
    assert affine(P,S,'lustcdef')==([40,268,536,344,56],[0,12,24,6,0],12)
    assert affine(R,T,'luqcdef')==([35,204,344,175,21],[0,6,6,0,0],16)
    print('PASS 2023 nonzero minors, 54 structural zeros and orientation tests')
