"""Exact sign and excursion checks for TWENTIETH.md.

Run python3 -I -B twentieth.py with assertions enabled.
The bivariate Bernstein implementation is adapted from roots.py.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial, ceil

class Poly(dict):
    """Bivariate integer polynomial in powers of radius and angle."""
    def __init__(self, value):
        if isinstance(value, int):
            value = {(0, 0): value}
        super().__init__({k: v for k, v in value.items() if v})

    def __add__(self, other):
        out=defaultdict(int,self)
        for k,v in Poly(other).items():
            out[k]+=v
        return Poly(out)

    __radd__=__add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})

    def __sub__(self,other):
        return self + (-Poly(other))

    def __rsub__(self,other):
        return (-self) + other

    def __mul__(self,other):
        rhs=Poly(other)
        out=defaultdict(int)
        for (i,j),v in self.items():
            for (r,s),u in rhs.items():
                out[i+r,j+s]+=v*u
        return Poly(out)

    __rmul__=__mul__

    def __pow__(self,n):
        assert type(n) is int and n>=0
        out=Poly(1)
        for _ in range(n):
            out=out*self
        return out

    def grid(self,bounded,cut):
        """Power to unnormalised Bernstein coefficients, one axis at a time."""
        m=max(i for i,j in self)
        n=max(j for i,j in self)
        rows=[]
        for i in range(m+1):
            scale=(100-cut)**i*100**(m-i) if bounded[0] else 1
            rows.append([self.get((i,j),0)*scale for j in range(n+1)])
        for finite in bounded:
            rows=list(zip(*rows))
            if finite:
                d=len(rows[0])-1
                rows=[[sum(comb(d-i,k-i)*row[i] for i in range(k+1))
                       for k in range(d+1)] for row in rows]
        return rows


def halves(grid,vertical):
    """Bisect the unit interval, multiplying all coefficients by 2^degree."""
    rows=list(zip(*grid)) if vertical else grid
    d=len(rows[0])-1
    def left(row):
        return [2**(d-k)*sum(comb(d-i,k-i)*row[i] for i in range(k+1))
                for k in range(d+1)]
    lo=[left(row) for row in rows]
    hi=[left(row[::-1])[::-1] for row in rows]
    if vertical:
        return list(zip(*lo)),list(zip(*hi))
    return lo,hi


def positive(grid,bounds):
    """Check corners and edges present in this rectangle, plus the interior."""
    if min(map(min,grid))<0:
        return False
    rows=[i for i,closed in zip((0,-1),bounds[0]) if closed]
    cols=[j for j,closed in zip((0,-1),bounds[1]) if closed]
    return (max(map(max,grid))>0 and all(max(grid[i])>0 for i in rows)
            and all(max(row[j] for row in grid)>0 for j in cols)
            and all(grid[i][j]>0 for i in rows for j in cols))


def certify(grids,bounds,depth=0,path=''):
    if positive(grids[0],bounds):
        return (1,0,depth)
    if len(grids)>1 and all(positive(g,bounds) for g in grids[1:]):
        return (0,1,depth)
    if depth>=19:
        raise ArithmeticError(path)
    axis=depth%2
    children=zip(*(halves(g,axis==0) for g in grids))
    counts=[]
    for side,child in enumerate(children):
        bb=[list(b) for b in bounds]
        bb[axis][1-side]=True
        counts.append(certify(child,bb,depth+1,path+str(side)))
    a,b=counts
    return a[0]+b[0],a[1]+b[1],max(a[2],b[2])



def run():
    r=Poly({(1,0):1})
    s=Poly({(0,1):1})
    charts=[
        ('low-low-1',1-r,1-r*s,(True,True),False,True,False),
        ('low-low-2',1-r*s,1-r,(True,True),False,True,False),
        ('low-high',1-r,1+r*s,(True,False),False,False,False),
        ('high-low',1+r*s,1-r,(True,False),True,True,False),
        ('high-high-1',1+r,1+r+s,(False,False),True,False,False),
        ('high-high-2',1+r,1+r*s,(False,True),True,False,True),
    ]
    counts=[]
    for name,t,w,finite,high_t,low_w,strong in charts:
        Y,H=t**10-1,w**10-1
        G=46*Y+54*(t-1) if high_t else 90*Y+10*(t-1)-250*(t-1)**2
        K=352 if low_w else 540
        J,den=t-w,1
        if strong:
            J,den=(t-w)*(4*w+t),4*w
        A=360*(H+2)
        B=9*G-A*Y
        C=den*G*(Y+10*H)-10*K*H*J
        # Check the cleared loss at three values of the quadratic variable.
        for F in (-1,0,1):
            x20=20-Y-9*F
            raw=den*(10*G*(H+2)-G*x20+360*(H+2)*F*(F-Y))-10*K*H*J
            assert raw==den*(A*F**2+B*F)+C
        forms=[4*A*C-den*B**2]
        if high_t:
            M=20-Y
            forms.extend([-(2*A*M+9*B),den*(A*M**2+9*B*M)+81*C])
        grids=[p.grid(finite,60) for p in forms]
        bounds=[[False,finite[0]],[True,finite[1]]]
        cnt=certify(grids,bounds,path=name+' ')
        print(name,cnt)
        counts.append(cnt)
    print('Discriminant leaves, face leaves, maximum depth',
          (sum(a for a,b,d in counts),sum(b for a,b,d in counts),max(d for a,b,d in counts)))


def decay(u):
    assert u>=0
    return 1/sum(u**i/factorial(i) for i in range(6))


def constants():
    e0=sum(Q(1,factorial(i)) for i in range(10))
    emin,emax=Q(2718,1000),Q(2719,1000)
    assert emin<e0<e0+Q(11,10*factorial(10))<emax
    assert emax<5
    entrance=0
    for i in range(5):
        u=Q(2*i+1,20)+Q(1,50)*(emax**(i+1)-emin**i-1)
        assert 0<u<200
        entrance+=Q(3,20)*(1-u/200)**200
    assert entrance>Q(42,100)
    print('Entrance bound exceeds 0.42')
    z0,z1=Q(852,1000),Q(1142,1000)
    assert z0**10>Q(1,5) and z1**10>Q(15,4)
    def drop(t):
        r=decay(t/10)
        D=max(Q(1),(1+(z0+(z1-z0)*r)**10)/2)
        V=min(Q(1),Q(7,5)-Q(49,50)*r)
        return 1-V/D
    assert drop(Q(10))==0
    # Upward rounding to millionths before summing.
    total=sum(ceil(10**6*drop(Q(j,10))) for j in range(100))
    assert total<34100000
    print('Upper bound on total log decrease',Q(total,10**7))
    assert 5*Q(3,5)**10 < (1-Q(341,10000))**100
    print('Both tenth roots exceed 3/5')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    constants()
    run()
