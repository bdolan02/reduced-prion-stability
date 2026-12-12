"""Integer Bernstein certificates for root energies. Run with python3 -IB roots.py."""

from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial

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

    def grid(self,bounded,slow):
        """Power to unnormalised Bernstein coefficients, one axis at a time."""
        m=max(i for i,j in self)
        n=max(j for i,j in self)
        # In the slow range a bounded radius stops at 43/100.
        rows=[]
        for i in range(m+1):
            scale=43**i*100**(m-i) if slow and bounded[0] else 1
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
    if depth>=26:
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


def run(label,n,l,h,low,high,slow=False):
    print(label)
    m=80
    totals=[0,0,0]
    r=Poly({(1,0):1})
    s=Poly({(0,1):1})
    # Names, t, w, finite endpoints, positive-t branch, below-one drift, stronger drift.
    charts=[
        ('low-low-1',1-r,1-r*s,(True,True),False,True,False),
        ('low-low-2',1-r*s,1-r,(True,True),False,True,False),
        ('low-high',1-r,1+r*s,(True,False),False,False,False),
        ('high-low',1+r*s,1-r,(True,False),True,True,False),
        ('high-high-1',1+r,1+r+s,(False,False),True,False,False),
        ('high-high-2',1+r,1+r*s,(False,True),True,False,True),
    ]
    for name,t,w,finite,high_t,low_w,strong in charts:
        Y,H=t**n-1,w**n-1
        slope=h if high_t else l
        G=slope*Y+(100-slope)*(t-1)
        K=low(w) if low_w else high
        # J and den represent the numerator and denominator of the drift.
        J,den=t-w,1
        if not slow and strong:
            J,den=t**2-w**2,w
        elif slow and name=='low-low-1':
            J=12*t*w*(t-w)+(t-w)**3
            den=6*t*(t+w)
        elif slow and low_w:
            J=2*w*(t-w)
            den=t+w
        A=9*m*(H+2)
        B=18*G-A*Y
        C=den*(2*G*(Y+5*H))-10*K*H*J
        P=4*A*C-den*B**2
        forms=[P]
        if high_t:
            M=10-Y
            forms.extend([-(2*A*M+9*B),den*(A*M**2+9*B*M)+81*C])
        elif low_w and n==10:
            M=-90+183*t
            forms.extend([-(2*A*M+90*B),den*(A*M**2+90*B*M)+8100*C,1-5*t**n])
        grids=[p.grid(finite,slow) for p in forms]
        bounds=[[False,finite[0]],[True,finite[1]]]
        cnt=certify(grids,bounds,path=name+' ')
        totals=[totals[0]+cnt[0],totals[1]+cnt[1],max(totals[2],cnt[2])]
        print(name,'degrees',[(len(g)-1,len(g[0])-1) for g in grids],'counts',cnt)
    print("Discriminant leaves, boundary leaves, maximum depth",tuple(totals))


def exp_interval(x):
    """Taylor bounds through order 36 with a geometric majorant."""
    x=Q(x)
    assert 0<=x<8
    lo=sum(x**j/factorial(j) for j in range(37))
    return lo,lo+x**37/factorial(37)/(1-x/38)


def constants():
    lower=0
    for j in range(5):
        cost=exp_interval(j+1)[1]-exp_interval(j)[0]-1
        assert cost>0
        arg=Q(1,10)*(j+Q(1,2))+Q(1,25)*cost
        lower+=Q(1,5)/exp_interval(arg)[1]
    assert lower>Q(47,100)
    assert Q(155,100)**10*5<Q(183,100)**10
    assert exp_interval(Q(37,25))[1]<Q(133,30)
    assert 10*(1-Q(47,150)-Q(1,5)*Q(37,25))<4
    assert 5*exp_interval(4)[1]*Q(57,100)**10<1
    print("Excursion and filter estimates pass.")

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without optimization.")
    constants()
    run('fifth',5,45,45,lambda w:100+50*w**5,160)
    run('tenth',10,80,46,lambda w:110+180*w**4,360)
    run('logarithmic',10,110,45,lambda w:200+100*w**8,540,slow=True)
