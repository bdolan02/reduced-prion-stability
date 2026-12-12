"""Exact outward integer comparisons for a capped secant on the p=1/20 slice."""
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Use ordinary Python")
R = 10**10


def up(a, b):
    assert b > 0
    return -(-a//b)


def dist(l, h):
    return max(l-R, R-h, 0)


@lru_cache(None)
def yinfo(Y):
    parts = [Y**(2*i)*R**(18-2*i) for i in range(10)]
    m = sum(parts)  # R^18 times 1/m(y)
    e = up(R*sum(i*t for i,t in enumerate(parts)), 10*m)
    ylo, yhi = Y**20//R**19, up(Y**20, R**19)
    return ylo,yhi,m//R**17,e,min(R,3*R**19//m),min(R,up(3*R**19,m))


@lru_cache(None)
def zinfo(Z):
    return Z**19//R**18,up(Z**19,R**18),Z*Z//R,up(Z*Z,R)


@lru_cache(maxsize=100000)
def budget(X, h, n, count):
    # Interpolate the convex kernel at a uniform mesh and integrate the
    # product of the interpolant with the parameter exactly, rounding up.
    N=R*count
    total=0
    factor=(R-X)*(R+h)*count*N**n
    for i in range(count+1):
        weight=1 if i==0 else 3*count-1 if i==count else 6*i
        total+=up(weight*factor, (N-X*i)*(N+h*i)**n)
    return up(total,6*count*count)


def verify(box, bottom, lam, count):
    X,U,Y,V,Z,W=box
    yl,_,ml,_,_,gu=yinfo(Y)
    _,yh,_,ell,gl,_=yinfo(V)
    zl,_,z2l,_=zinfo(Z)
    _,zh,_,z2h=zinfo(W)
    # Uniform rough y bound, and k >= .1 y + .9 z by equal rates.
    if yl>63*R:
        return True
    Kmin=max(bottom*X,(yl+9*(Z**20//R**19))//10-R)
    if Kmin>lam*U:
        return True
    Dlo=R+Y*zl//R
    Dhi=R+up(V*zh,R)
    if 2*(R-U)>=Dhi:
        return True
    if U*10*lam<=R:
        return True
    # mu=1-x/D in [0,1], on the portion D>x.
    muhi=R-2*R*(R-U)//Dhi
    mulo=max(0,R-up(2*R*(R-X),Dlo))
    # Lower bound for the normalized remainder R_* / (m D).
    ry=2*zl*dist(Y,V)*dist(yl,yh)//(Dhi*(R+zh))
    rz=dist(zl,zh)*dist(z2l,z2h)*ml//(R*(R+zh))
    hlo=Kmin*gl//R
    hhi=up(lam*U*gu,R)
    penalty=(ry+rz)*(R*R+lam*U*gl)*(R-U)//(R*U*U)
    gain=R-yl if ml <= 3*R else 3*(R-Y*Y//R)
    # At a crossing of m(y)=1/3 use the capped side for both derivatives.
    n=1 if ml<=3*R else 2
    T=up(ell*budget(X,hhi if n==1 else hlo,n,count),R)
    T=min(T,ell)
    slope=10*lam*T-R**2//U-lam*gain
    high=lam*(gain-R)+up((muhi if slope>0 else mulo)*slope,R)-penalty
    return high<0


def run(bottom,lam):
    stack=[(0,R,0,5*R//4,0,5*R//4)]
    leaves=0
    while stack:
        b=stack.pop()
        if verify(b,bottom,lam,12):
            leaves+=1
            continue
        X,U,Y,V,Z,W=b
        sizes=[U-X,5*(V-Y),6*(W-Z)]
        if max(sizes)<R//10 and verify(b,bottom,lam,40):
            leaves+=1
            continue
        if max(sizes)<R//100 and verify(b,bottom,lam,160):
            leaves+=1
            continue
        if max(sizes)<R//10000:
            print('unresolved',lam,b,'leaves',leaves,flush=True)
            return False
        index=2*sizes.index(max(sizes))
        mid=(b[index]+b[index+1])//2
        left=b[:index+1]+(mid,)+b[index+2:]
        right=b[:index]+(mid,)+b[index+1:]
        stack.extend([right,left])
        if leaves>2500000:
            raise RuntimeError('box budget')
    print(bottom,lam,leaves,flush=True)
    return leaves


def below():
    # Smaller y, where K can exceed four, 0<=Y<=17/20 and 0<=Z<=1.
    n=256
    assert R*17%(20*n)==R%n==0
    for i in range(n):
        Y=i*(17*R//(20*n))
        V=(i+1)*(17*R//(20*n))
        ml=yinfo(Y)[2]
        yh=yinfo(V)[1]
        for j in range(n):
            Z=j*(R//n)
            W=(j+1)*(R//n)
            zl=zinfo(Z)[0]
            _,zh,_,z2h=zinfo(W)
            lhs=2*R*zl*(R-V)*(R-yh)+(R*R+Y*zl)*(R-zh)*(R-z2h)*ml//R
            assert 289*R*lhs > 50*(R+zh)*(R*R-Y*zl)**2
    print('lower case',n*n,flush=True)

if __name__ == '__main__':
    assert 5**20 > 63*4**20 and 10*17**20 < 20**20
    assert 55*20**2-1050*20-1060 < 0
    below()
    grid=(0,1,3,5,7,9,11,13,15,17,18,19,20)
    total=0
    for low, high in zip(grid,grid[1:]):
        assert low<high
        leaves=run(low,high)
        assert leaves
        total += leaves
    print('upper case',total)
