"""Integer verifier for a >= 1/10 and lambda <= 10. Standard library only."""
from functools import lru_cache
from math import isqrt, factorial
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
S = 10 * (1 << 52)


def ceil(n, d):
    assert d > 0
    return -(-n//d)


def root(n):
    r = isqrt(n)
    return r+(r*r < n)


@lru_cache(1024)
def poly(t):
    # M and t M' with common denominator S**9.
    return tuple(sum(i**j*t**i*S**(9-i) for i in range(10)) for j in (0, 1))


@lru_cache(65536)
def chord(X,w,n,N):
    # Upper endpoint estimates as in bdolan02/reduced-prion-stability, CURVED Section 4.
    assert X < S and 0 <= w < S and n in (1,2)
    cap = root(S*(S-X))
    if n == 2:
        cap = min(cap,root(S*(S-w)))
    base = (S-X)*S**2*(S-w)**(n-1)*N**(n+1)
    value = 0
    for i in range(N+1):
        weight = 1 if i == 0 else 3*N-1 if i == N else 6*i
        den = (S*N-X*i)*((S-w)*N+w*i)**n
        value += ceil(base*weight,den)
    return min(cap,ceil(value,6*N*N))


LIMIT = 10
B, C = 2*S//5, 5*S//4
assert B*5 == 2*S and C*4 == 5*S
FC = Q(4)-Q(44,5)*Q(3,5)+Q(71,20)*Q(3,5)**2+Q(3,10)*Q(3,5)**3+Q(8,5)*Q(3,5)**4
assert FC == Q(3377,12500)


@lru_cache(65536)
def values(t):
    # F (both directions), upper logarithmic derivative.
    assert 0 <= t <= 2*S
    if t<B:
        n,d = S*FC.numerator*t**4, FC.denominator*B**4
        return n//d,ceil(n,d),4*S
    if t<=S:
        u = S-t
        n = 80*S**4-176*u*S**3+71*u*u*S*S+6*u**3*S+32*u**4
        d = 20*S**3
        derivative = 176*S**3-142*u*S**2-18*u**2*S-128*u**3
        assert n>0 and derivative>0
        return n//d,ceil(n,d),ceil(S*t*derivative,n)
    if t<=C:
        return 6*t-2*S,6*t-2*S,ceil(6*t*S,6*t-2*S)
    return 22*t//5,ceil(22*t,5),S


def lower():
    # Small exponential bounds, using upper tail for exp(1/2).
    def exp_lo(x):
        return sum(x**i/factorial(i) for i in range(19))
    assert exp_lo(Q(1,2))+2*Q(1,2)**19/factorial(19)<Q(5,3)
    assert exp_lo(Q(5,2))>12
    assert Q(1)-Q(9,50)-(1-Q(7,2)*Q(9,50))/12>Q(78,100)
    assert exp_lo(Q(78,100))>Q(100,46) and exp_lo(Q(11,4))>Q(1000,64)
    assert Q(46,100)+Q(54,100)*Q(64,1000)<Q(1,2)
    assert Q(1078,1000)**9 < 2
    n = 1000
    for j in range(400,n):
        a,b = Q(j,n),Q(j+1,n)
        F,F1 = values(int(a*S))[0],values(ceil((j+1)*S,n))[1]
        def deriv(s):
            u = 1-s
            return (176-142*u-18*u**2-128*u**3)/20
        u=1-a
        assert deriv(a)>0 and F>0
        assert a*deriv(a)**2>Q(F1,S)*(deriv(b)+b*(142+36*u+384*u**2)/20)
    print("history and 600 elasticity intervals passed",flush=True)
    # s=t^(1/18). Enclose (sum s^(2i))/9 and F(s^18) on each interval.
    n = 65536
    for j in range(n):
        left = j**18*S//n**18
        right = ceil((j+1)**18*S,n**18)
        lo,hi = values(left)[0],values(right)[1]
        a = (n**180-j**180)*S//(9*n**178*(n*n-j*j))
        if j == 0:
            loss = ceil(FC.numerator*5**4*S,FC.denominator*2**4*n**71)
        else:
            loss = ceil(hi*n,j)
        factor = 1078 if 5*right<=3*S else 1000
        assert factor*(a-loss)*n**19>1000*max(0,5*S//2-lo)*(j+1)**19,j
    print("lower intervals",n,flush=True)


@lru_cache(65536)
def jensen(U,W,N):
    # Lower bound for I_2 under the measure v dv.
    assert W<S and U<=S
    val=0
    for i in range(N):
        p,q=2*(3*i*i+3*i+1),3*N*(2*i+1)
        val+=(2*i+1)*(S-U)*(S-W)*S*S*q**3//((S*q-U*p)*((S-W)*q+W*p)**2)
    return val//(2*N*N)


def classify(box,N):
    X,U,t,T,w,W=box
    assert 0<=X<U<=S and 0<=w<W<=S and 0<=t<T<=2*S
    ml=poly(t)[0]
    m,weighted=poly(T)
    fl,_,eta=values(t)
    fu=values(T)[1]
    if T<=S:
        assert T<=B or t>=B
        if T<=B:eta=4*S
        gmin=fl*S**9//m
        # F(t)/sqrt(t) is increasing. Equivalent bound using F(T).
        top=ceil(fu*S,max(1,isqrt(S*T)))
        gmax=ceil(top*S**9,ml)
        G=ceil(top*(S-t),S)
    else:
        assert t>=S
        if t>=C:
            eta=S
            gmax=ceil(22*t*S**9,5*ml)
        else:
            assert T<=C
            eta=ceil(6*t*S,6*t-2*S)
            gmax=ceil(fu*S**9,ml)
        gmin=2*fl*S**10//((S+T)*m)
        G=ceil(-2*fl*(t-S),S+t)
    W=min(W,ceil(LIMIT*U*gmax*S,S*S+LIMIT*U*gmax))
    if W<w:return 1
    assert W>0
    r=root(S*T)
    elastic=min(10*S,ceil(weighted*S,m)+max(S//2,ceil(r*S,S+r)))
    I2=chord(X,w,2,N) if elastic>=eta else jensen(U,W,N//2)
    A=ceil(eta*chord(X,W,1,N)+(elastic-eta)*I2,S)
    A-=max(gmin*(S-W)//W,S*S//(LIMIT*U))
    if A<=S:return 2
    if G>=S:return 0
    L=A-G
    E=fl*S*S//(10*U*W)
    C0=L
    if t>=S:
        B0=-G*S*S//(U*W)
        if B0<L:
            C0=B0+(L-B0)*S**10//T**10
    if min(C0,E)<=0:return 0
    if C0>=6*E:
        minimum,branch=2*E,3
    else:
        minimum,branch=isqrt(32*E*(C0+2*E))-C0-8*E,4
    return branch if S*(A-S)<(S-U)*minimum else 0


def walk(a,b):
    stack=[(0,S,a,b,0,S)]
    hits=[0]*5
    while stack:
        box=stack.pop()
        X,U,t,T,w,W=box
        spans=U-X,2*(T-t),W-w
        size=max(spans)
        code=classify(box,16)
        if not code and size<=S//8:code=classify(box,64)
        if code:
            hits[code]+=1
            continue
        if size*100000<S or sum(hits)>300000:
            raise ArithmeticError(("unresolved",box,hits))
        i=2*spans.index(size)
        mid=(box[i]+box[i+1])//2
        assert box[i]<mid<box[i+1]
        stack.append(box[:i]+(mid,)+box[i+1:])
        stack.append(box[:i+1]+(mid,)+box[i+2:])
    print("band",Q(a,S),Q(b,S),"discard, direct, endpoint, interior",*hits[1:],"leaves",sum(hits),flush=True)
    return sum(hits)


if __name__=="__main__":
    assert 10*(1+LIMIT)<2**10
    lower()
    print("upper total",sum(walk(a,b) for a,b in zip([0,B,S,C],[B,S,C,2*S])))
