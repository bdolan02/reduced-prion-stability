"""Independent directed-arithmetic replay for the low side at one twelfth.

Only Python's standard library is required. Run with python3 -I -B low_review.py
and assertions enabled. All comparisons use integers or exact fractions.
"""
from functools import lru_cache
from math import isqrt, factorial
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")

S = 15 * (1 << 56)
V = S**3
D = 10**7
assert S % (3 * 256) == S % (3 * 40) == 0
# K/50 = 12 gamma and c(1) in thousandths.
CUTS = (0, 15, 27, 39, 51, 75, 600)
ENDS = (4000, 4400, 4850, 5100, 5250, 5250)
BAND0 = (0, 4, 8, 15, 30, 80, None)
BANDS = (0, 5, 20, 50, 150, None)
# Absolute knots in thousandths and relative knots in ten-thousandths.
ABS = (
    (125, 125, 125, 125, 125, 190, 350, 585, 1000, 1510, 2020, 2510, 2965, 3365, 3690, 3910, 4000),
    (125, 125, 245, 445, 725, 1020, 1370, 1745, 2120, 2485, 2825, 3140, 3425, 3670, 3860, 3975, 4000),
    (530, 615, 850, 1150, 1450, 1765, 2085, 2375, 2645, 2890, 3120, 3335, 3535, 3715, 3865, 3975, 4000),
    (870, 1120, 1400, 1700, 1990, 2250, 2470, 2665, 2845, 3017, 3186, 3355, 3521, 3682, 3832, 3944, 4000),
    (1650, 1850, 2050, 2245, 2425, 2570, 2700, 2820, 2938, 3060, 3186, 3320, 3461, 3612, 3762, 3895, 4000),
    (2100, 2315, 2465, 2560, 2630, 2692, 2755, 2825, 2905, 2998, 3105, 3226, 3360, 3510, 3670, 3833, 4000),
)
REL = (
    (1000, 1000, 1100, 1250, 1470, 1720, 2020, 2430, 3150, 4030, 5030, 6130, 7162, 8121, 8954, 9604, 10000),
    (1300, 1800, 2400, 3030, 3760, 4550, 5340, 5980, 6560, 7090, 7580, 8050, 8513, 8968, 9396, 9766, 10000),
    (2400, 3190, 4070, 4820, 5450, 5970, 6393, 6782, 7131, 7468, 7806, 8153, 8520, 8911, 9324, 9698, 10000),
    (3890, 4300, 4640, 4970, 5260, 5550, 5790, 6010, 6200, 6380, 6536, 6683, 6812, 6930, 7042, 7153, 7264, 7378, 7497, 7624, 7759, 7902, 8053, 8214, 8385, 8565, 8756, 8956, 9162, 9370, 9581, 9790, 10000),
    (4812, 5174, 5499, 5787, 6034, 6244, 6420, 6564, 6683, 6782, 6860, 6925, 6985, 7046, 7108, 7179, 7259, 7350, 7451, 7563, 7684, 7816, 7958, 8112, 8278, 8455, 8645, 8848, 9062, 9284, 9514, 9752, 10000),
)

# Express every row on the common 1/40 grid, inserting exact midpoints.
def refine(p, multiplier):
    assert len(p) in (17,33)
    q = tuple(v * multiplier for v in p)
    if len(q) == 33:
        return q
    assert all((x+y)%2 == 0 for x,y in zip(q,q[1:]))
    return tuple(r for x,y in zip(q,q[1:]) for r in (x,(x+y)//2)) + (q[-1],)


PROFILES = []
RANGES = []
EXPS = []
for ib, end in enumerate(ENDS):
    cuts = BANDS if ib else BAND0
    rows = REL if ib else ABS
    assert len(cuts) == len(rows)+1 and cuts[0] == 0 and cuts[-1] is None
    assert all(x < y for x,y in zip(cuts[:-2],cuts[1:-1]))
    for p,lo,hi in zip(rows, cuts, cuts[1:]):
        PROFILES.append(refine(p, end if ib else 10000))
        RANGES.append((lo,hi))
        EXPS.append((CUTS[ib],CUTS[ib+1],end))


def up(n,d):
    assert d > 0
    return (n+d-1)//d


def constants():
    assert CUTS[0] == 0 and CUTS[-1] == 600 and len(CUTS) == len(ENDS)+1
    assert all(a<b for a,b in zip(CUTS,CUTS[1:]))
    assert len(PROFILES) == 31
    for j, profile in enumerate(PROFILES):
        assert len(profile) == 33 and list(profile) == sorted(profile)
        assert 0 < profile[0] <= D*277//100
        for i, p in enumerate(profile):
            knot = (i+8)*S//40
            left = endpoint(j,i-1,knot)
            assert left[0] == p*S and left[4] >= left[3] >= S
            if i < 32:
                right = endpoint(j,i,knot)
                assert left[:3] == right[:3] and right[4] >= right[3] >= S
            else:
                assert left[1] == left[2] == S*EXPS[j][2]//1000
                assert 1000*p == EXPS[j][2]*D

    # History, using the first two positive atanh terms.
    r = Q(7,33)
    L = 2*(r+r**3/3)
    assert Q(144,11)*L > Q(50,9)
    assert 12*L-Q(55,24) > Q(11,4)
    def exp_low(q):
        return sum(q**j/factorial(j) for j in range(18))
    assert exp_low(Q(5,2)) > 12
    assert 1-Q(9,50)-(1-Q(9,50)*Q(7,2))/12 > Q(39,50)
    assert exp_low(Q(39,50)) > Q(50,23)
    assert exp_low(Q(11,4)) > Q(125,8)
    assert Q(23,50)+(1-Q(23,50))*Q(8,125) < Q(1,2)
    assert 53**11 < 2*50**11
    # Tails of the two signs.
    assert 2*Q(277,100)/64 < Q(9,100)
    assert 1+(Q(256,255)+Q(9,100))/(1-Q(9,100)) < 3
    assert 36 < 2*4**3
    assert Q(277,100)**2*Q(16,125) < 1
    assert 2*Q(4,6) > 1


@lru_cache(16384)
def negative_log(t):
    # Enclose r=t^(2^-46) and use 2(1-r)/(1+r) <= -log r <= (1/r-r)/2.
    assert S//256 <= t < S
    l = h = (V//S)*t
    for _ in range(46):
        l = isqrt(l*V)
        h = isqrt(h*V)+1
    assert 0 < l <= h < V
    return ((V-h)*V<<47)//(V+h), up((V*V-l*l)<<45,l)


@lru_cache(32768)
def moments(t,k):
    # Enclose W_q, Pi_q, and the upper endpoint of F^{-1} G, q=k/50.
    assert S//256 <= t <= S and 0 <= k <= 600
    if t == S:
        return S//12, up(S,12), (600-k)*S//100, up((600-k)*S,100), 0
    t12 = t**12
    den = S**12-t12
    if k == 600:
        return S//12, up(S,12), 0,0,up(den,12*S**11)
    a,b = negative_log(t)
    if k == 0:
        l,h = a,b
    else:
        # (1-v/N)^N <= exp(-v) <= (1+v/N)^(-N), with N=2^90.
        n = 1<<90
        low = V-up(b*k,50*n)
        high = up(V*V*(50*n),V*(50*n)+a*k)
        assert 0 < low <= high < V
        for _ in range(90):
            low = low*low//V
            high = up(high*high,V)
        # l,h enclose V*(1-t^q)/q.
        l,h = 50*(V-high)//k, up(50*(V-low),k)
    assert 0 < l <= h
    Wl = l*S**13//(V*den)
    Wh = up(h*S**13,V*den)
    # Pi = 1/((1-t^q)/q) - q - 12 t^12/(1-t^12).
    def num(e):
        return S*(50*V*den-e*(k*den+600*t12))
    Pl = max(0,num(h)//(50*h*den))
    Ph = up(num(l),50*l*den)
    assert 0 < Wl <= Wh and 0 <= Pl <= Ph
    return Wl, Wh, Pl, Ph, up(h*S,V)


@lru_cache(32768)
def endpoint(j,i,t):
    p = PROFILES[j]
    if i == -1:
        assert S//256 <= t <= S//5
        slope, cnum = 0, S*p[0]
    else:
        assert 0 <= i < 32 and (i+8)*S <= 40*t <= (i+9)*S
        slope = 40*(p[i+1]-p[i])
        cnum = p[i]*S+slope*(t-(i+8)*S//40)
    return (cnum, t*cnum//(D*S), up(t*cnum,D*S),
            S+t*slope*S//cnum, S+up(t*slope*S,cnum))


def thirds(i):
    start = (i+8)*S//40 if i >= 0 else S//256
    stop = (i+9)*S//40
    assert (stop-start)%3 == 0
    step = (stop-start)//3
    return [(start+k*step,start+(k+1)*step) for k in range(3)]


def lower_test(j,i,t,T,X,U):
    assert S//256 <= t < T <= S and 0 <= X < U <= S
    _,f,_,eta1,_ = endpoint(j,i,t)
    _,_,F,eta2,_ = endpoint(j,i,T)
    lo,hi = RANGES[j]
    k,K,_ = EXPS[j]
    m = moments(t,k)[1]
    A = S*S//m
    num,den = 3*(300**2+k**2),300**2
    factor = 2 if 20*T <= 13*S else 1
    gain = 53 if factor == 2 else 50
    if lo == 0:
        cost = up(num*S,den)
        return 2 if (A>F and ((A-F)*gain)**11*S**12 >
                     (50*max(0,cost-F))**11*T**12) else 0
    if X >= T or 12*X >= 11*S:
        return 1
    # Minimize the necessary history ratio over the allowed lambda band.
    if (lo+12)*X >= 11*S:
        left = factor*(S+lo*X)**12
        right = T**12*(1+lo)**11
    elif hi is not None and (hi+12)*X <= 11*S:
        left = factor*(S+hi*X)**12
        right = T**12*(1+hi)**11
    else:
        left = factor*12**12*(S-X)*X**11
        right = 11**11*T**12
    if left > right:
        return 1
    z = up(50*T,gain)
    if X >= z:
        return 1
    U = min(U,z)
    n = moments(t,K)[2]
    wl,_,_,N,_ = moments(T,K)
    g0 = f*wl//S
    g1 = up(F*m,S)
    if g1 >= S:
        return 0
    assert 0 < g0 <= g1
    q = up(S,lo)
    if z < S:
        q = min(q,up(S*(z-X),S-z))
    b = S*X//q
    C = S*S*(S-g1)//(S*q+U*g1)
    assert C > 0
    eta = min(eta1,eta2)
    K1 = (99*min(n,eta)*(S-U)*b*S //
          (24*(3*S-2*U)*(3*S*S+2*b*g1)))
    def psi(g):
        return g*(4*b*S)**2//(4*S*S+3*b*g)**2
    K2 = (44*max(0,eta-N)*(S-U)*min(psi(g0),psi(g1)) //
          (36*(4*S-3*U)*S))
    B = max(0,S-K1-K2)
    return 2 if num*B*(S*B+C*U) < den*A*S*(B+C) else 0


def lower(j):
    counts = [0,0,0]
    area = 0
    for i in range(-1,32):
        stack = [(t,T,0,S) for t,T in thirds(i)]
        while stack:
            box = stack.pop()
            t,T,X,U = box
            hit = lower_test(j,i,*box)
            if hit:
                counts[hit] += 1
                area += (T-t)*(U-X)
                continue
            assert T-t > S//10**7 and sum(counts) < 35000, (j,i,box)
            if RANGES[j][0] == 0 or 3*(T-t) >= U-X:
                m = (t+T)//2
                assert t < m < T
                stack.extend(((t,m,X,U),(m,T,X,U)))
            else:
                m = (X+U)//2
                assert X < m < U
                stack.extend(((t,T,X,m),(t,T,m,U)))
    assert area == S*(S-S//256)
    print(j,*counts[1:],sum(counts),flush=True)
    return sum(counts)


@lru_cache(8192)
def limit_one(X,N):
    # At w=1 the first integrand extends to x/(1-Xv).
    assert X < S
    value = 0
    for i in range(N+1):
        factor = 1 if i in (0,N) else 2
        value += up(factor*S*(S-X)*N,S*N-X*i)
    return up(value,2*N)


@lru_cache(16)
def mesh(N,flip):
    # Cubic spacing near the endpoint of rapid change.
    scale = N**3
    points = [i**3 for i in range(N+1)]
    if flip:
        points = [scale-v for v in reversed(points)]
    weights = [0]*(N+1)
    centers = []
    for i,(u,v) in enumerate(zip(points,points[1:])):
        weights[i] += (v-u)*(2*u+v)
        weights[i+1] += (v-u)*(u+2*v)
        centers.append((v*v-u*u, 2*(u*u+u*v+v*v), 3*scale*(u+v)))
    assert sum(weights) == 3*scale**2
    assert sum(w for w,p,q in centers) == scale**2
    assert all(0 < p < q for w,p,q in centers)
    return scale,tuple(zip(points,weights)),tuple(centers)


@lru_cache(32768)
def first(X,w,N):
    # Integrate chords of x/[(1-Xv)(1-w+wv)] against v dv.
    assert 0 <= X < S and 0 <= w <= S
    cap = limit_one(X,N)
    if w == S:
        return cap
    scale,items,_ = mesh(N,False)
    total = 0
    base = S*S*(S-X)*scale**2
    for i,wt in items:
        total += up(wt*base, (S*scale-X*i)*((S-w)*scale+w*i))
    return min(cap,up(total,6*scale**2))


@lru_cache(32768)
def second(a,N,lower):
    # Substitute v/(1-w+wv), then a=S^2 (1-X)(1-w).
    assert 0 <= a <= S*S
    if not a:
        return 0
    scale,items,centers = mesh(N,True)
    k = S*S-a
    total = 0
    if lower:
        # Jensen on each panel against v dv, centered at p/q.
        for wt,p,q in centers:
            total += wt*S*a*q//(S*S*q-k*p)
        return total//(2*scale**2)
    for i,wt in items:
        total += up(wt*S*a*scale,S*S*scale-k*i)
    return min(isqrt(a)+1,up(total,6*scale**2))


@lru_cache(24576)
def ranges(j,i,t,T):
    _,f,_,_,eta1 = endpoint(j,i,t)
    _,_,F,_,eta2 = endpoint(j,i,T)
    k,K,_ = EXPS[j]
    _,m,_,_,v = moments(t,k)
    P = moments(T,k)[3]
    g0 = f*moments(T,K)[0]//S
    g1 = up(F*m,S)
    return (f,max(eta1,eta2),P,g0,g1,up(F*v,S))


def phi(c,e):
    assert c > 0 and e > 0
    return 2*e if c >= 6*e else isqrt(32*e*(c+2*e))-c-8*e


def high_test(j,i,t,T,X,U,w,W,panels):
    assert S//5 <= t < T <= S and 0 <= X < U <= S and 0 <= w < W <= S
    lo,hi = RANGES[j]
    if X >= T or 12*X >= 11*S:
        return 1
    U = min(U,T,up(11*S,12))
    f,eta,P,g0,g1,G = ranges(j,i,t,T)
    assert 0 < g0 <= g1
    lo_h = lo*X*g0
    w = max(w,S*lo_h//(S*S+lo_h))
    if hi is not None:
        hi_h = hi*U*g1
        W = min(W,up(S*hi_h,S*S+hi_h))
    if w > W:
        return 1
    assert w < S and W > 0
    # Minimize over the ray above the lower bound on lambda X.
    u = max(lo*X,S*S*w//((S-w)*g1))
    if 12*X+u < 11*S:
        u = 11*S-12*X
    if X**11*(S+u)**12 > T**12*(X+u)**11:
        return 1
    if G >= S:
        return 0
    cost = g0*(S-W)//W
    if hi is not None:
        cost = max(cost,S*S//(hi*U))
    q = first(X,W,panels)
    if eta > P:
        r = second((S-U)*(S-W),panels,True)
    else:
        r = min(q,second((S-X)*(S-w),panels,False))
    A = up(eta*q+(P-eta)*r,S)-cost
    if A <= S:
        return 2
    c,e = A-G,f*S*S//(12*W*U)
    loss = S*(A-S)
    if loss < (S-U)*phi(c,e):
        return 3
    slope = 81*c-10*e
    if slope > 0 and 81*loss < (S-U)*(phi(slope,81*e)+6*e):
        return 4
    return 0


def upper(j):
    counts = [0]*5
    volume = 0
    for i in range(32):
        stack = [(t,T,0,S,0,S) for t,T in thirds(i)]
        while stack:
            box = stack.pop()
            t,T,X,U,w,W = box
            spans = (3*(T-t), U-X, W-w)
            size = max(spans)
            hit = high_test(j,i,*box,20)
            if not hit and 16*size < S:
                hit = high_test(j,i,*box,80)
            if not hit and 512*size < S:
                hit = high_test(j,i,*box,320)
            if not hit and 32768*size < S:
                hit = high_test(j,i,*box,1280)
            if hit:
                counts[hit] += 1
                volume += (U-X)*(T-t)*(W-w)
                continue
            assert size > S//10**7 and sum(counts) < 350000, (j,i,box,counts)
            idx = 2*spans.index(size)
            mid = (box[idx]+box[idx+1])//2
            assert box[idx] < mid < box[idx+1]
            stack.append(box[:idx]+(mid,)+box[idx+1:])
            stack.append(box[:idx+1]+(mid,)+box[idx+2:])
    assert 5*volume == 4*S**3
    print(j,*counts[1:],sum(counts),flush=True)
    return sum(counts)


if __name__ == "__main__":
    constants()
    print("lower profile, excluded, proved, total")
    print("lower total",sum(lower(j) for j in range(len(PROFILES))))
    print("upper profile, excluded, direct, phi, psi, total")
    print("upper total",sum(upper(j) for j in range(len(PROFILES))))
