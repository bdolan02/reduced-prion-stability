"""Exact scalar checks for a moving-equilibrium trap and contact bounds.

Adapted analytically from bdolan02 first-loss/TRAP.md and upper-strip/EXTENSION.md.
No floating point, trajectory samples, or project imports are used.
"""
from fractions import Fraction as Q
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_pair(x):
    """Enclose exp(x) using the order-48 sum and a geometric tail."""
    x = Q(x)
    assert 0 <= x <= 9
    term = total = Q(1)
    for j in range(1,49):
        term *= x/j
        total += term
    return total, total + term*x/49/(1-x/50)


def lower(x):
    return exp_pair(x)[0]


def upper(x):
    return exp_pair(x)[1]


def loglo(x):
    """Lower bound for log x, x>1, by the first 16 odd terms."""
    x = Q(x)
    assert x > 1
    v = (x-1)/(x+1)
    return sum(2*v**j/j for j in range(1,32,2))


def gt(name, x, threshold):
    threshold = Q(threshold)
    assert x > threshold, name
    print("PASS", name, ">", threshold)


def lt(name, x, threshold):
    threshold = Q(threshold)
    assert x < threshold, name
    print("PASS", name, "<", threshold)


g = Q(".00213")
a = Q(1,16384)
b = Q(1,8404992)
alpha = Q(257,513)
beta = 1-alpha
B = b/beta
A = a+B
X = 2*alpha
m = Q(1,128)
ell = 1-m*m
assert a == 513*b and a+b == a*X and A*(X-1)/(X-alpha) == B
assert 0 < B < A and X-alpha > beta > 0


def trap(h, P, ku, i, o):
    low = Q(5,8)
    J, r, level, M, J0 = map(Q, (6,4,"16.8",140,"5.73"))
    R = low-alpha
    T = A*(1-low)/R
    kl = 1/(X-alpha+alpha*P)
    assert g <= h and 0 < P < 1 and R > alpha*P
    assert 0 < i < 1 < o and i > (1+P)/(4*low)
    # (exp(t)-1)/t = integral_0^1 exp(pos*t) dpos.
    gt("secant lower", 1-h*J/2, i)
    lt("secant upper", (upper(h*J)-1)/(h*J), o)
    # Proves log(R/(R-alpha P))/(alpha P) < ku.
    gt("logarithmic slope margin", lower(ku*alpha*P)-R/(R-alpha*P), 0)
    qexp = upper(J)
    gt("inward lower-x margin", A*(1-low)-B*((R+alpha*P)*qexp-R), 0)
    c0 = i/2-(A+T)/(2*r*g)
    cj = c0-h*ku*ku/64
    cq = 1-h*ku*ku/(64*c0)
    assert c0 > 0
    gt("j face V/gamma", cj*J**2, level)
    gt("q face V/gamma", cq*P**2/h, level)
    # Strict inequality for every nonzero triple after two square completions.
    N = B*(qexp-1)/(J*g)
    U = B*alpha*qexp/R
    L1 = i*(i-(1+P)/(4*low))
    L2 = kl*(g/4-B*alpha*qexp-alpha*(T+B))
    C1 = max(o+(A+T)/g,r*N)
    C2 = max((A+T)/g,1/(4*low)+r*N)
    C3 = h*o*ku/4+U*C2
    C4 = r*U
    p1 = L1-C1**2/(4*r)
    p2 = L2-C4**2/(4*r)
    c3 = C3+C1*C4/(2*r)
    gt("reduced Y^2 coefficient", p1, ".42")
    gt("reduced q^2 coefficient", p2, ".00064")
    gt("four times final determinant", 4*p1*p2-c3**2, ".00095")
    # Entry at a maximum of the normalized second coordinate.
    x0 = 1-(M-1)/513-b*M
    T0 = A*(1-x0)/(x0-alpha)
    assert low < x0 < 1 and B < T0
    assert 0 < J0 < J and 1+J0 > (X-alpha)/beta
    gt("entry j margin", lower(J0)-M*beta/(x0-alpha), 0)
    entry = o*J0**2/2+(B*J0+B*(upper(J0)-1-J0)+r*T0*T0/(2*(A-B)))/g
    lt("entry V/gamma", entry, level)
    gt("140 exp(.61)", M*lower(".61"), 257)
    if h == Q(".00214"):
        assert cj*J**2 > Q("17.005")
        assert cq*P**2/h > Q("18.316")
        assert entry < Q("16.648")
        print("PASS tighter main bounds with faces above 17.005 and 18.316, entry below 16.648")


def energy():
    gt("log 2 lower comparison", 16384*loglo(2), 16384-5028)
    gt("f(8.525)", lower("8.525")-Q("9.525"), 5029)
    for j, L in enumerate((3,5,6,8,10,13,17,21,27,33,42,52,63,76,76)):
        t = 2+Q(j,2)
        floor = -128*L+16384*loglo(Q(128,128-L))
        assert floor > (upper(t)-1-t if j<13 else 5028), (j,L)
    print("PASS all 15 negative-X cutoff entries including Phi(-76)>5028")
    K0 = Q(".0005")
    assert 32768 < K0*lower(6)**3  # y <= -18 suffices
    assert 2*K0+Q(2,500)+(1+K0)/500 < m
    assert max(1/lower(1),upper(1)-2)+1/(2*(1-m))+Q(1,500) < 2
    assert 1+m < lower(1)
    assert 1+m < lower(1)*(1-m)/(1+m*K0)
    assert 1-m-(1+m)/lower(1) > Q(".6")
    assert Q(".6")/500 > K0*(1+m)
    print("PASS all clamp comparisons")
    cap = Q("3.375")
    assert lower(cap)-1-cap > 2
    lt("f(3.375)", upper(cap)-1-cap, "24.85")
    assert Q("24.85") < Q("26.74") < 27-Q(128,500)
    assert -52-m > -64
    # Keep both comparisons on the contact rectangle.
    assert 1-64*m == Q(1,2)


def contact(h, t):
    top = Q("14.1")
    assert lower("5.57") > 257
    assert Q("8.525")+Q("5.57") < top
    lt("height secant", (upper(top*h)-1)/(top*h), "1.02")
    gt("J comparison margin", t*t/4-t**4/96-Q("1.02")*h*top**2/2, 0)
    assert t >= 1 and upper(t+Q("4.5")) < 256
    inv = 1/lower("4.5")
    lt("maximum K", 32768*inv, 365)
    assert 126*m-1+inv < 0
    assert 1+256*inv < lower(Q(11,8))
    print("PASS height ceiling -4.5, H guard 126, logarithm bound 11/8")
    gain = Q(28,128)*(2*m*52**2/(1-52*m)-365*(1-52*m)/(1+365*m))
    gt("reverse U gain", gain, "3.257")
    assert gain > Q(128,500)
    z = 76*m
    flight = g*115**2*(Q(1,2)+g*115/6)
    cost = z*Q("23.5")+(1-z)*Q(11,8)
    assert flight == Q("15.23463463125") and cost == Q("14.51171875")
    gt("contact A flight", flight, cost)
    assert Q("8.53125")+28 < 37
    lt("speed secant times 128", 128*(upper(37*h)-1)/(37*h), 135)
    if h == Q(".00214"):
        lt("speed by exponential alone", 128*upper(37*h), 140)
    assert lower(Q("1.39")/2) > 2
    # Peak comparison, x>=2 and y<=-10, cap assumed.
    cap = Q("3.375")
    assert (1-h)*12 > 1
    KG = 32768/lower(5)**2*128*(upper(h*(cap+10))-1)
    lt("near-peak loss by KG and E", KG+upper(cap), 36)
    assert 36 < 44 and 2*44 == 88
    # Projection with |x+1|<.07, |H|<8.07, -12.96<y<-7.04.
    assert Q("8.07")*m < ell/upper("1.07")
    assert Q("3.93") > Q("3.92") > Q("3.9")
    max_y_speed = 128*(upper(Q("12.03")*h)-1)
    lt("projected segment y speed", max_y_speed,
       "3.5" if h==Q(".00214") else "3.92")


if __name__ == "__main__":
    if sys.argv[1:] == []:
        h,P,ku,i,o,t = map(Q,(".00214",".20",17,".993","1.007",1))
    elif sys.argv[1:] == ["--extended"]:
        h,P,ku,i,o,t = map(Q,(".0025",".21",18,".992","1.008","1.04"))
    else:
        raise SystemExit("Usage: python3 -I -B trap19.py [--extended]")
    print("Closed interval",g,h)
    trap(h,P,ku,i,o)
    energy()
    contact(h,t)
    print("PASS scalar inequalities, no numerical integration")
