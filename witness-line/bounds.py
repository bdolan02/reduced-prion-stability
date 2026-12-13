"""Rational endpoint checks for STABILITY.md with Taylor enclosures.

Monotonicity, the reduction to endpoints and trajectory arguments are in the
proof. All operations here use Python 3 standard library exact arithmetic.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_box(x):
    # For t >= 0 sum through degree 60. Starting at degree 61 the next
    # term is at most t/62 times the current term.
    t = F(x)
    assert 0 <= t < 62
    lo = sum(t**n/factorial(n) for n in range(61))
    hi = lo + t**61/factorial(61)/(1-t/62)
    return lo, hi


def check(label, value, limit, strict=False):
    assert isinstance(value,F) and isinstance(limit,F)
    assert (value < limit if strict else value <= limit), (label,value,limit)
    print(label, value, "<" if strict else "<=", limit, "margin", limit-value)


one,ell = F(1),F(513)
a,tau,h0,c = F(1,16384),F(1,8192),F(512),F(32)
V = (1+h0)/(tau+a*h0)
Q = (tau/a-1)/(tau/a+h0)
b = Q/V
beta = h0*Q/(1+h0*Q)
alpha = 1-beta
X = 1+1/ell
assert tau/a == 2 and V == F(4202496,257) and Q == F(1,514)
assert b == F(1,8404992) and a == b*ell
assert beta == F(256,513) and X == 2*alpha and ell*beta == 256
assert b/2 == F(1,16809984) and b*c == F(1,262656)
g,radius = F(1,640),F(8,10**9)
assert g/b == F(65664,5)
assert b*c < g-radius == F(".001562492") < g+radius == F(".001562508")
assert 2 < exp_box(1)[0] and exp_box(1)[1] < 3
assert F(5,2) < exp_box(1)[0] and F(5,2)**8 > 257
assert 1-F(10,128)-F(3**4,128**2) > 0
assert exp_box(7)[0] > ell and 100*ell*(1+7*a) < 51400
print("PASS equilibrium, normalized parameters, comparison points and endpoints")

# Section 2.
assert X/b < exp_box(16)[0] and exp_box(10)[0] > 4
assert exp_box(16*c*b)[1] < F("1.001")
check("crude v bound",X+16*a,F("1.003"),True)
check("tanh slope",F(".49"),one/2-F(".046")**2/24,True)
check("comparison distance squared",F(".008")**2*c,F(".046")**2)
check("J barrier",F("1.001")*b*16**2/2,F(".245")*F(".008")**2,True)
assert exp_box(".004")[0] > F(257,256)
assert exp_box(".046")[1] < F("1.05")
check("C growth factor",257*F(".008")*F("1.05"),F("2.16"))
dmax,Dmax,Cmax = F(".526"),F("1.026"),F(".026")
assert beta*(exp_box(".05")[1]-1) < Cmax
assert beta+Cmax <= dmax and 1+Cmax == Dmax
check("excursion rate",F(99),100-5000*c*b)
check("lower excursion",100*a+1+Cmax*F("1.003")*ell/99,F("1.15"),True)
check("log excess",16*a,F(".001"))
check("absolute exponent",c*F("1.151")/ell,F(".072"),True)
u = F(".072")
assert exp_box(u)[1] < 1+F("1.04")*u
assert 1-1/exp_box(u)[0] > F(".96")*u
check("negative u square",F("1.15")+a,F("1.151"))
check("positive square by Taylor", (1/F(".8")-one/2)**2,F(4,6))
print("PASS logarithms and exponential endpoints including both chord bounds")

# Section 3.
eps = F(".01")
kap = ell-eps
check("K lower",F(256),kap*alpha,True)
check("K upper",kap*Dmax,F(527),True)
check("R lower",F(".998"),1-a*17)
assert 1-a+F("1.15") <= F("2.15")
check("cost on G squared",2*b*eps,F(".001"))
check("cost on K*T",2*eps*Dmax*F("1.151"),F(".025"))
assert beta > F(".49")
check("xi",a*527*Cmax/F(".49"),F(".002"))
check("coefficient on exp(s)",18*a,F(".0011"),True)
for t,cap in [(0,"-.9"),(12,"0"),(16,".08")]:
    check("kernel remainder through "+str(t),
          -F(".99")+a*ell*(Cmax+Dmax*(1+2*t)),F(cap),True)
assert F(".08") < F(".0001")*exp_box(12)[0]
assert F(".0012")*exp_box(".05")[1] < F(".002")
check("constant part",1+eps/ell+F(".004"),F("1.01"))
check("sqrt part",(1+eps/ell)*F("2.16"),F("2.2"))

# Section 4.
check("reverse decay",F(".92"),F(".998")*(1-u),True)
check("reverse slope",F("1.4"),F("1.49")*F(".998")*F(".96"),True)
check("reverse peak",F("1.01")+F("2.2")**2/(4*F(".92")),F("2.34"),True)
check("reverse at c=9",F("1.01")+3*F("2.2")-9*F(".92"),F(0),True)
assert F("2.2") < 6*F(".92") and kap > 512
check("reverse near",dmax*9*F("2.34")*4/512,F(".09"))
check("reverse far",dmax*F("2.1")*F("2.34")**2/(2*F("1.4")*512),F(".005"))

# Section 5.
assert 2*(17+2) <= 40 and 2*3 <= 40*256
check("exponential cost",F(".0012")*F("1.04")*c*40/kap,F(".004"))
check("d/D",dmax/(alpha+dmax),F(".513"))
check("d + D",dmax+Dmax,F("1.552"))
check("forward peak",F("1.01")+F("2.2")**2/(4*F(".998")),F("2.3"),True)
check("forward nonnegative v",
      F(".513")*F("1.001")*(F("2.3")*c+F(".776")*F("1.001")*c**2*F(".8"))/kap,
      F(".72"))
check("negative v cubic",F(".8")+6*a,F(".81"))
assert F(".8")/F(".9")**2 <= 1 and F(".81")/F(".1")**2 <= 256
check("forward negative v",F(".75")*F("1.04")**2*c**2/(2*kap),F(".82"),True)
check("integral total",max(F(".09"),F(".005"),F(".004")+max(F(".72"),F(".82"))),
      F(".824"))
check("final dissipation on K*T",F(".15"),1-F(".025")-F(".824"))
print("PASS rational estimates")
