"""Rational endpoint checks for PROOF.md with Taylor enclosures.

Monotonicity, the reduction to endpoints and trajectory arguments are in the
proof. All operations here use Python 3 standard library exact arithmetic.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def exp_box(x):
    # For t >= 0 sum through degree 14. Starting at degree 15 the next
    # term is at most t/16 times the current term.
    t = F(x)
    assert 0 <= t < 16
    lo = sum(t**n/factorial(n) for n in range(15))
    hi = lo + t**15/factorial(15)/(1-t/16)
    return lo, hi


def check(label, value, limit, strict=False):
    assert isinstance(value,F) and isinstance(limit,F)
    assert (value < limit if strict else value <= limit), (label,value,limit)
    print(label, value, "<" if strict else "<=", limit, "margin", limit-value)


one,b,c,k,eta = F(1),F(3,20),F(1,2),F(1,4),F(1,3)
z=F("1.71")
C,d=(z-1)/2,z/2
w,D=1-C,1+C
f=F(".79")
assert exp_box(1)[0]>F("2.7") and exp_box(1)[1]<F(40,3)
assert exp_box("2.6")[0]>F(40,3) and exp_box("2.71")[0]>10
assert exp_box("1.4")[0]>4 and exp_box(".841")[1]<F(7,3)
assert exp_box("1.48")[1]<F(350,79)<exp_box("1.50")[0]
assert exp_box(".59")[1]<F("1.81") and exp_box(".20")[1]<F("1.222")
assert exp_box(".41")[0]>F("1.5")
print("PASS Taylor enclosures for the exponential and logarithm comparisons")

# Section 2.
check("positive logarithm",b*F("2.6"),F(".40"))
check("concavity exponent",13*b*c,one)
check("barrier curvature",F(13,24)*F("1.35")**2,one,True)
check("barrier root",F(".64")**2,(z-1)/z,True)
check("barrier at 1.71",c*(2+F(".20")),(z-1)*(1+F(".90")*F(".64")),True)
check("C as multiple of c",(2+F(".40"))/2,F("1.2"))
r=F(7,4)/D
assert r==F(350,271) and r/(r-1)==F(350,79)
check("deficit derivative",r*F("1.50")-1,one,True)
check("deficit at 1",1-F(3,4)*F(".841"),F(".37"),True)
check("deficit at 1.355",1-(r-1)*F("1.48"),F(".57"),True)
check("negative logarithm",b*F("1.4")+F(".57"),F(".78"))
check("negative logarithm intercept",b*F("1.4")+F(".37"),F(".58"))
check("exponent span",c*(F(".78")+F(".40")),F(".59"))
check("M lower bound",F(".70"),one-F(".59")/2)
check("M upper bound",(1+F("1.81"))/2,F("1.405"))
check("q slope",c*F("1.405"),F(".705"))
check("q derivative",c*F("1.81"),F(".905"))
check("absolute bq",max(F(".59"),F("1.81")-1),F(".81"))
check("short exponent",c*F(".40"),F(".20"))
check("short M",(1+F("1.222"))/2,F("1.111"))
check("short q slope",c*F("1.111"),F(".556"))
check("short bq",F("1.222")-1,F(".222"))

# Sections 3 and 4.
check("coefficient of r squared",F(1,2),1-k/F(".5"))
check("graph gap",f,1-b-b*k/w,True)
check("twice f intercept",F("1.625"),2*(1-b-b*k))
check("twice f slope",2*b*k*F("1.2")/w,F(".14"))
check("loss in B",b*k*d/(w*w*f)+b*c,one-F(".82"))
check("bounded h above graph",b*(z/w-1),F(".58"))
check("short entropy",b,F(".58"))
check("long entropy cutoff",F(".5"),1-1/F("2.7"),True)
check("entropy intercept",1+F(".58")-F("1.625"),F("-.045"))
check("entropy slope",k*(F("1.2")+F(".14"))/f,F(".43"))
check("minimum D",F(".43"),F(".5"),True)
loss=k*(b+F(".78")+b*F(".41"))
check("general scalar",F(".46"),1-b-loss/w)
check("nonpositive v scalar",F(".60"),1-b-loss)
check("reverse cost on GN",eta/(3*k),F(".60"),True)
check("reverse intercept",2-(1-F(".43"))/F("1.2"),F("1.525"))
check("reverse Z/B",d/(d+F(".82")),F(".511"))
check("reverse triangle",F(".511")*F("1.525")**2*C/(2*F(".70")),F(".302"),True)
check("reverse diagonal",F(".302"),eta,True)

# Section 5. Bound 2/sqrt(6) from below by 3/4.
check("quadratic exponential inequality",(1/F(".8")-F(".5"))**2,F(4,6))
check("D plus d",D+d,F("2.21"))
short=F(".556")
check("forward above zero shift",F(".222")*k*d/(2*w),F(".037"))
check("forward above zero constant",2*d*short*F(".8")/12,F(".064"))
check("forward above zero slope",d*(D+d)*short**2*F(".8")/2,F(".234"))
check("forward above zero diagonal",eta*F("1.111")/12,F(".031"))
pos=F(".037")+F(".064")+F(".234")+F(".031")
check("forward above zero total",pos,F(".366"))
check("T bound",F(".75")/F("2.7"),F(".28"))
check("negative v absorption",2*c*F("1.5"),F(2),True)
check("negative v T squared",F(".705")*F(".8")*c,F(".282"))
check("forward diagonal",F(".282"),eta,True)
check("negative v X squared",F(".705")*F(".905")*(F(".28")+F(".40")),F(".435"))
check("negative v shift",F(".81")*k*F(".5")/2,F(".051"))
neg=F(".435")+F(".051")
check("negative v total",neg,F(".486"))
check("common G squared reserve",F(".10"),min(F(".46"),f-max(pos,neg)),True)
check("complementary gamma at b below one",c,one,True)

# Scope comparison only. The existence proof is Taprooted's separate Lean work.
lam,mu,Mp,omega=one,one,one,F(512)
delta,tau,gamma=F(1,16384),F(1,8192),F(1,640)
h0=omega*Mp
R0=lam*tau/(delta*mu)
Qstar=(R0-1)/(tau/delta+h0)
Vstar=(mu+lam*h0)/(tau+delta*h0)
a0,b0=delta/mu,Qstar/Vstar
beta=h0*Qstar/(1+h0*Qstar)
assert (R0,Qstar,Vstar)==(2,F(1,514),F(4202496,257))
assert (a0,b0,beta)==(F(1,16384),F(1,8404992),F(256,513))
assert a0/b0==513 and gamma/b0==F(65664,5)
assert R0==(1+b0/a0)/(1-beta)
assert 0<beta<=F(1,2) and a0!=b0 and gamma>b0/2
print("Taprooted normalized witness outside this theorem",
      "a/b",a0/b0,"gamma/b",gamma/b0,"beta",beta)
