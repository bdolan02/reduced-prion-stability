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


b = F(1,14)
m = 1-b
assert exp_box(F('3.08'))[0]>21
assert exp_box(F('1.38'))[1]<4
assert exp_box(F('.44'))[0]>F('1.54')
assert exp_box(F('.215'))[1]<F('1.24')
print("PASS log and exp bounds by rational Taylor enclosure")
assert F(7,4)/F(21,16)==F(4,3)
check("upper log",b*F('3.08'),F('.22'))
check("negative log",1-(F(1,3)-b)*F('1.38'),F('.64'),True)
assert F('.86')/4==F('.215')
dy = F(13,16)
lo = F('.66')
check("yhat lower",lo,1-F(5,16)/m)
check("yhat upper",1+1/(2*m),F('1.54'))
check("R",dy/(m-F(5,16)),F('1.32'),True)
check("p R^2 at p up to half",F('1.32')**2/2,F(1),True)
check("product derivative cost",F('.24')*F('1.32'),F('.32'))
check("power secant",dy/lo,F('1.24'))
check("log graph",1/(m*lo),F('1.64'))
check("log secant",(b*F('1.44')+F('.64'))/lo,F('1.13'))
check("forward gain",F(0),F('.68')*m-F('.565'),True)
check("reverse gain",F('.36'),m-F('.565'))
check("reverse cost",F('.82')**2*F('1.24')*dy*b/(4*F('.36')),F('.035'))
check("sharp forward gain",F('.59'),F('.68')*m-b/2)
assert 1/(2*m)<=F('.54')
check("forward cost",F('.54')**2*b/4/(4*F('.59')),F('.003'))

# Below the diagonal.
k = F(1,2)
z = F(13,8)
R = F('1.32')
assert exp_box(F('2.4'))[0]>10
assert F('2.71')<exp_box(1)[0]<exp_box(1)[1]<3
assert exp_box(F('.482'))[1]<z<exp_box(F('.488'))[0]
assert exp_box(F('.54'))[1]<1/F('.58')
assert exp_box(F('.215'))[1]<F('1.24')
check("lower M",F('.892'),1-F('.215')/2)
assert (1+F('1.24'))/2==F('1.12')
assert F('1.12')/4==F('.28')
check("L coefficient",F('.25'),k*(m-b)-k*k*(b+F('.64')))
check("local L coefficient",F('.39'),k*(m-b)-2*k*k*b)
C = F(5,16)
gap = F('.616')
reserve = F('.01')
check("m-C", gap, m-C, True)
check("dstar upper for p at least half, squared",k*k*z,F('.64')**2,True)
check("R for p at least half, v nonnegative",F('.64')/(m-F('.14')),F('.82'),True)
assert F('.82')**2<1 and k/m<F('.54')
check("negative v, small h",-m*F('.9')+k+F('.32'),F(0),True)
check("negative v, h above 1/10", k+F('2.4')/28,F('.59'))
assert F('1.54')*F('.59')<1
assert F('.446')-F('.035')>reserve

# Absorption in (8) and (9), using d_s <= (13/8) beta when s <= v.
check("absorption for h up to one",2*(C+k+F('.32'))/gap,F(4))
assert 1/b-4==10
check("constant in (8)", -m+k+F('.32'),F('-.108'))
check("nearby constant in (8)", -m+k+b/2,F('-.392'))
A = z-1+C+k
assert A==F('1.4375')
check("first part for h at least one",A*F('1.625')/gap,F('3.8'))
check("1/yhat coefficient",F('.625')/gap,F('1.02'))
check("second part constant",A/4,F('.36'))
# Expand at fixed beta and majorize beta^2 by beta/2.
check("second part linear term",A*(F('.75')+F('1.02')*(F('.25')+F('.75')/2)),F(2))
assert F('3.8')+2<=6 and 1/b-6==8
cut = F('.15')
assert 1-8*cut<=0 and F('.36')<k
assert 1-10*cut<=0 and 1-14*cut<=0
check("baseline for h at least one below cut",-k+F('.36')*cut,F('-.446'))
check("graph curvature below cut",F('.43'),(1-cut)*(1-cut*R**2)/(1+cut*R)**2,True)
assert (1-cut)+F('.43')==F('1.28') and F('.43')/2==F('.215')
assert 1-F('.375')/z==F(10,13) and 1-1/z==F(5,13)
check("triangle intercept",max(F('-.108')+F(10,13)*dy,F(5,13)*dy),F('.52'))
check("triangle slope", F('1.24'),F('.215')+F('1.28')*dy)
check("linear cost (10)", dy*F('.52')**2/(2*F('1.24')*F('.89')),F('.1'))
assert 1-1/F('2.71')>F('.63')
check("large negative u, logarithmic loss",F('.054')*C,F('.017'))
check("large negative u, Y^2 reserve",reserve,m-C/F('.63')-F('.049')/F('.63')**2)
check("large negative u, L reserve",reserve,F('.25')-F('.117')/F('.63'))
check("local K coefficient", -F('.392')+F('1.25')*k,F('.234'))
assert F(1,3)>C
check("C_v v / C",F('.488')/(1-1/z),F('1.27'))
check("C / v", C/F('.482'), F('.65'))
check("local T cost", F('.117')*F('1.27'),F('.15'))
check("local u^2 cost", F('.117')*dy,F('.096'))
check("local T reserve",reserve,
      F('.446')-F('.035')-F('.65')/(4*F('.72'))-F('.054')*F('.325')-F('.15'),True)
assert min(m-F('.72'),F('.39')-F('.054')-F('.192'))>reserve

# Forward orientation.
q = F('.28')
assert F(4,6)>F(3,4)**2 and k+F(3,4)==F(5,4)
check("nonnegative v, cost on Y^2",q*(F('.25')+dy*(k+F('.42')*F('.8'))),F('.261'))
assert min(m-F('.261'),F('.25')-F('.06')*F('.65'),k-F('.003'))>reserve
assert F('.8')*F('1.54')==F('1.232')
check("negative s near zero",F('.27')*(1+F('.54')*b),F('.58')/2,True)
assert k+F('.64')/4==F('.66')
# Both sides are affine in beta.
for beta in (F(0),k):
    check("negative segment at beta="+str(beta),
          q*(F('.66')-beta+F('.14')*(1+beta)*F('1.232')),
          F('.24')-F('.2')*beta)
assert k-F('.003')-F('.24')==F('.257')
assert k*F('1.54')+k==F('1.27') and F('1.27')/2==F('.635')
assert F('.42')==q*F('1.5')
assert F('.42')<=F('.635')<=2*F('.42')==F('.84')
check("positive segment Y^2 cost",q*k*(F('.635')*F('.8')+F('.84')),F('.19'))
check("positive segment mixed cost",q*F('.42')*F('1.232'),F('.15'))
check("remaining Y^2",F('.73'),m-F('.19'))
assert 1+F('.24')+F('.15')==F('1.39')
assert F('.73')-reserve==F('.72') and F('.257')-reserve==F('.247')
check("reserve on T, worst beta", F('.69')*k,F('.247')+F('.2')*k)
check("final square after 1/100 reserve",F('1.39')**2,4*F('.72')*F('.69'),True)
print("PASS endpoint arithmetic and reserve in (6) on all branches")
