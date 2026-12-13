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
check("p R^2",F('1.32')**2/2,F(1),True)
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
check("negative v, small h",-m*F('.9')+k+F('.32'),F(0),True)
check("negative v, h above 1/10", k+F('2.4')/28,F('.59'))
assert k/m<F('.54') and F('1.27')*F('.59')<1
# Squared comparisons at the right endpoint p=1/2 prove the two chords.
check("chord up to one", (1+R*k)**2/lo,(1+F('2.1')*k)**2)
check("chord above one",(1+R*k)**2*z/lo,(1+F('3.22')*k)**2)
check("absorption up to one",F('2.1')*(dy+F('.32')),F('9.5')*k/F('1.66'))
check("absorption above one",F('3.22')*(z-1+dy),F('9.5')*k)
check("baseline in (6)",-m+dy+F('.32')-k,F('-.296'))
assert 1/b-F('9.5')==F('4.5')
cut = F('.15')
check("p above cut", (1-F('4.5')*cut)*dy, F('.296'),True)
check("graph curvature below cut",F('.43'),(1-cut)*(1-cut*R**2)/(1+cut*R)**2,True)
assert (1-cut)+F('.43')==F('1.28')
check("triangle intercept", dy-F('.296'),F('.52'))
check("triangle slope", F('1.24'),F('.215')+F('1.28')*dy)
check("linear cost (7)", dy*F('.52')**2/(2*F('1.24')*F('.89')),F('.1'))
C = dy-k
check("large negative u, Y terms",F('.17'),F('.63')*(m*F('.63')-C),True)
check("large negative u, logarithmic loss",F('.054')*C,F('.017'))
check("linear cost, slope",F('.1'),F('.25')*F('.63')-F('.017'),True)
assert F('.1')*F('.49')<F('.17') and 1-1/F('2.71')>F('.63')
check("local K coefficient", -m+dy+b/2+dy-k,F('.234'))
check("C_v v / C",F('.488')/(1-1/z),F('1.27'))
check("C / v", C/F('.482'), F('.65'))
check("local T cost", F('.117')*F('1.27'),F('.15'))
check("local u^2 cost", F('.117')*dy,F('.096'))
check("local T before I",F('.16'),
      F('.446')-F('.035')-F('.65')/(4*F('.72'))-F('.054')*F('.325'),True)
assert m>F('.72') and F('.39')-F('.054')>2*F('.096')

# Above the diagonal.
q = F('.28')
check("positive v integrand, squared comparison",
      (1+R*k)**2/(4*lo),(F('1.84')-dy)**2)
assert k+2*dy==F('2.125')
check("positive v cost", dy*q*(F('1.84')+F('2.125')*q/2*F('.75')),F('.48'))
assert m>F('.48') and F('.25')>F('.06')*F('.65')
assert F('1.54')<F('1.25')**2 and 2+k/m<=F('2.54')
assert F(4,6)>F(3,4)**2 and k+F(3,4)==F(5,4)
check("second moment of C_v",F('.625')*F('.8')*F('2.54'),F('1.27'))
check("negative segment near zero",F('.135')*(1+F('.54')*b)-F('.08'),F(1,16),True)
check("integrated negative segment",F('.64')/4+F(1,16),F('.223'))
assert F('1.5')*q/2==F('.21')
check("negative segment cost",q*(F('.223')+F('.21')*F('1.27')),F('.138'))
check("integrated positive segment",F('.5675')/2+F('.42')/2,F('.494'))
assert F('.494')+F('.42')==F('.914')
check("positive segment Y^2 cost",q*k*(F('.494')*F('.75')+F('.914')),F('.18'))
check("positive segment mixed cost",q*F('.42')*F('1.27'),F('.15'))
check("remaining Y^2",F('.748'),m-F('.18'))
assert k-F('.003')-F('.138')==F('.359')
assert 1+F('.138')+F('.15')==F('1.288')
check("final square",k*F('1.288')**2,4*F('.748')*F('.359'),True)
print("PASS endpoint comparisons for (B) and both orientations in (4)")
