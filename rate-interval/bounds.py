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


a = F(1,14)
m = 1-a
lower,upper = F(3,4),F(5,4)
k = upper/2
zero,one,half = F(0),F(1),F(1,2)
beta = half
g = F(1,42)
reserve = F('.01')
assert a/lower==F(2,21) and a/lower/4==g
assert exp_box(2)[1] < F('31.5') < exp_box('3.46')[0]
assert exp_box('.405')[1] < F('1.5') < exp_box('.41')[0]
assert exp_box('.37')[1] < F('1.45')
assert exp_box('1.4')[0]>4
assert exp_box('1.51')[1]<F(32,7)
assert exp_box('1.25')[1]<F('3.5')
assert exp_box('.29')[1]<F('1.34')
assert exp_box('.42')[0]*F('.66')>1
assert F('2.71')<exp_box(1)[0]<exp_box(1)[1]<3
assert exp_box(F(1,12))[1]<F('1.09')
print("PASS exponential and logarithm bounds by rational Taylor enclosures")

# Section 2. All bounds for the two ratio subintervals hold at the join.
assert F('2.25')/a==F('31.5')
check("upper log",a*F('3.46'),F('.25'))
check("upper log squared",a*F('3.46')**2,F('.86'))
assert upper-F('.25')==1
sigma = F('.15')+upper*beta
assert sigma==F('.775')
check("positive u in (2)",sigma*g,F('.15'),True)
check("negative u up to six in (2)",sigma*g/2,F('.15')/14,True)
check("negative tail in (2)",sigma,F('.15')*(6-18*g),True)
check("absorb beta p term",F('.43')/4,lower*F('.37'),True)
for left,z,sqrt_lo,log_lo in [(lower,'1.5','.577','.405'),(one,'1.45','.55','.37')]:
    z = F(z)
    assert F(sqrt_lo)**2 < (z-1)/z
    barrier = F('.85')*(z-1)*(1+F(2,3)*F(sqrt_lo))+F('.15')*F(log_lo)
    check("upper barrier at "+str(z),(1+1/left+F('.25'))/4,barrier,True)
for right,r,log_lo,cap in [(one,'1.4','1.25','.60'),(upper,'1.28','1.51','.68')]:
    assert (1+lower/right)/F('1.25')==F(r)
    assert F(r)/(F(r)-1) in (F(7,2),F(32,7))
    check("excursion through ratio "+str(right),
          a*F('1.4')+1-(F(r)-1)*F(log_lo),F(cap))
check("exponent in (4)",max(F('.85')/3,F('.93')/4),F('.29'))
check("lower M",F('.85'),1-F('.29')/2)
check("upper M",(1+F('1.34'))/2,F('1.2'))
q = F('.30')
assert F('1.2')/4==q

# Graph bounds and (5)-(6).
gap = F('.616')
ymin = F('.66')
C = F('.25')
cv = F('.75')
R = F('1.53')
check("m minus ell C",gap,m-upper*C,True)
check("yhat lower",ymin,1-upper*C/m)
check("R for negative v",upper*beta/m,F('.674'))
for cap,high_p,bound in [(C,'.4',R),(F('.15'),'.6',F('1.10')),(F('.10'),'1',F('.94'))]:
    check("R at C up to "+str(cap),upper*(beta+cap)/(m-upper*cap),bound)
    check("p R squared through p="+high_p,F(high_p)*bound**2,one,True)
check("C over positive v",C/F('.405'),F('.62'))
for ell in (lower,upper):
    K=ell/2
    check("global L gain at "+str(ell),F('.215'),K*(m-a)-K*K*(a+F('.68')))
    check("local L gain at "+str(ell),F('.38')*ell,K*(m-a)-2*K*K*a)
assert (a+F('.68'))*k<m
check("mixed secant",cv/ymin,F('1.14'))
check("mixed log bound",(a+F('.68'))/ymin,F('1.14'))
check("reverse gain",F('.216'),m-F('1.14')*k)
check("reverse coefficient",1/(2*gap),F('.812'))
check("reverse cost divided by ell squared",
      F('.812')**2*upper**3*F('1.14')*a*F('.62')/(4*F('.216')),F('.08'))

# (7)-(9). For h<=1 use C/dstar<=1/3. For h>=1 use C/d_s<=1/2.
assert 3*C==beta+C and 2*C==beta
assert C+half*(1+F('.68'))==F('1.09')
check("absorption for h up to one",F(4,3)*F('1.09')*upper/gap,F(4))
assert 1/a-4==10
A = half+upper*C+k
assert A==F('1.4375')
check("first part for h at least one",A*F('1.5')/gap,F('3.51'))
check("1 over yhat coefficient",upper*half/gap,F('1.02'))
check("second part constant",A/4,F('.36'))
# Expand at fixed beta and majorize beta^2 by beta/2.
check("second part linear term",A*(1+F('1.02')*(F('.25')+half)),F('2.54'))
check("second part in units of ell d_s",F('2.54')/lower,F('3.4'))
assert 1/a-F('3.51')-F('3.4')>=7

# Section 5. Both sides of the cuts, including the degenerate limits.
cut = F('.1')
assert 1-10*cut==0 and 1-14*cut<0
for p in (cut,one):
    for B in (zero,beta):
        for ell in (lower,upper):
            check("reversed (9) p,beta,ell="+str((str(p),str(B),str(ell))),
                  -1+ell/2+ell*B+p*(F('.36')-7*ell*B),zero,True)
check("no tail through six",k*(1+6*a),m)
assert R-6+F('.42')<0
check("tail intercept",-m+k*(1+F('.68')),F('.122'))
check("tail triangle",F('.122')**2/(2*F('.85')),F('.009'))
assert F('.215')-F('.009')/F('.63')>reserve
check("curvature for small p",half,(1-cut)*(1-cut*R**2)/(1+cut*R)**2,True)
assert 1-cut+half==F('1.4')
assert -1+k+F('.36')*cut<F('.122')
for ell,z in ((one,F('1.5')),(upper,F('1.45'))):
    check("triangle intercept through "+str(ell),F('.122')+ell*(z-1),F('.685'))
    check("triangle slope through "+str(ell),F('1.26'),F('.25')+F('1.4')*z/2)
    assert half+z-1>2*F('.19')*ell
    check("local K through "+str(ell),-1+ell/2+ell*(z-1)+F('.091'),F('.19')*ell**2)
check("triangle dominance",F('1.26')*F('.122')/F('.25'),F('.685'))
check("cost (10)",cv*F('.685')**2/(2*F('.85')*F('1.26')),F('.165'))
assert 1/F('2.71')<F('.37')
check("large negative u, quadratic gain",F('.432'),m-upper*C/F('.63'))
check("large negative u, log loss",upper*k*F('.15')*C,F('.03'))
assert F('.85')/2-F('.08')==F('.345')
assert F('.345')*lower**2>reserve and F('.205')>F('.195')
check("large negative u after reserve",zero,
      F('.422')*F('.63')**2+F('.205')*F('.63')-F('.195')-F('.165')*F('.41'),True)
check("local M",F('.98'),1-g*F('1.41')/2)
assert upper*C<F(1,3)
check("local correction a(1-1/e)+ka",a*(1-1/exp_box(1)[1]+k),F('.091'))
assert F('.36')*cut<F('.091')
check("C_v v over C",F('.41')/(1-F(2,3)),F('1.23'))
check("local T cost",F('.095')*F('1.23'),F('.117'))
check("local L cost",2*F('.095')*cv,F('.143'))
assert m-F('.8')>reserve
check("local L reserve",reserve,lower*(F('.38')-F('.153')*upper),True)
check("local T reserve",reserve,
      lower**2*(F('.49')-F('.08')-F('.62')/F('3.2')-F('.0031')-F('.117')),True)

# Section 6. The product term is removed on s>=0 only.
check("product cost at positive v",a*k,(1-F('.09')*R)*m)
check("forward mixed gain",F('.56'),F('.66')*m-a*k)
assert F(4,6)>F(3,4)**2 and half+F(3,4)==F(5,4)
assert k*beta==F('.3125') and upper*beta==k and q*F('1.5')==F('.45')
check("nonnegative v, cost on Y squared",
      q*(F('.3125')+cv*(k+F('.45')*F('.8'))),F('.34'))
assert min(m-F('.34'),F('.215')-F('.2')*upper*k*F('.62'),lower**2/2)>reserve
assert half*(1+F('.60'))<m
slope = k*F('.68')
check("negative segment triangle",(slope+k-m)**2/(2*slope),F('.036'))
assert k/m<14
assert k<F('.90') and q*F('.225')==F('.0675')

rows = [
    (lower,one,'1.54','1.232','.003','0','.084','.195','.167','.723','.097','.251','.056'),
    (one,upper,'1.674','1.34','.008','.036','.102','.21','.181','.708','.120','.283','.253'),
]
for row in rows:
    left,right,ymax,D0,eps,tail,alpha,d0,e0,A1,B1,E1,margin = map(F,row)
    print("Forward estimate on",left,"through",right)
    check("mixed cost",right**5*a/(64*F('.56')*m**2),eps)
    check("yhat upper",1+right*beta/m,ymax)
    check("tail constant (12)",F('.8')*ymax,D0)
    check("negative segment (13)",q*(tail+F('.225')*D0),alpha)
    check("negative u and v, T reserve",reserve,left**2/2-alpha-eps,True)
    check("positive segment Y squared (14)",
          q*half*(max(right/2,F('.45'))*F('.8')+F('.90')),d0)
    check("positive segment mixed (14)",q*F('.45')*D0,e0)
    check("Y squared after reserve",A1,m-d0-reserve)
    assert eps+alpha+reserve==B1 and alpha+e0==E1
    check("final square gap after reserve",margin,
          4*A1*(half-B1/left**2)-half*(1+E1/left)**2,True)
print("PASS endpoint arithmetic and 1/100 reserve on every branch")
