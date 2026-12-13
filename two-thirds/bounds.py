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
k = upper/3
zero,one,half = F(0),F(1),F(1,2)
beta = F(2,3)
g = F(1,42)
reserve = F('.01')
assert a/lower==F(2,21) and a/lower/4==g
assert exp_box(2)[1]<F('31.5')<exp_box('3.46')[0]
assert exp_box('.37')[1]<F('1.45')<exp_box('.38')[0]
assert exp_box('.33')[1]<F('1.4')
assert exp_box('1.4')[0]>4
assert exp_box('1.34')[1]<F(35,9)
assert exp_box('1.54')[1]<F(24,5)
assert exp_box('.30')[1]<F('1.35')
assert exp_box('.83')[0]>F('1.45')/F('.64')
assert F('2.71')<exp_box(1)[0]<exp_box(1)[1]<3
assert exp_box(3)[0]>20 and exp_box(5)[0]>100
assert exp_box(F(1,12))[1]<F('1.09')
print("PASS exponential and logarithm bounds by rational Taylor enclosures")

# Section 2. Clipping, maximum comparison and low excursions.
assert F('2.25')/a==F('31.5')
check("upper log",a*F('3.46'),F('.25'))
check("upper log squared",a*F('3.46')**2,F('.86'))
clip = F('.075')
sigma = clip+upper*beta
assert upper*beta==F(5,6)
check("positive u in (2)",sigma*g,clip,True)
check("negative u through one in (2)",sigma*g/2,clip/4,True)
check("at p=1/t in (2)",(16*clip+upper*beta)*g/2,clip/3,True)
check("negative tail after 16 in (2)",sigma,clip*(16-16**2*g/2),True)
check("maximum curvature bound",F(21,41)*F('1.39')**2,one,True)
check("absorb beta p term",F('.43')/4,lower*F('.33'),True)
for left,z,sqrt_lo,log_lo in [(lower,'1.45','.55','.37'),(one,'1.4','.53','.33')]:
    z = F(z)
    assert F(sqrt_lo)**2<(z-1)/z
    barrier = (1-clip)*(z-1)*(1+F(2,3)*F('1.39')*F(sqrt_lo))+clip*F(log_lo)
    check("upper barrier at "+str(z),(1+1/left+F('.25'))/4,barrier,True)
for right,z,r,quot,log_lo,cap in [
        (one,'1.45',F(35,26),F(35,9),'1.34','.64'),
        (upper,'1.4',F(24,19),F(24,5),'1.54','.70')]:
    assert (1+lower/right)/(1+beta*(F(z)-1))==r
    assert r/(r-1)==quot
    check("excursion through ratio "+str(right),a*F('1.4')+1-(r-1)*F(log_lo),F(cap))
check("exponent in (4)",max(F('.89')/3,F('.95')/4),F('.30'))
assert 1-F('.30')/2==F('.85') and (1+F('1.35'))/2==F('1.175')
q = F('.30')
check("q slope",F('1.175')/4,q)

# Section 3. Graph, curvature and the common logarithmic gain.
gap = F('.595')
ymin = F('.64')
chi = F(1,3)
cv = F(29,30)
assert beta*F('1.45')==cv and cv-beta==F('.30')
assert upper*beta*F('.40')==chi
check("m minus ell C",gap,m-chi,True)
check("yhat lower",ymin,1-chi/m)
check("yhat upper",1+upper*beta/m,F('1.90'))
check("R",upper*cv/gap,F('2.1'))
check("Q0 and negative-v R",upper*beta/m,F('.90'))
check("C over positive v",F('.30')/F('.37'),F('.82'))
assert F('.55')-F('.4')>0 and F('.9')**2==F('.81')
for ell in (lower,one,upper):
    K=ell/3
    check("L gain at "+str(ell),F('.166') if ell<1 else F('.20'),
          K*(m-a)-K*K*(a+F('.70')))

# Section 4. Mixed term and common reversed bound.
check("mixed term at negative v",k*(a+F('.70')),m)
check("mixed secant",cv/ymin,F('1.52'))
check("mixed log bound",(a+F('.70'))/ymin,F('1.21'))
check("reverse gain",F('.42'),m-F('1.21')*k)
check("reverse coefficient",1/(3*gap),F('.562'))
check("reverse cost divided by ell squared",
      F('.562')**2*upper**3*F('1.52')*a*F('.82')/(4*F('.42')),F('.04'))
check("A_s at s<=0",chi+k*F('1.70'),F('1.2'))
check("A_s at s>=0",F('.45')+chi+k,F('1.2'))
check("absorption of both errors in (8)",
      F('1.2')/gap+F('.83')*(1+F('1.2')/(lower*half)),1/a,True)
check("no tail for ell<=1",F('2.7')/3,m)
check("no tail through three",k*(2+3*a),m)
H = F('.197')
check("tail intercept",k*F('2.70')-m,H)
check("tail triangle",H**2/F('1.70'),F('.023'))
check("negative v L reserve",reserve,
      min(F('.166'),F('.20')-F('.023')/F('.95'))-F('.20')*beta,True)
check("reverse T reserve",reserve,lower**2*(F('.85')/3-F('.04')),True)
check("local intercept",k*(2+a),m)
assert (1+F('.38'))/2==F('.69')
check("local M",F('.98'),1-g*F('1.38')/2,True)
check("nearby comparison on negative u",F('.95'),2*F('.98')-1-k*F('.02'))
assert F('.69')<min(F('1.96'),F('.95'),one)
for x in (zero,chi):
    check("tail secant bound at ell C="+str(x),
          (H+2*x)**2/F('1.70'),F('.023')+F('1.25')*x)
check("large negative u slope factor",F('1.63'),2*F('.85')-k*F('.15'))
assert 1-1/F('2.71')>F('.63')
assert m-reserve>F('.918') and F('.166')-reserve==F('.156')
assert F('.156')*F('.63')>F('.023') and F('1.63')>F('1.25')
assert F('.63')-F('1.25')*F('1.38')<0
check("large negative u after reserve",F('.065'),
      F('.918')*F('.63')**2+F('.156')*F('.63')+F('.63')*chi
      -(F('.023')+F('1.25')*chi)*F('1.38'),True)

# Section 5. Forward product cost and mixed terms.
assert F('.25')/3==F(1,12) and (1+F('1.09'))/2==F('1.045')
check("product term at positive v",a*k,(1-F('.09')*F('2.1'))*m)
check("forward mixed gain",F('.56'),F('.65')*m-a*k)
assert beta**2/3**2/4==F(1,81)
eps = F('.006')
check("mixed cost",upper**5*a/(81*F('.56')*m**2),eps)
assert F(4,6)>F(3,4)**2 and half+F(3,4)==F(5,4)
assert k*beta==F(5,18) and upper*beta==F(5,6) and q*(1+beta)==half
check("nonnegative v, integral",q*(k*beta+cv*(upper*beta+half*F('.8'))),F('.45'))
check("nonnegative v, M cost",2*F('1.045')+k*F('.045')-1,F('1.11'))
check("nonnegative v, correction",upper*F('.82')*F('1.11')**2/8,F('.16'),True)
assert m-F('.45')-F('.16')>reserve and lower**2/3>reserve
assert F('.8')*F('1.90')==F('1.52')
assert upper*beta<1 and F(1,3)<half
check("negative s absorption",k*F('1.70')/m,1/a,True)
check("negative s through five",k*(2+5*a),one,True)
check("negative s beyond five, gap",F('.30'),lower*half-a,True)
check("negative s beyond five",k*F('2.70')-F('.30')*F('.99'),one,True)
check("negative segment (12)",q*half/2*F('1.52'),F('.114'))
check("negative u and v, T reserve",reserve,lower**2/3-F('.114')-eps,True)
assert k/m<14 and 2*k<1 and F(1,3)+beta==one
assert half<upper/2==F('.625')<1
check("positive segment Y squared (13)",
      q*beta*(F('.625')*F('.8')+1),F('.30'))
check("positive segment mixed (13)",q*half*F('1.52'),F('.228'))
assert F('.20')-F('.114')==F('.086')
assert F('.086')-eps==F('.08')
check("chord loss",F('.08')*beta/2,F('.027'))
assert F('.166')-F('.027')>reserve
check("Y squared after reserve",F('.618'),m-F('.30')-reserve)
assert F('.228')-F('.08')==F('.148')
assert (F('.08')-reserve)*3==F('.21')
check("last Cauchy comparison",beta*(1+F('.148')**2/F('.21')),4*F('.618')/3,True)
print("PASS endpoint arithmetic and 1/100 reserve on every branch")
