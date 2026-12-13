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
g = b/4
beta0,k = F(2,3),F(1,6)
zero,one,half = F(0),F(1),F(1,2)
assert k==(1-beta0)/2 and g==F(1,56)
assert exp_box(2)[1]<28<exp_box('3.34')[0]
assert exp_box('.33')[1]<F('1.4')
assert exp_box('1.4')[0]>4
assert exp_box('1.6')[1]<5
assert exp_box('.70')[0]>2
assert exp_box('.85')[0]>F(7,3)
assert F('2.71')<exp_box(1)[0]<exp_box(1)[1]<3
assert exp_box('.24')[1]<F('1.272')
assert exp_box('.06')[1]<F('1.062')
print("PASS exponential and logarithm bounds by rational Taylor enclosures")

# Section 2. Clipping, upper barrier and low excursions.
assert 2/b==28
umax,umin = F('.24'),F('.70')
check("upper log", b*F('3.34'),umax)
check("upper log squared", b*F('3.34')**2,F('.81'))
clip = F('.075')
sigma = clip+1
check("positive u in (2)",sigma*g,clip,True)
check("negative u through one in (2)",sigma*g/2,clip/4,True)
check("at p=1/t in (2)",(18*clip+1)*g/2,clip/3,True)
check("negative tail after 18 in (2)",sigma,clip*(18-18**2*g/2),True)
check("concavity threshold",42*g,one)
check("maximum curvature bound",F(21,41)*F('1.39')**2,one,True)
assert F('.81')/2==F('.405')
check("absorb beta p term",F('.405')/4,F('.33'),True)
z = F('1.4')
check("square root at barrier",F('.53')**2,(z-1)/z,True)
barrier = (1-clip)*(z-1)*(1+F(2,3)*F('1.39')*F('.53'))+clip*F('.33')
check("upper barrier",(2+umax)/4,barrier,True)
r = F(7,4)/z
assert r==F(5,4) and r/(r-1)==5
check("excursion",b*F('1.4')+1-(r-1)*F('1.6'),umin)
span = umin+umax
check("exponent in (4)",span/4,F('.24'),True)
Mlow,Mhigh = F('.88'),F('1.14')
check("lower tangent for M",Mlow,1-F('.24')/2)
check("upper chord for M",(1+F('1.272'))/2,Mhigh)
q = F('.285')
check("absolute q slope",Mhigh/4,q)
assert F('.24')<F('.272') and F('1.272')-1==F('.272')

# Section 3. Use lower bounds for w, f1, m and upper bounds for b, k.
w = 2-z
R = z/w
assert w==F('.6') and R==F(7,3)
check("curvature at positive v",2*(z-1),one,True)
f1 = F('.908')
check("f1 lower",f1,m-b*k/w)
check("absolute log w below one",half,w)
width = F('.75')
check("centered log width",umin+b*F('.70'),width)
check("logarithm cost b|N|/|G|", k*(b+width)/w,F('.23'))
gain,reserve = F('.69'),F('.15')
check("scalar factor in (7)",gain,m-F('.23'))
check("coefficient of r squared",half,one-half)

# Section 4. Sign of kernel terms and triangle estimate.
check("k C_v",z*beta0*(1-beta0)/2,F('.156'))
check("log derivative loss",F('.156')/(w*w*f1),F('.48'))
check("reverse q loss",F('.48')*span,1-F('.24'),True)
check("relative entropy on h>w", b*(R-1),width)
check("absorb logarithmic correction",1+width,2*f1)
check("reverse p term",(z-w+k*(1+width))/(w*f1),F('2.1'))
check("larger theta term",F('.85')*(z+2*(z-1))/beta0,F('2.81'))
check("both reverse p costs",F('2.1')+F('2.81'),1/b,True)
check("negative-v correction relative to k", F(1,8)/half,gain,True)
check("reverse triangle",2*(z-1)/Mlow,F('.91'))
check("reverse strict margin",F('.09'),1-F('.91'))
check("reverse square reserve",reserve,gain,True)

# Section 5. Product cost, scalar estimates and strictness on the graph.
check("Taylor quadratic coefficient",(F(5,4)-half)**2,F(4,6),True)
check("forward p term including lower segment",(1+width)*k/(w*f1),1/b,True)
assert umax/4==F('.06')
check("short M chord",(1+F('1.062'))/2,F('1.04'))
qshort = F('.26')
check("short q slope",F('1.04')/4,qshort)
check("v>=0 product delta",F('.062')*R,F('.145'))
check("v>=0 product square",F('.062')*k/(2*w),F('.009'))
check("v>=0 C term",qshort*F('.8'),F('.208'))
check("v>=0 d term",2*z*qshort**2*F('.8'),F('.152'))
check("v>=0 correction",F('1.04')/8,F('.13'))
check("v>=0 delta remains",F('.145'),gain,True)
check("v>=0 after square reserve",reserve,gain-F('.009')-F('.208')-F('.152')-F('.13'),True)
check("v<0 rho zeta T0 squared",2*F('.8'),F('1.6'))
check("v<0 rho zeta T0",2/F('2.71'),F('.74'),True)
check("v<0 product square",F('.272')*k/2,F('.023'))
check("v<0 absorb T0",4*q,F('1.14'))
check("v<0 T0 coefficient",F('1.14'),F(2),True)
check("v<0 T0 squared cost",q*F('1.6')/4,F('.114'))
check("v<0 strict margin",F('.011'),F(1,8)-F('.114'))
check("v<0 alpha plus two",1-beta0+2,F(7,3))
check("v<0 X terms",q**2*F(7,3)*(F('.74')+F('.8')),F('.293'))
check("v<0 delta remains",F('.272'),gain,True)
check("v<0 after square reserve",reserve,gain-F('.023')-F('.293'),True)
print("PASS endpoint arithmetic, 3/20 square reserve and strict graph margins")
