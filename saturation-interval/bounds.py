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


one,lo,hi = F(1),F(3,4),F(5,4)
a,clip = F(1,14),F('.075')
assert exp_box('2')[1]<F('31.5')<exp_box('3.46')[0]
assert exp_box('.33')[1]<F('1.4')<exp_box('.34')[0]
assert exp_box('.37')[1]<F('1.45') and exp_box('1.4')[0]>4
assert exp_box('2.07')[1]<8 and exp_box('.27')[1]<F('1.32')
assert exp_box(1)[1]<F(25,9) and exp_box(1)[0]>F(5,2)
assert exp_box('.224')[0]>hi and F('.73')*exp_box('.32')[0]>1
check("positive log",a*F('3.46'),F('.25'))
check("positive log squared",a*F('3.46')**2,F('.86'))
for left,right,cutoff,z,root,log in [
        (lo,one,19,F('1.45'),F('.55'),F('.37')),
        (one,hi,22,F('1.4'),F('.53'),F('.33'))]:
    g=a/(4*left)
    check("positive clip",(clip+right)*g,clip,True)
    check("short negative clip",(clip+right)*g/2,clip/4,True)
    check("middle negative clip",(clip*cutoff/left+1)/112,clip*F('.36'),True)
    check("long negative clip",clip+right,clip*(cutoff-g*cutoff**2/2),True)
    check("absorb beta p",F('.43')/4,left*log,True)
    assert root**2<(z-1)/z
    barrier=(1-clip)*(z-1)*(1+F(2,3)*F('1.39')*root)+clip*log
    check("upper z comparison",(1+1/left+F('.25'))/4,barrier,True)
check("low excursion",a*F('1.4')+1-F('2.07')/7,F('.81'))
assert exp_box("1.74")[1]<F(35,6) and exp_box(".82")[0]>F(9,4)
assert exp_box(".70")[0]>2 and exp_box(2)[0]>F(1)/F(".18")
assert exp_box("1.07")[0]>F("2.9") and exp_box("1.03")[0]>F("2.8")
assert exp_box(".33")[1]<F("1.40") and exp_box(".265")[1]<F("1.305")
assert exp_box(F(1,12))[1]<F("1.09") and exp_box(F(1,16))[1]<F("1.065")
assert exp_box(F("1.03")/14)[1]<F("1.08") and exp_box(".30")[1]<F("1.35")
assert exp_box(1)[0]>F("2.7")
print("PASS rational Taylor enclosures for all exponential and logarithm tests")
check("positive clip using common cap",(clip+hi)/42,clip,True)
check("short clip using common cap",(clip+hi)/84,clip/4,True)
check("barrier curvature",F(21,41)*F("1.39")**2,one,True)
assert F(7,4)/F('1.45')==F(35,29) and (1+lo/hi)/F('1.4')==F(8,7)
check("excursion for lower ratios",a*F('1.4')+1-F(6,29)*F('1.74'),F('.74'))
check("exponent",max(F(".99")/3,F("1.06")/4),F(".33"))
check("slope",(1+F("1.40"))/8,F(".30"))
check("reverse M",F(".83"),1-F(".33")/2)
check("short slope",(1+F("1.09"))/8,F(".262"))
assert F("1.045")==(1+F("1.09"))/2 and F(".265")==F("1.06")/4

# Graph and scalar comparisons.
check("lower ratios graph feedback",F(".45")*2,F(".90"))
assert 18**2-4*17*10<0
check("logarithm width",F(".81")+a*F(".82"),F(".87"))
check("R",max(F("1.45")/F(".55"),hi*F("1.4")*2),F("3.5"))
kw,fl,fw = F(5,16),F(29,32),F(45,56)
assert hi/4==kw and 1-a-a*kw==fl and 1-a-a*F("1.75")==fw
check("linear scalar",F(".63"),1-a-kw*(a+F(".87")))
check("linear upper graph scalar",F(".90"),fl)
check("weighted scalar",F(".14"),1-a/2-F("1.75")*(a+F(".87"))/2)
check("weighted scalar v<=0",F(".66"),1-a/2-hi*(a+F(".87"))/4)
check("weighted upper graph scalar",F(".90"),1-a/2-a*F("1.75")/2)

# Linear curvature and reversed integral.
check("logarithmic derivative loss",hi**2*F("1.45")*F("1.06")/(4*fl),F(".70"),True)
check("negative exponential",F(".70"),1/F("1.40"),True)
t=F(".36")
assert t*t>F(1,8) and 56*t<28
check("p threshold",t*(28+17*t**2),8+28*t**2,True)
check("retained damping",hi-1/hi,t*(1+t),True)
check("E1 bound",(hi**2-1)*(1-t)/(1+t),F('.28'),True)
check("E1 for v<=0",(hi**2-1)*(1-F('.8'))/(1+F('.8')),F(1,16))
check("E1/rho if pR>=1",(hi**2-1)/4,F(9,64))
check("E1/rho if pR<1",(hi-1)/F("1.8")**2,F(9,64))
for loss,ratio,span in [(F('.28'),F(1,2),F('.34')),
                        (F(1,16),F(3,4),F('1.34'))]:
    check("reverse short",loss*ratio*64/112,F('.6')/6,True)
    check("reverse long",loss*ratio*span,F('.6')/6,True)
check("relative entropy",F("1.81"),2*fl)
check("m/f1",1+a*kw/fl,F("1.025"))
check("k/(w f1)",kw/fl,F(".345"))
check("reverse first p term",hi*max(F("1.025")*F("1.9")+F(".345"),
                                     F(".345")*F("1.87")),F("2.9"))
check("reverse theta cost",F("2.45")*F("1.07")*F("1.5"),F("3.94"))
check("lower ratio absorption",F("6.84")*a/lo,F(5,6),True)
for ell in (one,hi):
    check("upper ratio absorption "+str(ell),F("1.5")*(ell-1),
          F(5,6)-F("6.84")*a/ell)
check("linear triangle",hi/F(".83"),F("1.51"))
check("negative diagonal cost",F(".32")/lo**2,F(".57"))

# Weighted damping, four rows from Section 5.
check("weighted pR",a*F("2.8"),F(".20"))
check("weighted chord",F("1.03")*(1+F("1.08"))/2,F("1.08"))
check("positive F circle",F(".75"),fw-a*F("1.20")*F("1.08")/2)
check("A1 H1",a*F("3.5")*F(".625")/(2*fw),F(".24"),True)
for left,right,target in [(F(0),F(".02"),".80"),(F(".02"),F(".04"),".66"),
                          (F(".04"),F(".06"),".57"),(F(".06"),a,".59")]:
    D0 = (28+17*left)/(8+28*left)
    V = (1-right*D0**2)/(1+right*D0)**2
    check("V1 from "+str(left),F(".24"),V)
    check("damping from "+str(left),F(target),1+V-D0*(2+D0)/(26-D0))
check("damping above graph",F(0),
      1+F(".24")-F("3.50")*F("1.08")*F("5.70")/(28*F(".75")),True)
check("weighted p cost",F("2.8")+F("1.4")*F("1.03")*F("1.5")+
      F("1.5")*F("1.08")*F("1.2"),14*F(".75"))
for C in (F(0),F(".4")):
    check("below graph C="+str(C),hi/2*(1+a)*(1+C)-(1-a)*(1-hi*C),F("1.19")*C)
    check("above graph C="+str(C),-F(".375")+F("1.875")*C+
          F(".1")*(1+F("1.75")+F(".6")*F("1.08")),F("1.79")*C)
check("reverse exponent",(F(".81")+F(".34")/14)/4,F(".21"),True)
assert 1-F(".21")/2==F(".895")
check("weighted triangle",F("1.19")**2*F(".4")*F("1.2")/
      (2*F(".895")*F(".57")*fw),F(".84"))
check("weighted upper segment",F("1.79")*F("1.4")*F("1.03")/4,F(".65"),True)
check("reverse strict graph margin",F(".09"),
      F("1.6")-max(F("1.51"),F(".84")+F(".65")))

# Forward estimates. The product and other costs are in different units.
check("Taylor quadratic coefficient",(F(5,4)-F(1,2))**2,F(4,6),True)
check("linear k cost",F("1.87")*a*kw/fl,F(".10"),True)
assert hi-1==F(".375")*F(2,3)
check("linear A2 coefficient",F("1.5"),min(2*lo,2-F(".375")))
check("weighted forward width",F(".25")+a*F(".70"),F(".30"))
check("weighted F circle",F(".55"),fw-F(".15")*F("1.20")*F("1.35"),True)
assert a<F(".55")
for branch,bq,prod,err,pt,et in [
        ("linear positive",F(".09"),F("3.5"),hi*kw,".315",".018"),
        ("weighted positive",F(".065"),F("3.5"),1+F("1.75")+F("1.40"),".228",".135"),
        ("linear negative",F(".40"),hi,hi*kw,".50",".079"),
        ("weighted negative",F(".305"),1+3*hi/2,1+hi/2+F(".5"),".877",".325")]:
    check(branch+" product",bq*prod,F(pt))
    check(branch+" square",bq*err/2,F(et))
q = F(".262")
check("v>=0 kernel",q**2*2*F("1.45")*F(".8"),F(".160"))
check("v>=0 correction",F("1.6")*F("1.045")/(4*(1+lo)),F(".24"))
check("v>=0 square reserve",F(".10"),F(".90")-F(".135")-q-F(".160")-F(".24"),True)
check("v>=0 product reserve",max(F(".315"),F(".228")),F(".90"),True)
check("negative T squared",(1+hi)*F(".8"),F("1.8"))
check("negative T",(1+hi)/F("2.7"),F(".84"),True)
check("negative T contribution",F(".60")*(1+hi),F("1.35"))
check("negative coefficient",F("1.46"),(3-a)/2)
check("weighted intercept",hi/2*(1+a),1-a,True)
check("alpha contribution",F(".30")*F("1.8")*(1+F(".87")/12)/4,F(".145"))
check("forward strict graph margin",F(".015"),F(".16")-F(".145"))
check("remaining X terms",F(".30")**2*F(7,3)*(F(".84")+F(".8")),F(".345"))
check("forward curvature",F(9,64)*(F('.34')*F('.36')+F('.224')),F(1,16),True)
check("forward high y",F('.2')/16,(F('.8')-F('.73'))*F('.8')/2,True)
check("forward low y",F('.30')*F('.224')*F('.2')/16,
      F('.04')*F('.2')*F('.128'),True)
check("v<0 above graph product",max(F(".50")+F(".04"),F(".877")),F(".90"),True)
check("v<0 above graph square reserve",F(".10"),F(".90")-F(".325")-F(".345"),True)
check("v<0 below graph product",F(".04"),F(".63"),True)
check("reverse and lower graph reserve",F(".10"),min(F(".14"),F(".63")),True)
print("PASS endpoint bounds, square reserve and strictness coefficients")
