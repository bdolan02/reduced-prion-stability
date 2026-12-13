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


def main():
    # D converts an exact decimal string to a rational.
    D = F
    b,c,k,rho = D(".15"),D(".25"),D(".5"),D(".5")
    m = 1-b
    assert F(8,3)<exp_box(1)[0]<exp_box(1)[1]<3
    assert exp_box(F(7,3))[0]>10
    assert exp_box(D("1.4"))[0]>4
    assert exp_box(D(".63"))[1]<F(213,113)
    assert exp_box(D(".48"))[0]>D("1.6")
    print("PASS degree 14 Taylor bounds with geometric tails for logs and e")

    z = 2-(1-c)/2
    assert z==F(13,8)
    up = b*F(7,3)
    assert D("1.5")/b==10 and up==D(".35")
    lowD = D(".82")
    check("low excursion d squared", max(c*c,c*z)/4, (lowD-k)**2)
    rate = D("2.13")
    check("comparison rate", rate, F(7,4)/lowD)
    down = D(".5")
    check("negative logarithm", b*D("1.4")+1-(rate-1)*D(".63"), down, True)
    radius = c*(down+up)
    assert radius==D(".2125")
    check("exponential bound",exp_box(radius)[1], D("1.24"),True)
    lo,hi = D(".88"),D("1.12")
    check("lower M",lo,1-radius/2)
    assert (1+D("1.24"))/2==hi
    q = c*hi
    bq = D(".24")
    assert q==D(".28") and q*(up+down)<=bq

    # Implicit graph and local derivative.
    Cmax = D(".14")
    check("upper C, squared comparison",z,(1+2*Cmax)**2,True)
    Ymin,Ymax = D(".83"),D("1.6")
    check("lower yhat",Ymin,1-Cmax/m)
    check("upper yhat",1+k/m,Ymax)
    ds = k+Cmax
    R,Rneg = D(".91"),D(".6")
    check("R",ds/(m*Ymin),R)
    check("R at negative v",k/m,Rneg)
    Cv = D(".26")
    cut = D(".52")
    check("C_v",max(rho*cut,rho*ds/(1+k*cut)),Cv)
    assert 1-R**2>0 and k*Ymax==D(".8")
    check("graph lower tail denominator", 2*(1+k/m),D("3.2"))
    # Scalar dissipation (7).
    logcoef = b+down
    error = k*max(hi-1,1-lo)
    assert logcoef==D(".65") and error==D(".06")
    y2 = m-k
    log0 = k*(m-b)-logcoef*k*k-error
    tail0 = k*lo-Cv/2-error
    assert (y2,log0,tail0)==(D(".35"),D(".1275"),D(".25"))
    print("PASS (7) coefficients",y2,log0,tail0)

    # Below the diagonal. The convex function at 1 vanishes.
    tenth = D(".1")
    check("very small h",m*(tenth-1)+k*(1+down),F(0),True)
    check("convex comparison at 1/10",
          m*(tenth-1)+k*(1+up),tenth/2)
    assert 1/(1+Rneg)>k
    check("p C_v / (b rho)", D("1.14"),k*k/(b*(1+k*R)),True)
    check("A below 1",Cmax+k*(1+down),D(".89"))
    assert z/16==F(13,128)<k
    check("A above 1", z-1+Cmax+k,D("1.265"))
    check("additional gain above 1",D(".22"),(k+1-z/2)*(k/(1+R))/(z/2),True)
    check("sum above 1",D("1.265"),D("1.14")+D(".22"),True)

    # Above the diagonal.
    coefficient = (k-2*rho*bq)/b-1
    check("coefficient on d",D(".73"),coefficient,True)
    assert k*(1+Rneg)==D(".8")
    assert D(".8")*b*F(3,4)==D(".09")
    assert D(".4")**2+D(".09")==D(".25")
    check("first term factor",k*(1+R)/Ymin,D("1.16"),True)
    check("net factor",D("1.16")-D(".73")/2,F(1),True)
    assert F(4,6)>F(3,4)**2 and k+F(3,4)==F(5,4)
    cubic = F(4,5)
    log_cost, tail_cost = D(".009"),D(".161")
    assert rho*Cv==D(".13") and cubic**2*D("3.2")==D("2.048")
    check("cubic cost on L",q*q*rho*Cv*cubic,log_cost)
    check("cubic cost on T",q*q*cubic**2*D("3.2"),tail_cost)

    # Mixed term and final retained coefficients.
    slope = D(".78")
    check("secant",ds/Ymin,slope)
    check("log secant",(b+b*D(".48")+down)/Ymin,D(".87"),True)
    check("log yhat",1/(m*Ymin),D("1.42"))
    left = D(".21")
    cross = D(".71")
    assert cross==k*D("1.42")
    check("G delta / b left",left,(1-bq)*m-k*D(".87"))
    mixed = D(".019")
    check("square completion on T",cross**2*slope*b*Cv/(4*left),mixed)
    check("L retained",D(".11"),log0-log_cost)
    check("T retained",D(".07"),tail0-tail_cost-mixed)
    print("PASS (9) lower bounds on Y^2, L and T",y2,D(".11"),D(".07"))


if __name__ == "__main__":
    main()
