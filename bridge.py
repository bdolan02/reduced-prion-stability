"""Certify the two intervening intervals in BRIDGE.md.

Run python3 -I -B bridge.py with history.py in this directory.
"""
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location("history", Path(__file__).with_name("history.py"))
H = importlib.util.module_from_spec(spec)
spec.loader.exec_module(H)
F, R, Interval, ratio, exp = H.F, H.R, H.Interval, H.ratio, H.exp
a, half, one = H.a, H.half, H.one


def correction(t, Q):
    # Lower endpoint of the nonnegative exponent B in BRIDGE.md.
    x = ratio(55, 1000)*(t-ratio(3))
    y = ratio(16, 100)*(Q-ratio(415, 100))
    return Interval(max(0, min(x.lo, y.lo)))


def verify(Q, t, chi, slope, negative, bounds):
    kernel, feedback, rate, sigma, cap = bounds
    E = exp(-Q)
    lam = one / (one + kernel*E)
    U = exp(-t)
    d = one / (one + lam*U/ratio(9))
    A = a*(U-one)
    j = exp(a*(Q-t))-one
    j0 = exp(a*Q)-one
    delta = j-A
    weight = feedback*exp(Q)
    loss = d*(weight*A.sq()+j.sq())

    if negative:
        if delta.hi <= 0:
            return True
        int_j = ratio(10)*exp(a*Q)*(exp(-a*t)-one)+t
        int_A = a*(U-one+t)
        upper = chi*j0 + lam*(int_j/(one+lam/ratio(9)).sq()-rate*ratio(10)*d.sq()*int_A)
        return loss.lo > (Interval(0, delta.hi)*upper).hi

    # Use the derivative TA-j to enclose J about the midpoint.
    mid = Interval((t.lo+t.hi)//2)
    J = rate*(one-exp(-mid)-mid)-ratio(10)*exp(a*Q)*(one-exp(-a*mid))+mid
    J = J + (t-mid)*(rate*(U-one)-j)
    if slope.hi or delta.lo < 0:
        F = cap*exp(-t/ratio(9)-correction(t, Q))
        P = sigma*(one-(ratio(9, 10)+a*U)*F)/(half+half*E*(ratio(9, 10)*kernel)*F)
        if P.lo > R:
            loss = loss + a*weight*d*(one+U/ratio(9))*(P-one).sq()/P
        if slope.hi:
            # The potential contributes slope * (P-1-A) / N to the loss.
            inv_N = sigma*(one+exp(Q)/kernel)
            loss = loss + slope*inv_N*(P-one-A)
    if delta.hi >= 0 and (chi.hi or slope.hi):
        upper = chi*j0 + lam*J/(one+lam/ratio(9)).sq()
        if loss.lo <= (Interval(0, delta.hi)*upper).hi:
            return False
    if delta.lo >= 0:
        return True
    err = lam*Interval(0, min(E.hi, (half*t.sq()).hi))/ratio(45)
    gain = ratio(0)
    if t.lo >= R and Q.lo >= R:
        gain = a*lam*(exp(a*(Q-one))-one)
    lower = chi*j0 + lam*(J-err+gain)
    return loss.lo > (Interval(delta.lo, 0)*lower).hi


def cover(Q, t, chi, slope, negative, bounds, depth=0):
    if verify(Q, t, chi, slope, negative, bounds):
        return 1
    if depth >= 44:
        raise ArithmeticError((Q.lo,Q.hi,t.lo,t.hi,chi.lo))
    if Q.hi-Q.lo > t.hi-t.lo:
        mid = (Q.lo+Q.hi)//2
        return (cover(Interval(Q.lo,mid),t,chi,slope,negative,bounds,depth+1)
                + cover(Interval(mid,Q.hi),t,chi,slope,negative,bounds,depth+1))
    mid = (t.lo+t.hi)//2
    return (cover(Q,Interval(t.lo,mid),chi,slope,negative,bounds,depth+1)
            + cover(Q,Interval(mid,t.hi),chi,slope,negative,bounds,depth+1))


def check_correction():
    H.constants()
    # C <= 1, X > .095, exp(-Q) * sigma / D < 1.6
    assert F(6, 10)/(F(1, 10)+F(9, 100)/F(13, 10)) < 4
    assert exp(ratio(-3)).hi < R//20
    assert (ratio(101)*exp(ratio(-415, 100))).hi < ratio(16, 10).lo
    assert F(95, 905) > F(104, 1000)
    assert F(55, 1000)*(F(905, 1000)-F(33, 100)) < F(104, 1000)*F(33, 100)
    grid = [3, 6, 8, 10, 13, 17, 22, None]
    for l, u in zip(grid, grid[1:]):
        e = exp(ratio(-l, 9))
        P0 = ratio(202, 100)*(one-ratio(905, 1000)*e)/(one+ratio(16, 10)*e)
        assert P0.lo > ratio(33, 100).hi
        term = ratio(0) if u is None else exp(ratio(415-100*u, 1000))
        assert (ratio(104, 1000)*P0).lo > (ratio(16, 100)*(ratio(905, 1000)-term)).hi
    # Revised analytical complements for the smaller lower bound on D.
    assert exp(ratio(12)).lo > 150000*R
    assert exp(ratio(7, 10)).hi < ratio(21, 10).lo
    assert F(72, 1000000)*F(1, 4)*150000 > F(21, 10)
    assert F(9, 10)*F(18, 1000)*F(9, 100)**2*3000000 > (
        F(2, 5)*21 + F(1, 20)*225*F(9, 2))
    assert F(9, 10)*F(202, 100)*F(1, 10)**2/F(6, 5)**2 > F(51, 1000)*F(1, 5)

    assert exp(ratio(1, 100)).hi < ratio(11, 10).lo
    assert exp(ratio(1, 4)).hi < 2*R
    assert exp(ratio(-62, 90)).hi < ratio(51, 100).lo
    assert exp(ratio(-62, 10)).hi < ratio(1, 100).lo
    assert F(202, 100)*(1-F(901, 1000)*F(51, 100)) > 1+F(101, 3000000)


def band(l, u):
    bnd = H.bounds(l, u)
    total = 0
    if u <= F(15, 1000):
        cuts = [(0, 0), (260, 230), (310, 440), (350, 610), (380, 800),
                (405, 880), (477, 800), (525, 740), (570, 610), (850, 0)]
    elif u <= F(24, 1000):
        cuts = [(0, 0), (250, 300), (300, 550), (350, 800), (390, 880),
                (450, 830), (490, 750), (550, 650), (850, 0)]
    elif u <= F(4, 100):
        cuts = [(0, 0), (250, 480), (300, 720), (350, 855), (435, 820),
                (480, 730), (550, 620), (850, 0)]
    else:
        cuts = [(0, 0), (250, 480), (300, 720), (350, 825), (435, 790),
                (480, 730), (550, 620), (850, 0)]
    for (left, level), (right, _) in zip(cuts, cuts[1:]+[(1500, 0)]):
        Q = Interval(left*R//100, right*R//100)
        chi = ratio(level, 1000)
        total += cover(Q, Interval(-35*R//10, -R//100), chi, ratio(0), True, bnd)
        start = 0 if level else 2
        for t0, t1, value in [(start, 62, 0), (62, 66, 55), (66, 69, 77), (69, 73, 100),
                              (73, 200, 150), (200, 800, 0)]:
            t = Interval(t0*R//10, t1*R//10)
            total += cover(Q, t, chi, ratio(value, 1000), False, bnd)
    return total


def upper_interval():
    # On 1 <= D <= 5/2 the uncorrected energy with chi = 0 suffices.
    assert exp(ratio(42, 10)).lo > 61*R
    assert exp(ratio(84, 100)).hi < ratio(5, 2).lo
    assert exp(ratio(96, 10)).lo > 14000*R
    assert F(225, 100000)*F(1, 10)*14000 > F(5, 2)
    assert F(9, 10)*4*F(1, 10)**2/F(6, 5)**2 > F(81, 1000)*F(1, 5)
    assert exp(ratio(-13, 10)).hi < ratio(3, 10).lo
    assert exp(ratio(12, 10)).hi < ratio(17, 5).lo
    assert F(9, 10)*F(18, 10)*F(9, 100)**2*150000 > (
        F(7, 10)*25 + F(1, 20)*144*F(17, 5))
    assert F(3, 10)*128 - 10*F(17, 5) > 4
    grid = [F(i, 10) for i in (10, 11, 13, 16, 20, 25)]
    assert grid[0] == 1 and grid[-1] == F(5, 2)
    total = 0
    for l, u in zip(grid, grid[1:]):
        assert l < u
        bnd = H.bounds(l, u)
        Q = Interval(0, 12*R)
        n = H.cover(Q, Interval(-42*R//10, -R//10), ratio(0), True, bnd)
        n += H.cover(Q, Interval(R//5, 128*R), ratio(0), False, bnd)
        print(l, u, n, flush=True)
        total += n
    return total


def main():
    check_correction()
    total = 0
    grid = [F(i, 10000) for i in (
        100, 104, 108, 112, 116, 120, 125, 130, 135, 140, 145, 147, 148,
        150, 155, 161, 167, 173, 179, 185, 192, 199, 206, 213, 220, 228, 236,
        240, 248, 256, 265, 274, 283, 292, 302, 312, 322, 333, 344, 355, 367, 379, 391,
        400, 413, 426, 440, 454, 469, 485, 500, 520, 540, 560, 580, 600, 630, 660,
        690, 720, 750, 780, 810, 840, 870, 900, 940, 970, 1000)]
    assert grid[0] == F(1, 100) and grid[-1] == F(1, 10)
    assert F(15, 1000) in grid and F(24, 1000) in grid and F(4, 100) in grid
    for l, u in zip(grid, grid[1:]):
        assert l < u
        n = band(l, u)
        total += n
        print(l, u, n, flush=True)
    print("Lower interval rectangles", total)
    upper = upper_interval()
    print("Upper interval rectangles", upper)
    print("Total rectangles", total+upper)


if __name__ == '__main__':
    main()
