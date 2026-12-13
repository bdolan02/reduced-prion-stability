"""Independent rational audit of ENERGY.md. No code or data imported from energy.py.
Python 3.9+. Polynomials are interpolated from the displayed expressions, then
tested for positive roots by exact Sturm sequences with signed primitive parts.
"""
from fractions import Fraction as Q
from math import factorial, gcd, lcm

if not __debug__:
    raise RuntimeError("Assertions disabled")


def primitive(p):
    """Normalize by a positive scalar, trim zeros at high degree."""
    p = [Q(x) for x in p]
    while p and p[-1] == 0:
        p.pop()
    if not p:
        return []
    den = lcm(*(x.denominator for x in p))
    ints = [int(x * den) for x in p]
    common = gcd(*ints)
    assert common > 0
    return [x // common for x in ints]


def interpolate(func, degree):
    """Lagrange interpolation at consecutive signed integers centered on zero."""
    assert degree % 2 == 0
    nodes = list(range(-(degree//2), degree//2+1))
    poly = [Q(0)]*(degree+1)
    for point in nodes:
        basis = [Q(func(Q(point)))]
        for other in nodes:
            if point == other:
                continue
            # Multiply by (x-other)/(point-other).
            new = [Q(0)]*(len(basis)+1)
            for i, coeff in enumerate(basis):
                new[i+1] += coeff/(point-other)
                new[i] -= coeff*other/(point-other)
            basis = new
        poly = [a+b for a,b in zip(poly,basis)]
    assert poly[-1] > 0
    for q in list(map(Q,nodes)) + [Q(5,3), Q(19,23), Q(67)]:
        assert sum(b*q**i for i,b in enumerate(poly)) == func(q)
    return primitive(poly)


def neg_remainder(f, g):
    p = [Q(x) for x in f]
    while len(p) >= len(g):
        k, a = len(p) - len(g), p[-1]/g[-1]
        for j, b in enumerate(g):
            p[j+k] -= a*b
        assert p.pop() == 0
    return primitive([-x for x in p])


def changes(coeffs):
    signs = [x > 0 for x in coeffs if x]
    return sum(x != y for x, y in zip(signs, signs[1:]))


def prove(name, f, n, origin_order):
    p = interpolate(f, n)
    assert p[:origin_order] == [0]*origin_order
    p = p[origin_order:]
    assert p[0] > 0 and p[-1] > 0
    seq = [p, primitive([i*p[i] for i in range(1, len(p))])]
    while len(seq[-1]) > 1:
        r = neg_remainder(*seq[-2:])
        assert r and len(r) < len(seq[-1])
        seq.append(r)
    start = changes([p[0] for p in seq])
    end = changes([p[-1] for p in seq])
    assert start == end
    print(f'{name} degree {n}, origin order {origin_order}, '
          f'variations {start} -> {end}, positive roots 0')


def exp8(x):
    return sum(x**j / factorial(j) for j in range(9))


a, tau, h = Q(1, 16384), Q(1, 8192), 512
# V = (1+h Q*)/tau, 1=aV+Q*.
Zstar = (tau-a)/(tau+a*h)
Vstar = (1+h*Zstar)/tau
beta = h*Zstar/(1+h*Zstar)
b = Zstar/Vstar
ell = a/b
gamma = 64*b
assert (Vstar, Zstar, beta, b, ell, gamma) == (
    Q(4202496,257), Q(1,514), Q(256,513), Q(1,8404992), 513, Q(1,131328))
assert ell*beta == 256 and 1+1/ell == 2*(1-beta)

# Alternative exponential bounds. For r=x/64, 0<=r<=1/4, truncate at
# degree 8 and bound terms from degree 9 by a geometric series of ratio 1/40.
def exp_bounds(x):
    r = Q(x)/64
    assert 0 <= r <= Q(1,4)
    lo = exp8(r)
    return lo**64, (lo+r**9*Q(40,39)/factorial(9))**64


s0, s1, vmax = Q('.004'), Q('.064'), Q('.068')
mult, flo, rho = Q('1.001'), Q('.998'), Q('.999')
C, d, D = Q('.036'), Q('.536'), Q('1.036')
assert exp_bounds(16)[0] > (1+1/ell)/b
assert exp_bounds(16*gamma)[1] < mult
assert exp_bounds(s0)[0] > Q(257,256)
assert Q(1,2) - s1**2/24 >= Q('.49')
assert Q('.245')*s1**2 > mult*128*gamma and s0+s1 == vmax
exp_v = exp_bounds(vmax)[1]
assert beta*(exp_v - 1) < C and C+beta <= d and D == 1+C
assert 1-17*a >= flo and a*ell*D*C/beta <= Q('.003')
assert 18*a < Q('.0011')
assert -1+a*ell*(C+25*D) < 0
assert -1+a*ell*(C+33*D) < Q('.08') < Q('.0001')*exp_bounds(12)[0]
assert -1+a*(2+ell) < 0
print('Equilibrium, normalized parameters, trajectory and kernel bounds passed')

assert ell*C+Q('.003')+Q('.0012')*exp_v < 19
assert flo*(beta+1-gamma) >= Q('1.48') and 19*b < Q('.74')
assert 2+Q(1,256) < Q('2.01')
assert d*Q('2.01')*19**2/(4*flo) < Q('.19')*ell
assert 2*(1+vmax) == Q('2.136')
assert d*Q('2.136')*19**2/Q('1.48') < Q('.55')*ell
e_lo, e_hi = exp_bounds(1)
assert 2 < e_lo < e_hi < 3 and (rho-Q(1,2))*e_lo > 1
assert 2*(17+2) < 40 and 2*3 < 40*256
assert Q('.0012')*64*40*mult < Q('.006')*ell
assert Q(1,2)/(1-vmax/3) < Q('.52')
assert d*mult*32*19 < Q('.98')*ell
print('Reversed integral and forward exponential charge passed')

for j in range(8):
    low, high = vmax*j/8, vmax*(j+1)/8
    dupper = beta*(1+high+Q('.52')*high**2)
    dlower = beta*(1+low)
    assert dlower < dupper <= d and beta*exp_bounds(high)[1] < dupper
    Dm, Dp = 1+dlower-beta, 1+dupper-beta
    H = ell*(dupper-beta)+Q('.003')
    assert 0 < H < 19

    def slice_gap(w):
        Y = (1+low)*exp8(w)-1
        G = Y+256*low
        KT = ell*Dm*((w+low)*Y+256*low*low)
        cost = dupper*(64*w)**2 * (
            (dupper+Dp)*mult**2*w/2 - flo*Dm + mult*H/64)
        return Q('.98')*(KT+G*G)-cost

    prove(f'v slice {j+1}', slice_gap, 16, 0 if j else 2)

A, B, k = Q('.376'), Q('.498'), Q('.0005')
assert beta*(1+beta)*mult**2/2 < A
assert flo*beta > B and a+2*gamma < 1-rho
assert B*(1-rho) < k
assert 3*A+k+(3*A+2*k)/10 < Q('1.25')
assert A+k+Q(5,2)*(3*A+2*k) < Q('3.3')
prove('negative v cubic', lambda u: Q('.104')*(exp8(u)-1)-A*u*u+B*u, 8, 1)
prove('negative v mixed', lambda u: Q('1.3')*(exp8(u)-1)
      - u*(Q('1.25')*u-2*B)**2, 8, 1)
assert Q('.104')+Q('.015') == Q('.119')
assert Q('1.3')/(4*Q('.015'))+Q('3.3') < Q('.119')*256
assert Q('.119')*4096 < Q('.951')*ell
assert 1-max(Q('.55'), Q('.006')+max(Q('.98'), Q('.951'))) == Q('.014')
print('Negative tail and total dissipation constants passed')
