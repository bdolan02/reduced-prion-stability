"""Multiply the six homogeneous polynomials for the alternative proof in POLYNOMIAL.md."""
from fractions import Fraction as Q
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('enable assertions')
beta, xi = Q(256,513), Q(514,513)
price = Q(1920,257)
assert price == Q(2**20*30,257*16384)
goal = Q(401,10000)
k = Q(93,100)-goal
a = Q(1,4)
assert 2*a*(1+a*a/(3*(1-a*a))) == Q(23,45)
assert Q(6,5)*Q(5,6)-Q(22,45) == Q(23,45)
u = Q(77,100)
assert (6*u**7/u+u**6)/7 == u**6
cuts = [(Q(0),10000), (Q(2,25),9963), (Q(1,2),9752), (Q(33,40),9554),
        (Q(1),9430), (Q(3,2),8963), (1/beta,8027)]
assert 1-Q(8,9)*beta > Q(1,4)
assert price*xi*(Q(63,8)+Q(6,5)/beta-Q(22,45))/(16*30*beta) < k
assert cuts[0][0] == 0 and cuts[-1][0] == 1/beta


def multiply(out, scale, *factors):
    """Accumulate scale times five terms of the form p+q*t. No interpolation."""
    assert len(factors) == 5
    poly = [Q(scale)]
    for p,q in factors:
        poly = [p*v+q*w for v,w in zip(poly+[Q(0)],[Q(0)]+poly)]
    for i,val in enumerate(poly):
        out[i] += val


lines = []
for (left,w0), (right,w1) in zip(cuts,cuts[1:]):
    assert 0 <= left < right <= 1/beta
    assert right <= Q(1,2) or left >= Q(1,2)
    assert right <= 1 or left >= 1
    for x,w in [(left,w0),(right,w1)]:
        assert 5000 < w <= 10000 and Q(w,10000)**10 <= 1-Q(8,9)*beta*x

    def linear(const, slope):
        return const+slope*left, const+slope*right

    one = linear(1,0)
    X = linear(0,1)
    r = linear(1,-beta)
    j = linear(1,-Q(8,9)*beta)
    z = (Q(w0,5000)-1, Q(w1,5000)-1)
    J = linear(Q(63,8)-Q(22,45), Q(6,5))
    row = [Q(0)]*6
    if right <= Q(1,2):
        P = linear(u**6/7, 12/(7*u))
        multiply(row,k,linear(8,-2),one,z,z,r)
        multiply(row,-Q(307,50)*Q(8,7),linear(1,-2),r,z,z,r)
        multiply(row,-price*7*xi/30,j,j,X,linear(8,-Q(1,4)),r)
        multiply(row,-price*7*beta/20,j,j,P,linear(1,-1),one)
    elif right <= 1:
        multiply(row,k,z,z,r,one,one)
        multiply(row,-price*xi/30,j,j,X,J,r)
        multiply(row,-price*beta/10,j,j,X,linear(1,-1),one)
    else:
        multiply(row,k,z,z,one,one,one)
        multiply(row,-price*xi/30,j,j,X,J,one)
    assert min(row) > 0
    lines.append(' '.join(map(str,[left,right]+[int(v*10**6) for v in row])))
lines.append('PASS 36 positive coefficients, scalar margin above '+str(goal))
data = ('\n'.join(lines)+'\n').encode()
if sys.argv[1:] == ['--check']:
    assert data == Path(__file__).with_name('polynomial.txt').read_bytes()
elif sys.argv[1:]:
    raise SystemExit('only optional argument is --check')
sys.stdout.buffer.write(data)
