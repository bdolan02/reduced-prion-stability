"""Rational endpoint checks for PAST.md. Python 3 standard library."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError('assertions required')


def exponential(v, degree=18):
    # Through degree plus the first omitted term times a geometric tail.
    assert 0 < v < degree+2
    low = sum(v**k/factorial(k) for k in range(degree+1))
    high = low+v**(degree+1)/factorial(degree+1)/(1-v/(degree+2))
    return low, high


theta = F(33, 40)
xmax = F(2, 5)
m = F(18, 17)
E = F(19, 20)
assert 1/(F(5, 2)) == xmax
assert m/E == F(360, 323)
assert m/(1-theta) == F(720, 119)
assert 5*(1-theta) == F(7, 8)
_, e_high = exponential(m/E)
assert e_high < F(49, 16)
assert xmax*(e_high-1) < theta
print("B chord coefficient times 10^6 below", 1+int(10**6*xmax*(e_high-1)))
log_arg = 1+19*F(7, 8)
assert log_arg == F(141, 8)
assert exponential(F(2))[1] < log_arg < exponential(F(23, 8))[0]
assert (m/(1-theta)*F(23, 8))**2 < 16*19
print("2 < log(141/8) < 23/8")
print("(720/119 * 23/8)^2 < 16 * 19")
assert 160+4 < 200
print("verified: 1/(200n) fits the log-squared condition at all integers n >= 19")

# Section 4, with L > 4, gamma L^2 <= d/1000 and 0 < d <= 1.
assert exponential(F(4))[1] < (1+F(5, 2))*18 == 63
time_factor = F(61, 10)
q_upper = F(101, 100)
u_upper = F(2, 1000)
assert m/(1-theta) < time_factor
assert 1+F(2, 4000) < q_upper
assert q_upper*time_factor/4000 < u_upper
loss = 2*time_factor/1000 + (time_factor*q_upper)**2/(2000*(1-u_upper))
assert loss < F(32, 1000) < F(1, 20)
print("Section 4 finite exclusion loss less than 0.032")
