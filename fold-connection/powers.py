"""Rational brackets for the integer exponents in W^(p/gamma)."""
from fractions import Fraction as F
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit('enable assertions')
here = Path(__file__).resolve().parent
data = runpy.run_path(str(here/'joins.py'))['rows'](True)


def residual(index, tick):
    # gamma=tick/10^12. A returned sign is a sign for the true fold.
    r = F(6400*tick, 10**12)
    for a,b,p in data:
        if a <= r <= b:
            u = (2*r-a-b)/(b-a)
            diff = sum(c*u**i for i,c in enumerate(p[3])) - index*r/10
            err = F(4,10**10) if a>=10 else F(8,10**11)
            return diff,err
    raise ValueError('index out of range')


def bracket(index, left, right, direction):
    # Find a bracket using the predictor. Certify it using strict signs
    # including its entire error. Monotonicity and uniqueness are proved in text.
    while left+1 < right:
        m = (left+right)//2
        d,_ = residual(index,m)
        if direction*d > 0:
            right = m
        else:
            left = m
    left -= 1
    right += 1
    x,e = residual(index,left)
    y,f = residual(index,right)
    assert direction*x < -e and direction*y > f
    assert F('5.3') < F(left*6400,10**12) < F(right*6400,10**12) < F('13.7')
    return left,right


print('Exponent, lower gamma bracket, upper gamma bracket. Units of 10^-12.')
for k in (1,2,3,4):
    a,b = bracket(k,830000000,1400000000,1)
    c,d = bracket(k,1450000000,2130000000,-1)
    assert F(b*6400,10**12) < F('9.10') and F(c*6400,10**12) > F('9.11')
    print(k, a, b, c, d)
print('PASS strict opposite signs on both sides for all four exponents')
