"""Exact arithmetic comparisons in INCIDENCE.md, in addition to large.py and polynomial.py."""
from fractions import Fraction as Q
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('enable assertions')

alpha, beta = Q(257,513), Q(256,513)
b, L = Q(1,8404992), 514
xi, rho, theta, lam = 2*alpha, Q('.9'), Q('.1'), alpha/(30*b)
assert xi == 1+Q(1,513) and rho+theta == 1
assert (xi-alpha)/beta == Q(257,256) == alpha/beta
assert xi/(alpha+6*beta) < Q(1,3)
assert Q(2,16) <= 1
assert beta-Q('.46') > Q('.039')
assert L/xi-Q(1,6)-500 > 12
assert theta*L-Q(1,6)-4 > 47
assert rho*(xi-1) < theta
assert Q('.3')*20*400 < Q('.02')*lam
rows = ['PASS entrance, reserves and lag estimate, lambda0 '+str(lam)]

# For positive lag bound the sum of 20 powers. R+2/R <= 3 by (R-1)(R-2) <= 0.
assert Q(20,14) == Q(10,7) < 2 and Q(2,14) == Q(1,7)
powers = [2-j for j in range(1,21)]
for i in (1,-1,-2):
    powers.remove(i)
assert max(powers) == 0 and (len(powers)+3)**2 == 400
assert Q(401,10000) > Q(1,32)
assert 1/Q(4,32) == 8
assert 8*400*Q(6,5)*(1+xi/30)**2/lam < Q('.030') == Q('.039')-Q('.009')
assert 8*400*6/lam < Q('.14') < 12-11
rows.append('PASS positive lag, epsilon squared at most 400 A f squared')
assert Q(401,10000)-Q(1,32) == Q(177,20000)
rows.append('PASS fraction of lambda0 A f squared left at least '+str(Q(401,10000)-Q(1,32)))

# For negative lag check the small-w comparison before using the bound with 1/w.
xmax, dmax, hmax = Q('2.01'), Q('1.01'), Q('.34')
assert 1/beta < xmax and xmax-1 == dmax and rho*xmax < 2
assert Q('.3')+dmax/30 < hmax
assert xmax*(theta+hmax/4)+400*Q(1,4) < 101
assert (4*theta*L-Q(1,6)-4)*Q(3,4)**2 > 113 > 101
assert 1+xi*xmax/30 < Q('1.07')
assert xmax*Q('.3') < Q('.61')
assert alpha+400*beta < 201
assert Q('.98')*lam*Q(1,4)*Q('.02')/201 > Q('3.4')
assert Q('1.07')*dmax+Q(3,4)+Q('.61') < Q('2.45') < Q('3.4')
assert alpha/(1-beta/2) < 1
assert theta+xi*Q('.3')+rho < Q('1.35') < Q('.98')*lam*Q(1,4)*Q('.02')*2
rows.append('PASS negative lag, small w and large absolute lag')

assert (1-Q('.02'))**(-20) < 1+25*Q('.02') == Q('1.5')
cut = Q(3,2)
assert 0 < 1-beta*cut and alpha*cut/(1-beta*cut) < 3
assert alpha/(2-beta) < 3
cost = 25*beta/(4*Q('.98')*lam*Q(1,4))
assert 3*cost < Q('.0003') and 1+128*cut == 193
assert Q('.0003')*2*Q('1.07')**2 < Q('.001') < Q('.039')
assert Q('.0003')*2*193**2 < 23 < 47
assert 400*cost < Q('.037') and Q('1.07')+Q('.61')/(cut-1) < Q('2.3')
assert Q('.037')*2*Q('2.3')**2 < Q('.4') < Q('1.5') < beta/(1-beta*cut)-Q('.46')
assert Q('.037')*2 == Q('.074') < 47
rows.append('PASS negative lag, both ranges at the cut x = '+str(cut))

data = ('\n'.join(rows)+'\n').encode()
if sys.argv[1:] == ['--check']:
    assert data == Path(__file__).with_name('incidence.txt').read_bytes()
elif sys.argv[1:]:
    raise SystemExit('only optional argument is --check')
sys.stdout.buffer.write(data)
