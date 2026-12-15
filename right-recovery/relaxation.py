"""Two outward calculations of the critical distance coefficient at both folds."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import re
import sys

if not __debug__:
    raise SystemExit('run with assertions enabled')
base = Path(__file__).resolve().parent


def inherited(name, pin):
    b = (base.parent/name).read_bytes()
    row = sha256(b).hexdigest() + '  ' + name
    assert row in (base/pin).read_text().splitlines()
    return b.decode()


def intervals(text, label):
    pattern = '^' + re.escape(label) + r' \[(\d+\.\d+), (\d+\.\d+)\]$'
    hits = re.findall(pattern, text, re.M)
    assert len(hits) == 2
    pairs = [(F(x), F(y)) for x, y in hits]
    assert all(0 < x <= y for x, y in pairs)
    assert max(x for x, y in pairs) <= min(y for x, y in pairs)
    return pairs


def atan(q):
    s = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(18))
    return s, s + F(1, 37*q**37)


a, b = atan(5)
c, d = atan(239)
pi = (16*a-4*d, 16*b-4*c)
assert 3 < pi[0] < pi[1] < 4 and pi[1]-pi[0] < F('1e-25')


def decimal(n, places):
    integer, fraction = divmod(n, 10**places)
    return str(integer)+'.'+str(fraction).zfill(places)


def rounded(pair, places=10):
    x, y = pair
    assert 0 < x <= y
    return ('['+decimal(int(x*10**places), places)+', '+
            decimal(int(y*10**places)+1, places)+']')


def coefficients(label, seed, delay, profile, low, high):
    length = F(seed.splitlines()[2])
    tol = F('1e-22')
    times = intervals(delay, 'full delay')
    quad = intervals(delay, 'quadratic coefficient')
    maximum = intervals(profile, 'max transverse length')
    shape = intervals(profile, 'sqrt coefficient')
    lines = []
    common = []
    for j in range(2):
        t0, t1 = times[j]
        a0, a1 = quad[j]
        m0, m1 = maximum[j]
        s0, s1 = shape[j]
        direct = 128*(length-tol)*m0/a1, 128*(length+tol)*m1/a0
        product = t0*s0/pi[1], t1*s1/pi[0]
        common.extend((direct, product))
        assert F(low) < product[0] <= product[1] < F(high)
        lines.append(label+' '+str(j+1)+' direct '+rounded(direct)+' product '+rounded(product))
    assert max(x for x,y in common) <= min(y for x,y in common)
    lines.append('PASS '+label+' critical coefficient in ('+low+', '+high+')')
    return lines


rows = coefficients('lower', inherited('periodic-fold/seeds/fold.txt', 'window.sha256'),
                    inherited('fold-threshold/delay.txt', 'timing.sha256'),
                    (base/'profile_lower.txt').read_text(), '7096.99454991', '7096.99454994')
rows += coefficients('upper', (base/'right.txt').read_text(), (base/'delay.txt').read_text(),
                     (base/'profile.txt').read_text(), '16995.79056706', '16995.79056707')
data = ('\n'.join(rows)+'\n').encode()
if sys.argv[1:] == ['--check']:
    assert data == (base/'relaxation.txt').read_bytes()
elif sys.argv[1:]:
    raise SystemExit('only optional argument is --check')
sys.stdout.buffer.write(data)
