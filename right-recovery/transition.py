"""Outward comparisons for passages across either fold at fixed old gamma."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import re
if not __debug__:
    raise SystemExit('enable assertions')
base = Path(__file__).resolve().parent


def two(data, label):
    pattern = '^' + re.escape(label) + r' \[(-?\d+\.\d+), (-?\d+\.\d+)\]$'
    a,b = re.findall(pattern, data, re.M)
    assert a == b
    lo,hi=map(F,a)
    assert lo<=hi
    return lo,hi


def earlier(name):
    data = (base.parent/name).read_bytes()
    assert sha256(data).hexdigest()+'  '+name in (base/'timing.sha256').read_text().splitlines()
    return data.decode()


def row(name, sensitivity, delay, lo, hi):
    c,d = two(delay,'full delay')
    a,b = two(sensitivity, 'd gamma / d p')
    if name=='upper':
        a,b=-b,-a
    assert 0<a<b and 0<c<d and 0<F(lo)<F(hi)
    assert F(lo)**2*b < c**2 and F(hi)**2*a>d**2
    print('PASS',name,'coefficient for p in (' + lo + ', ' + hi + ')')


row('lower',earlier('fold-threshold/sensitivity.txt'),earlier('fold-threshold/delay.txt'),
    '996.9522066820','996.9522066827')
row('upper',(base/'sensitivity.txt').read_text(),(base/'delay.txt').read_text(),
    '1851.3788630714','1851.3788630738')
for name,data,left,right in [
    ('lower',earlier('fold-threshold/profile.txt'),'784.11560127','784.11560128'),
    ('upper',(base/'cubic_time.txt').read_text(),'211.23895162627','211.23895162628')
]:
    lo,hi=two(data,'log coefficient')
    assert 0<F(left)<lo<hi<F(right)
    print('PASS',name,'logarithmic term in ('+left+', '+right+')')
raw = (base/'cubic_time.txt').read_text()
(a,b),=re.findall(r'^refined coordinate 3 \[(\d+\.\d+), (\d+\.\d+)\]$',raw,re.M)
lo,hi=F(a)/6400,F(b)/6400
assert F('.002130445601290245481065')<lo<hi<F('.002130445601290245481067')
assert 0<hi-lo<=F('1e-34')/6400
print('PASS refined upper fold inside the original threshold enclosure')
