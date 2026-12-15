"""Exact graph-transform inequalities and checks of outward-rounded output."""
from fractions import Fraction as F
from pathlib import Path
import re

if not __debug__:
    raise SystemExit('enable assertions')

R, T, dr = F('.06'), F('.002'), F('.001125')
assert F('.336')*R**2+F('.065')*T+F('.235')*dr < T
assert F('.149')*R**2+F('1.113')*T+F('.343')*dr < R-F('.04')
lipschitz = F('.1')
horizontal = F('.96')-F('1.113')*lipschitz
vertical = F('.06')+F('.065')*lipschitz
assert horizontal == F('.8487') and vertical == F('.0665')
assert vertical/horizontal < lipschitz
assert F('.065')+vertical*F('1.113')/horizontal < F('.153') < 1
assert F('1.113')*lipschitz/(1-F('.065')) < F('.12')
assert F('.025') < F('.032') < F('.04')
assert F('.45')*F('.025')**2/2-F('.117')*dr > 0
print('PASS graph range, cover, inverse, contraction, sign and exit inequalities')

source = (Path(__file__).resolve().parent/'profile.txt').read_text().splitlines()
assert len(source)==10
bounds = [('max squared length', '13.53258701595', '13.53258701596'),
          ('max transverse length', '3.678666472507', '3.678666472509'),
          ('sqrt coefficient', '142.01579496819', '142.01579496822')]
for j, (panels, order) in enumerate([(288, 40), (320, 42)]):
    batch = source[5*j:5*j+5]
    assert batch[0].startswith(f'panels {panels} order {order} mesh maximum ')
    match = re.fullmatch(r'enclosures (\d+) depth (\d+) samples (\d+)', batch[1])
    assert match
    pieces, depth, samples = map(int, match.groups())
    assert pieces == panels+2*(samples-panels-1) and 0<=depth<=40
    for line, (name,a,b) in zip(batch[2:],bounds):
        match = re.fullmatch(re.escape(name)+r' \[(\d+\.\d+), (\d+\.\d+)\]',line)
        assert match
        lo,hi=map(F,match.groups())
        assert F(a)<lo<=hi<F(b)
print('PASS both transverse maxima and both one-sided coefficient enclosures')

R, T, dr = F('.032'), F('.001'), F('.00036')
assert F('.01')*R+F('.26')*T+F('.126')*dr < T
assert F('.016')*R+F('3.06')*T+F('.30')*dr < R-F('.026')
horizontal = F('.984')-F('3.06')*F('.04')
vertical = F('.01')+F('.26')*F('.04')
assert horizontal==F('.8616') and vertical==F('.0204')
assert vertical/horizontal < F('.04')
assert F('.26')+vertical*F('3.06')/horizontal < F('.34')
assert F('3.06')*F('.04')/(1-F('.26')) < F('.17')
assert F('.022') < F('.024') < F('.026')
assert 6400*(F(67897,81920000)-F('.000828765891437608503154')) < dr
assert F('.01113')*F('.022') < T
assert F('1.138477479835')**2 > 1+F('.52013')**2
assert F('3.678666472507')**2 > 1+F('.74637')**2
print('PASS lower endpoint graph and both strict interior maximum tests')
source=(Path(__file__).resolve().parent/'profile_lower.txt').read_text().splitlines()
assert len(source)==10
bounds = [('max squared length', '1.29613097209', '1.29613097210'),
          ('max transverse length', '1.138477479835', '1.138477479839'),
          ('sqrt coefficient', '79.58866720334', '79.58866720350')]
for j,(panels,order) in enumerate([(288,40), (320,42)]):
    batch=source[5*j:5*j+5]
    assert batch[0].startswith(f'panels {panels} order {order} mesh maximum ')
    match=re.fullmatch(r'enclosures (\d+) depth (\d+) samples (\d+)',batch[1])
    assert match
    pieces,depth,samples=map(int,match.groups())
    assert pieces==panels+2*(samples-panels-1) and 0<=depth<=40
    for line,(name,a,b) in zip(batch[2:],bounds):
        match=re.fullmatch(re.escape(name)+r' \[(\d+\.\d+), (\d+\.\d+)\]',line)
        assert match
        lo,hi=map(F,match.groups())
        assert F(a)<lo<=hi<F(b)
print('PASS lower transverse maximum and both coefficient enclosures')
