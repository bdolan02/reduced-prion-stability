"""Independent exact scalar checks for the opening examples of Paper II.

Run with Python 3 (assertions enabled) and the phase study directory as
the first argument. No imports from the computational archive. This tests
the arithmetic of deductions from certified intervals, not the ODE solver.
"""
from csv import DictReader
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import re
import sys

if not __debug__ or len(sys.argv) != 2:
    raise SystemExit(__doc__)
root = Path(sys.argv[1])


def read(relpath):
    b = (root / relpath).read_bytes()
    print(relpath, sha256(b).hexdigest())
    return b.decode('ascii').splitlines()


def bounds(path, label):
    (line,) = [v for v in read(path) if v.startswith(label + ' [')]
    lo, hi = map(F, re.findall(r'\d+\.\d+', line)[:2])
    assert 0 < lo < hi
    return lo, hi


def outward(q, up=False, digits=14):
    sign = -1 if up else 1
    n = sign * ((sign*q*10**digits)//1)
    return f'{n // 10**digits}.{n % 10**digits:0{digits}d}'


def show(lo, hi):
    return '[' + outward(lo) + ', ' + outward(hi, True) + ']'


def ln_bounds(q):
    # For q > 1, log q = 2 atanh(x), x = (q-1)/(q+1).
    # After 24 positive terms, dominate the tail by a geometric series.
    x = (q-1)/(q+1)
    assert 0 < x < 1
    s = 2*sum(x**j / j for j in range(1, 49, 2))
    return s, s + 2*x**49/(49*(1-x*x))


rec = {}
for row in read('decision/record.out'):
    j, t, lo, hi = row.split()
    key = int(j), int(t)
    assert key not in rec and lo[0] == '[' and hi[-1] == ']'
    l, h = F(lo[1:-1]), F(hi[:-1])
    assert 0 <= h-l <= F(2,10**14)
    rec[key] = l, h
ns = {-1:579, 1:579, 0:257}
assert set(rec) == {(j, 64*i) for j,n in ns.items() for i in range(n)}
assert rec[1,0] == rec[-1,0] == rec[0,0]
diff = {}
for t in range(0, 36993, 64):
    a, b = rec[1,t]
    c, d = rec[-1,t]
    diff[t] = max(F(0), a-d, c-b), max(b-c, d-a)
bl, bh = ln_bounds(F(101,100))
print('log(1.01)', show(bl, bh))
for scale, first in [(1,7616), (2,6016)]:
    early = [(x,y) for t,(x,y) in diff.items() if t < first]
    lo, hi = (max(v) for v in zip(*early))
    assert len(early) == first//64
    assert hi < bl/scale and bh/scale < diff[first][0]
    assert diff[first-64][0] > max(v for _,v in early[:-1])
    print('First sampled gap above b/'+str(scale), first, 'index', first//64,
          'readings', first//64+1)
    print('  Earlier maximum at', first-64, show(lo,hi), 'first excess', show(*diff[first]))
assert diff[7936][1] < bl
print('At 7936 the gap again falls below b', show(*diff[7936]))

P, R = bounds('results/seed.out','period')
u, v = bounds('results/phase.out','Lambda')
assert 1 < u < v < 2
assert P/ln_bounds(v)[1] > F('2978.175')
assert R/ln_bounds(u)[0] < F('2978.185')
print('P/log(Lambda)',show(P/ln_bounds(v)[1], R/ln_bounds(u)[0]))
E = [row for row in DictReader(read('tables/intervals.csv')) if row['n']=='6']
a = sum(F(r['basin_right_lo'])-F(r['basin_left_hi']) for r in E)
b = sum(F(r['basin_right_hi'])-F(r['basin_left_lo']) for r in E)
assert F('4.0137445') < 10**6*a/R < 10**6*b/P < F('4.0137450')
print('Combined length per million at the largest gap',show(10**6*a/R,10**6*b/P))
for row, percent in zip(E, ['41.1054363','93.7599397']):
    assert F(row['basin_left_hi']) < F(row['response_zero_lo']) < F(row['response_zero_hi']) < F(row['basin_right_lo'])
    assert F(percent)-F('0.00000005') < 100*F(row['response_zero_lo'])/R
    assert F(percent)+F('0.00000005') > 100*F(row['response_zero_hi'])/P
    for i in range(128):
        assert i*R/128 < F(row['basin_left_lo']) or i*P/128 > F(row['basin_right_hi'])
print('PASS response zero rounding, both interior points, all 128 mesh points outside both bands')

thresholds=list(map(F,('1.02','1.13','1.31','1.41','1.752')))
L,U=[1335,1215,1165,1065],[2850,2790,2725,1495]
assert max(b-a for a,b in zip(L,U))==1575<P
windows={('root1',1):(44855,45286), ('root1',2):(46442,46873),
         ('root2',1):(45606,46037), ('root2',2):(47344,48920)}
rows=list(DictReader(read('tables/decision_examples.csv')))
seen=set()
for r in rows:
    name, e, j, m = r['start'], int(r['exponent']), int(r['sign']), int(r['m'])
    key = (name, e, j, m)
    assert key not in seen
    seen.add(key)
    d0,d1=F(r['D0_lo']),F(r['D0_hi'])
    assert 0 < d0 <= d1 < F(192,10**e)
    phl,phh=F(r['phase_lo']),F(r['phase_hi'])
    if name.startswith('root'):
        ii=int(name[-1])-1
        assert phl <= F(E[ii]['response_zero_lo']) <= F(E[ii]['response_zero_hi']) <= phh
        assert r['label']=='A'
    else:
        f=F(name)
        assert phl <= P*f <= R*f <= phh
        at_mark=(P*f > F(E[1]['basin_right_hi']) or R*f < F(E[0]['basin_left_lo']))
        assert r['label']==('e' if (j>0)==at_mark else 'A')
    zl,zh=1000*d0/m,1000*d1/m
    i=0
    while zh<thresholds[0]:
        zl,zh=zl*u,zh*v
        i+=1
    k=sum(s<=zl for s in thresholds)-1
    assert 0<=k<4 and zh<thresholds[k+1]
    assert i==int(r['index']) and k+1==int(r['row_lo'])==int(r['row_hi'])
    lo=(i+1)*P-phh+L[k]
    hi=(i+1)*R-phl+U[k]
    # The table rounds the exact phase bounds and times separately.
    assert abs(lo-F(r['time_lo']))<=F(1001,10**9)
    assert abs(hi-F(r['time_hi']))<=F(1001,10**9)
    if e==6 and name.startswith('root'):
        x,y=windows[name,m]
        assert x<lo<hi<y
        if name=='root1':
            assert F('9.6333e-10')<d0<=d1<F('9.6335e-10')
            assert i==26+m and k==3
    if e==6 and name=='0/128':
        assert lo<(9216 if m==1 else 10880)<hi
        if j==1 and m==2:
            assert F('.0001764115')<d0<d1<F('.0001764125')
            assert i==5 and k==1 and F('1.267065')<zl<=zh<F('1.267075')
assert seen=={(name,e,j,m) for name in ['root1','root2']+[f'{i}/128' for i in range(128)]
              for e in range(6,10) for j in [-1,1] for m in [1,2]}
print('PASS labels, trigger indices and rows for',len(rows),'printed examples')
print('PASS worked case enclosures at the mark and both exact response zeros')

# Transcript checks below verify interpretation, not the solver's inclusions.
times = {}
for name in ['lower', 'upper']:
    for s in read('decision/'+name+'.out'):
        if not s.startswith('PASS '+name+' '):
            continue
        j,den,t = re.search(r'^PASS \w+ (-?1) factor 1/(1|2) (?:through|at) (\d+)',s).groups()
        t = int(t)
        m = 2//int(den)
        times[name,int(j),m]=t
        if name=='lower':
            assert t//64+1 == int(re.search(r'samples (\d+)',s).group(1))
            assert F(re.search(r'slack at least \[([\d.]+),',s).group(1))>0
        else:
            assert F(re.search(r'min F \[([\d.]+),',s).group(1))>0
for j in [-1,1]:
    for m,t,k in [(1,9216,145),(2,10880,171)]:
        assert times['lower',j,m]+64==times['upper',j,m]==t==64*(k-1)
    assert times['upper',j,2]-times['upper',j,1]==26*64
print('PASS adjacent failing and deciding samples for both signs and both tests')

quiet=read('results/quiet.out')
for i in [1,2]:
    (k,)=[k for k,s in enumerate(quiet) if s.startswith('PASS all-time root %s n 6 '%i)]
    assert F(re.search(r'ratio sup \[[\d.]+, ([\d.]+)\]', quiet[k-1]).group(1))<F('1.001')
assert F('1.001')**2 < F('1.01')
print('PASS all-time ratio bounds at the two exact zeros for d=10^-6')

(q,)=[x for x in DictReader(read('tables/phase_duration.csv'))
      if (x['exponent'],x['m'],x['statistic'])==('6','2','mean')]
assert F('7.9510')<F(q['turns_lo'])<F(q['turns_hi'])<F('8.7784')
late=[x for x in DictReader(read('tables/late_fraction.csv'))
      if x['exponent']=='6' and x['m']=='2']
assert len(late)==64
(q,)=[x for x in late if x['turns']=='20']
assert F('0.0560')<100*F(q['late_fraction_lo'])<100*F(q['late_fraction_hi'])<F('0.0857')
for n in [8,10,15,20,25,30]:
    (q,)=[x for x in late if int(x['turns'])==n]
    assert 0 < F(q['late_fraction_lo']) < F(q['late_fraction_hi']) < 1
print('PASS phase mean and late fraction units, six plotted intervals')

V,W,Q=F(4202496,257),F(1),F(1,514)
a=1/(8192*(1+512*Q))
assert (1-V/16384-a*V*W**640*Q,W*(a*V-W)/640,Q*(W-1))==(0,0,0)
print('PASS equilibrium by substitution')
