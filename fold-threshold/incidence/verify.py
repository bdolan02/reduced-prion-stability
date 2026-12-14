"""Reproduce both periodic branches at fixed gamma and varying p, offline."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess

if not __debug__:
    raise SystemExit('enable assertions')

here = Path(__file__).resolve().parent
root = here.parents[1]
orig = root/'periodic-fold'


def trans(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)


def chart(x):
    x=trans(x,'K=z[2].expjet()*T(32768),W=(g*(z[0]-z[2])).expjet()', 'K=(z[2]+g*(z[0]-z[2])).expjet()*T(32768),W=((z[0]-z[2])/640).expjet()')
    x=trans(x,'k[0]=u[2].expjet()', 'k[0]=(u[2]+g*(u[0]-u[2])).expjet()')
    x=trans(x,'w[0]=(g*(u[0]-u[2])).expjet();','w[0]=((u[0]-u[2])/640).expjet();')
    x=trans(x,'dy(N),dw(N);','dy(N),dw(N),ds(N);')
    x=trans(x,'dw[i]=g*(dx[i]-dy[i]);', 'dw[i]=(dx[i]-dy[i])/640;\n        ds[i]=dy[i]+g*(dx[i]-dy[i]);')
    x=trans(x,'b.mac(k[j],dy[i-j])','b.mac(k[j],ds[i-j])')
    x=trans(x,'6400*gamma','640*p')
    x=trans(x,'return g/6400;','return g/640;')
    x=trans(x,'q[3])/6400','q[3])/640')
    return x

def examples():
    """Four rational brackets for s=640*p, using the verified row enclosures."""
    data = [list(map(int,line.split())) for line in (here/'segments.txt').read_text().splitlines()]
    assert len(data)==164 and all(len(r)==30 for r in data)
    rho = Fraction(1,10**8)
    for s,side,low,high,period in (
            (1, 1,-587663536,-587663534,18310423),
            (1,-1,-447051525,-447051524,16115052),
            (4, 1,-558596108,-558596107,17833052),
            (4,-1,-507354609,-507354607,17023706)):
        a,b = low*rho,high*rho
        assert a<b and (b<Fraction('-5.37') if side==1 else a>Fraction('-5.34'))
        row, = (r for r in data if r[0]<=1000*a and 1000*b<=r[1])
        def coeff(start):
            return [Fraction(v,10**15) for v in row[start:start+7]]
        def value(poly,t):
            return sum(v*t**j for j,v in enumerate(poly))
        h,l,q = coeff(2),coeff(16),coeff(23)
        assert h[1]>0 and not any(h[2:])
        u,v = (a-h[0])/h[1],(b-h[0])/h[1]
        assert -1<=u<v<=1
        assert side*(value(q,u)-s)<-rho and side*(value(q,v)-s)>rho
        mid = value(l,(u+v)/2)
        err = rho+(v-u)*sum(j*abs(c) for j,c in enumerate(l))/2
        assert period < 10**4 * 128*(mid-err) < 10**4 * 128*(mid+err) < period+1
    print('PASS attracting and saddle periods at p=1/640 and 1/160')


def run(folder):
    # Only the parameter, field, auxiliary recurrences and domain test change.
    hashes = {k:h for h,k in (line.split() for line in (here.parent/'prior.sha256').read_text().splitlines())}
    for entry in ('interval.hpp','flow.hpp','validate.hpp','models.hpp','seeds/start.txt','seeds/return.txt'):
        data = (orig/entry).read_bytes()
        assert sha256(data).hexdigest() == hashes['periodic-fold/'+entry]
    (folder/'interval.hpp').write_bytes((orig/'interval.hpp').read_bytes())
    (folder/'flow.hpp').write_text(chart((orig/'flow.hpp').read_text()))
    for file,a,b in [
        ('validate.hpp','h.l>0&&g[0].l>0,"nonpositive time or parameter"','h.l>0,"nonpositive time"'),
        ('models.hpp','hh.l>0&&gh[0].l>0,"time or parameter"','hh.l>0,"time"')]:
        (folder/file).write_text(trans((orig/file).read_text(),a,b))
    flags = []
    prefix = os.environ.get('GMP_PREFIX')
    if not prefix and Path('/opt/homebrew/include/gmpxx.h').is_file():
        prefix = '/opt/homebrew'
    if prefix:
        prefix = Path(prefix).resolve()
        flags = ['-isystem',str(prefix/'include'),'-L'+str(prefix/'lib')]
    exe = folder/'check'
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-Wall','-Wextra','-std=c++20',
                    '-I',str(folder),*flags,here/'check.cpp','-lgmpxx','-lgmp','-o',exe],
                   cwd=folder,check=True)
    result = subprocess.check_output([exe,here/'fold.txt',orig/'seeds/start.txt',orig/'seeds/return.txt'],
                                     input=(here/'segments.txt').read_bytes(),cwd=folder)
    rows = result.decode('ascii').splitlines()
    assert len(rows)==172 and rows[4].startswith('p fold [') and rows[-1].startswith('PASS 164')
    lo,hi = map(Fraction,rows[4].split('[')[1].rstrip(']').split(','))
    assert Fraction('.007064756608281289420875') <= lo < hi <= Fraction('.007064756608281289420876')
    assert Fraction(1,640) < Fraction(1,160) < lo and 640*hi < 5
    return result


if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        data = run(Path(tmp).resolve())
    assert data == (here/'result.txt').read_bytes()
    examples()
    print('PASS incidence fold, branches and anchors',sha256(data).hexdigest())
