"""Supplementary enclosure of one entire A-bound trajectory.
Run after replay.py. This program creates no persistent compiled files.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
import subprocess,os,runpy,argparse
from math import factorial
from hashlib import sha256

here=Path(__file__).resolve().parent
def need(q,tag):
    if not q:raise ValueError(tag)
def launch(base,w):
    src=(here/'phase.cpp').read_text()
    need(src.count('int main(')==1,'phase.cpp')
    # Same base data, signed phase variations and node errors as the phase proof.
    src=src.split('int main(')[0]+(here/'crossover.hpp').read_text()
    (w/'launch.cpp').write_text(src)
    cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra','-I',here,'-I',base/'periodic-fold']
    if os.environ.get('GMP_PREFIX'):
        g=Path(os.environ['GMP_PREFIX']).resolve()
        cmd+=['-isystem',g/'include','-L'+str(g/'lib')]
    subprocess.run(cmd+['launch.cpp','-lgmpxx','-lgmp','-o','launch'],cwd=w,check=True)
    out=subprocess.check_output([w/'launch',base/'periodic-fold/seeds/return.txt'],cwd=w)
    a=(here/'results/phase.out').read_bytes().splitlines()
    need(out.splitlines()[:2]==[a[0],next(l for l in a if l.startswith(b'Max node radii'))],'launch nodes')
    print(out.decode().strip(),flush=True)
def strips(base,w,search):
    h=runpy.run_path(str(here/'history.py'))
    m,table=h['build'](base,w)
    data=(w/'flow.hpp').read_text()
    # The integer tube already proves displacement bounds a[0],b[0],c[0].
    for before,after in [
      ('Error tube(Z h,Z xu,','Error tube(Z xl,Z yu,Z h,Z xu,'),
      ('auto rem=tube(h.norm(),','auto rem=tube(p.x.lo(),p.y.hi(),h.norm(),'),
      ('ensure(a[0]<span && b[0]<R,"x or H exit");',r'''ensure(a[0]<span && b[0]<R,"x or H exit");
    ensure(xl-a[0]>-32*one && xu+a[0]<4*one,"x corridor");
    ensure(H+b[0]<12*one,"H corridor");
    ensure(yu+c[0]<0,"y corridor");''')]:
        data=h['rep'](data,before,after)
    (w/'flow.hpp').write_text(data)
    m['compile_one'](w,'check')
    m['compile_one'](w,'suggest')
    ref=(here/'results/history.out').read_text().splitlines()
    for idx,r in enumerate('01'):
        tree=(subprocess.check_output([w/'suggest',r],cwd=w) if search else (here/f'inputs/trees/{r}.tree').read_bytes())
        h['verify'](tree,table[r][-1])
        data=subprocess.check_output([w/'suggest',r,''],input=tree,cwd=w)
        row=subprocess.check_output([w/'check',r,''],input=data,cwd=w).decode().strip().split()
        need(row==table[r][:2]+['-']+table[r][2:-2],'histogram')
        dig=sha256(data).hexdigest()
        need(dig==ref[idx].split()[-1],'transfer data')
        print('PASS all tubes',' '.join(row[1:9]),dig,flush=True)
def exp_bounds(x):
    need(0<=x<=7,'exp range')
    y=sum(x**j/factorial(j) for j in range(49))
    return y,y+x**49/factorial(49)/(1-x/50)
def early():
    v=F(9,8)
    need(exp_bounds(F(34,640))[1]<F('1.06'),'W upper')
    need(1+256/exp_bounds(F('6.4'))[0]<F('1.45'),'denominator')
    need(1+256/exp_bounds(F('6.392'))[0]<F('1.50'),'second denominator')
    need(F('1.06')*36/1280<F('.030') and F('1.06')*6/640<F('.010'),'early output')
    need(1-(56*6+v*55*18)/16384>F('.91'),'initial v change')
    need(F('.91')-F('1.45')*(v*F('.03')/4+F('.01'))>F('.88'),'s lower')
    need(F('.88')/F('1.45')>F('.6'),'s lower coarse')
    need(F('.95')*F('.6')*36/1280*F(7500,8192)>F('.01'),'initial range')
    need(F('.95')*F('.6')*4/2>1,'ratio for 4 to 6')
    need(F('.45')/F('1.45')*F('.06')<F('.02'),'denominator drift')
    need(F('.88')/exp_bounds(F('.08'))[1]>F('.80'),'rate ratio')
    need(F('.95')*F('.80')**2>F('1.06')/2,'monotone')
    print('PASS unique positive crossover in first four time units')
def continuous():
    # Bound the energy divided by b^2 at each upper endpoint.
    v=F(9,8)
    C=v*55/16384
    for b,v0 in [(F('.001'),F('112.5')),(F('.008'),F('.001125'))]:
        Z=641*b
        G=exp_bounds(Z)[1]-1-Z+2*Z*(exp_bounds(b)[1]-1)
        need(v0**2+2*C*G/b**2<(145-F(1,2))**2,'energy bound')
    need((145+v/4)/640<F('.228'),'velocity')
    h=F('4.3')
    need(F('.228')*h<1 and F('.95')*F('.995')*(h-F('.228')*h*h/2)>2,'area')
    for b,r in [(F('.008'),F('.008')-F('.008')**2/2),(F('.694'),F(1,2))]:
        c=v*(1+b/4)/640
        need(h*c<b and F('.95')*(h*r-c*h*h/2)>2*b,'large area')
    print('PASS continuous comparison for d/100 <= log cutoff <= log 2')
def margins():
    # Integer and rational checks for the common sampled record.
    early()
    continuous()
    need((F(12)+F(55,128))/128<F(1,8),'normalized V')
    need(1-F(32,640)==F(19,20),'exp lower tangent')
    need(F(9,8)*(1+(F(19,1000)+4*F(36,640))/4)<F(6,5),'speed')
    # At small ratios use duration h in [3,5.3] or the last 5.3 and a loss.
    for h in [F(3),F(53,10)]:
        loss=F(0) if h==3 else F(4,640)*(6-h)**2
        for ell,r in [(F(1,100),F(1,101)),(F(19,1000),F(19,1000)-F(19,1000)**2/2)]:
            lower=F(19,20)*(h*r-F(6,5)*h*h/1280)-loss
            need(lower>2*ell,'short records')
    need(F(53,10)*F(6,5)/640<F(995,100000),'positive near the endpoint')
    # On the remaining interval [.019,ln(2)] use the last 3 or more.
    need(6*F(2,640)<F(19,1000),'large duration')
    for ell,r in [(F(19,1000),F(19,1000)-F(19,1000)**2/2),(F(694,1000),F(1,2))]:
        need(F(19,20)*(3*r-F(9,640))>2*ell,'large ratios')
    need(F(1,100)-F(1,20000)==F(995,100000),'ln(1.01)')
    need(sum(F(694,1000)**i/factorial(i) for i in range(6))>2,'ln2')
    print('PASS common ratio 1.01 through 2, lookback 3 through 6')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,default=here.parent)
    p.add_argument('--search',action='store_true')
    a=p.parse_args()
    base=a.base.resolve()
    runpy.run_path(str(here/'replay.py'))['pin'](base)
    with TemporaryDirectory() as t:
        w=Path(t)
        launch(base,w)
        strips(base,w,a.search)
    margins()
if __name__=='__main__':main()
