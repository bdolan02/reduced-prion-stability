"""Read the complete flight enclosures before comparing sampled channels."""
from pathlib import Path
import os,subprocess,sys,runpy,argparse
from tempfile import TemporaryDirectory
from fractions import Fraction as F
root=Path(__file__).resolve().parent
def need(q,l):
    if not q:raise RuntimeError(l)
def replace(s,a,b):
    need(s.count(a)==1,'source '+a)
    return s.replace(a,b)
def compile_flight(base,w):
    cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra',
        '-I',base/'periodic-fold','-I',base/'first-loss/passage']
    if os.environ.get('GMP_PREFIX'):
        g=Path(os.environ['GMP_PREFIX']).resolve()
        cmd+=['-isystem',g/'include','-L'+str(g/'lib')]
    subprocess.run(cmd+[root/'grid_channel.cpp','-lgmpxx','-lgmp','-o','flight'],cwd=w,check=True)
    subprocess.run([w/'flight'],check=True,cwd=w)
def charts(base,w):
    s=(root/'charts.py').read_text()
    s=replace(s,'const auto &y=region[2][0];','''const auto &y=region[2][0];
   central::inside(region[1][0],"-8.5","8.5","H cap");
   central::inside(y,"-30","-8","y cap");''')
    (w/'charts.py').write_text(s)
    q=subprocess.check_output([sys.executable,'-I','-B',w/'charts.py',base],cwd=w)
    need(q==(root/'results/charts.out').read_bytes(),'chart reference')
    print('PASS tighter chart bounds',flush=True)
def strips(base,w,search):
    s=(root/'channels.py').read_text()
    s=replace(s,'ensure(H+b[0]<12*one','ensure(H+b[0]<17*one/2')
    s=replace(s,'ensure(yu+c[0]<0','ensure(yu+c[0]<-8*one')
    # Only the two negative transfer roots. Use the original arithmetic and
    # add the stronger assertions in the isolated build.
    s=replace(s,'here=Path(__file__).resolve().parent','here=Path('+repr(str(root))+')')
    (w/'stricter.py').write_text(s)
    runpy.run_path(str(w/'stricter.py'))['strips'](base,w,search)
    print('PASS tighter negative-strip bounds',flush=True)
def rational():
    # All constants are rationals. Only transitions already enclosed in
    # WINDOWS.md or by the tighter strip and chart checks are used.
    q=F('.0681')
    need(F('.000851')+q<F('.069'),'u mark')
    need(F('.000501')+F('.018')*F('.038')<F('.0013'),'prior v mark')
    need(F('.054')*F('.000501')+F('.018')*q+F('1e-9')<F('.0013'),'last v mark')
    drift=F('.000103')+(F('1.33')+F('.61')*F('.018'))*q/F('.61')+(F('1.33')*F('1.70')+F('.61'))*F('.000501')/(1-F('.054'))
    need(128*drift<21,'paired offset')
    need(128*F('12.46')+42<1700 and 1679+21<=1700,'fixed-time range')
    need(128*F('.00030')+1588+67<F('1.5')*1587,'prefix')
    exp_bounds=runpy.run_path(str(root/'channels.py'))['exp_bounds']
    need((F('8.5')+F(55,128))/128<F('.07'),'v range')
    need(1-F(24,640)>F('.96') and exp_bounds(F(36,640))[1]<F('1.06'),'W range')
    need(256/exp_bounds(F(4))[0]**2<F('.086'),'D range')
    need(F('.086')/(1+F('.086'))**2<F('.074'),'inverse derivative')
    need(F('2.12')-F('.93')/F('1.086')<F('1.27'),'drag')
    A,B,C=F('1.06')*F('.14'),F('1.06')*F('1.07')*F('.074'),F('1.27')
    den=640-B*67**2/8-C*67/2
    need(den>0,'curvature factor')
    for h in (F(3),F(67)):
        value=F('.02')/h+((A+B*F('.01'))*h+F('.02')*C)/(2*den)
        need(value<F('.0096'),'endpoint derivative')
        print('PASS derivative bound at',h,'under',-((-value*10**8)//1),'units 1e-8')
    print('PASS sampled Q suffices at ratio 1.01, channel bounds and mark clocks')
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base',type=Path,default=root.parent)
    parser.add_argument('--search',action='store_true')
    a=parser.parse_args()
    b=a.base.resolve()
    runpy.run_path(str(root/'replay.py'))['pin'](b)
    with TemporaryDirectory() as tmp:
        w=Path(tmp)
        strips(b,w,a.search)
        charts(b,w)
        compile_flight(b,w)
    rational()
if __name__=='__main__':main()
