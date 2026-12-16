"""Check maximal continuous S:A differences and rational spacing brackets."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,os,runpy,re,subprocess
root=Path(__file__).resolve().parent

def require(p,msg):
    if not p:raise ValueError(msg)
def build(base,w):
    src=(root/'returns.cpp').read_bytes()
    require(sha256(src).hexdigest()=='61e55f079afb5d103aad5441235b11495ec21777cffe4150f4b4c2c54b675e58',
            'unexpected profile routines')
    require(src.count(b'int main(')==1,'profile split')
    (w/'run.cpp').write_bytes(src.split(b'int main(')[0]+(root/'spacing.cpp').read_bytes())
    cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra',
        '-I',root,'-I',base/'periodic-fold']
    if os.environ.get('GMP_PREFIX'):
        g=Path(os.environ['GMP_PREFIX']).resolve()
        cmd+=['-isystem',g/'include','-L'+str(g/'lib')]
    subprocess.run(cmd+['run.cpp','-lgmpxx','-lgmp','-o','run'],check=True,cwd=w)
    seeds=base/'periodic-fold/seeds'
    out=subprocess.check_output([w/'run',seeds/'return.txt',seeds/'start.txt'],cwd=w).decode()
    require(out.splitlines()[:7]==(root/'results/returns.out').read_text().splitlines()[:7],
            'different profile or fold calculations')
    print(out,end='',flush=True)
    return out

def compare(out):
    def box(start,k=0):
        z=[l for l in out.splitlines() if l.startswith(start)]
        require(len(z)==1,start)
        a,b=map(F,re.findall(r'\[(-?[.0-9]+), (-?[.0-9]+)\]',z[0])[k])
        require(a<=b,'inverted')
        return a,b
    p,P=box('S tiles')
    t,T=box('A tiles')
    a,b,c,d=4356335566969177924281,5049680396119128111814,8635797506193670079299,10010252126242865114585
    q=b+d
    require(b*c-a*d==1 and F(a,b)<p/T<=P/t<F(c,d),'Farey')
    require(T/q<F('1.23e-19'),'mesh')
    require(p>1587 and P<1588 and T<1840,'periods')
    require(F('.81')-2*F('.055')>F('.694'),'full-turn margin')
    require(sum(F(694,1000)**n/[1,1,2,6,24,120,720][n] for n in range(7))>2,'log2')
    require(F('2.67')-F('.055')*T/54>F('.79') and
            F('8.31')/2-F('.055')*P/26>F('.79'),'uniform-grid margins')
    require(26*12*10**22<q*p,'regular cutoff')
    print('PASS full turn for all log thresholds through log2, regular steps to 1e22')
    lo,hi=box('supremum')
    require(F('3479.3872200905004595224')<=lo<=hi<F('3479.3872200905004595225'),'length')
    a0,a1=box('two-turn offsets')
    c0,c1=box('two-turn offsets',1)
    d0,d1=box('derivative')
    require(a0>262 and c1<312 and a1+1<c0 and -F('.25')<d0<=d1<0,'arc')
    require(2*P+200<lo and c1-a0<T-p,'other arcs')
    # The first occupied offset strictly after the left endpoint is at most
    # T/q from it for a rational rotation, even when the endpoint is occupied.
    lower=F('3479.38722009050045952240')
    upper=F('3479.38722009050045952244')
    require(lower<lo+d0*T/q and hi<upper,'cutoffs')
    print('PASS every exact phase pair has a strict window longer than 3479.38722009050045952240')
    print('PASS no exact phase pair has a strict window as long as 3479.38722009050045952244')
    # At these finite integer gaps verify a sufficient open interval using
    # only the slope bounds and all consecutive offsets from each phase.
    for bound in (3000,3400,3470,3474,3478,3479):
        width=min(c0-a1,(lo-bound)/(-d0))
        for n in (51,73,102,153,255,365,512,1000,2000,4096):
            pts=sorted((i*p%t,i) for i in range(n))
            uncertainty=n*((P-p)+(T-t))
            gaps=[v-u for (u,_),(v,_) in zip(pts,pts[1:])]
            gaps.append(t+pts[0][0]-pts[-1][0])
            # Linear intervals on the circle can cross 0. Perturb each point
            # on the circle by at most uncertainty, and enlarge each gap twice.
            if max(gaps)+2*uncertainty+(T-t)<width:
                print('PASS full rotation coverage for gaps through',bound,'in',n,'offsets')
                break
        else:raise ValueError('rotation coverage')
    print('PASS spacing bounds')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--base',type=Path,default=root.parent)
    base=ap.parse_args().base.resolve()
    runpy.run_path(str(root/'replay.py'))['pin'](base)
    with TemporaryDirectory() as w:compare(build(base,Path(w)))
