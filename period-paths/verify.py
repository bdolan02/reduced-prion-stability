"""Test the possible tangencies for a family of exponent profiles."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import subprocess

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
TILES='fold-connection/surface/tiles.txt'
BOUNDS='fold-connection/surface/tiles.out'
LEVELS='period-fibers/turns.txt'
N=693


def require(ok,what):
    if not ok:
        raise ValueError(what)


def inputs():
    names={'periodic-fold/'+s+'.hpp' for s in ('models','flow','validate','interval')}
    names.update('fold-connection/'+s+'.hpp' for s in ('jets','enclose','surface/patch','surface/bivar'))
    names.update((TILES,BOUNDS))
    data={}
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        h,n=line.split('  ')
        require(n in names and n not in data,n)
        b=(ROOT/n).read_bytes()
        require(sha256(b).hexdigest()==h,n)
        data[n]=b
    require(set(data)==names,'input list')
    return data


def enclosure(record,key):
    a=re.findall(' '+key+r' \[(-?\d+\.\d+), (-?\d+\.\d+)\]',record.decode('ascii'))
    require(len(a)==1,key)
    lo,hi=map(Q,a[0])
    require(lo<=hi,key)
    return lo,hi


def screen(row,bound,level):
    """A necessary condition for 0 <= sigma_r <= s/r at a physical solution."""
    x=list(map(int,row.split()))
    require(len(x)==6+3*45,'tile size')
    _,a,b,c,d,e=x[:6]
    require(0<a<b,'tile range')
    require(bound.endswith(b' PASS') and level.endswith(b' PASS'),'input checks')
    require(list(map(int,bound.split()[:4]))==[a,b,c,e],'surface id')
    require(list(map(int,level.split()[:5]))==[a,b,c,d,e],'level id')
    # Bound the third free output s on the full predictor cube using |u|,|v|<=1.
    hi=Q(x[-45]+sum(map(abs,x[-44:])),10**17)+Q(1,10**8)
    lo_K,hi_K=enclosure(level,'K')
    lo_B,hi_B=enclosure(bound,'Bs')
    require(lo_B>0,'orientation')
    if hi<0:
        return 'height'
    if hi_K<0:
        return 'negative'
    if lo_K*Q(a,10000)>Q(3,2)*hi_B*hi:
        return 'steep'
    return 'check'


def build(work,guard=False):
    data=inputs()
    (work/'surface').mkdir()
    for n,b in data.items():
        if n.endswith('.hpp'):
            (work/n.split('/',1)[1]).write_bytes(b)
    (work/'band.cpp').write_bytes((HERE/'band.cpp').read_bytes())
    exe=work/'band'
    cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra','-I'+str(work)]
    if guard:
        cmd+=['-fsanitize=signed-integer-overflow,shift,integer-divide-by-zero','-fno-sanitize-recover=all']
    prefix=os.environ.get('GMP_PREFIX')
    if prefix:
        cmd+=['-isystem',str(Path(prefix)/'include'),'-L'+str(Path(prefix)/'lib')]
    elif Path('/opt/homebrew/include/gmpxx.h').is_file():
        cmd+=['-isystem','/opt/homebrew/include','-L/opt/homebrew/lib']
    subprocess.run([*cmd,'band.cpp','-lgmpxx','-lgmp','-o',str(exe)],cwd=work,check=True)
    return exe


def plan():
    data=inputs()
    tiles=data[TILES].splitlines()
    bounds=data[BOUNDS].splitlines()
    levels=(ROOT/LEVELS).read_bytes()
    prior=(ROOT/'period-fibers/SHA256SUMS').read_text().splitlines()
    require(sha256(levels).hexdigest()+'  '+LEVELS in prior,LEVELS)
    levels=levels.splitlines()
    require(len(tiles)==len(bounds)==len(levels)==N,'table size')
    return [(i,t,k,screen(t,b,k)) for i,(t,b,k) in enumerate(zip(tiles,bounds,levels),1)]


def one(exe,item):
    i,t,k,reason=item
    prefix=f'{i} {reason} '.encode()
    if reason!='check':
        return prefix+b'PASS\n'
    line=subprocess.check_output([exe],cwd=exe.parent,input=t+b'\n')
    require(line.endswith(b' PASS\n') and line.count(b'\n')==1,i)
    require(line.split()[:5]==t.split()[1:6],i)
    a,b=enclosure(line,'K')
    c,d=enclosure(k,'K')
    require(a<=d and c<=b,i)
    return prefix+line


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,choices=(1,2,3),default=1)
    parser.add_argument('--guard',action='store_true')
    parser.add_argument('--screen',action='store_true',help='only check which boxes need derivatives')
    args=parser.parse_args()
    worklist=plan()
    expected=(HERE/'band.txt').read_bytes()
    table=expected.splitlines(keepends=True)
    require(len(table)==N,'transcript size')
    for i,t,k,reason in worklist:
        require(table[i-1].startswith(f'{i} {reason} '.encode()),i)
        if reason!='check':
            require(table[i-1]==one(None,(i,t,k,reason)),i)
    selected=[v for v in worklist if v[3]=='check']
    print('PASS screened',N,'tiles,',len(selected),'selected for derivative checks',flush=True)
    if args.screen:
        return
    with TemporaryDirectory() as tmp:
        exe=build(Path(tmp).resolve(),args.guard)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for j,(item,r) in enumerate(zip(selected,pool.map(lambda v:one(exe,v),selected)),1):
                i=item[0]
                require(r==table[i-1],i)
                if j%10==0:
                    print('Checked',j,'of',len(selected),flush=True)
    print('PASS',len(selected),'second derivative tests')
    print('SHA256',sha256(expected).hexdigest())


if __name__=='__main__':
    main()
