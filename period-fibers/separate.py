"""Separate resonances by strict period tests at common rational parameters."""
from bisect import bisect_left,bisect_right
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
import csv,re,runpy,subprocess,os,sys
if not __debug__:
    raise RuntimeError('enable assertions')
directory=Path(__file__).resolve().parents[1]/'fold-connection'
pins={
    'surface/tiles.txt':'702b45e1f15d556ca4582a5c68a34483f2b453da92e62b62412cdc358f21510c',
    'surface/tiles.out':'23b3387ca44b22900d965c55b10dc3ddb4091c74316f4f6ad963cd45ec067210',
    'curve.txt':'7fdf609294ec2f7ab74374ecd15b30a9d5f9a98a6c3b21fda1ef96d3fba28b41',
    'descending.txt':'1c752af03f25919e0c758ad8ae1bc56bc0a6ee9655e01c1b08a886c5bb8d88fc',
    'periods/periods.csv':'90de01edfa50cac22f139f9bbb4accf6ca612ae159a5d0f6c5c216fdc37ded9d',
    'periods/stationary.out':'c6953fd21274cc5b9e0fa02f45e4d75c7ad5ce520bb92f6688437c32ce47d987'
}
def read(name):
    data=(directory/name).read_bytes()
    assert sha256(data).hexdigest()==pins[name]
    return data.decode('ascii').splitlines()


R=10**18                     # unit for 6400 gamma
T=10**16                     # unit for period
V=1<<42                      # vertical coordinates j/V
raw,done=read('surface/tiles.txt'),read('surface/tiles.out')
assert len(raw)==len(done)==693
slabs={}
for row,out in zip(raw,done):
    _,a,b,c,t,e,*z=map(int,row.split())
    w=out.split()
    assert w[-1]=='PASS' and list(map(int,w[:4]))==[a,b,c,e]
    assert len(z)==135 and e>0 and w[4:6]==['ratio','[0.0000000,']
    margin=int(re.fullmatch(r'0\.(\d{7})\]',w[6]).group(1))
    assert 0<margin<5000000
    slabs.setdefault((a*R//10000,b*R//10000),[]).append((c,t,e,margin,z[45:90],z[90:]))
folds=[]
for row in read('curve.txt')+read('descending.txt'):
    a,b,*z=map(int,row.split())
    folds.append((a*R//10000,b*R//10000,z[:7]))


def evaluate(p,j):
    t=0
    for k in reversed(p):
        t=t*j+k
    return t


def choose(r):
    # Used only to propose an interior location for bisection.
    a,b,c=next(q for q in folds if q[0]<=r<=q[1])
    u,d=2*r-a-b,b-a
    return sum(x*u**i*d**(6-i) for i,x in enumerate(c))//(d**6*10**9)


class Retry(Exception):pass


def sample(r):
    (a,b),tiles=next((k,v) for k,v in slabs.items() if k[0]<=r<k[1])
    u,d=2*r-a-b,b-a
    g=gcd(u,d)
    u//=g
    d//=g
    assert abs(u)<=d
    # Coefficient of v^j after specialization at the rational u/d.
    weights=[u**i*d**(8-i) for i in range(9)]
    def specialize(p):
        w=[0]*9
        k=0
        for n in range(9):
            for j in range(n+1):
                w[j]+=p[k]*weights[n-j]
                k+=1
        return [z<<(42*(8-j)) for j,z in enumerate(w)]
    scale=d**8*V**8
    den=scale*10**17
    centers=[c*d+t*u for c,t,e,margin,l,h in tiles]
    goal=choose(r)*d
    start=next(i for i,c in enumerate(centers) if abs(goal-c)<=tiles[i][2]*d)
    def side(direction):
        # direction -1 searches the lower H bracket (attracting).
        pos=start
        while 0<=pos<len(tiles):
            c,t,e,margin,l,h=tiles[pos]
            err=100*margin*scale
            S=specialize(h)
            near=(goal-centers[pos])*V//(e*d) if pos==start else -direction*V
            far=direction*V
            assert -V<=near<=V
            if evaluate(S,far)<-err:
                break
            pos+=direction
        else:raise Retry()
        if evaluate(S,near)<=err:raise Retry()
        plus,minus=near,far
        while abs(plus-minus)>1:
            j=(plus+minus)//2
            if evaluate(S,j)>0:plus=j
            else:minus=j
        pad=1
        while True:
            inside=direction*max(direction*near,direction*plus-pad)
            outside=direction*min(direction*far,direction*minus+pad)
            if evaluate(S,inside)>err and evaluate(S,outside)<-err:break
            pad*=2
            if pad>4*V:raise Retry()
        lo,hi=sorted((inside,outside))
        assert -V<=lo<hi<=V and direction*(outside-inside)>0
        # Keep the full bracket. Bound the variation of L on it.
        L=specialize(l)
        j=(lo+hi)//2
        val=evaluate(L,j)
        spread=err+max(j-lo,hi-j)*sum(k*abs(z)*V**(k-1) for k,z in enumerate(L) if k)
        box=128*T*(val-spread)//den,-(-128*T*(val+spread)//den)
        return centers[pos]*V+lo*e*d,centers[pos]*V+hi*e*d,box
    l,m,A=side(-1)
    n,h,S=side(1)
    assert l<m<n<h and 0<S[0]<=S[1]<A[0]<=A[1]
    return A,S


def edges():
    for z in csv.DictReader(read('periods/periods.csv')):
        if z['level']!='zero' or z['fold']!='1':continue
        ends=[]
        for s in ('lo','hi'):
            assert z['attracting_'+s+'_1e7']==z['saddle_'+s+'_1e7']
            ends.append(int(z['attracting_'+s+'_1e7'])*T//10**7)
        yield tuple(int(z['gamma_'+s+'_1e15'])*6400*R//10**15 for s in ('lo','hi')),(tuple(ends),tuple(ends))


def close_points(guard):
    # Compile only the unmodified two-direction enclosure code.
    here=Path(__file__).resolve().parent
    data=runpy.run_path(str(here/'verify.py'))['inputs']()
    with TemporaryDirectory() as tmp:
        base=Path(tmp)
        for n in ('enclose','jets','models','validate','interval','flow'):
            key=('fold-connection/' if n in ('enclose','jets') else 'periodic-fold/')+n+'.hpp'
            (base/(n+'.hpp')).write_bytes(data[key])
        (base/'surface').mkdir()
        for h in ('patch.hpp','bivar.hpp'):
            (base/'surface'/h).write_bytes(data['fold-connection/surface/'+h])
        (base/'separate.cpp').write_bytes((here/'separate.cpp').read_bytes())
        cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra','-I'+str(base)]
        if guard:
            cmd+=['-fsanitize=signed-integer-overflow,shift,integer-divide-by-zero','-fno-sanitize-recover=all']
        gmp=os.environ.get('GMP_PREFIX')
        if gmp:
            cmd+=['-isystem',str(Path(gmp)/'include'),'-L'+str(Path(gmp)/'lib')]
        elif Path('/opt/homebrew/include/gmpxx.h').is_file():
            cmd+=['-isystem','/opt/homebrew/include','-L/opt/homebrew/lib']
        subprocess.run([*cmd,'separate.cpp','-lgmpxx','-lgmp','-o','points'],cwd=base,check=True)
        tables=data['fold-connection/surface/tiles.txt'].splitlines(keepends=True)
        patches=b''.join(tables[i-1] for i in (625,637,691,691))
        lines=subprocess.check_output([str(base/'points')],input=patches,cwd=base).decode('ascii').splitlines()
    assert len(lines)==4
    fixed={}
    for k,line in enumerate(lines):
        z=re.fullmatch(r'(\d) r (\d+\.\d+) T \[(\d+\.\d+), (\d+\.\d+)\] D \[(-?\d+\.\d+), (-?\d+\.\d+)\] PASS',line)
        assert z and int(z.group(1))==k
        r,lo,hi,d0,d1=map(Q,z.groups()[1:])
        assert r>0 and (r*R).denominator==1 and 0<lo<=hi
        assert (d0<=d1<0 if k%2==0 else 0<d0<=d1)
        fixed.setdefault(int(r*R),[]).append((int(lo*T),-(-hi*T//1)))
        print(line)
    assert len(fixed)==2 and all(len(j)==2 and j[0][0]>j[1][1] for j in fixed.values())
    return fixed


def solve(guard):
    fixed=close_points(guard)
    used=set()
    Qmax=1000
    levels=sorted(1700*q*T//m for q in range(1,Qmax+1)
                  for m in range(1,2*q+1) if gcd(m,q)==1 and 1400*m<1700*q<2000*m)
    assert len(set(levels))==len(levels)
    def indices(box):
        return tuple((bisect_left(levels,lo),bisect_right(levels,hi)) for lo,hi in box)
    def count(x,y):
        return tuple(max(0,x0-y1,y0-x1) for (x0,x1),(y0,y1) in zip(x,y))
    (left,L),(right,H)=edges()
    rl=left[1]
    rh=right[0]
    middle=[int(Q(x.split()[1][1:-1])*6400*R) for x in read('periods/stationary.out') if x.strip().startswith('gamma ')]
    keys=[rl,*middle,rh]
    assert len(keys)==4 and all(a<b for a,b in zip(keys,keys[1:]))
    vals=[indices(z) for z in (L,*(sample(r) for r in middle),H)]
    base=[count(l,h) for l,h in zip(vals,vals[1:])]
    assert sum(sum(k) for k in base)==157868
    print('Parameter tags in 10^-18 units of r',*keys)
    print('Initial strict crossings (A,S)',*base)
    steps=skips=fin=loss=deep=0
    digest=sha256()
    def visit(a,b,l,h,depth):
        nonlocal steps,skips,fin,loss,deep
        assert a<b
        total=count(l,h)
        deep=max(deep,depth)
        if min(total):
            for num,den in [(1,2),(1,3),(2,3),(1,4),(3,4)]:
                m=a+(b-a)*num//den
                if not a<m<b:continue
                steps+=1
                try:box=sample(m)
                except Retry:
                    skips+=1
                    continue
                c=indices(box)
                add=tuple(u+v for u,v in zip(count(l,c),count(c,h)))
                if add==total:
                    digest.update(f'{m} {box}\n'.encode())
                    visit(a,m,l,c,depth+1)
                    visit(m,b,c,h,depth+1)
                    return
                skips+=1
            # The full-tile errors can mask a short separating interval.
            for m,box in fixed.items():
                if not a<m<b:continue
                c=indices(box)
                assert m not in used
                assert tuple(u+v for u,v in zip(count(l,c),count(c,h)))==total
                used.add(m)
                digest.update(f'{m} {tuple(box)}\n'.encode())
                visit(a,m,l,c,depth+1)
                visit(m,b,c,h,depth+1)
                return
            raise ValueError(('could not separate',a,b,l,h))
        fin+=max(total)
        loss+=min(total)
    for i in range(3):visit(keys[i],keys[i+1],vals[i],vals[i+1],0)
    assert used==set(fixed) and loss==0 and fin==157868
    print('Upper denominator',Qmax,'trial cuts',steps,'skipped',skips,'maximum depth',deep)
    print('Accepted interior cuts sha256',digest.hexdigest())
    print('PASS distinct exponents',fin)


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--guard'])
    solve(len(sys.argv)==2)
