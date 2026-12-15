"""Verify the local return calculations with inherited GMP headers."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

HERE=Path(__file__).resolve().parent
HEADERS=(
    'periodic-fold/interval.hpp',
    'periodic-fold/flow.hpp',
    'periodic-fold/validate.hpp',
    'periodic-fold/models.hpp',
    'first-loss/passage/model3.hpp',
    'right-recovery/section.hpp',
)
UNIT=10**9


def require(test,message):
    if not test:
        raise ValueError(message)


def integers(path,n):
    data=[]
    for i,row in enumerate(path.read_text(encoding='ascii').splitlines(),1):
        values=tuple(map(int,row.split()))
        require(len(values)==n and all(abs(x)<100*UNIT for x in values),(path.name,i))
        data.append(values)
    return data


def endpoint(row,j,t):
    # Coordinates (H,y,k,h,v) at the common endpoint, in physical units.
    a,b,c,d,e,f,k,m,h,v=(Q(x,UNIT) for x in row[j:j+10])
    return a+t*b+c,d+t*e+f,k+t*m,h,v


def includes(src,dst):
    # Is the 93% box of src strictly inside dst, in the common physical section?
    H,y,k,h,v=src
    X,Y,K,U,V=dst
    radius=Q(93,100)
    return (abs(H-X)+radius*h<U and
            abs(y-Y-K*(H-X))+radius*(v+abs(k-K)*h)<V)


def read_tables():
    rows=integers(HERE.parent/'rows.txt',24)
    guesses=integers(HERE/'times.txt',20)
    require(len(rows)==len(guesses)==245,'table lengths')
    require(rows[0][0]==33250000000 and rows[-1][1]==84906250000,'span')
    for i,r in enumerate(rows):
        require(r[0]<r[1] and r[10]>0 and r[11]>0 and 0<r[20]<r[22]
                and 0<r[23]<r[21],('domain',i))
        if i:
            prev=rows[i-1]
            require(prev[1]==r[0],('slab boundary',i))
            for j in (2,12):
                x=endpoint(prev,j,1)
                y=endpoint(r,j,-1)
                require(includes(x,y) or includes(y,x),('overlap',i,j))
    return rows,guesses


def compile_one(work,root,gmp):
    lines=(HERE/'inputs.sha256').read_text().splitlines()
    require(len(lines)==len(HEADERS),'pins')
    for name,line in zip(HEADERS,lines):
        src=(root/name).read_bytes()
        require(sha256(src).hexdigest()+'  '+name==line,name)
        (work/Path(name).name).write_bytes(src)
    (work/'charts.cpp').write_bytes((HERE/'charts.cpp').read_bytes())
    cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra']
    if gmp:
        p=Path(gmp).resolve()
        cmd+=['-isystem',str(p/'include'),'-L'+str(p/'lib')]
    cmd+=['charts.cpp','-lgmpxx','-lgmp','-o','charts']
    subprocess.run(cmd,cwd=work,check=True)


def run(root,gmp,progress):
    rows,times=read_tables()
    expected=(HERE/'charts.txt').read_bytes()
    result=bytearray()
    with TemporaryDirectory() as td:
        work=Path(td).resolve()
        compile_one(work,root,gmp)
        for i,(r,t) in enumerate(zip(rows,times),1):
            values=(' '.join(map(str,r+t))+'\n').encode()
            chunk=subprocess.check_output([work/'charts'],input=values,cwd=work)
            result.extend(chunk)
            if progress and (i%10==0 or i==len(rows)):
                print('Checked',i,'of',len(rows),'parameter intervals',file=sys.stderr,flush=True)
    require(bytes(result)==expected,'local return transcript')
    sys.stdout.buffer.write(result)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=HERE.parent.parent)
    parser.add_argument('--gmp-prefix',type=Path,default=os.environ.get('GMP_PREFIX') or None)
    parser.add_argument('--progress',action='store_true')
    args=parser.parse_args()
    run(args.root.resolve(),args.gmp_prefix,args.progress)
