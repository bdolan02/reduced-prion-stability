"""Period-level test on the given 693 closed patches, using the existing interval code."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
SURFACE='fold-connection/surface/tiles.txt'
N=693


def require(ok,what):
    if not ok:
        raise ValueError(what)


def inputs():
    expected={'periodic-fold/'+s+'.hpp' for s in ('models','flow','validate','interval')}
    expected.update('fold-connection/'+s+'.hpp' for s in ('jets','enclose','surface/patch','surface/bivar'))
    expected.add(SURFACE)
    data={}
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        h,n=line.split('  ')
        require(n in expected and n not in data,n)
        b=(ROOT/n).read_bytes()
        require(sha256(b).hexdigest()==h,n)
        data[n]=b
    require(set(data)==expected,'pins')
    return data


def build(work,guard=False):
    data=inputs()
    (work/'surface').mkdir()
    for n,b in data.items():
        if n==SURFACE:
            continue
        if n=='fold-connection/jets.hpp':
            # The three-direction shortcut needs r instead of s.
            # Mode 4 keeps both derivatives in the original slots.
            a=b'if constexpr(N>=3)p[3]=T(1);'
            d=b'if constexpr(N==3)g[3]=T(1);\n        if constexpr(N==4)p[3]=T(1);'
            require(b.count(a)==1,n)
            b=b.replace(a,d)
        (work/n.split('/',1)[1]).write_bytes(b)
    for name in ('test.cpp','examples.cpp'):
        (work/name).write_bytes((HERE/name).read_bytes())
    exe=work/'test'
    cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra','-I'+str(work)]
    if guard:
        cmd+=['-fsanitize=signed-integer-overflow,shift,integer-divide-by-zero','-fno-sanitize-recover=all']
    prefix=os.environ.get('GMP_PREFIX')
    if prefix:
        cmd+=['-isystem',str(Path(prefix)/'include'),'-L'+str(Path(prefix)/'lib')]
    elif Path('/opt/homebrew/include/gmpxx.h').is_file():
        cmd+=['-isystem','/opt/homebrew/include','-L/opt/homebrew/lib']
    for program in ('test','examples'):
        subprocess.run([*cmd,program+'.cpp','-lgmpxx','-lgmp','-o',str(work/program)],
                       cwd=work,check=True)
    lines=data[SURFACE].splitlines(keepends=True)
    require(len(lines)==N and all(x.endswith(b'\n') for x in lines),'tiles')
    return exe,lines


def one(exe,line):
    result=subprocess.check_output([exe],input=line,cwd=exe.parent)
    require(result.count(b'\n')==1 and result.endswith(b' PASS\n'),'test result')
    require(result.split()[:5]==line.split()[1:6],'patch')
    return result


def examples(work,lines):
    data=[]
    seeds=(HERE/'seeds.txt').read_bytes().splitlines()
    require(len(seeds)==6,'six seeds')
    for row in seeds:
        cells=row.split()
        require(len(cells)==5,'columns')
        j=int(cells[1])
        require(1<=j<=N,'patch number')
        data.append(cells[1]+b' '+lines[j-1].strip()+b' '+row+b'\n')
    raw=subprocess.check_output([work/'examples'],cwd=work,input=b''.join(data))
    require(len(raw.splitlines())==6 and raw.count(b' PASS\n')==6,'example checks')
    require(raw==(HERE/'examples.txt').read_bytes(),'example transcript')
    print('PASS six inverse solutions',sha256(raw).hexdigest(),flush=True)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,choices=(1,2,3),default=1)
    parser.add_argument('--guard',action='store_true')
    parser.add_argument('--examples-only',action='store_true')
    args=parser.parse_args()
    with TemporaryDirectory() as tmp:
        exe,lines=build(Path(tmp).resolve(),args.guard)
        examples(exe.parent,lines)
        if args.examples_only:
            return
        expected=(HERE/'turns.txt').read_bytes()
        rows=expected.splitlines(keepends=True)
        require(len(rows)==N,'transcript length')
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for index,result in enumerate(pool.map(lambda line:one(exe,line),lines)):
                require(result==rows[index],index+1)
                if (index+1)%20==0:
                    print('Checked',index+1,'of',N,flush=True)
        print('PASS',N,'period tests',expected.count(b' J '),'curvature tests')
        print('SHA256',sha256(expected).hexdigest())


if __name__=='__main__':
    main()
