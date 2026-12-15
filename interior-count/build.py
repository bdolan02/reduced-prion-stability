"""Assemble the untrusted search and the independent integer checker."""
from hashlib import sha256
from pathlib import Path
import os
import subprocess
here=Path(__file__).resolve().parent
root=here.parent


def change(data,a,b):
    if data.count(a)!=1:
        raise ValueError(a)
    return data.replace(a,b)


def stage(work):
    rows=(here/'inputs.sha256').read_text().splitlines()
    names=[]
    for row in rows:
        expected,name=row.split('  ')
        data=(root/name).read_bytes()
        if sha256(data).hexdigest()!=expected:
            raise RuntimeError(name)
        short=Path(name).name
        if short in names:
            raise ValueError(short)
        names.append(short)
        (work/short).write_bytes(data)
    # Both edits below affect proposals only. The integer code imports rules.hpp.
    code=(work/'advance.hpp').read_text()
    code=change(code,'204*g*(width+.5)','207*g*(width+.5)')
    code=change(code,'gamma<.00214','gamma<.002501')
    code=change(code,'w={w.x+x,w.H+v,w.y+y};',
                'suggest_time(h,w);w={w.x+x,w.H+v,w.y+y};')
    code=change(code,'.00213<','.000825<')
    (work/'advance.hpp').write_text(code)
    code=(work/'dynamic.hpp').read_text()
    code=change(code,'a<.00214','a<.002501')
    code=change(code,'return dn(dn(rise*rise)*w)>up(cost*cost)?Y:1;',
                'hints::floor_level=b;return dn(dn(rise*rise)*w)>up(cost*cost)?Y:1;')
    code=change(code,'return Y<fast&&sufficient(b,Y,h)?Y:fast;',
                'if(Y<fast&&sufficient(b,Y,h)){hints::floor_level=b;return Y;}return fast;')
    code=change(code,'double b=goal(H);','double b=goal(H);hints::target=b;')
    code=change(code,'.00213<','.000825<')
    (work/'dynamic.hpp').write_text(code)


def compile_one(work,name,guard=False):
    cmd=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-fno-fast-math',
         '-ffp-contract=off',str(work/(name+'.cpp')),'-o',str(work/name)]
    if guard and name=='check':
        cmd[1:1]=['-fsanitize=signed-integer-overflow,shift,integer-divide-by-zero',
                  '-fno-sanitize-recover=all']
    subprocess.run(cmd,check=True,cwd=work)


def build(work,guard=False):
    stage(work)
    for table in ('rows.txt','strips.txt'):
        (work/table).write_bytes((here/table).read_bytes())
    for name in ('suggest','check'):
        (work/(name+'.cpp')).write_bytes((here/(name+'.cpp')).read_bytes())
        compile_one(work,name,guard)
