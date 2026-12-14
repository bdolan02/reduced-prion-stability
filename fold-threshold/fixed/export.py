"""Instrument only the proposal builder. Keep arithmetic and tests unchanged."""
from pathlib import Path
import subprocess,os
from hashlib import sha256
here=Path(__file__).resolve().parent
base=here.parents[1]
def change(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)
def build(folder,phase,transform=None):
    folder.mkdir(exist_ok=True,parents=True)
    upper=base/'upper-strip'
    src=base/('fold-threshold' if phase else 'upper-strip')
    for name in ('exit_check.hpp','peak.hpp'):
        (folder/name).write_bytes((base/'first-loss'/name).read_bytes())
    (folder/'hints.hpp').write_bytes((here/'hints.hpp').read_bytes())
    if phase:
        for name in ('mark.hpp','descent.hpp'):
            (folder/name).write_bytes((src/name).read_bytes())
    x=(src/'advance.hpp').read_text()
    x=change(x,'#include "peak.hpp"','#include "hints.hpp"')
    x=change(x,'    a[0]=(D*h)','    hints::record(h);\n    a[0]=(D*h)')
    (folder/'advance.hpp').write_text(x)
    x=(upper/'dynamic.hpp').read_text()
    x=change(x,'        speed=up(132*a);','        hints::maximum=M;hints::cutoff=z*128;\n        speed=up(132*a);')
    x=change(x,'        return sufficient(b,Y,h)?','        hints::floor_level=b;hints::target=Y;\n        return sufficient(b,Y,h)?')
    (folder/'dynamic.hpp').write_text(x)
    x=(src/'cover.cpp').read_text()
    x=change(x,'        current=t;','        hints::start();current=t;')
    x=change(x,'        if(code){','        if(code){\n            hints::terminal(code);')
    x=change(x,"        tree+=char('0'+axis);","        hints::emit(uint8_t('0'+axis));\n        tree+=char('0'+axis);")
    if phase:
        x=change(x,'try{if(trigger(w,steps))return 11;}catch(Bad&){}','try{if(trigger(w,steps))return 11;}catch(Bad&){}\n                hints::path.clear();')
        x=change(x,'                Box p=w;', '                auto saved=hints::path.size();\n                Box p=w;')
        x=change(x,'                timebound=save;', '                hints::path.resize(saved);\n                timebound=save;')
    x=change(x,'if(argc!=3)return 1;', 'if(argc!=4)return 1;\n    hints::stream=fopen(argv[3],"wb");if(!hints::stream)return 1;')
    x=change(x,'    return cout.good()?0:2;','    return cout.good() && fclose(hints::stream)==0 ? 0:2;')
    (folder/'export.cpp').write_text(x)
    if transform is not None:
        transform(folder)
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-Wall','-Wextra','-std=c++20','-ffp-contract=off','-fno-fast-math','export.cpp','-o','export'],cwd=folder,check=True)
def export(folder,phase,i,j):
    directory=folder/str(phase)
    output=directory/f'{i}{j}.plan'
    data=subprocess.check_output([directory/'export',str(i),str(j),output],stderr=subprocess.PIPE)
    first,tree,last=data.split(b'\n')
    assert last==b''
    source=base/('fold-threshold' if phase else 'upper-strip')
    assert first+b' tree '+sha256(tree).hexdigest().encode()==(source/'cover.txt').read_bytes().splitlines()[i*10+j]
    return output
