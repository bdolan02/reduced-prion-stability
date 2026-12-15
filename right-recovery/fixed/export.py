"""Build an untrusted supplier of suggested durations. Everything is rechecked."""
import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent


def change(data, old, new):
    if data.count(old) != 1:
        raise ValueError(old)
    return data.replace(old, new)


def build(folder, snap):
    folder.mkdir(exist_ok=True, parents=True)
    for item in ('peak.hpp', 'exit_check.hpp', 'mark.hpp', 'descent.hpp'):
        (folder/item).write_bytes(snap[item])
    (folder/'hints.hpp').write_bytes((here/'hints.hpp').read_bytes())
    x = change(snap['advance.hpp'].decode(), '#include "peak.hpp"', '#include "hints.hpp"')
    x = change(x, '    a[0]=(D*h)', '    hints::record(h);\n    a[0]=(D*h)')
    (folder/'advance.hpp').write_text(x)
    x = change(snap['dynamic.hpp'].decode(), '        speed=up(140*a);',
               '        hints::maximum=M;hints::cutoff=z*128;\n        speed=up(140*a);')
    x = change(x, '        return dn(dn(rise*rise)*w)>',
               '        hints::floor_level=b;hints::target=Y;\n        return dn(dn(rise*rise)*w)>')
    x = change(x, '        return Y<fast&&sufficient(b,Y,h)?Y:fast;',
               '''        if(Y<fast&&sufficient(b,Y,h)){
            hints::floor_level=b;hints::target=Y;return Y;
        }
        return fast;''')
    (folder/'dynamic.hpp').write_text(x)
    x = change(snap['cover.cpp'].decode(), 'try{if(trigger(w,steps))return 11;}catch(Bad&){}',
               'try{if(trigger(w,steps))return 11;}catch(Bad&){}\n                hints::path.clear();')
    x = change(x, 'try{if(transfer(w))return 11;}catch(Bad&){}',
               '''auto saved=hints::path.size();
                    try{if(transfer(w))return 11;}catch(Bad&){}
                    hints::path.resize(saved);''')
    x = change(x, '                Box p=w;', '                auto saved=hints::path.size();\n                Box p=w;')
    x = change(x, '                timebound=save;', '                hints::path.resize(saved);\n                timebound=save;')
    (folder/'builder.hpp').write_text(x[:x.index('int main(int argc,')])
    (folder/'suggest.cpp').write_bytes((here/'suggest.cpp').read_bytes())
    for pair in (False, True):
        cmd = [os.environ.get('CXX', 'c++'), '-O3', '-Wall', '-Wextra', '-std=c++20',
               '-ffp-contract=off', '-fno-fast-math']
        if pair:
            cmd.append('-DPAIR_TEST')
        subprocess.run([*cmd, 'suggest.cpp', '-o', 'pair' if pair else 'suggest'], cwd=folder, check=True)
    subprocess.run([os.environ.get('CXX','c++'), '-O3', '-std=c++20', '-Wall', '-Wextra',
                    here/'check.cpp', '-o', 'check'], cwd=folder, check=True)
