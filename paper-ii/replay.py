"""Rebuild the phase calculations using a pinned public source tree."""
from __future__ import annotations
import argparse, os, subprocess, sys, tempfile, time
from pathlib import Path
from hashlib import sha256

HERE = Path(__file__).resolve().parent
REF = HERE / 'results'
PARTS = ['seed','charts','phase','bends','edges','grazing','constants','history','quiet','horizon','earliest','flight','windows','latest','sample','example']
EXTRA={f'{name}{n}':(name,n) for n in (7,8,9) for name in ('earliest','horizon')}
PARTS+=list(EXTRA)+['aseed','attractor','lag','outer','core','tangent']

FAMILIES={f'{kind}{n}{k}':(kind,n,k) for n in (7,8,9) for k in (1,2) for kind in ('prefix','extension')}
PARTS+=list(FAMILIES)+['returns','rotation']

def pin(base):
    names=[]
    for line in (HERE/'inputs/baseline.sha256').read_text().splitlines():
        digest, filename=line.split('  ')
        if sha256((base/filename).read_bytes()).hexdigest()!=digest:
            raise ValueError('unexpected public source '+filename)
        names.append(filename)
    if len(names)!=33 or len(set(names))!=len(names):raise ValueError('pin list')
    print('PASS public dependency pins',len(names),flush=True)

def compare(name, result, out):
    where=(out if out else REF)/(name+'.out')
    if out:
        with where.open('xb') as f:f.write(result)
    elif where.read_bytes()!=result:
        raise RuntimeError('different transcript '+name+' actual SHA256 '+sha256(result).hexdigest())
    print('SAVED' if out else 'MATCH',name,sha256(result).hexdigest(),flush=True)

def build(base,w,name):
    cc=[os.environ.get('CXX','c++'),'-std=c++20','-O3','-Wall','-Wextra',
        '-I',str(base/'periodic-fold'),'-I',str(base/'first-loss/passage')]
    if os.environ.get('GMP_PREFIX'):
        g=Path(os.environ['GMP_PREFIX']).resolve()
        cc+=['-isystem',str(g/'include'),'-L'+str(g/'lib')]
    family,cap=EXTRA.get(name,(name,6))
    if name in FAMILIES:family=FAMILIES[name][0]
    if cap!=6:cc+=['-DGAP_CAP='+str(cap)]
    src=base/'periodic-fold/verify.cpp' if name in ('seed','aseed') else HERE/(family+'.cpp')
    subprocess.run(cc+[str(src),'-lgmpxx','-lgmp','-o',str(w/name)],check=True,cwd=w)

def run(a,w,name):
    base=a.base
    py=[sys.executable,'-I','-B']
    if name=='charts':
        cmd=py+[HERE/'charts.py',base]
    elif name=='history':
        cmd=py+[HERE/'history.py','--base',base]
        if not a.search:cmd+=['--trees',HERE/'inputs/trees']
    elif name in ('windows','rotation'):
        cmd=py+[HERE/(name+'.py')]
    elif name=='constants':
        cmd=py+[HERE/'review/analytic/constants.py']
    else:
        build(base,w,name)
        cmd=[w/name,base/'periodic-fold/seeds/return.txt']
        if name in FAMILIES:
            tag,n,k=FAMILIES[name]
            if tag=='prefix':
                cmd.extend([str(n),str(k)])
            else:
                anchor=REF/f'prefix{n}{k}.out'
                if a.record and (a.record/anchor.name).exists():anchor=a.record/anchor.name
                cmd=[w/name,base/'periodic-fold/seeds/start.txt',str(n),str(k),anchor]
        if name=='returns':cmd+=[base/'periodic-fold/seeds/start.txt']
        if name=='seed':cmd+=['3','600','56','46']
        if name=='aseed':cmd=[w/name,base/'periodic-fold/seeds/start.txt','3','720','56','46']
        if name=='lag':cmd=[w/name,base/'periodic-fold/seeds/start.txt']
        if name in ('core','tangent'):cmd+=[base/'periodic-fold/seeds/start.txt']
        if name in ('edges','latest'):cmd+=[HERE/'inputs/edges.csv']
    result=subprocess.check_output(cmd,cwd=w)
    if b'PASS' not in result:raise ValueError('missing success '+name)
    if name=='quiet' and result.count(b'PASS all-time root')!=8:raise ValueError('incomplete tail checks')
    if name=='history' and result.count(b' leaves ')!=6:raise ValueError('incomplete cover')
    if name.startswith('horizon') and b'PASS whole cycle' not in result:raise ValueError('partial cycle')
    if name=='latest' and (result.count(b'PASS lower edge later')!=4 or result.count(b'PASS first ')!=8):raise ValueError('late contacts')
    if name=='example' and (result.count(b'curve ')!=1600 or result.count(b'zoom ')!=162):raise ValueError('sample count')
    if name=='outer' and result.count(b'PASS annuli')!=2:raise ValueError('partial outer')
    if name=='core' and result.count(b'PASS core')!=2:raise ValueError('partial core')
    if name=='tangent' and result.count(b'PASS both lag derivatives')!=2:raise ValueError('partial tangent')
    if name in FAMILIES:
        tag,n,k=FAMILIES[name]
        verb='prefix' if tag=='prefix' else 'continuous phase test'
        if not result.endswith(f'PASS {verb} {n} {k}\n'.encode()):raise ValueError('partial family')
        if tag=='extension' and result.count(b' exponent ')!=11:raise ValueError('partial strips')
    compare(name,result,a.record)

def main():
    if not __debug__: raise RuntimeError("enable assertions")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,default=HERE.parent)
    p.add_argument('--parts',nargs='+',choices=PARTS,default=PARTS)
    p.add_argument('--search',action='store_true',help='regenerate all six untrusted trees too')
    p.add_argument('--record',type=Path,help='create new result files instead of comparing, refuses overwrites')
    a=p.parse_args()
    a.base=a.base.resolve()
    os.umask(0o077)
    if a.record:
        a.record=a.record.resolve()
        a.record.mkdir(exist_ok=True)
    pin(a.base)
    with tempfile.TemporaryDirectory() as td:
        w=Path(td)
        for name in a.parts:
            t=time.monotonic()
            print('start',name,flush=True)
            run(a,w,name)
            print('seconds',name,round(time.monotonic()-t,2),flush=True)
    print('PASS',len(a.parts),'parts,', 'recorded' if a.record else 'compared')
if __name__=='__main__':main()
