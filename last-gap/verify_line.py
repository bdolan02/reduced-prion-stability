"""Reproduce the computations for the full gamma line, or one named part.
Use --stage all for the full route. The default quick stage does no orbit integration.
In the offline kit --saved uses the designated 40 subdivision trees.
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
import os
import runpy
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
STAGES=('quick','lower','connection','right','longer','high','observables')
PY=[sys.executable,'-I','-B']


def check(ok,label):
    if not ok:
        raise ValueError(label)


def integrity():
    seen={}
    for name,count in [('last-gap/earlier.sha256',254),('fold-connection/SHA256SUMS',62),
                       ('right-recovery/SHA256SUMS',98),('longer-recovery/SHA256SUMS',10),
                       ('last-gap/SHA256SUMS',29),('observables/SHA256SUMS',11)]:
        lines=(ROOT/name).read_bytes()
        entries=lines.decode('ascii').splitlines()
        check(len(entries)==count,name)
        if name.endswith('SHA256SUMS'):
            check(name not in seen,name)
            seen[name]=sha256(lines).hexdigest()
        for line in entries:
            h,f=line.split('  ')
            p=PurePosixPath(f)
            check(not p.is_absolute() and p.as_posix()==f and '..' not in p.parts and f not in seen,f)
            check(not (ROOT/f).is_symlink() and sha256((ROOT/f).read_bytes()).hexdigest()==h,f)
            if name.endswith('SHA256SUMS'):
                check(f.startswith(name.split('/')[0]+'/'),f)
            seen[f]=h
    check(len(seen)==469,'line inventory')
    print('PASS inventory',len(seen),'files',flush=True)
    return seen


def call(file,*args,expect=None):
    print('Running',file,*args,flush=True)
    cmd=[*PY,ROOT/file,*args]
    if expect is None:
        subprocess.run(cmd,cwd=ROOT,check=True)
    else:
        data=subprocess.check_output(cmd,cwd=ROOT)
        check(data==(ROOT/expect).read_bytes(),expect)
        print('PASS',expect,flush=True)


def quick():
    # Exact order of the joins, including both endpoint uncertainty cubes.
    d=Q(1,10**22)
    def endpoint(path):
        r=Q((ROOT/path).read_text().split()[-1])
        return (r-d)/6400,(r+d)/6400
    l,h=endpoint('periodic-fold/seeds/fold.txt')
    u,v=endpoint('right-recovery/right.txt')
    check(0<l<h<Q(67897,81920000)<Q(1,640)<Q(10907,5120000)<u<v<Q(171,80000),
          'fold ordering')
    check([40000*x for x in (Q(171,80000),Q(1,400),Q(1,20))]==[Q(171,2),100,2000],
          'closed joins')
    a,b,s=Q(1,16384),Q(1,8404992),Q(256,513)
    check(a/b==513 and a+b==514*b and b<Q(1,2**23) and 0<s<Q(1,2),
          'rate region')
    print('PASS fold ordering, joins and strict rate inequalities',flush=True)
    for tag in ('large','polynomial','incidence','region','short_region','relaxation'):
        call('right-recovery/'+tag+'.py','--check')
    call('right-recovery/window.py',expect='right-recovery/window.txt')
    call('right-recovery/trap19.py','--extended',expect='right-recovery/extended.out')
    for directory,stem in [('longer-recovery','identities'),('last-gap','bounds'),
                           ('last-gap','traps'),('last-gap','profiles'),('observables','minors')]:
        f=directory+'/'+stem
        call(f+'.py',expect=f+'.txt')
    call('last-gap/figure.py',expect='last-gap/classification.svg')


def saved_maxima(scope,jobs):
    """Use the same complete prefix verification, in reverse lexicographic order."""
    sub=ROOT/scope
    v=runpy.run_path(str(sub/'verify.py'))
    expected=('N','P') if scope=='longer-recovery' else tuple(a+b for a in 'NP' for b in '1234')
    check(v['roots']==expected,'roots')
    data=(sub/'cover.txt').read_bytes()
    table=data.decode('ascii').splitlines()
    check(len(table)==len(expected),'rows')
    trees={}
    parts={}
    for r,line in zip(expected,table):
        tree=(ROOT/'extra-trees'/scope/(r+'.tree')).read_bytes()
        check(line.split()[:2]==['PASS',r] and line.split()[-1]==sha256(tree).hexdigest(),r)
        trees[r]=tree
        pieces,depth=v['geometry'](r,tree)
        check(parts.keys().isdisjoint(pieces.keys()),'duplicate')
        parts.update(pieces)
        print('Read',r,len(pieces),'pieces, depth',depth,flush=True)
    v['coverage'](parts,expected)
    results={}
    schedule=sorted(parts,reverse=True)
    with TemporaryDirectory() as tmp:
        work=Path(tmp).resolve()
        v['build'](work)
        def one(job):
            return v['replay'](work,job,parts[job])
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for job,row in zip(schedule,pool.map(one,schedule)):
                results[job]=row
                print('Rechecked',len(results),'of',len(parts),*job,flush=True)
    actual=v['make_table'](trees,parts,results)
    check(data==actual==(sub/'cover.txt').read_bytes(),'complete transcript')
    print(actual.decode('ascii'),end='')
    print('PASS fresh verification of',scope,flush=True)


def stage(which,jobs,saved):
    workers=['--jobs',str(jobs)]
    gmp=['--gmp-prefix',os.environ['GMP_PREFIX']] if os.environ.get('GMP_PREFIX') else []
    print('Starting stage',which,flush=True)
    if which=='quick':
        quick()
    elif which=='lower':
        call('fold-threshold/verify_all.py','--route','integer',*workers)
    elif which=='connection':
        call('fold-connection/verify.py','--scope','all',*workers)
    elif which=='right':
        with TemporaryDirectory() as tmp:
            trees=ROOT/'trees' if saved else Path(tmp).resolve()/'trees'
            options=['--scope','local'] if saved else ['--scope','all','--save-trees',trees]
            call('right-recovery/verify.py','--with-window',*gmp,*workers,*options)
            call('right-recovery/fixed/verify.py','--trees',trees,*workers)
    elif which in ('longer','high'):
        folder='longer-recovery' if which=='longer' else 'last-gap'
        if saved:
            saved_maxima(folder,jobs)
        else:
            call(folder+'/verify.py',*workers)
    elif which=='observables':
        call('observables/verify.py',*gmp)
        call('observables/graph.py',*gmp,expect='observables/graph.txt')
    else:
        raise ValueError(which)
    print('PASS stage',which,flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--stage',choices=STAGES+('all',),default='quick')
    parser.add_argument('--jobs',type=int,choices=(1,2,3),default=1)
    parser.add_argument('--saved',action='store_true',help='Use proposed subdivisions from the offline kit')
    args=parser.parse_args()
    if os.environ.get('GMP_PREFIX'):
        os.environ['GMP_PREFIX']=str(Path(os.environ['GMP_PREFIX']).resolve())
    if args.saved:
        for name in ('trees','extra-trees'):
            check((ROOT/name).is_dir(),'missing saved data in '+name)
    start=integrity()
    for label in STAGES if args.stage=='all' else (args.stage,):
        stage(label,args.jobs,args.saved)
    check(start==integrity(),'changed input')
    print('PASS selected computations',args.stage,flush=True)
    if args.stage!='all':
        print('The selected stage alone does not verify the entire line.')


if __name__=='__main__':
    main()
