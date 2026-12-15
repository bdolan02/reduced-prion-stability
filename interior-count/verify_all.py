"""Check the classification. Use --stage all for every calculation.
With the offline package --saved reuses proposed subdivisions, never checked output.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path, PurePosixPath
import os
import re
import runpy
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
PY=[sys.executable,'-I','-B']
STAGES=('quick','line','witness','local','global','periods','profiles')
SAVED=ROOT/'interior-trees.txt'


def require(ok,what):
    if not ok:
        raise ValueError(what)


def inventory():
    prior=runpy.run_path(str(ROOT/'last-gap'/'verify_line.py'))
    entries=prior['integrity']()
    for folder,count in (('witness-count',17),('fold-seams',5),('interior-count',23),('period-fibers',16),('period-paths',5)):
        name=folder+'/SHA256SUMS'
        data=(ROOT/name).read_bytes()
        files=data.decode('ascii').splitlines()
        require(len(files)==count and not (ROOT/name).is_symlink(),folder+' manifest')
        require(name not in entries,name)
        entries[name]=sha256(data).hexdigest()
        for line in files:
            digest,f=line.split('  ')
            p=PurePosixPath(f)
            require(p.as_posix()==f and f.startswith(folder+'/') and '..' not in p.parts,f)
            require(f not in entries and not (ROOT/f).is_symlink(),f)
            require(sha256((ROOT/f).read_bytes()).hexdigest()==digest,f)
            entries[f]=digest
    require(len(entries)==540,'inventory size')
    print('PASS joined inventory',len(entries),'files',flush=True)
    return entries


def run(name,*args,expect=None):
    print('Running',name,*args,flush=True)
    cmd=[*PY,ROOT/name,*args]
    if expect:
        data=subprocess.check_output(cmd,cwd=ROOT)
        require(data==(ROOT/expect).read_bytes(),expect)
        print('PASS',expect,flush=True)
    else:
        subprocess.run(cmd,cwd=ROOT,check=True)


def period_table():
    v=runpy.run_path(str(ROOT/'period-fibers/verify.py'))
    tiles=v['inputs']()[v['SURFACE']].splitlines()
    table=(ROOT/'period-fibers/turns.txt').read_bytes().splitlines()
    require(len(tiles)==len(table)==693,'period rows')
    fmt=r'([a-zA-Z_]+) \[(-?\d+\.\d{8}), (-?\d+\.\d{8})\]'
    count=0
    left=[]
    right=[]
    for i,(patch,row) in enumerate(zip(tiles,table),1):
        head=b' '.join(patch.split()[1:6])+b' '
        require(row.startswith(head) and row.endswith(b' PASS'),i)
        rest=row[len(head):-5].decode('ascii')
        require(re.fullmatch(fmt+'(?: '+fmt+'){0,5}',rest),i)
        a=re.findall(fmt,rest)
        labels=[x[0] for x in a]
        require(labels in (['K'],['K','C','J','J_L','lower','upper']),i)
        ranges=[(Q(l),Q(h)) for _,l,h in a]
        require(all(l<=h for l,h in ranges),i)
        if len(a)==1:
            lo,hi=ranges[0]
            require(lo>0 or hi<0,i)
        else:
            count+=1
            k,c,j,m,low,high=ranges
            require(k[0]<=0<=k[1] and c[1]<0 and j[0]>0 and m[1]<0,i)
            require(min(low[0],high[0])>0,i)
            left.append((low[0]/j[1],i))
            right.append((high[0]/j[1],i))
    require(count==49,'critical tiles')
    require(min(left)==(Q(76849951,72363265),195),'lower minimum')
    require(min(right)==(Q(3500624,17591141),673),'upper minimum')
    require(min(left)[0]>Q(106,100) and min(right)[0]>Q(19,100),'slope bounds')
    data=(ROOT/'fold-connection/periods/stationary.out').read_bytes()
    require(sha256(data).hexdigest()=='c6953fd21274cc5b9e0fa02f45e4d75c7ad5ce520bb92f6688437c32ce47d987','period endpoints')
    longest=data.decode('ascii').split('Longest tile ')
    require(len(longest)==2,'longest cycle')
    def endpoint(label):
        m=re.findall(r'^  '+label+r' \[([0-9.]+), ([0-9.]+)\]$',longest[1],re.M)
        require(len(m)==1,label)
        lo,hi=map(Q,m[0])
        require(0<lo<hi,label)
        return lo,hi
    require(6400*endpoint('gamma')[1]<Q(1311,100),'rightmost period extremum')
    require(endpoint('period')[0]/128>Q(1498,100),'largest period')
    require(Q(103,100)*Q(1498,1311)>Q(7,6),'relative separation')
    print('PASS strict slope and relative separation of the extrema',flush=True)
    print('PASS period transcript structure',len(tiles),'tiles',count,'curvature tests',flush=True)
    run('period-fibers/sampling.py',expect='period-fibers/sampling.txt')
    run('period-fibers/figure.py',expect='period-fibers/count.svg')


def quick(saved):
    q0=Q(67897,2048)
    q1=Q(10907,128)
    require(q0/40000==Q(67897,81920000),'left join')
    require(q1/40000==Q(10907,5120000),'right join')
    require(q0<Q(133,4)<Q(31999,512)<Q(32001,512)<Q(2717,32)<q1,'central joins')
    for f in ('bounds','geometry'):
        run('interior-count/'+f+'.py',expect='interior-count/'+f+'.txt')
    for f in ('inputs.sha256','local/inputs.sha256'):
        for line in (HERE/f).read_text().splitlines():
            h,name=line.split('  ')
            require(sha256((ROOT/name).read_bytes()).hexdigest()==h,name)
    v=runpy.run_path(str(HERE/'verify.py'))
    tbl=v['catalog']()
    require(len(tbl)==742,'roots')
    counts=[0]*20
    total=steps=0
    if saved:
        trees=SAVED.read_bytes().splitlines()
        require(len(trees)==len(tbl),'ordered proposal count')
    for i,(key,line) in enumerate(tbl.items()):
        cells=line.split()
        require(len(cells)==31 and cells[-2]==b'tree' and cells[2:9:2]==[b'leaves',b'steps',b'depth',b'codes'],key)
        leaves,moves,depth=map(int,cells[3:8:2])
        hist=list(map(int,cells[9:-2]))
        require(leaves==sum(hist)>0 and min(hist)>=0 and 0<=moves<=2000*leaves and 0<=depth<=56,key)
        allowed=(b'ABCDEFGHIJKLMO' if key in ('N','P') else b'MP' if key=='B'
                 else b'NPQ' if key[0]=='0' else b'MOP' if key[-1]=='1' and key[0] in 'LU'
                 else b'MOPRST' if key[0] in 'LU' else b'MOP' if key[0]=='1'
                 else b'MNOPQRST')
        require(all(i+65 in allowed or n==0 for i,n in enumerate(hist)),key+' codes')
        if saved:
            tree=trees[i]
            require(sha256(tree).hexdigest().encode()==cells[-1],key+' hash')
            require(len(tree)==2*leaves-1,key+' size')
            require(hist==[tree.count(j) for j in range(65,85)],key+' counts')
            pieces,actual=v['geometry'](key,tree)
            require(depth==actual,key+' depth')
            v['coverage'](pieces,(key,))
        total+=leaves
        steps+=moves
        counts=[j+k for j,k in zip(counts,hist)]
    require(total==sum(counts),'total')
    period_table()
    run('period-paths/verify.py','--screen')
    print('PASS transcript structure',len(tbl),'domains',total,'terminal boxes',steps,'steps',flush=True)
    print('This check does not itself propagate any trajectories.',flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,choices=(1,2,3),default=1)
    p.add_argument('--stage',choices=STAGES+('all',),default='quick')
    p.add_argument('--guard',action='store_true',help='instrument the new integer and period checks')
    p.add_argument('--saved',action='store_true',help='use trees from the offline kit')
    args=p.parse_args()
    if os.environ.get('GMP_PREFIX'):
        os.environ['GMP_PREFIX']=str(Path(os.environ['GMP_PREFIX']).resolve())
    initial=inventory()
    selected=STAGES if args.stage=='all' else (args.stage,)
    jobs=['--jobs',str(args.jobs)]
    if 'quick' in selected:
        quick(args.saved)
        if 'line' not in selected:
            run('last-gap/verify_line.py')
    if 'line' in selected:
        saved=['--saved'] if args.saved else []
        run('last-gap/verify_line.py','--stage','all',*jobs,*saved)
    if 'witness' in selected:
        run('witness-count/verify_all.py',*jobs)
    if 'local' in selected:
        run('fold-seams/verify.py',expect='fold-seams/bridge.txt')
        run('interior-count/local/charts.py','--progress',expect='interior-count/local/charts.txt')
    if 'global' in selected:
        extra=['--saved',SAVED] if args.saved else []
        if args.guard:
            extra.append('--guard')
        run('interior-count/verify.py',*jobs,*extra)
    if 'periods' in selected:
        guard=['--guard'] if args.guard else []
        run('period-fibers/separate.py',*guard,expect='period-fibers/separate.txt')
        run('period-fibers/verify.py',*jobs,*guard)
    if 'profiles' in selected:
        guard=['--guard'] if args.guard else []
        run('period-paths/verify.py',*jobs,*guard)
    require(inventory()==initial,'changed proof inputs')
    print('PASS',args.stage,'and unchanged inputs')


if __name__=='__main__':
    main()
