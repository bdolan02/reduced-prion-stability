"""Verify the entire interval between the two previously counted end regions."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory, TemporaryFile
import runpy
import subprocess
import sys

HERE=Path(__file__).resolve().parent
base=('N','P','B','L1','L2','U1','U2')
middle=tuple(str(k)+str(i) for i in range(245) for k in range(3))
roots=base+middle
build=runpy.run_path(str(HERE/'build.py'))['build']
LIMIT=2048


def check(b,tag):
    if not b:
        raise ValueError(tag)


def geometry(root,tree):
    """Every internal node splits one full closed box into both halves."""
    check(root in roots and 0<len(tree)<10000000,'tree')
    pieces={}
    def read(i,path):
        check(i<len(tree) and len(path)<=56,'tree shape')
        k=tree[i]
        if k in b'012':
            side=2*(k-48)
            mid,lvl=read(i+1,path+chr(97+side))
            end,other=read(mid,path+chr(98+side))
            return end,max(lvl,other)
        check(65<=k<=84,'tree label')
        return i+1,len(path)
    end,depth=read(0,'')
    check(end==len(tree),'end')
    def cut(i,j,p):
        if j-i<=2*LIMIT-1:
            check((root,p) not in pieces,'path')
            pieces[root,p]=tree[i:j]
        else:
            side=2*(tree[i]-48)
            check(side in (0,2,4),'cut axis')
            mid,_=read(i+1,p+'a')
            check(i+1<mid<j,'cut position')
            cut(i+1,mid,p+chr(97+side))
            cut(mid,j,p+chr(98+side))
    cut(0,end,'')
    return pieces,depth


def coverage(jobs,expected):
    check(set(root for root,path in jobs)==set(expected),'all roots')
    for root in expected:
        paths={p for r,p in jobs if r==root}
        check(paths and all(len(p)<=56 and set(p)<=set('abcdef') for p in paths),'prefixes')
        while paths!={''}:
            prefix=max(paths,key=lambda x:(len(x),x))[:-1]
            siblings={p for p in paths if p.startswith(prefix)}
            check(siblings in [{prefix+i,prefix+j} for i,j in ('ab','cd','ef')],'siblings')
            paths.difference_update(siblings)
            paths.add(prefix)


def parse(job,tree,data):
    r,p=job
    items=data.decode('ascii').split()
    check(len(items)==30 and items[:3]==['PASS',r,p or '-'],job)
    check(items[3:10:2]==['leaves','steps','depth','codes'],job)
    count,steps,depth=map(int,items[4:9:2])
    hist=list(map(int,items[10:]))
    check(count==sum(hist) and count>0 and count*2-1==len(tree),job)
    check(len(p)<=depth<=56 and 0<=steps<=count*2000,job)
    check(hist==[tree.count(n) for n in range(65,85)],job)
    return count,steps,depth,hist


def replay(work,job,tree):
    r,p=job
    with TemporaryFile() as stream:
        stream.write(tree)
        stream.seek(0)
        with subprocess.Popen([work/'suggest',r,p],cwd=work,stdin=stream,stdout=subprocess.PIPE) as proc:
            try:
                q=subprocess.run([work/'check',r,p],cwd=work,stdin=proc.stdout,stdout=subprocess.PIPE)
            finally:
                proc.stdout.close()
            proc.wait()
            q.check_returncode()
            check(proc.returncode==0,job)
    parse(job,tree,q.stdout)
    return q.stdout


def make_table(trees,parts,results,selected=roots):
    check(set(trees)==set(selected) and parts.keys()==results.keys(),'completion')
    coverage(parts,selected)
    lines=[]
    for r in selected:
        tree=trees[r]
        want,maximum=geometry(r,tree)
        check(want=={k:a for k,a in parts.items() if k[0]==r},'subtrees')
        z=[parse(job,t,results[job]) for job,t in want.items()]
        leaves=sum(v[0] for v in z)
        steps=sum(v[1] for v in z)
        depth=max(v[2] for v in z)
        hist=[sum(v[3][k] for v in z) for k in range(20)]
        check(2*leaves-1==len(tree) and maximum==depth and sum(hist)==leaves,r)
        check(hist==[tree.count(n) for n in range(65,85)],r)
        lines.append(f'PASS {r} leaves {leaves} steps {steps} depth {depth} codes '
                     +' '.join(map(str,hist))+' tree '+sha256(tree).hexdigest()+'\n')
    return ''.join(lines).encode()


def scope_names(scope):
    if scope=='central':
        return middle
    if scope=='ends':
        return base[3:]
    if scope=='outer':
        return ('B',)
    if scope=='maxima':
        return ('N','P')
    if scope!='all':
        raise ValueError(scope)
    return roots


def catalog():
    data=(HERE/'cover.txt').read_bytes()
    lines=data.splitlines(keepends=True)
    check(len(lines)==len(roots),'row count')
    table=dict(zip(roots,lines))
    for r,row in table.items():
        check(row.startswith(('PASS '+r+' leaves ').encode()),r+' name')
    return table


def run(work,parallel,scope,saved,guard):
    build(work,guard)
    selected=scope_names(scope)
    table=catalog()
    expected=b''.join(table[r] for r in selected)
    trees={}
    parts={}
    if saved is not None:
        supplied=saved.read_bytes().splitlines()
        check(len(supplied)==len(roots),'saved count')
        cache=dict(zip(roots,supplied))
    def create(r):
        if saved is None:
            tree=subprocess.check_output([work/'suggest',r],cwd=work)
        else:
            tree=cache[r]
        check(sha256(tree).hexdigest().encode()==table[r].split()[-1],r+' tree')
        return tree
    with ThreadPoolExecutor(max_workers=parallel) as pool:
        for i,(r,tree) in enumerate(zip(selected,pool.map(create,selected)),1):
            trees[r]=tree
            pieces,depth=geometry(r,tree)
            parts.update(pieces)
            if i%50==0 or r in base or i==len(selected):
                print('Prepared',i,'of',len(selected),'domains,',len(parts),'pieces',flush=True)
    coverage(parts,selected)
    results={}
    jobs=sorted(parts,key=lambda job:-len(parts[job]))
    def one(job):
        return replay(work,job,parts[job])
    with ThreadPoolExecutor(max_workers=parallel) as pool:
        for job,row in zip(jobs,pool.map(one,jobs)):
            results[job]=row
            if len(results)%10==0 or len(results)==len(jobs):
                print('Checked',len(results),'of',len(jobs),*job,flush=True)
    actual=make_table(trees,parts,results,selected)
    check(actual==expected,'transcript')
    rows=[v.split() for v in actual.splitlines()]
    print('PASS',len(rows),'domains',sum(int(v[3]) for v in rows),
          'terminal boxes',sum(int(v[5]) for v in rows),'steps')
    print('SHA256',sha256(actual).hexdigest())


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,choices=range(1,9),default=1)
    parser.add_argument('--scope',choices=('all','central','ends','outer','maxima'),default='all')
    parser.add_argument('--saved',type=Path,help='optional ordered file of untrusted preorder trees')
    parser.add_argument('--guard',action='store_true',help='additional compiler checks')
    args=parser.parse_args()
    with TemporaryDirectory() as d:
        run(Path(d).resolve(),args.jobs,args.scope,args.saved,args.guard)
