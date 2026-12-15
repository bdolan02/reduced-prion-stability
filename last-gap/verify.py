"""Integer verification of all eight maximum rectangles."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory, TemporaryFile
import runpy
import subprocess
import sys

HERE=Path(__file__).resolve().parent
roots=tuple(a+b for a in 'NP' for b in '1234')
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
        check(65<=k<=75,'tree label')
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
    check(len(items)==23 and items[:3]==['PASS',r,p or '-'],job)
    check(items[3:12:2]==['leaves','steps','depth','halves','codes'],job)
    count,steps,depth,halves=map(int,items[4:11:2])
    hist=list(map(int,items[12:]))
    check(count==sum(hist) and count>0 and count*2-1==len(tree),job)
    check(len(p)<=depth<=56 and 0<=steps<=count*2000,job)
    check(hist==[tree.count(n) for n in range(65,76)],job)
    check(0<=halves<=15*steps,job)
    return count,steps,depth,hist,halves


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


def make_table(trees,parts,results):
    check(set(trees)==set(roots) and parts.keys()==results.keys(),'completion')
    coverage(parts,roots)
    lines=[]
    for r in roots:
        tree=trees[r]
        want,maximum=geometry(r,tree)
        check(want=={k:a for k,a in parts.items() if k[0]==r},'subtrees')
        z=[parse(job,t,results[job]) for job,t in want.items()]
        leaves=sum(v[0] for v in z)
        steps=sum(v[1] for v in z)
        depth=max(v[2] for v in z)
        halves=sum(v[4] for v in z)
        hist=[sum(v[3][k] for v in z) for k in range(11)]
        check(2*leaves-1==len(tree) and maximum==depth and sum(hist)==leaves,r)
        check(hist==[tree.count(n) for n in range(65,76)],r)
        lines.append(f'PASS {r} leaves {leaves} steps {steps} depth {depth} halves {halves} codes '
                     +' '.join(map(str,hist))+' tree '+sha256(tree).hexdigest()+'\n')
    return ''.join(lines).encode()


def run(work,parallel):
    build(work)
    data=(HERE/'cover.txt').read_bytes()
    table=data.decode('ascii').splitlines()
    check(len(table)==len(roots),'table')
    trees={}
    parts={}
    for r,line in zip(roots,table):
        tree=subprocess.check_output([work/'suggest',r],cwd=work)
        check(sha256(tree).hexdigest()==line.split()[-1],r+' tree')
        trees[r]=tree
        pieces,depth=geometry(r,tree)
        parts.update(pieces)
        print('Rebuilt',r,len(pieces),'pieces, depth',depth,flush=True)
    coverage(parts,roots)
    results={}
    jobs=sorted(parts,key=lambda job:-len(parts[job]))
    def one(job):
        return replay(work,job,parts[job])
    with ThreadPoolExecutor(max_workers=parallel) as pool:
        for job,row in zip(jobs,pool.map(one,jobs)):
            results[job]=row
            print('Checked',len(results),'of',len(jobs),*job,flush=True)
    actual=make_table(trees,parts,results)
    check(actual==data,'transcript')
    print(actual.decode('ascii'),end='')
    print('PASS all eight complete integer covers')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,choices=(1,2,3),default=1)
    args=parser.parse_args()
    with TemporaryDirectory() as d:
        run(Path(d).resolve(),args.jobs)
