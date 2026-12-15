"""Check both global proofs with integers. Suggested trees must be reproduced or hashed."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory, TemporaryFile
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
V = runpy.run_path(str(BASE/'verify.py'))
EXPORT = runpy.run_path(str(HERE/'export.py'))
check = V['check']
ROOTS = [str(g)+str(j) for g in range(3) for j in range(10)]
SIZE = 4096


def pins():
    return {p.name: sha256(p.read_bytes()).digest() for p in HERE.iterdir()
            if p.suffix in ('.cpp', '.hpp', '.py')}


def prepare(work, store=None):
    """Only the prior transcript and the exact root geometry constrain the candidate trees."""
    snap = V['snapshot']()
    for folder, name in [(BASE, 'bounds'), (BASE, 'pair_bounds'), (HERE, 'bounds')]:
        data = subprocess.check_output([sys.executable, '-I', '-B', folder/(name+'.py')], cwd=work)
        check(data == (folder/(name+'.txt')).read_bytes(), name)
    EXPORT['build'](work, snap)
    if store is None:
        store = work/'trees'
        store.mkdir()
        for name, data in snap.items():
            if '/' not in name:
                (work/name).write_bytes(data)
        # Keep the suggestion binaries, which were compiled before this step.
        for pair in (False, True):
            binary = V['build'](work, 'cover', None, pair)
            for i, j in V['JOBS'][10 if pair else 0:]:
                result = subprocess.check_output([binary, str(i), str(j)], cwd=work)
                V['parse']((i, j), result, pair)
                (store/f'{2 if pair else i}{j}').write_bytes(result.splitlines()[1])
    return tasks(store)


def split(root, tree):
    """Return a family of disjoint full subtrees with a checkable prefix code."""
    parts = {}

    def end(pos):
        n = 1
        while n:
            n += 1 if tree[pos] in b'012' else -1
            pos += 1
        return pos

    def take(start, stop, path):
        if stop-start <= 2*SIZE-1:
            parts[root, path] = tree[start:stop]
            return
        axis = tree[start]-48
        check(axis in (0, 1, 2) and len(path)<36, 'cut')
        boundary = end(start+1)
        check(start+1 < boundary < stop, 'two children')
        take(start+1, boundary, path+chr(97+2*axis))
        take(boundary, stop, path+chr(98+2*axis))

    take(0, len(tree), '')
    return parts


def tasks(store):
    parts = {}
    for root in ROOTS:
        g, j = map(int, root)
        i = min(1, g)
        tree = (store/root).read_bytes()
        name = 'pair_marked.txt' if g == 2 else 'cover.txt'
        text = (BASE/name).read_bytes().splitlines()[j if g == 2 else i*10+j]
        label, digest = text.rsplit(b' tree ', 1)
        check(sha256(tree).hexdigest().encode() == digest, (root, 'proposal digest'))
        v = V['parse']((i, j), label+b'\n'+tree+b'\n', g == 2)
        check(text+b'\n' == v[0], (root, 'proposal parse'))
        parts.update(split(root, tree))
    complete(parts)
    return parts


def complete(keys):
    """Each root admits a complete bisection tree with precisely these terminal paths."""
    check({r for r, path in keys} == set(ROOTS), 'root set')
    for r in ROOTS:
        paths = {p for k, p in keys if k == r}
        check(paths and all(len(p)<=36 and set(p)<=set('abcdef') for p in paths), r)
        while paths != {''}:
            parent = max(paths, key=len)[:-1]
            children = {p for p in paths if p.startswith(parent)}
            check(children in [{parent+a, parent+b} for a, b in ('ab', 'cd', 'ef')], (r, parent))
            paths.difference_update(children)
            paths.add(parent)


def parse(job, tree, data):
    root, path = job
    tokens = data.decode('ascii').split()
    check(len(tokens)==24 and tokens[:3] == ['PASS', root, path or '-'], job)
    check(tokens[3:10:2] == ['leaves', 'steps', 'depth', 'codes'], job)
    leaves, moves, depth = map(int, tokens[4:9:2])
    counts = list(map(int, tokens[10:]))
    check(1<=leaves==sum(counts) and 2*leaves-1==len(tree), job)
    check(0<=moves<=24000*leaves and len(path)<=depth<=36, job)
    check(counts == [tree.count(k) for k in range(65, 79)], job)
    return (leaves, moves, depth, counts)


def check_piece(work, job, tree):
    root, path = job
    supplier = work/('pair' if root[0]=='2' else 'suggest')
    # Only the small decision tree is copied to disk. Durations use a bounded pipe.
    with TemporaryFile() as f:
        f.write(tree)
        f.seek(0)
        with subprocess.Popen([supplier, root, path], cwd=work, stdin=f, stdout=subprocess.PIPE) as p:
            try:
                q = subprocess.run([work/'check', root, path], cwd=work, stdin=p.stdout,
                                   stdout=subprocess.PIPE)
            finally:
                p.stdout.close()
            p.wait()
            q.check_returncode()
            check(p.returncode==0, (job, 'proposal'))
    parse(job, tree, q.stdout)
    return q.stdout


def summarize(parts, result):
    check(result.keys() == parts.keys(), 'every task exactly once')
    complete(result)
    rows = {job: parse(job, parts[job], out) for job, out in result.items()}
    blocks = []
    for root in ROOTS:
        pieces = [x for (r, _), x in rows.items() if r == root]
        leaves = sum(z[0] for z in pieces)
        steps = sum(z[1] for z in pieces)
        depth = max(z[2] for z in pieces)
        hist = [sum(z[3][i] for z in pieces) for i in range(14)]
        g, j = map(int, root)
        text = (BASE/('pair_marked.txt' if g==2 else 'cover.txt')).read_text().splitlines()
        label = text[j if g==2 else g*10+j].split()
        check((leaves, depth)==(int(label[10]), int(label[14])), root)
        check(hist==list(map(int, label[16:-2])), root)
        blocks.append(f'PASS {root} leaves {leaves} steps {steps} depth {depth} codes ' +
                      ' '.join(map(str, hist))+'\n')
    for g, label in enumerate(('outer', 'marks', 'pair')):
        group = [x for (r, _), x in rows.items() if r[0] == str(g)]
        print('PASS', label, sum(z[0] for z in group), 'leaves,', sum(z[1] for z in group),
              'integer propagations, depth', max(z[2] for z in group), flush=True)
    return ''.join(blocks).encode()


def main():
    if not __debug__:
        raise SystemExit('Run Python with assertions enabled')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, choices=(1, 2, 3), default=1)
    parser.add_argument('--trees', type=Path, help='optional directory of proposed trees named 00 through 29')
    args = parser.parse_args()
    source = pins()
    with TemporaryDirectory() as tmp:
        work = Path(tmp).resolve()
        parts = prepare(work, args.trees)
        order = sorted(parts, key=lambda key: -len(parts[key]))

        def one(job):
            data = check_piece(work, job, parts[job])
            print('Checked', job[0], job[1] or '-', flush=True)
            return job, data

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            results = dict(pool.map(one, order))
        transcript = summarize(parts, results)
        check(source == pins(), 'integer sources changed')
        check(transcript == (HERE/'cover.txt').read_bytes(), 'integer transcript')
        print('PASS all integer inequalities and partitions', sha256(transcript).hexdigest())


if __name__ == '__main__':
    main()
