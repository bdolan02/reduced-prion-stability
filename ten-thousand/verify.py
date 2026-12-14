"""Replay the interval down to 1/10000 in a clean temporary directory. No network access."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import os
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
BASE = HERE.parent
REGIONS = [
    "maximum [-1,2] x [-18,-5.5]", "maximum [2,3] x [-18,-5.5]",
    "maximum [3,4] x [-18,-5.5]", "maximum [4,10] x [-18,-5.5]",
    "boundary [-618,-18] x [-52,-20]", "boundary [-618,-18] x [-20,-5]",
    "boundary [-618,-18] x [-5,10]", "boundary [-618,-18] x [10,128]",
    "maximum [-2,-1] x [-18,-5.5]",
]
ENDS = (8.875, 7.5, 6.25, 5, 4)
JOBS = [(i, j) for i in range(4) for j in range(len(REGIONS))]


def require(ok, context):
    if not ok:
        raise SystemExit("Check failed for " + str(context))


def read_result(job, data):
    band, root = job
    lines = data.decode("ascii").splitlines()
    require(len(lines) == 2, job)
    pattern = (re.escape(REGIONS[root]) +
               r" leaves (\d+) steps (\d+) depth (\d+) codes((?: \d+){10})")
    match = re.fullmatch(pattern, lines[0])
    require(match is not None, job)
    leaves, steps, depth = map(int, match.groups()[:3])
    counts = list(map(int, match.group(4).split()))
    require(0 < leaves == sum(counts) and 0 <= depth <= 38, job)
    require(leaves <= 2**depth and steps <= 100000000, job)
    if root < 4 or root == 8:
        require(counts[8] == 0 and (root in (0, 1, 8) or counts[9] == 0), job)
    else:
        require(counts[0] == 0 and counts[9] == 0, job)
    require(counts[6] == 0, job)
    q, top = ENDS[band+1], ENDS[band]
    require(lines[1] == f"PASS root {root}, {q} <= 40000 gamma <= {top}, "
            f"{leaves} leaves, {steps} step attempts", job)
    return leaves, steps, depth, counts[9]


def summarize(blocks):
    require(set(blocks) == set(JOBS) and len(blocks) == 36, "jobs")
    results = [read_result(job, blocks[job]) for job in JOBS]
    leaves, steps, depth, transfers = zip(*results)
    return (f"PASS 36 roots, 4 <= 40000 gamma <= 8.875, {sum(leaves)} leaves, "
            f"{sum(steps)} step attempts, maximum depth {max(depth)}, "
            f"{sum(transfers)} transfers by code 10")


def replay(work, workers):
    # Source files are copied explicitly so that header search cannot pick up
    # an unlisted local version of an earlier header.
    files = {}
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest, name = line.split()
        data = (BASE/name).read_bytes()
        require(sha256(data).hexdigest() == digest, name)
        files[name] = data
    require(len(files) == 15, "dependency count")
    for name in ["peak.hpp", "exit_check.hpp", "trap.py", "trap.txt"]:
        (work/name).write_bytes(files["first-loss/"+name])
    for name in ["bounds.py", "bounds.txt", "cover.cpp", "advance.hpp", "barrier.hpp",
                 "levels.hpp"]:
        (work/name).write_bytes((HERE/name).read_bytes())
    for suffix in (".py", ".txt"):
        (work/("earlier"+suffix)).write_bytes(files["lower-band/bounds"+suffix])
    print("Fifteen pinned inputs agreed", flush=True)
    for name in ["trap", "earlier", "bounds"]:
        actual = subprocess.check_output([sys.executable, "-I", "-B", name+".py"], cwd=work)
        require(actual == (work/(name+".txt")).read_bytes(), name)
        print(name + " agreed", flush=True)
    binary = work/"cover"
    subprocess.run([os.environ.get("CXX", "c++"), "-std=c++20", "-O3", "-Wall",
                    "-Wextra", "-ffp-contract=off", "cover.cpp", "-o", binary],
                   cwd=work, check=True)

    def run(job):
        data = subprocess.check_output([binary, *map(str, job)], cwd=work)
        read_result(job, data)
        print(data.decode("ascii").splitlines()[1], flush=True)
        return job, data

    with ThreadPoolExecutor(max_workers=workers) as pool:
        blocks = dict(pool.map(run, [(i, j) for j in [3, 6, 0, 2, 5, 1, 4, 7, 8]
                                     for i in [3, 2, 1, 0]]))
    summary = summarize(blocks)
    actual = b"".join(blocks[job] for job in JOBS)
    require(actual == (HERE/"cover.txt").read_bytes(), "cover transcript")
    print(summary)
    print("All cover outputs agreed byte for byte")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, choices=range(1, 4), default=1,
                        help="number of concurrent checker processes (default 1)")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        replay(Path(tmp).resolve(), args.jobs)
