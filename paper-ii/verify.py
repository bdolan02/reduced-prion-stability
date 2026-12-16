"""Verify the Paper II supplement using the Python standard library.

The default checks the archive and calculations on stored enclosures.
--paper and --full also run C++20/GMP programs in temporary directories.
Full replays can take hours. See VERIFICATION.md for scope and requirements.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import os
from pathlib import Path
import re
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

ROOT = Path(__file__).resolve().parent
PYTHON = [sys.executable, "-I", "-B"]
PAPER = ("seed aseed phase bends edges constants returns rotation spacing modes "
         "charts history flight quiet windows").split()
SPECIAL = {"channels": "channels.py", "grid": "grid_check.py", "spacing": "spacing.py"}
# Place long runs first to limit the final backlog if --jobs is used.
LARGE = ("horizon9 horizon8 quiet latest horizon7 horizon tangent "
         "extension72 extension71 extension92 extension91 extension82 extension81 "
         "history outer prefix91 core prefix92 earliest9 prefix81 prefix82").split()


def verify_list(base, listing, count=None):
    items = {}
    for row in listing.read_text(encoding="utf8").splitlines():
        digest, name = row.split("  ", 1)
        path = Path(name)
        if (path.is_absolute() or ".." in path.parts or path.as_posix() != name
                or name in items or not re.fullmatch("[0-9a-f]{64}", digest)):
            raise ValueError("Invalid checksum entry in " + listing.name)
        target = base / path
        if (target.is_symlink() or base not in target.resolve().parents
                or not target.is_file() or sha256(target.read_bytes()).hexdigest() != digest):
            raise ValueError("Missing or changed file: " + name)
        items[name] = digest
    if not items or (count is not None and count != len(items)):
        raise ValueError("Wrong number of entries in " + listing.name)
    print("PASS", listing.name, len(items), "files", flush=True)
    return items


def core_run(name, args, driver):
    print("START", name, flush=True)
    start = monotonic()
    with TemporaryDirectory() as tmp:
        w = Path(tmp)
        if name in SPECIAL:
            cmd = PYTHON + [ROOT / SPECIAL[name], "--base", args.base]
            if args.search and name in ("channels", "grid"):
                cmd.append("--search")
            result = subprocess.check_output(cmd, cwd=w)
            if b"PASS" not in result:
                raise ValueError(name + " success marker absent")
            driver["compare"](name, result, None)
        else:
            driver["run"](args, w, name)
    print("SECONDS", name, round(monotonic()-start, 2), flush=True)


def run_decisions(args, rebuild):
    flags = ["--base", args.base]
    if rebuild:
        flags.append("--full")
        if args.ubsan:
            flags.append("--ubsan")
    for script in ("reproduce.py", "check_examples.py", "check_length.py"):
        subprocess.run(PYTHON + [ROOT / "decision" / script] + flags, cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--full", action="store_true", help="46 core and 15 decision outputs")
    group.add_argument("--paper", action="store_true", help="15 selected core and all 15 decision outputs")
    group.add_argument("--decisions", action="store_true", help="rebuild the decision outputs only")
    group.add_argument("--parts", nargs="+", metavar="NAME", help="rebuild individual core results from outputs.sha256")
    parser.add_argument("--base", type=Path, default=ROOT.parent, help="root of the Paper I repository")
    parser.add_argument("--jobs", type=int, default=1, help="concurrent core jobs, default 1")
    parser.add_argument("--ubsan", action="store_true", help="use the C++ undefined-behavior sanitizer")
    parser.add_argument("--saved-trees", action="store_true", help="use saved proposal trees for core replays")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Python assertions must be enabled")
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if not (args.full or args.paper or args.parts) and (args.jobs != 1 or args.saved_trees):
        parser.error("choose --full, --paper or --parts for core replay settings")
    if args.ubsan and not (args.full or args.paper or args.decisions or args.parts):
        parser.error("choose a rebuild mode for --ubsan")
    if args.ubsan and os.name != "posix":
        parser.error("the compiler wrapper requires a POSIX shell")
    os.umask(0o077)
    args.base = args.base.resolve()
    args.search = not args.saved_trees
    args.record = None
    if "GMP_PREFIX" in os.environ and os.environ["GMP_PREFIX"]:
        os.environ["GMP_PREFIX"] = str(Path(os.environ["GMP_PREFIX"]).resolve())
    files = verify_list(ROOT, ROOT / "SHA256SUMS")
    outputs = verify_list(ROOT, ROOT / "outputs.sha256", 61)
    if not outputs.items() <= files.items():
        raise ValueError("output list inconsistent with supplement manifest")
    verify_list(args.base, ROOT / "inputs/baseline.sha256", 33)
    verify_list(args.base, ROOT / "decision/extras.sha256", 2)
    driver = runpy.run_path(str(ROOT / "replay.py"))
    names = list(driver["PARTS"]) + list(SPECIAL) + ["modes"]
    assert len(names) == len(set(names)) == 46
    assert set(PAPER+LARGE) <= set(names)
    assert {f"results/{name}.out" for name in names} == {p for p in outputs if p.startswith("results/")}
    jobs = names if args.full else PAPER if args.paper else args.parts or []
    if len(jobs) != len(set(jobs)) or not set(jobs) <= set(names):
        parser.error("use distinct core names from " + ", ".join(names))
    for script in ("tables.py", "qa/check_paper.py", "check_reader.py"):
        subprocess.run(PYTHON + [ROOT / script], cwd=ROOT, check=True)
    for name in ("max/constants", "max/bend_constants", "analytic/finite/check", "analytic/uniform/check"):
        script = ROOT / "review" / (name + ".py")
        cmd = PYTHON + [script]
        if name.startswith("max/"):
            cmd.append(args.base)
        result = subprocess.check_output(cmd, cwd=ROOT)
        if result != script.with_suffix(".out").read_bytes():
            raise ValueError("Different arithmetic output from " + name)
        print("MATCH", name, sha256(result).hexdigest(), flush=True)
    # The decision scripts check their own pin lists again in isolated copies.
    rebuild = args.full or args.paper or args.decisions
    run_decisions(args, rebuild)
    if jobs:
        with TemporaryDirectory() as tmp:
            if args.ubsan:
                wrapper = Path(tmp) / "cxx"
                wrapper.write_text('#!/bin/sh\nexec "$PAPER_CXX" -fsanitize=undefined -fno-sanitize-recover=all "$@"\n')
                wrapper.chmod(0o700)
                os.environ["PAPER_CXX"] = os.environ.get("CXX", "c++")
                os.environ["CXX"] = str(wrapper)
            order = [j for j in LARGE if j in jobs] + [j for j in jobs if j not in LARGE]
            with ThreadPoolExecutor(max_workers=min(len(order), args.jobs)) as pool:
                list(pool.map(lambda name: core_run(name, args, driver), order))
    if files != verify_list(ROOT, ROOT / "SHA256SUMS"):
        raise ValueError("changed manifest")
    if not jobs and not rebuild:
        print("PASS Paper II archive and arithmetic checks. No new flow integrations.")
    else:
        print("PASS rebuilt", len(jobs), "core and", 15 if rebuild else 0, "decision outputs.")


if __name__ == "__main__":
    main()
