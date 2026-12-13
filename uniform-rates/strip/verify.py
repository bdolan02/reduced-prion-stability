"""Rebuild and compare the 1/14 certificate in an empty temporary directory."""
import argparse
import hashlib
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

HERE = Path(__file__).resolve().parent
INPUTS = ("high14.cpp", "high_rows.txt", "low_mass14.cpp",
          "low_fourteenth.py", "cost.py", "join.py")
RESULTS = ("high14.txt", "low_fourteenth.txt", "cost.txt", "join.txt")
FLAGS = ("clang++", "-std=c++17", "-O3", "-ftrapv",
         "-fsanitize=undefined", "-fsanitize-trap=undefined")
PY = (sys.executable, "-I", "-B")


def table(lines, length, cols):
    assert len(lines) == length
    result = []
    for i, line in enumerate(lines):
        j, *row, total = map(int, line.split())
        assert j == i and len(row) == cols and min(row) >= 0
        assert sum(row) == total > 0
        result.append(row)
    return [sum(col) for col in zip(*result)]


def check(root):
    for filename in INPUTS + RESULTS:
        body = (root / filename).read_bytes()
        if not body or body != (HERE / filename).read_bytes():
            raise RuntimeError("Mismatch in " + filename)
        print(hashlib.sha256(body).hexdigest(), filename)
    high, low, cost, join = ((root / name).read_text().splitlines() for name in RESULTS)
    assert high[-1] == "Tail t >= 5, total 683"
    assert all(s.startswith("Profile ") for s in high[:-1])
    totals = table([s[len("Profile "):] for s in high[:-1]], 136, 6)
    assert totals == [96751, 745301, 25782, 18629, 16187908, 617427]
    assert sum(totals) == 17691798
    assert low[0] == "Profiles 120 parameter cells 150"
    assert low[1] == "Lower profile history strict total"
    assert sum(table(low[2:122], 120, 2)) == 72210
    assert low[122] == "Lower total 72210"
    assert low[123] == "Upper profile excluded direct phi psi quadratic mass total"
    assert sum(table(low[124:-1], 120, 6)) == 1985058
    assert low[-1] == "Upper total 1985058"
    assert cost == ["D <= x correction accepted", "direct 6219", "infeasible 407",
                    "lag impossible 380", "lag sign 1137", "rows 136", "segments 3920"]
    assert join == ["Low rows 120 high rows 136", "Common cells 192 matched pairs 138",
                    "Rows used 120 136", "Covered every positive lambda and every gamma in (0,1]"]
    print("All four result tables and their counts agree.")


def replay(root):
    for name in INPUTS:
        shutil.copyfile(HERE / name, root / name)

    def run(command, result, source=None):
        data = None if source is None else (root / source).read_bytes()
        with (root / result).open("wb") as out:
            subprocess.run(command, cwd=root, input=data, stdout=out, check=True)
        if (root / result).read_bytes() != (HERE / result).read_bytes():
            raise RuntimeError("Recomputed output differs in " + result)

    run((*PY, "join.py"), RESULTS[3])
    run((*PY, "cost.py", "high_rows.txt"), RESULTS[2])
    subprocess.run((*FLAGS, "-fPIC", "-shared", "low_mass14.cpp", "-o", "low_mass14.so"),
                   cwd=root, check=True)
    run((*PY, "low_fourteenth.py"), RESULTS[1])
    subprocess.run((*FLAGS, "high14.cpp", "-o", "high14"), cwd=root, check=True)
    run(("./high14",), RESULTS[0], "high_rows.txt")
    check(root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, metavar="DIR",
                        help="Only compare sources and outputs from an existing run")
    args = parser.parse_args()
    if args.compare is not None:
        print("Comparison only. No inequalities rerun.")
        check(args.compare)
    else:
        with tempfile.TemporaryDirectory(prefix="strip14-") as tmp:
            replay(Path(tmp))
        print("Clean rebuild and all four recomputations passed.")

