"""Run the exact checks in a temporary build directory, compare every output."""
from hashlib import sha256
from decimal import Decimal, localcontext
from pathlib import Path
import os
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

if not __debug__:
    raise RuntimeError("Enable assertions")

URL = ("https://raw.githubusercontent.com/Taprooted/left-to-solve-biology/"
       "e2fc29dfea55206ed4139745317676f892623c62/proofs/"
       "prion-general-incidence-global-stability.lean")
DIGEST = "a1068d06904870fb14d74c3111c4a2c57fc0c7313d5c20a466dc4f6a558c09dc"
here = Path(__file__).resolve().parent


def run(*args, data=None):
    return subprocess.check_output(args, input=data, cwd=here, timeout=1200)


def match(name, raw):
    if raw != (here / (name + ".txt")).read_bytes():
        raise RuntimeError("Output mismatch for " + name)
    print(name + ".txt matched", len(raw.splitlines()), "lines", flush=True)


def reject(label, args, reason, data=None):
    result = subprocess.run(args, cwd=here, input=data, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, timeout=1200)
    if result.returncode != 1 or reason not in result.stderr:
        raise RuntimeError("Unexpected outcome for " + label)
    print("Rejected", label, flush=True)


def main():
    if len(sys.argv) > 2:
        raise SystemExit("Usage: python3 -I -B verify.py [pinned-source.lean]")
    py = [sys.executable, "-I", "-B"]
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        if len(sys.argv) == 2:
            source = Path(sys.argv[1]).read_bytes()
        else:
            with urlopen(URL, timeout=30) as f:
                source = f.read(250000)
        if sha256(source).hexdigest() != DIGEST:
            raise RuntimeError("Wrong pinned file")
        pinned = work / "source.lean"
        pinned.write_bytes(source)
        for stem in ("energy", "sturm", "joins"):
            match(stem, run(*py, stem + ".py"))
        match("row00", run(*py, "row00.py", pinned, "seeds/start.txt"))
        inc = []
        prefix = os.environ.get("GMP_PREFIX")
        if not prefix and Path("/opt/homebrew/include/gmpxx.h").exists():
            prefix = "/opt/homebrew"
        if prefix:
            inc = ["-isystem", str(Path(prefix)/"include"), "-L" + str(Path(prefix)/"lib")]
        for name in ("verify", "disk", "chain"):
            exe = work / name
            run(os.environ.get("CXX", "c++"), "-O3", "-std=c++20", "-Wall", "-Wextra",
                *inc, name+".cpp", "-lgmpxx", "-lgmp", "-o", exe)
            if name == "verify":
                out = b""
                for key in ("start", "return", "stable", "saddle", "left", "right", "fold"):
                    out += (key + "\n").encode()
                    out += run(exe, "seeds/"+key+".txt", "4" if key == "fold" else "3",
                               "288", "40", "22")
                match("point", out)
                trial = work / "perturbed.txt"
                for i in (0, 2):
                    values = (here/"seeds/stable.txt").read_text().split()
                    with localcontext() as ctx:
                        ctx.prec = 90
                        z = Decimal(values[i])
                        values[i] = str(z + Decimal("1e-21") if i == 0 else 2*z)
                    trial.write_text(" ".join(values))
                    if i == 0:
                        reject("displaced center", [exe, trial, "3", "288", "40", "22"],
                               b"failed contraction")
                    else:
                        reject("doubled period", [exe, trial, "3", "576", "40", "22"],
                               b"intermediate marked crossing")
            elif name == "disk":
                match("disk", run(exe))
            else:
                data = (here/"segments.txt").read_bytes()
                match("chain", run(exe, data=data))
                rows = data.splitlines()
                row = rows[1].split()
                row[1] = str(int(row[1])+1).encode()
                rows[1] = b" ".join(row)
                reject("one-unit mismatch at a join", [exe], b"FAIL join",
                       data=b"\n".join(rows)+b"\n")
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
