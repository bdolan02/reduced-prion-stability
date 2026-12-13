"""Reproduce all checks. Optional argument is the local pinned data file."""
from hashlib import sha256
from pathlib import Path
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


def main():
    if len(sys.argv) > 2:
        raise SystemExit("Usage: verify.py [pinned-source.lean]")
    base = Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        source = Path(tmp)/"pinned-source.lean"
        if len(sys.argv) == 2:
            data = Path(sys.argv[1]).read_bytes()
        else:
            with urlopen(URL, timeout=30) as f:
                data = f.read(250000)
        assert sha256(data).hexdigest() == DIGEST, "Wrong source"
        source.write_bytes(data)
        tables = []
        for stem in ("identities", "bounds", "tube", "recheck"):
            args = [sys.executable, "-I", "-B", stem+".py"]
            if stem in ("tube", "recheck"):
                args.append(str(source))
            actual = subprocess.check_output(args, cwd=base, timeout=120)
            expected = (base/(stem+".txt")).read_bytes()
            if actual != expected:
                raise SystemExit("Output mismatch for "+stem+".py")
            print(stem+".txt", "matched", len(actual.splitlines()), "lines")
            if stem in ("tube", "recheck"):
                table = [list(map(int, row.split()[:6])) for row in actual.splitlines()
                         if row[:2].isdigit() and row[2:3] == b" " and len(row.split()) >= 6
                         and all(x.isdigit() for x in row.split()[:6])]
                assert [r[0] for r in table] == list(range(27))
                assert all(len(r) == 6 for r in table)
                tables.append(table)
        assert tables[0] == tables[1]
        print("Both implementations agree on all 135 rounded chart bounds.")
        print("All four exact checks passed.")


if __name__ == "__main__":
    main()
