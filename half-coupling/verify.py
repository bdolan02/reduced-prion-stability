"""Reproduce the exact checks from any working directory."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")


def main():
    base = Path(__file__).resolve().parent
    for stem in ("identities", "bounds"):
        actual = subprocess.check_output(
            [sys.executable, "-I", "-B", stem+".py"], cwd=base, timeout=30)
        expected = (base/(stem+".txt")).read_bytes()
        if actual != expected:
            raise SystemExit("Output mismatch for "+stem+".py")
        print(stem+".txt", "matched", len(actual.splitlines()), "lines")
    print("Both exact checks passed.")


if __name__ == "__main__":
    main()
