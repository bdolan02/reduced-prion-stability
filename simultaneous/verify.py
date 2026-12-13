"""Compare diagnostic and exact-check outputs with the 14 saved transcripts."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parent
names = (
    "review/shift_exact", "review/all_exact", "analysis/linear",
    "review/proportional_exact", "analysis/two", "review/two_exact",
    "history/identity", "history/sign", "history/ratio",
    "averaging/quadratic", "averaging/integrated", "averaging/extended",
    "review/companions_exact", "analysis/stress"
)


def main():
    for name in names:
        path = (root/name).with_suffix(".py")
        result = subprocess.run([sys.executable, "-I", "-B", path.name],
                                cwd=path.parent, stdout=subprocess.PIPE,
                                check=True, timeout=120)
        expected = path.with_suffix(".txt").read_bytes()
        if result.stdout != expected:
            raise RuntimeError("Transcript differs for "+name+".py")
        print("Matched", name+".txt", flush=True)
    print("All 13 exact transcripts and one floating-point diagnostic matched.")


if __name__ == "__main__":
    main()
