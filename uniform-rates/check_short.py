"""Recompute all the supplied complementary checks, excluding the large strip replay."""
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")
root = Path(__file__).resolve().parent
programs = [
    'analysis/join_barrier', 'analysis/two_states', 'high/past',
    'review/exact', 'review/exponent', 'review/polynomial_exact', 'review/cubic_exact',
    'review/allrows', 'review/join', 'review/past_exact'
]
for name in programs:
    path = root / (name + '.py')
    output = subprocess.check_output([sys.executable, '-I', '-B', path.name],cwd=path.parent)
    if not output or output != path.with_suffix('.txt').read_bytes():
        raise RuntimeError("Output disagreement in " + name)
    print(name, "matched")
print("Matched",len(programs),"short checks. See strip/verify.py for the full strip replay.")

