"""Independent high-side verifier with optional C++ acceleration.
Compile the local high_review_lag.cpp first as documented there.
"""

from pathlib import Path
import ctypes
import importlib.util

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("high_review", here / "high_review.py")
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)
library = ctypes.CDLL(str(here / "high_review_lag.so"))
helper = library.verify_lag
helper.argtypes = [ctypes.c_int64] * 10
helper.restype = ctypes.c_int
S = run.S
scale = S // 10**9
assert scale * 10**9 == S


def down(z):
    return z // scale


def up(z):
    return -(-z // scale)


def fast(n, N, q, r, R, D, x, y, Y, K):
    args = (n, N, up(q), down(r), up(R), down(D), up(x), down(y), up(Y), up(K))
    if min(args) < 0 or max(args) >= 10**16:
        return False
    return helper(*args) == 1


if __name__ == "__main__":
    run.lag = fast
    assert run.coeff(run.Q(21, 20), 0)[0] == run.coeff(run.Q(21, 20), 1)[0]
    assert run.coeff(run.Q(13, 10), 1)[0] == run.coeff(run.Q(13, 10), 2)[0]
    cuts = [100, 105, 112, 120, 130, 150, 180, 220, 300]
    print(
        "Finite high total",
        sum(
            run.band(a * S // 100, b * S // 100, 0 if a < 105 else 1 if a < 130 else 2)
            for a, b in zip(cuts, cuts[1:])
        ),
    )
