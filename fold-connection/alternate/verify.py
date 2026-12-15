"""Rebuild the independent changed-clock point checks and verify graph inclusion."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import re
import subprocess
import sys

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")

HERE = Path(__file__).resolve().parent
GRID = 1 << 96
OLD = Q(1, 10**22)
LOWER = "../../periodic-fold/seeds/fold.txt"
UPPER = "../../fold-threshold/incidence/fold.txt"
HASHES = {
    "binary.hpp": "6d96a49867d62eb0f29c1dce79852a4eb955dd5ee67fa821407991d082b16e19",
    "clock.cpp": "a15e13e9477ca28888854a8efd0501cf415e61472da3926c1f584111d0278a7e",
    "centers.txt": "aa4aecd15d98ab9a561be42fba4969ecd7284a7403f43d3e7430f4c2cc795b9b",
    "../curve.txt": "7fdf609294ec2f7ab74374ecd15b30a9d5f9a98a6c3b21fda1ef96d3fba28b41",
    "../descending.txt": "1c752af03f25919e0c758ad8ae1bc56bc0a6ee9655e01c1b08a886c5bb8d88fc",
    "../peak.txt": "d7946c41f8493801413e9ee2cce5ae963257430b2b80b3b38eef1573b549c200",
    "../other.txt": "4cf2bee5baff33aaac45788e53a0fd8491938e21caa077989528b5e4d0e12f7b",
    "../right.txt": "3a3a77598efbbca9f95f683ea8b6fe15004add11ba8246fdffbe5436340c23de",
    LOWER: "7260c5f798fca526d9b209fb29c93141ee69e87ed308388651848eeaaea6141e",
    UPPER: "9658819c0b0169e280df82c913e29bbae31c9b484312b2dabee9e737448bb558",
}
EXPECTED = "0c16d6da0b056d9974761a76c928475a11804cb59c703b63630ca058e24f1ce2"
ORDER = ("lower", "r6", "r7", "r8", "r9", "level", "peak", "tight", "upper", "r12", "right")
FIX_R = {"r6": 6, "r7": 7, "r8": 8, "r9": 9, "upper": 10, "r12": 12}


def packet():
    """Verify the exact bytes later used for input and compilation."""
    blobs = {}
    for name, digest in HASHES.items():
        data = (HERE / name).read_bytes()
        if sha256(data).hexdigest() != digest:
            raise SystemExit("Hash mismatch for " + name)
        blobs[name] = data
    return blobs


class I:
    """Closed interval with exact rational endpoints."""
    def __init__(self, lo, hi=None):
        if isinstance(lo, I):
            self.a, self.b = lo.a, lo.b
        else:
            self.a, self.b = Q(lo), Q(lo if hi is None else hi)
        assert self.a <= self.b

    def __add__(self, other):
        y = I(other)
        return I(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.b, -self.a)

    def __sub__(self, other):
        return self + -I(other)

    def __rsub__(self, other):
        return I(other) + -self

    def __mul__(self, other):
        y = I(other)
        p = [u*v for u in (self.a, self.b) for v in (y.a, y.b)]
        return I(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = I(other)
        assert y.a * y.b > 0
        return self * I(1/y.b, 1/y.a)

    def center(self):
        return (self.a+self.b)/2

    def sup(self):
        return max(abs(self.a), abs(self.b))

    def inside(self, lo, hi):
        return Q(lo) < self.a <= self.b < Q(hi)

    def show(self, digits=14):
        scale = 10**digits

        def form(i):
            sign = "-" if i < 0 else ""
            return sign + str(abs(i)//scale) + "." + str(abs(i)%scale).zfill(digits)

        return "[" + form(self.a*scale//1) + ", " + form(-((-self.b)*scale//1)) + "]"


def det(matrix):
    n = len(matrix)
    assert all(len(r) == n for r in matrix)
    if n == 1:
        return matrix[0][0]
    ans = I(0)
    for j, x in enumerate(matrix[0]):
        minor = det([r[:j]+r[j+1:] for r in matrix[1:]])
        ans = ans + (x*minor if j % 2 == 0 else -(x*minor))
    return ans


def inv(matrix):
    n = len(matrix)
    a = [row + [Q(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for i in range(n):
        k = max(range(i, n), key=lambda j: abs(a[j][i]))
        a[k], a[i] = a[i], a[k]
        d = a[i][i]
        assert d
        a[i] = [v/d for v in a[i]]
        for j in range(n):
            if j != i:
                a[j] = [v - a[j][i]*w for v, w in zip(a[j], a[i])]
    assert all(a[i][j] == (i == j) for i in range(n) for j in range(n))
    return [row[n:] for row in a]


def determinant_gradient(cols, second, axes):
    # Differentiate one column at a time. det is unchanged by transposition.
    return [sum(det([second[j][k] if j == h else cols[j] for j in axes])
                for h in axes) for k in range(5)]


class Shot:
    def __init__(self, exe, mesh, q, e):
        assert len(q) == len(e) == 5 and min(e) >= 0
        args = " ".join(map(str, [*mesh, *q, *e])) + "\n"
        data = subprocess.run([str(exe)], input=args, text=True,
                              stdout=subprocess.PIPE, check=True).stdout.splitlines()
        assert len(data) == 67
        panels, order, front, back = map(int, data[0].split())
        assert (panels, order) == mesh and 0 < front < panels-back < panels
        assert list(map(int, data[1].split())) == q
        assert list(map(int, data[2].split())) == e
        assert all(len(line.split()) == 2 for line in data[3:])
        self.runs = front, back
        self.q, self.e = q, e
        self.box = [I(Q(u-r, GRID), Q(u+r, GRID)) for u, r in zip(q, e)]
        values = [I(*(Q(int(x), GRID) for x in line.split())) for line in data[3:]]
        self.length = values[0]
        self.residual = []
        cols = [[None]*3 for _ in range(5)]
        second = [[[None]*3 for _ in range(5)] for _ in range(5)]
        fixed = (0, 1, 3, 4)  # H0, y0, s, r
        for i in range(3):
            x = values[1 + 21*i : 22 + 21*i]
            self.residual.append(x[0])
            slot = 5
            for index, j in enumerate(fixed):
                cols[j][i] = x[1+index]
                for k in fixed[:index+1]:
                    second[j][k][i] = second[k][j][i] = x[slot]
                    slot += 1
                second[j][2][i] = second[2][j][i] = x[16+index]
            assert slot == 15
            cols[2][i] = x[15]
            second[2][2][i] = x[20]
        self.rows = [list(row) for row in zip(*cols)]
        for axes in ((0, 1, 2), (1, 2, 4)):
            self.residual.append(det([cols[k] for k in axes]))
            self.rows.append(determinant_gradient(cols, second, axes))
        self.br = self.residual[4]
        self.bs = det([cols[1], cols[2], cols[3]])
        self.speed = cols[2][0]
        projected = [[I(i == j) + cols[j][i+1] - cols[2][i+1]*cols[j][0]/self.speed
                      for j in range(2)] for i in range(2)]
        self.mult = det(projected)
        self.js = det([row[:4] for row in self.rows[:4]])
        self.j5r = det(self.rows)
        self.j5s = det(self.rows[:4] + [determinant_gradient(cols, second, (1, 2, 3))])


def grid(blobs):
    mesh = list(range(53000, 100000, 1000)) + [99500, 100000] + list(range(101000, 137001, 1000))
    inputs = [blobs[k].decode("ascii").splitlines() for k in ("../curve.txt", "../descending.txt")]
    assert [len(rows) for rows in inputs] == [48, 37]
    rows = []
    for line, a, b in zip(inputs[0]+inputs[1], mesh, mesh[1:]):
        assert re.fullmatch(r"-?[0-9]+( -?[0-9]+){29}", line)
        l, u, *coeff = map(int, line.split())
        assert (a, b) == (l, u)
        polys = [[Q(v, 10**17) for v in coeff[k:k+7]] for k in range(0, 28, 7)]
        if rows:
            for previous, current in zip(rows[-1][2], polys):
                assert sum(previous) == sum(v*(-1)**j for j, v in enumerate(current))
        rho = Q(8, 10**11) if a < 100000 else Q(4, 10**10)
        rows.append((Q(a,10000), Q(b,10000), polys, rho))
    assert len(rows) == 85
    return rows


def tube_error(rows, tag, full):
    q = full.box.copy()
    q[2] = full.length  # Use sigma, never the changed integration horizon.
    r = q[4]
    errors = []
    for a, b, polys, rho in rows:
        if not a <= r.a <= r.b <= b:
            continue
        t = (2*r-a-b)/(b-a)
        assert -1 <= t.a <= t.b <= 1
        for v, poly in zip(q, polys):
            z = I(0)
            for c in reversed(poly):
                z = t*z+c
            errors.append((z-v).sup()/rho)
    assert len(errors) == (8 if tag in FIX_R else 4)
    assert max(errors) < Q(1,100)
    return len(errors)//4, max(errors)


def references(blobs):
    def seed(name):
        return list(map(Q, blobs[name].decode("ascii").split()))

    lo, hi = seed(LOWER), seed(UPPER)
    peak, level, right = (seed("../"+k+".txt") for k in ("peak", "other", "right"))
    assert len(lo) == len(hi) == 4 and len(peak) == len(level) == len(right) == 5
    assert right[3] == 0
    return {
        "lower": (lo[:3]+[Q(0),lo[3]], OLD, 3),
        "upper": (hi+[Q(10)], OLD, 4),
        "peak": (peak, Q(1,10**26), None),
        "tight": (peak, Q(1,10**26), None),
        "level": (level, OLD, None),
        "right": (right, OLD, 3),
    }


def clock_join(exe, mesh, full, anchor):
    # For every old non-time coordinate, bound sigma at the new central
    # duration. Its derivative is >= 1 on the full cube.
    exact, radius, fixed = anchor
    q, e = full.q.copy(), [0]*5
    for j in (0, 1, 3, 4):
        if j == fixed:
            assert exact[j]*GRID == q[j] and full.e[j] == 0
            continue
        q[j] = round(exact[j]*GRID)
        e[j] = (radius*GRID)//1 + 2
        assert abs(q[j]-exact[j]*GRID) + radius*GRID < e[j]
        assert abs(q[j]-full.q[j]) + e[j] <= full.e[j]
    bound = Shot(exe, mesh, q, e)
    used = ((bound.length-exact[2]).sup()+radius)*GRID/full.e[2]
    assert used < 1
    return used


def contraction(exe, tag, q, incidence):
    mesh = (384, 28) if tag in ("tight", "r12", "right") else (320, 24)
    bits = {"tight": 50, "upper": 52}.get(tag, 44)
    radius = 1 << (96 - bits)
    external = [0]*5
    if tag in FIX_R:
        axes = (0, 1, 2, 3)
        assert q[4] == FIX_R[tag]*GRID
    elif tag in ("peak", "tight"):
        axes = (0, 1, 2, 3, 4)
    else:
        axes = (0, 1, 2, 4)
        if tag == "level":
            external[3] = 1 << (96-50)
            assert abs(q[3] - incidence*GRID) + OLD*GRID < external[3]
        else:
            assert tag in ("lower", "right") and q[3] == 0
    n = len(axes)
    center = Shot(exe, mesh, q, [0]*5)
    full = Shot(exe, mesh, q, [radius if j in axes else external[j] for j in range(5)])
    preconditioner = inv([[row[j].center() for j in axes] for row in center.rows[:n]])
    bounds = []
    for i, row in enumerate(preconditioner):
        shift = sum(center.residual[k]*row[k] for k in range(n)).sup()*GRID/radius
        defect = sum((I(i == j) - sum(row[k]*full.rows[k][col] for k in range(n))).sup()
                     for j, col in enumerate(axes))
        # Mean derivative along the external s segment at the free center.
        level_error = sum(row[k]*full.rows[k][3] for k in range(n)).sup()*external[3]/radius
        bounds.append(shift+defect+level_error)
    assert max(bounds) < 1
    assert full.box[0].b < 0 and full.box[2].a > 0 and full.box[3].a >= 0 and full.box[4].a > 0
    assert full.bs.a > 0 and full.js.b < 0 and full.speed.b < 0 and full.mult.inside(0,1)
    if n == 5:
        assert full.j5r.b < 0 and full.br.a <= 0 <= full.br.b
        assert full.box[4].inside("9.90", "9.95") and full.box[3].a > incidence+OLD
    elif tag in ("upper", "r12", "right"):
        assert full.br.a > 0
    else:
        assert full.br.b < 0
    return mesh, full, bounds


def verify(blobs):
    rows, anchors = grid(blobs), references(blobs)
    inputs = blobs["centers.txt"].decode("ascii").splitlines()
    assert len(inputs) == len(ORDER)
    report = ["PASS mesh with 85 segments and 84 exact polynomial face joins"]
    solutions = {}
    with TemporaryDirectory() as root:
        work = Path(root)
        for name in ("binary.hpp", "clock.cpp"):
            (work/name).write_bytes(blobs[name])
        exe = work/"clock"
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++20", "-O2", "clock.cpp",
                        "-o", str(exe)], cwd=work, check=True)
        for tag, line in zip(ORDER, inputs):
            label, *tokens = line.split()
            assert label == tag and len(tokens) == 5
            q = list(map(int, tokens))
            mesh, y, bounds = contraction(exe, tag, q, anchors["upper"][0][3])
            solutions[tag] = y
            num, mismatch = tube_error(rows, tag, y)
            report.extend(("", f"{tag} panels {mesh[0]} order {mesh[1]} "
                           f"tails {y.runs[0]} {y.runs[1]} grid radius {y.e[0]}"))
            for i, bound in enumerate(bounds):
                report.append(f"row {i+1} {I(bound).show()}")
            for name, interval in zip(("H", "y", "U", "s", "r"), y.box):
                report.append(name + " " + interval.show(20))
            for name, interval in (("gamma", y.box[4]/6400), ("p", y.box[3]/640),
                                   ("L", y.length), ("period", 128*y.length)):
                report.append(name + " " + interval.show(20))
            curvature = (y.br*y.j5s-y.bs*y.j5r)/(y.js*y.bs*y.bs)
            for name, interval in (("dx/du", y.speed), ("multiplier", y.mult),
                                   ("Bs", y.bs), ("Br", y.br), ("Js", y.js),
                                   ("J5r", y.j5r), ("J5s", y.j5s), ("ds/dr", -y.br/y.bs),
                                   ("curvature", curvature)):
                report.append(name + " " + interval.show())
            if tag in ("peak", "tight"):
                assert curvature.b < 0
                report.append("stationary point with negative curvature")
            if tag in anchors:
                used = clock_join(exe, mesh, y, anchors[tag])
                report.append("clock radius fraction " + I(used).show())
            report.append(f"PASS graph inclusion in {num} row(s), radius fraction " + I(mismatch).show())
    peak = solutions["peak"].box
    tight = solutions["tight"].box
    assert all(a.a < b.a <= b.b < a.b for a, b in zip(peak, tight))
    chain = [solutions[k].box[4] for k in ORDER if k != "tight"]
    assert all(a.b < b.a for a, b in zip(chain, chain[1:]))
    assert chain[0].inside("5.3", "5.4") and chain[-1].inside("13.6", "13.7")
    assert solutions["level"].box[4].inside("9.8", "9.9")
    low, high = solutions["level"].box[3], solutions["upper"].box[3]
    assert low.a < high.a < high.b < low.b < tight[3].a
    report.append("PASS the level check covers the entire independent s enclosure at r=10")
    report.extend(("", "PASS nested peak checks", "PASS 11 certificates at 10 distinct points"))
    return ("\n".join(report)+"\n").encode("ascii")


if __name__ == "__main__":
    if len(sys.argv) != 1:
        raise SystemExit("No arguments expected.")
    blobs = packet()
    expected = (HERE/"result.txt").read_bytes()
    if sha256(expected).hexdigest() != EXPECTED:
        raise SystemExit("Hash mismatch for result.txt")
    if verify(blobs) != expected:
        raise SystemExit("Transcript mismatch.")
    print("PASS 11 certificates at 10 distinct points, all graph inclusions and reference clock checks")
