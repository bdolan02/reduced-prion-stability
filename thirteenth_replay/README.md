# Reproducing the one-thirteenth proof

Read [the theorem](../THIRTEENTH.md), [the low-side argument](../THIRTEENTH_LOW.md) and [the high-side bounds](../THIRTEENTH_CHECKS.md) together. From the repository root, run

```sh
python3 -I -B verify_thirteenth.py
```

Use Python 3.9 or newer, a Unix-like environment and `clang++` supporting C++17, 128-bit integers and sanitizer traps. The [driver](../verify_thirteenth.py) uses a temporary directory, compiles four C++ sources, runs the Python and C++ checks serially and compares all eight outputs with the saved files. It also checks that the embedded high rows agree with [the input](../high_rows.txt). No network or installed Python packages are needed. Keep assertions enabled. A complete run takes several minutes on the reference setup. A failed comparison or an unfinished calculation does not certify a sign.

| Region or condition | Primary | Separate check |
|---|---|---|
| $0<y\le1$, $x<1$ | [Profiles and bounds](../low_thirteenth.py), [lag helper](../low_mass.cpp), [output](../low_thirteenth.txt) | [Derivation](low_review.md), [bounds](low_review.py), [fixed mesh](low_review_mass.cpp), [output](low_review.txt) |
| $y\ge1$, $D\le x<1$ | [12 panels](../tilt_certificate.py), [output](../tilt_certificate.txt) | [Analytic reduction](low_review_tilt.md), [rational check](low_review_tilt.py), [output](low_review_tilt.txt) |
| $y\ge1$, $D>x$, $x<1$ | [Finite and tail checks](../thirteenth_high.cpp), [output](../thirteenth_high.txt) | [Derivation](replay_high.md), [finite](replay_high.cpp), [tail](replay_tail.py), [finite output](replay_high.txt), [tail output](replay_tail.txt) |
| Parameter coverage and $y=1$ | [Tracker for 66 row intersections](../tilt_certificate.py) | [Common refinement into 70 cells](low_review_join.py), [output](low_review_join.txt) |

The two join counts agree. The second program splits at $\lambda=3$ in every exponent band, including four in which the low profiles have no break there. The [correction](low_review_tilt.md) is zero on both sides of the join.

## Scope of verification

The checks use directed integer or rational bounds on entire intervals. The independent programs were written by separate AI reviewers with access to the mathematics and the common profile data. They include alternative integral bounds and different subdivisions. Agreement tests the computations under the written argument. The reduction to the inequalities, use of compactness and convergence argument still require mathematical review. There is no Lean verification or claim of peer review. The calculation deals only with the autonomous ODE.
