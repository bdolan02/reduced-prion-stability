# Reproduce the lower-interval proof

From this directory in the companion repository run

~~~sh
python3 -I -B verify.py
~~~

For up to three concurrent checker processes, use

~~~sh
python3 -I -B verify.py --jobs 3
~~~

The [replay](verify.py) uses only the Python standard library and a C++20 compiler. It requires Python 3.9 or newer, assertions enabled, and a writable temporary directory from which programs can run. Set the CXX environment variable to the compiler executable if needed. The reference build used Python 3.9.6 and Apple Clang 21.0.0 with the flags below.

~~~sh
c++ -std=c++20 -O3 -Wall -Wextra -ffp-contract=off cover.cpp -o cover
~~~

Compilation is in a temporary directory with exactly the listed source files. Use IEEE 754 binary64, round to nearest with ties to even, gradual underflow, no excess precision, no contraction, no unsafe reassociation and no fast math. The arithmetic justification is in [VALIDATION.md](VALIDATION.md). Diagnostic checks are no substitute for these assumptions.

## What runs

1. Check [eight dependency hashes](inputs.sha256) against files from [commit 14c5aff](https://github.com/bdolan02/reduced-prion-stability/commit/14c5aff05a879f8a7cc71f07941fd6a4f9abfc99). The replay requires the adjacent first-loss and periodic-fold directories. It uses no network access.
2. Recheck all three rows of [the attracting region](../first-loss/TRAP.md) with the pinned [trap.py](../first-loss/trap.py). The new proof needs its second row. Run [bounds.py](bounds.py) for the estimates in [the proof](LOWER.md). It uses rational arithmetic and exponential Taylor bounds through degree 96 with a geometric upper tail. Compare both outputs byte for byte with [trap.txt](../first-loss/trap.txt) and [bounds.txt](bounds.txt).
3. Rebuild [cover.cpp](cover.cpp) with the two new and two pinned headers. Run every pair of interval and rectangle indices. Each process checks its binary subdivision tree and total weight. The Python driver verifies the successful exits, transcript fields and presence of all 56 roots. It compares the complete output in canonical order with [cover.txt](cover.txt). Changing the number of workers changes only the order of progress messages.

## Reference totals

| $40000\gamma$ | Roots | Accepted boxes | Step attempts | Greatest depth | Code 10 |
|---|---:|---:|---:|---:|---:|
| $[16,18]$ | 8 | 95,409 | 29,409,119 | 21 | 419 |
| $[18,20]$ | 8 | 82,103 | 24,556,223 | 21 | 402 |
| $[20,22]$ | 8 | 72,686 | 21,102,913 | 21 | 362 |
| $[22,24]$ | 8 | 65,498 | 18,393,380 | 22 | 345 |
| $[24,26]$ | 8 | 62,188 | 16,988,986 | 22 | 371 |
| $[26,28]$ | 8 | 60,855 | 16,332,359 | 22 | 356 |
| $[28,30]$ | 8 | 60,747 | 16,058,331 | 22 | 376 |
| **All** | **56** | **499,486** | **142,841,311** | **22** | **2,631** |

Attempts include steps on boxes later subdivided and rejected steps. Code 10 means transfer to the separately checked boundary. Every accepted leaf has a proved exclusion. The first run took about 20 minutes of cumulative process time, or about seven minutes elapsed with three workers.

The [earlier interval](../first-loss/ATTRACTION.md) is used only to join the two theorems at $3/4000$. Its full computation and the periodic-branch results have [their own](../first-loss/VERIFICATION.md) [replay instructions](../periodic-fold/VERIFICATION.md). The new replay reuses the earlier analytical lemmas, model operations and scalar trap checks. It does not rerun the earlier cover or the fold calculation. This is a computer-assisted mathematical proof under the stated arithmetic assumptions. It has no new Lean verification or human peer review.

