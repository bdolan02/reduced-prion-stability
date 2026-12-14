# Reproduce the calculation

From this directory in the companion repository run

~~~sh
python3 -I -B verify.py
~~~

To run up to three checker processes concurrently, use

~~~sh
python3 -I -B verify.py --jobs 3
~~~

[The replay](verify.py) uses Python 3.9 or later with its standard library, assertions enabled, a C++20 compiler and a writable temporary directory from which executables can run. It needs no network access. Set CXX to the compiler executable if desired. The recorded build used Python 3.9.6 and Apple Clang 21.0.0. The compiler invocation in a temporary directory containing the selected headers is equivalent to

~~~sh
clang++ -std=c++20 -O3 -Wall -Wextra -ffp-contract=off cover.cpp -o cover
~~~

The proof assumes IEEE binary64, round to nearest with ties to even, gradual underflow, no excess precision, no fast math, no contraction and no unsafe reassociation. Preserve these assumptions when changing the compiler. See [the validation argument](VALIDATION.md).

## What is checked

1. The script compares 12 [input hashes](inputs.sha256) with files from [the earlier companion revision](https://github.com/bdolan02/reduced-prion-stability/commit/b13e79c55b41aed0d1b97a22d8dbe3f28a31cbe5). The adjacent first-loss, lower-band and periodic-fold directories are required. The two inherited headers are copied to a fresh directory alongside the explicit list of new sources.
2. Run the [original trap checks](../first-loss/trap.py), the [previous scalar checks](../lower-band/bounds.py) and the new [rational inequalities](bounds.py). Compare all three outputs with the stored transcripts. The new checks include the [entry estimate](ENTRY.md), the four level comparisons, all 279 nonzero speed comparisons and 245 primitive bounds in the actual [integer arrays](levels.hpp). The 44 zero cells make no exclusion. See [bounds.txt](bounds.txt).
3. Build [cover.cpp](cover.cpp). Run the four closed panels and eight closed rectangles in every combination. Require successful process exits, full weight in every root, the prescribed labels, admissible codes, consistent counts and exact agreement with [cover.txt](cover.txt). Concurrent runs can report progress in a different order. The comparison is in fixed order.

The mathematical proof also relies on the earlier analytical lemmas identified in [EXTENSION.md](EXTENSION.md). Prior global intervals enter only when joining the three theorems at their common endpoints. The earlier cover and fold computations have separate reproduction instructions in [lower-band](../lower-band/VERIFICATION.md), [first-loss](../first-loss/VERIFICATION.md) and [periodic-fold](../periodic-fold/VERIFICATION.md).

## Recorded totals

| $40000\gamma$ | Roots | Accepted boxes | Step attempts | Greatest depth | Code 10 |
|---|---:|---:|---:|---:|---:|
| $[8.875,10]$ | 8 | 64,505 | 16,645,548 | 21 | 250 |
| $[10,12]$ | 8 | 96,299 | 24,991,809 | 21 | 422 |
| $[12,14]$ | 8 | 76,460 | 18,720,023 | 21 | 443 |
| $[14,16]$ | 8 | 62,249 | 14,772,172 | 22 | 431 |
| **All** | **32** | **299,513** | **75,129,552** | **22** | **1,546** |

Steps include attempts on boxes subsequently split. Code 10 invokes the already excluded boundary case. The calculation used about ten minutes of cumulative process time. A clean rebuild and replay with three workers took about 208 seconds elapsed and reproduced the complete transcript byte for byte. These runs used the same implementation. They do not constitute a separate review of the mathematical argument.
