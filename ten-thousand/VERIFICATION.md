# Reproducing the interval calculation

From this directory in the companion repository, run

~~~sh
python3 -I -B verify.py
~~~

The following version runs up to three checker processes concurrently.

~~~sh
python3 -I -B verify.py --jobs 3
~~~

[The replay](verify.py) needs Python 3.9 or later with its standard library, assertions enabled, a C++20 compiler and a writable temporary directory from which executables can run. It works offline. Set CXX to the compiler executable to select one. We used Python 3.9.6 and Apple Clang 21.0.0. The compiler command in the temporary directory is equivalent to

~~~sh
clang++ -std=c++20 -O3 -Wall -Wextra -ffp-contract=off cover.cpp -o cover
~~~

The proof assumes IEEE binary64, round to nearest with ties to even, gradual underflow, no excess precision, no fast math, no contraction and no unsafe reassociation. See [the validation argument](VALIDATION.md).

## What is checked

1. The script checks 15 [dependency hashes](inputs.sha256) for inputs from [the preceding revision](https://github.com/bdolan02/reduced-prion-stability/commit/75c8d7b47d6b9ac8051b79439a10190b7fe99aa3). Keep the adjacent first-loss, lower-band, lower-extension and periodic-fold directories. It copies the two required headers to a fresh directory with the new sources.
2. It runs the [original energy neighborhood checks](../first-loss/trap.py), [earlier scalar checks](../lower-band/bounds.py) and [new rational checks](bounds.py). The last script checks the new [entry estimate](ENTRY.md), both strict decay bounds, the four boundary cutoff margins, the Taylor bounds, all 280 nonzero speed comparisons and 245 primitive estimates in [levels.hpp](levels.hpp). A zero in any of the 43 unused cells makes no exclusion. The three transcripts must agree exactly, including [bounds.txt](bounds.txt).
3. It builds [cover.cpp](cover.cpp) and runs all nine closed rectangles on each of four adjoining closed exponent panels. The program requires full weight in every root. The script requires all process exits to succeed, checks the labels and admissible codes and compares every output byte to [cover.txt](cover.txt). Concurrent runs can report progress in different orders. The comparison is in fixed order.

The analytical lemmas are identified in [the proof](EXTENSION.md). Joining intervals uses the earlier results at their shared endpoints. Their computations have separate instructions in [lower-extension](../lower-extension/VERIFICATION.md), [lower-band](../lower-band/VERIFICATION.md), [first-loss](../first-loss/VERIFICATION.md) and [periodic-fold](../periodic-fold/VERIFICATION.md).

## Rate corollary

The [convergence-rate argument](RATE.md) has a separate [rational check](rate.py). Run it from this directory and compare with [rate.txt](rate.txt).

~~~sh
python3 -I -B rate.py
~~~

This checks the determinant and polynomial identities, bounds the separation of the eigenvalues and verifies strict signs at both endpoints of each numerical bracket. The compactness and nonlinear estimates are proved in the text.

## Recorded totals

| $40000\gamma$ | Roots | Accepted boxes | Step attempts | Greatest depth | Code 10 |
|---|---:|---:|---:|---:|---:|
| $[4,5]$ | 9 | 178,776 | 50,838,000 | 25 | 163 |
| $[5,6.25]$ | 9 | 155,577 | 42,061,473 | 23 | 269 |
| $[6.25,7.5]$ | 9 | 117,431 | 29,970,011 | 22 | 289 |
| $[7.5,8.875]$ | 9 | 101,366 | 24,300,740 | 22 | 300 |
| **All** | **36** | **553,150** | **147,170,224** | **25** | **1,021** |

Step attempts include work on boxes subsequently split. Code 10 invokes a separately excluded boundary case. No boundary box uses that code. The exponent range is continuous. The count of accepted boxes is a subdivision count and has no statistical interpretation.

The SHA-256 digest of the full transcript is 83f4e1c1720af16dabf7e6410c27c3952389617a232d5c3ad928ca92d364bb6e. The initial run with three workers took about 411 seconds elapsed. A clean rebuild took about 429 seconds and reproduced every byte. A separate traversal with integer endpoints visited the upper halves first and matched every root count. Both used the same leaf integrator. To test a different implementation, see the [rescaled calculation](rescaled/README.md). Separate AI reviews of the derivation, scalar constants, implementation and transcript found no blocking flaw under the stated assumptions. There is no Lean certification of this extension.
