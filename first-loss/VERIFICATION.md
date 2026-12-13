# Reproducing the calculations

From this directory in the companion repository, run

~~~sh
sh replay.sh
~~~

The [script](replay.sh) builds in a temporary directory, runs the calculations serially and compares the output byte for byte. It uses no network access. The local passage part reads the adjacent [periodic-fold](../periodic-fold/) directory after checking [nine file hashes](passage/fold-inputs.sha256) against commit [d750b03](https://github.com/bdolan02/reduced-prion-stability/commit/d750b0317a883c956d8ae0bf24f4056f0b7e71f8). The earlier point and branch results remain premises for that part. See [their verification instructions](../periodic-fold/VERIFICATION.md) for a separate replay.

## Requirements

Use a POSIX shell, Python 3.9 or newer with assertions enabled, a C++20 compiler, cmp and shasum. The global cover assumes IEEE binary64, ties to even, gradual underflow, no excess precision, no contraction and no unsafe reassociation. Preserve the flag -ffp-contract=off and avoid fast math. The separate [passage code](passage/replay.sh) uses GMP with its C++ binding, signed 128-bit integers and 64-bit long. The tested toolchain was Python 3.9.6, Apple Clang 21.0.0 and GMP 6.3.0. Set the CXX environment variable to choose a compiler. If needed, supply GMP include and library search paths through the compiler environment.

To check just the global argument without GMP or the earlier fold directory, run the following in a fresh copy of this directory and compare with the linked outputs.

~~~sh
python3 -I -B bounds.py
python3 -I -B trap.py
c++ -std=c++20 -O3 -Wall -Wextra -ffp-contract=off cover.cpp -o cover
./cover
~~~

## What each check establishes

* [bounds.py](bounds.py) verifies the scalar estimates in [the proof](ATTRACTION.md) and [the arithmetic argument](ARITHMETIC.md) with fractions and two-sided Taylor bounds. See [bounds.txt](bounds.txt).
* [trap.py](trap.py) checks polynomial identities and all three estimates for the [attracting regions](TRAP.md). See [trap.txt](trap.txt).
* [cover.cpp](cover.cpp) takes no arguments. It must exit successfully and report all eight root boxes and full weight in each root. The [recorded run](cover.txt) used 82,102 leaves and 50,683,861 attempted integration steps, including work on boxes later split. Each leaf has a contradiction, with no undecided boxes accepted. The maximum depth was 23. This is a finite proof using bounds across boxes. Point samples do not supply coverage. The run took approximately 392 seconds for the executable alone. The effort limits only request subdivision. A depth failure is fatal.
* The [passage verifier](passage/passage.cpp) uses a separate integer-based interval calculation. See [passage.txt](passage/passage.txt) for the graph and return estimates. Its optional [prediction script](passage/predict.py) generated starting guesses and has no role in validating the bounds.

If any comparison fails, investigate the discrepancy before using that run as a reproduction. The proofs also require the analytical arguments in the linked notes. A transcript alone cannot validate those arguments.

## Review status

Separate Codex agents reviewed the attracting-region proof, the global argument, the Taylor-model implementation and the local passage argument. Checks included a separate rational calculation of the energy and barrier inequalities, all 400 basis products in the cubic model, high-precision one-step comparisons, partition tests, a rebuild of the passage calculation and an independent check of the slow-passage constant. Numerical samples are diagnostics. The full global cover uses one implementation. These checks are internal AI review. No independent human review or Lean proof of these results is claimed.
