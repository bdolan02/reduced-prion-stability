# Reproducing the first-loss calculation

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematical research with OpenAI Codex (GPT-6)

The [main theorem](THEOREM.md) is a written proof with finite arithmetic parts. For example, the checker bounds trajectories and compares two marks. The deduction from a minimum over a compact invariant set to a statement about **all** positive trajectories is a mathematical argument in the text. No program here checks a Lean theorem.

## 1. Starting from the repository root

Use a local checkout containing the two new directories, [upper-strip](../upper-strip/README.md) and [fold-threshold](README.md), alongside the earlier files. The [input manifest](prior.sha256) lists 163 earlier files from [revision 22d7411](https://github.com/bdolan02/reduced-prion-stability/tree/22d74115d7d2843eb1b6b80741e6be3bc991d76d). The driver verifies their hashes at the beginning and end. It compiles temporary programs locally and makes no network requests.

Requirements are Python 3.9 or later with standard library and assertions enabled, a C++20 compiler with signed 128-bit integers, and the GMP library including the C++ interface. Use a trusted compiler and headers. Set CXX to the compiler executable and GMP_PREFIX to the GMP installation prefix if needed. The default compiler is c++. Python options -I and -B isolate the interpreter and avoid bytecode caches. The numerical searches use binary64 with round-to-nearest, gradual underflow, no fast math and no fused contraction. Do not change the floating-point environment during a run.

~~~sh
python3 -I -B fold-threshold/verify_all.py --route update --jobs 2
~~~

The number of workers can be 1, 2 or 3. The default is 1. Use a temporary directory with free space for the generated programs and schedules. Some individual schedules exceed 100 MB. The full routes can take hours.

| Route | Contents beyond the common exact checks | Result checked |
|---|---|---|
| core | No global domain covers | Arithmetic lemmas, fold, branch, section and local coefficients only |
| update | Both new primary calculations, both rescaled calculations, 30 integer roots, 10 extra marked roots | New conclusions using the earlier global interval through $1/1250$ |
| primary | Earlier five primary covers, both new primary calculations and the extra 10 integer roots | A full route through the theorem and its upper counting extension |
| integer | [160 earlier roots](earlier/README.md), [30 new roots](fixed/README.md) and the extra 10, all checked in integers | A full route using integer acceptance tests for every enclosure |
| all | All of these calculations | Cross-checks the two complete routes and the second clock |

For a complete replay of every included route run

~~~sh
python3 -I -B fold-threshold/verify_all.py --route all --jobs 3
~~~

A successful run exits with code zero and prints a final line beginning with PASS for the selected route. A discrepancy in any transcript, a rejected leaf, a missed bound or a compilation failure stops the run. Reproducing a particular tree can depend on floating-point proposal choices in the compiler and math library. On the integer route an untrusted proposal is only an input to a fresh proof of all inequalities. The integer verifier reconstructs the initial domains from the root indices.

## 2. Logical order

1. **Equations, compactness and endpoints.** Read [the normalization and compactness argument](../lower-gap/ROBUSTNESS.md#1-normalization-and-compactness), [the energy estimate](../periodic-fold/ENERGY.md) and [the trapping tests](../first-loss/TRAP.md). The energy result handles every $0<\gamma\le1/131328$. The common arithmetic checks rerun energy, trap and the polynomial identities of robust.py.
2. **Earlier global exclusion.** The [previous driver](../lower-gap/VERIFICATION.md) checks the exact joins of five primary covers from the energy interval through $1/1250$. It covers 25 closed panels, 222 roots, 2,612,485 leaves and 548,644,456 step attempts. Alternatively the [new integer calculation](earlier/README.md) uses a new height estimate, a new partition and the same upper bounds as the next part. It begins at $19/2560000<1/131328$ and ends at $1/1250$. Its analytical conclusion starts at $1/131328$. The 160 integer roots give 1,727,448 terminal boxes and 120,465,041 validated steps.
3. **The requested upper interval.** [The proof](../upper-strip/EXTENSION.md) and [its numerical details](../upper-strip/VALIDATION.md) handle $32\le40000\gamma\le32.5$, joining the earlier result at exactly $1/1250$. Three contact rectangles are excluded without using the subsequent maximum exclusion. Then the seven maximum rectangles may transfer to those contacts.
4. **The fold and first return.** The [point calculation](../periodic-fold/PROOF.md), [second shooting calculation](../periodic-fold/DISK.md) and [continuation](../periodic-fold/CONTINUATION.md) establish the fold and two periodic branches. The [passage proof](../first-loss/passage/PASSAGE.md) and [its checker](../first-loss/passage/CHECKS.md) supply the central graph, its secant bounds and finite differences for the first return. The driver recomputes point.txt, disk.txt, chain.txt and passage.txt along with the polynomial and join tests. The fold is identified by the equations and their certified root enclosure. There is no equality test on rounded decimal approximations.
5. **The remaining strip through the exact threshold.** The [outer and marked tests](VALIDATION.md) run on $32.5\le40000\gamma\le33.15625$. The outer calculation gives uniform bounds and a first mark. Only after that deduction does the marked calculation rule out a proposed minimum. Its code 14 discards parameters provably above $33.15065$ in $40000\gamma$. The fold upper bound is strictly smaller. [The argument at equality](THEOREM.md#4-what-happens-at-the-fold) is separate from exclusion below the threshold.
6. **Exact count just above.** [The counting proof](TWO_CYCLES.md) uses the same outer result and [ten additional marked tests](above/verify.py) on $67892/2048\le40000\gamma\le67897/2048$. Both the C++ program and the Python wrapper require zero parameter discards. There are 1,302 leaves and 156,683 validated propagations. The [rational margins](above/bounds.txt) apply to the signed return argument. The extra test is unnecessary for the first-loss result.
7. **Dynamics and derivatives.** Read [nearby parameters](NEARBY.md), [basins](BASINS.md), [their geometry](GEOMETRY.md), [delay](DELAY.md), [the uniform profile](PROFILE.md) and [threshold derivatives](SENSITIVITY.md). The [delay](delay.txt), [cubic](profile.txt) and [sensitivity](sensitivity.txt) checks each integrate at two panel counts and orders. The cubic calculation uses the improved inclusion implied by the four original contraction rows. The driver tests all four upper bounds before using this radius. The [figure](threshold.svg) is regenerated from archived predictors for illustration only.
8. **Varying the incidence exponent.** The [second continuation](incidence/README.md) fixes $\gamma=1/640$ and connects the two previously certified endpoints along a curve with a strict maximum of $p$. Every route includes [the 164 new rows](incidence/result.txt), the joins and the new point enclosure. This check is separate from the global exclusion in steps 2–6.

## 3. Comparing the covers

| Domain and stage | Primary leaves | Other clock | Integer leaves |
|---|---:|---:|---:|
| $32\le q\le32.5$ | 20,036 | 19,252 | 20,036 |
| $32.5\le q\le33.15625$ · outer | 22,183 | 21,025 | 22,183 |
| Same · marked | 5,109 | 5,608 | 5,109 |
| Total for these 30 roots | 47,328 | 45,885 | 47,328 |

Here $q=40000\gamma$. The [upper-strip second calculation](../upper-strip/rescaled/README.md) and [threshold second calculation](rescaled/README.md) change the clock and recompute their own trees. They share the mathematical reduction. The [integer verifier](fixed/README.md) uses the primary trees and chosen durations for these 30 roots. It validates 4,183,021 propagations using a $2^{-72}$ grid, its own coefficient enclosures, first-exit tests, remainder bounds, scalar comparisons and subdivision checks. Hence the matching integer leaf counts are expected. The number of primary step attempts includes searches on boxes subsequently split. It is not the number of steps in the accepted schedules.

The additional marked run includes seven negative controls. They require rejection of a truncated schedule, trailing data, excessive depth, an unused label, an excessive step count, an invalid duration format and an attempted discard of the upper half of the parameter interval. Even if arithmetic checks succeed, the mathematical proof, the programs, the compilation toolchain, integer range estimates and their interfaces still require scrutiny. Separate AI reviews are not substitutes for human review or proof-assistant verification.
