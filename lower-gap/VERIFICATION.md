# Reproducing the connected stability interval

Use Python 3.9 or later with its standard library, assertions enabled, a C++20 compiler, and a writable temporary directory that permits execution. The checks work offline. Keep the neighboring directories from [the preceding revision](https://github.com/bdolan02/reduced-prion-stability/commit/07d4baa5b54bc34b2058fdb3e3eab284ad21df27). Run the commands below in the directory containing this file. Omit the jobs option for serial execution. Set CXX to the compiler executable if needed.

## The entire primary calculation

~~~sh
python3 -I -B verify_interval.py --jobs 3
~~~

[This driver](verify_interval.py) creates a temporary directory and checks [55 prior files](previous.sha256) before using them. It replays the [energy bounds](../periodic-fold/ENERGY.md), both [previous](../ten-thousand/RATE.md) and [current](RATE.md) rate calculations, and all five primary interval programs. It extracts rational panel endpoints from the reproduced outputs, checks the complete list of starting rectangles on each panel and verifies overlap or equality at every join.

| Calculation | Closed panels | Starting rectangles across all panels |
|---|---:|---:|
| [New segment](EXTENSION.md) | 9 | 90 |
| [Beginning at 1/10000](../ten-thousand/EXTENSION.md) | 4 | 36 |
| [Lower extension](../lower-extension/EXTENSION.md) | 4 | 32 |
| [Lower band](../lower-band/LOWER.md) | 7 | 56 |
| [Upper end](../first-loss/ATTRACTION.md) | 1 | 8 |
| **Total** | **25** | **222** |

The primary total is **2,612,485 terminal boxes and 548,644,456 attempted steps**. The last line of a successful run reads “All five primary calculations reproduced”. The argument down to arbitrarily small positive exponents comes from the energy proof on $(0,1/131328]$. The numerical cover starts at its included right endpoint. The written reductions and the floating-point assumptions remain part of the proof.

Neither the local passage calculation near the fold nor the continuation of periodic solutions enters the stability calculation. The [claim about the least failure](README.md) also uses [the transition theorem](../witness-line/TRANSITION.md) and the [fold proof](../periodic-fold/PROOF.md), which have separate arguments and [fold verification instructions](../periodic-fold/VERIFICATION.md).

## Checking just the new contribution

~~~sh
python3 -I -B verify.py --jobs 3
python3 -I -B rate.py
python3 -I -B robust.py
python3 -I -B rescaled/verify.py --jobs 3
~~~

* The [primary driver](verify.py) verifies [14 inherited inputs](inputs.sha256). In a temporary build it adjusts the scaling divisor and its comment in the inherited header, then checks [the attracting neighborhood](../first-loss/trap.py) and the [new scalar bounds](bounds.py) against their exact output, including [bounds.txt](bounds.txt). These cover the height, energy and crossing bounds, the new comparisons, the step widths and the scalar remainder bounds.
* The driver builds [cover.cpp](cover.cpp). For every exponent panel it covers seven rectangles of possible maxima and three of possible contacts. It reconstructs each entire binary tree with integer arithmetic, checks the reason counts and volume, then compares every row, including the SHA-256 of the preorder tree, with [cover.txt](cover.txt). A reason 10 transfers a maximum to a separately excluded contact. The transfer is one way. See [the proof](EXTENSION.md) and [arithmetic details](VALIDATION.md).
* Compare the output of [rate.py](rate.py) with [rate.txt](rate.txt). It uses rational arithmetic for identities, orderings and isolating intervals. The [nonlinear rate argument](RATE.md) and [small-parameter estimates](UNIFORMITY.md) are analytical.
* Compare the output of [robust.py](robust.py) with [robust.txt](robust.txt) for the polynomial identities used in the [perturbation proof](ROBUSTNESS.md). The existence of a common neighborhood follows from the two limiting arguments there. The periodic conclusions also use the earlier [validated continuation](../periodic-fold/CONTINUATION.md). No numerical perturbation radius is asserted.
* The [second program](rescaled/verify.py) changes the time variable, eliminates the reciprocal from the flow equations, uses degree 13 in time in place of 12, and implements its own tests and subdivision. It compares all 90 results with [its own transcript](rescaled/cover.txt). See [its separate validation](rescaled/README.md). The order of progress messages can depend on scheduling. The final comparison uses the fixed order of the transcripts.

### Primary results on the new segment

| $131328\gamma$ | Terminal boxes | Step attempts | Greatest depth | Transfers |
|---|---:|---:|---:|---:|
| $[1,1.375]$ | 247,041 | 25,810,975 | 29 | 11 |
| $[1.375,1.875]$ | 191,963 | 20,902,073 | 29 | 14 |
| $[1.875,2.625]$ | 174,013 | 19,725,135 | 26 | 26 |
| $[2.625,3.625]$ | 138,079 | 16,049,568 | 26 | 32 |
| $[3.625,4.875]$ | 109,175 | 12,678,792 | 25 | 60 |
| $[4.875,6.5]$ | 95,577 | 11,182,039 | 24 | 73 |
| $[6.5,8]$ | 67,314 | 7,844,012 | 23 | 71 |
| $[8,10]$ | 70,922 | 8,497,991 | 24 | 89 |
| $[10,13.25]$ | 84,150 | 10,128,923 | 24 | 141 |
| **Total** | **1,178,234** | **132,819,508** | **29** | **517** |

The second calculation on the same segment used 1,387,323 terminal boxes and 138,323,956 attempted steps, with maximum depth 30 and 656 transfers. Each calculation exhausts the two starting surfaces on its own. The secondary counts are excluded from the primary total.

| Ordered transcript | SHA-256 |
|---|---|
| Primary | 1d6c9a2cf5253a707118b4eb3fe283e83fe85b4bbf49f180c4db4d64f07c9fed |
| Rescaled | 5b690602d2d02ae03ee5d5871cbd0dda32e031a9ce8c7b0d31e53aa4e3bfbdd3 |

## Numerical assumptions and review

We used Python 3.9.6 and Apple Clang 21.0.0. The new drivers compile with C++20, -O3, -Wall, -Wextra, -fno-fast-math and -ffp-contract=off. They require IEEE 754 binary64 operations, round to nearest with ties to even, gradual underflow, no excess precision, no unsafe reassociation and no contraction. Keep assertions enabled throughout. A different platform or compiler may change the subdivision. Treat a transcript mismatch as a failed reproduction requiring investigation.

Both implementations are AI-assisted work from one research effort and share analytical hypotheses. Two separate AI reviewers examined the analysis and arithmetic, including independent reconstructions of tree coverage, checks on scalar comparisons and sampled coefficient enclosures. These reviews did not rerun both complete integrations. The verification scripts perform the actual integrations from source. The counts and hashes alone cannot certify enclosures. There is no Lean verification of this extension or external peer review.
