# How the periodic solutions were found

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted numerical work with OpenAI Codex (GPT-6)

These calculations generated guesses and diagnostics. The [proof](CONTINUATION.md) uses interval enclosures, independently of numerical convergence. See [PROOF.md](PROOF.md) for the parameter line through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) in [Gabriel's reduced system](https://arxiv.org/abs/1406.1807).

![Attracting and saddle cycles meeting at the fold](branches.svg)

[figure.py](figure.py) draws the polynomial predictors used in the validated continuation, converting $L$ to period $128L$. The drawing is illustrative. The plot starts well above the small-$\gamma$ stability bound.

## Two sections

[trace.cpp](trace.cpp) starts at $x=-1$, $H<0$, near $H=-5.93$, $y=-10.1$, $r=6400\gamma=10$. Classical RK4 integrates the flow and its first derivatives. Bisection locates the next observed descending crossing. Correcting for the crossing time gives the return derivative in $(H,y)$, with an additional column for the parameter. Newton correction and tangent prediction give [21 rows](grid.csv) at $\gamma=(100-j)/64000$ for $j=0,\ldots,20$. The [arclength run](arc.csv) instead intersects the zero set with planes orthogonal to the predictor tangent in $(H,y,r)$, allowing passage through a turn. It extends past the theorem's endpoints for exploration.

The CSV columns include the two multiplier real parts, the magnitude of any imaginary part, $\det(I-P)$ and the spectral radius for the return derivative $P$. The extrema of $Q$ and their difference are sampled along the integration grid. The residual is the Euclidean norm in the corrected system. The determinant diagnostic subtracts the exponential of the integrated divergence, which equals the transverse determinant at an exact periodic return. The last two columns give $\|(P-I)^{-1}\|_\infty$ and $\|P-I\|_\infty\|(P-I)^{-1}\|_\infty$. The condition number rises from about 20 at $1/640$ to 24.5 at $1/800$ and about 6382 near the turn at arclength row 107. A fixed-parameter Newton solve becomes singular at the fold.

A separate implementation, [return_taylor.cpp](return_taylor.cpp), starts from the upward $W=1$ section used by [147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282). It uses a degree-20 Taylor method in time with second-order derivatives and a different phase convention. It varies $G=64000\gamma$, switching near the turn to $\log Q$. See [the numerical branches](branch_2.csv). The [decimal replay](decimal_replay.py) uses a separate degree-32 recurrence in original time for $V,W,Q,Y=QW^{1/\gamma}$, central differences and 41-digit decimal arithmetic. Its [output](decimal_4.txt) checks the two orbits at both selected values and the augmented fold problem.

| Parameter and type | Period | Return multipliers |
|---|---:|---|
| $1/640$ attracting | 1839.867155 | 0.425703, 0.105953 |
| $1/800$ attracting | 1762.156990 | 0.341153, 0.261400 |
| Fold | 1547.961742 | 1, 0.229840 |
| $1/800$ saddle | 1509.153095 | 1.648271, 0.076635 |
| $1/640$ saddle | 1587.244755 | 1.703964, 0.040548 |

The table rounds numerical values. See the [independent intervals](disk.txt) for rigorous bounds. Over the requested 21 rows, reducing the RK4 step in original time from .25 to .125 and then .0625 changed the reported periods by at most $1.63\cdot10^{-8}$ and $1.11\cdot10^{-9}$ respectively. Comparing the .0625 run with the second solver at step 2, the period and multiplier differences were below $1.32\cdot10^{-10}$ and $1.1\cdot10^{-12}$. These comparisons are empirical.

The corrected upward crossing at $1/640$ gives $V\approx8396.045283688$, $Q\approx1.905386036\cdot10^{-9}$. The earlier posted estimates for the period and multipliers were $1839.86715215$ and $(0.4242,0.1099)$. The period discrepancy is about $2.52\cdot10^{-6}$. Both calculations indicate attraction. We have not identified the cause of the differences. No claim about basin fractions is used.

## Optional numerical reproduction

Run these commands in a copy of this directory. The commands create local executables and diagnostic files. Last digits can change with compiler and platform.

~~~sh
c++ -O3 -std=c++17 trace.cpp -o trace
./trace 0.25 > coarse.csv
./trace 0.125 > medium.csv
./trace 0.0625 > fine.csv
./trace 0.25 0.05 300 > arclength.csv
c++ -O3 -std=c++17 -ffp-contract=off return_taylor.cpp -o return_taylor
./return_taylor 2 > upward.csv
python3 -I -B decimal_replay.py 4 > decimal-replay.txt
python3 -I -B figure.py
~~~

The decimal replay reads the supplied branch_2.csv. To regenerate the initial polynomials, [guess.cpp](guess.cpp) solves the section equation at seven equispaced parameter nodes per segment and [predict.py](predict.py) interpolates and rounds the first two coefficients to enforce exact shared endpoints. The following example produces the first segment. The complete ranges are recoverable from [segments.txt](segments.txt), each given by the constant coefficient of the independent coordinate plus or minus its linear coefficient in units of $10^{-15}$.

~~~sh
c++ -O3 -std=c++17 guess.cpp -o guess
printf 'stable 6 6.05\n' | python3 -I -B predict.py ./guess arc.csv
~~~

[refine.cpp](refine.cpp) uses GMP floating point and the time recurrence in [flow.hpp](flow.hpp) to improve isolated guesses. It takes four coordinates in shooting order, dimension, panel count, Taylor order and Newton iteration count. For example, with GMP in the compiler search path, the following gives a high-precision fold guess from a rounded starting point.

~~~sh
c++ -O3 -std=c++17 refine.cpp -lgmpxx -lgmp -o refine
./refine -4.0443 -9.4996 12.09345 5.3041017052 4 176 34 4 > rough.txt
./refine $(cat rough.txt) 4 360 71 1
~~~

The choice of guesses has no bearing on the proof once the checks in [VERIFICATION.md](VERIFICATION.md) pass.
