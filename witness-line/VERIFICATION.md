# Checking the change in global attraction

We vary only $\gamma$ in [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/386#issuecomment-7657971705) for the autonomous limiting system of [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789). All conclusions below concern the positive octant with the other parameters fixed as in [STABILITY.md](STABILITY.md).

| Parameter range | Conclusion | Evidence |
|---|---|---|
| $0<\gamma\le1/262656$ | Every positive solution converges to the stable equilibrium | [Energy argument](STABILITY.md) |
| $1/262656<\gamma<.001562492$ | Contains the first failure of global attraction. Its precise location and mechanism are unknown | [Compactness and continuation](TRANSITION.md#4-existence-of-a-first-loss) |
| $.001562492\le\gamma\le.001562508$ | A hyperbolic attracting periodic orbit and an attracting equilibrium coexist. The least period is in $(1839.5,1840.2)$ | [Uniform contraction and crossing proof](TRANSITION.md) |

Local stability of the equilibrium holds on the entire positive line. There is no monotonicity assertion about the set where global attraction fails. The proof does not follow a periodic branch all the way to the first loss.

## Reproduction

Run in this directory with Python 3.9 or later and assertions enabled. Only the standard library is required.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

The first command fetches one [pinned text file by Taprooted](https://raw.githubusercontent.com/Taprooted/left-to-solve-biology/e2fc29dfea55206ed4139745317676f892623c62/proofs/prion-general-incidence-global-stability.lean). It checks SHA-256 before parsing the integer data. No downloaded code executes. For offline reproduction supply an unmodified local copy.

~~~sh
python3 -I -B verify.py /path/to/prion-general-incidence-global-stability.lean
~~~

The required SHA-256 is

~~~text
a1068d06904870fb14d74c3111c4a2c57fc0c7313d5c20a466dc4f6a558c09dc
~~~

[verify.py](verify.py) compares four regenerated outputs byte for byte with the retained files. It also compares both tables of outward rounded bounds. See [replay.txt](replay.txt).

* [identities.py](identities.py) checks [15 polynomial identities](identities.txt) over the rationals, including the Hurwitz calculation, rescaling, kernel and energy derivative. In the energy section the script uses $Q=q/c$, $I=\int_v^u L(s,v)\,ds$ and a derivative multiplied by $D$. The script implements the product rule with the stated derivatives of the variables.
* [bounds.py](bounds.py) checks [38 explicit comparisons](bounds.txt) and additional assertions for parameters, exponents and inequalities. For $0\le t<62$ it encloses $e^t$ between the degree-60 Taylor sum and that sum plus $t^{61}/(61!(1-t/62))$.
* [tube.py](tube.py) reads 27 sets of coefficients. It uses trivariate polynomials over the rationals, a cross product formula for the inverse matrix, and analytic estimates valid over a full parameter interval. It checks the chart seams, positivity, nonsingularity, 81 velocity bounds, 54 derivative bounds, crossing and time estimates. The five columns of [tube.txt](tube.txt) are the bounds from (1) in [TRANSITION.md](TRANSITION.md) rounded up in millionths.
* [recheck.py](recheck.py) independently implements the same written estimates using integer polynomials with common denominators and signed minors. It checks all entries of the adjugate product. Its [output](recheck.txt) gives the 243 seam equalities, chart bounds, crossing tests, exact period enclosure and maxima. The table entries agree in all 135 positions. Both implementations use the same external coefficients and the same mathematical inequalities.

The first ratio is compared strictly with four millionths **before** rounding. Its largest upper bound rounded up to trillionths is $0.000003974514$. The largest transverse face ratio is below $.891$ and the largest derivative ratio below $.704$. The resulting time enclosure lies inside $[1839.573226,1840.161177]$.

## Attribution and limits

The earlier [large-ratio energy](https://github.com/bdolan02/reduced-prion-stability/blob/a5cbb60590bd2ac2bbc22f5254f34377ea99fc38/simultaneous/history/LARGER_RATIO.md) already implies stability at $\gamma/b=1/51400$ on this line. The new sufficient bound reaches $\gamma/b=32$. This compares sufficient estimates only. The larger-ratio proof and other computer-assisted stability ranges are unnecessary for the new argument.

Taprooted supplied the periodic counterexample at $1/640$, the coordinate system, 27 charts and their coefficients, the trial velocity formula, the contraction strategy and the approximate period. See [the construction](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/386#issuecomment-7657971705) and [the Lean proof](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The present interval estimates use enlarged charts and include explicit derivative and least-period bounds. Our argument uses the numerical coefficients as exact input and verifies their required properties directly.

At $g=1/640$, Taprooted's smaller charts sit in the enlarged ones under the same linear rescaling of both transverse coordinates at every seam. The original closed traversal therefore yields a fixed point of the enlarged return map. Uniqueness identifies our orbit at the center with that traversal.

[147as001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282) independently reported numerical evidence for an attracting cycle at the center and estimated a period near $1839.867152$. That value lies inside our interval. We do not use those numerical calculations as proof or certify their reported multipliers.

Independent AI review covered both written proofs. A separate AI reviewer implemented the second chart calculation from the mathematics before seeing the first implementation or its output. The public version of that check accepts a local input path and has a version-independent output header. The calculus, trajectory comparisons, limit arguments, contraction implication and continuation step require mathematical review beyond executing these scripts. These results have no new Lean certification, human peer review or claim to platform credit.

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6)
