# Stability of the reduced prion model

When does every positive solution of the autonomous moment equations converge to the endemic equilibrium? This repository gives partial analytical results for the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) based on [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789).

**Lean theorem.** [ReducedModel.stability_filter](FilterGlobal.lean) proves Lyapunov stability and convergence of every positive forward solution for $R_0>1$ whenever

$$
p+\gamma\ge1 \quad\text{or}\quad \omega M_p=0 \quad\text{or}\quad \delta\ge\mu \quad\text{or}\quad \delta/\mu\text{ lies in the interval below.}
$$

**All exponents at $\delta\ge\mu$.** The [new proof](FILTER.md) handles $\delta>\mu$ by showing that every positive forward solution enters a region where a single energy decreases strictly away from equilibrium. This establishes the conclusion of Section 6 directly on forward solutions. The [equal-rate proof](Stability.lean) supplies the boundary.

**Interval around equal rates.** With $a=\delta/\mu$, $b=Q_*/V_*$, $\alpha=(1+\omega M_p Q_*)^{-1}$ and $\beta=1-\alpha$, put $M=2+2/b$. The [unequal-rate extension](BAND.md) applies to every $p\ge0$ when

$$
|a-1|\le\min\left\{\frac18,\sqrt{\frac{\alpha\min\{b\gamma,\beta\gamma^2\}}{32bM^2}}\right\}.
$$

This includes $\delta=\mu$ and a [checked unequal-rate example](BandExample.lean) with $a=0.9999$, $b=1/10$, $\alpha=1/2$ and $\gamma=1/100$. [Two exact states](BAND.md#why-changing-a-constant-cannot-finish-the-proof) show why simply changing the quadratic weight cannot cover the whole parameter space.

The [proof guide](FORMAL.md) explains the argument, the scope of the quantifiers and a checked comparison with the exact definitions of [PR 32](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/32). This is a partial result for the original autonomous equations. The full problem remains open here.

**Written results.** For $R_0>1$, the [research note](NOTE.md) proves global asymptotic stability whenever **either** $p+\gamma\ge1$ **or** $\delta\ge\mu$. The proof covers every positive initial state. It also gives explicit regions below both boundaries.

In particular, writing $a=\delta/\mu$, the result holds for all $p\ge0$ at $a\ge 2/(2+\gamma^3)$, and also at $a\ge23/25$ when $\gamma\ge1/4$. In the first bound the case $\gamma>1$ follows directly from the exponent condition. The part of parameter space with $0<a<1$, $0<\gamma<1-p$ and positive saturation is only partly covered.

| Argument | Range | Supporting files |
| --- | --- | --- |
| Relative entropy with an integral correction | $p>1$, every $\gamma>0$ | [Lean](Above.lean) · [polynomial and numerical checks](check.py) |
| Strict Lyapunov function using a power inequality | $0\le p<1$, $\gamma\ge1-p$ | [Lean](Below.lean) |
| Weighted entropy | Additional sufficient conditions in [Section 4](NOTE.md) | [Rational checks](weighted.py) |
| Planar entropy and a linear filter | $p=1$ or zero saturation | [Section 5](NOTE.md#5-continuation-stability-and-the-planar-boundary-cases) |
| Energy weighted by the reciprocal denominator | Remaining exponents at $a\ge1$ | [Section 6](NOTE.md) · [Lean theorem](FilterGlobal.lean) · [rational checks](reciprocal.py) |
| Different weights on either side of the equilibrium | A rate interval below $a=1$ for each exponent | [Section 7](NOTE.md) · [rational checks](rescale.py) |

[Nondecreasing denominators](DENOMINATORS.md) extends the first argument to an abstract family with plateaus, including a constant denominator. It is a separate written result.

## Further written results

Write $b=Q_*/V_*$, $\alpha=(1+hQ_*)^{-1}$ and $\beta=1-\alpha$ as in Section 1.

- [Conditional excursion estimates](EXCURSIONS.md) prove stability for every $p\ge0$ when $1/10\le a\le1$, $b\ge a$, $0<\beta\le1/2$ and $0<\gamma\le10a^2/(35a+6)$. In particular this covers the test case $a=b=0.1$, $\alpha=0.5$, $p=0$, $\gamma=0.01$.
- [A comparison using Hölder’s inequality](HOLDER.md) extends Section 4 under its exponent condition to $1-p-\gamma\le 2a+b$. It also gives an all-exponent result for $a,b\ge1/10$, $0<\beta\le1/2$ and $\gamma\ge(3-\sqrt5)/2$.
- [Two filters in a single energy](JOINT.md) cover all exponents at $1/10\le a\le1$, $b\ge1$, $0<\beta\le1/2$. This resolves the earlier test at $a=0.1$, $b=1$, $\alpha=0.5$, $p=0$, $\gamma=0.01$.
- [A logarithmic bound](LOGBOUND.md) covers every $p\ge0$ when $0<\gamma\le\min(a,1/8)$, $a\le1/\sqrt{10}$, $b\ge1/4$ and $0<\beta\le1/2$. With $a=1/10$ and the same saturation range, it also covers $b\ge1/5$ for $0<\gamma\le1/40$.
- [Slow-coordinate proof](SLOW.md) gives a positive threshold for $\gamma$ at each fixed $a,b,\alpha$, uniform in $0\le p\le1$.
- [Small-coupling proof](COUPLING.md) gives a positive threshold for $b$ at fixed $a,\alpha$ when $\gamma$ stays above a fixed positive lower bound. These two existence results do not assert a common threshold as $b$ and $\gamma$ tend to zero together.
- [Two obstructions](OBSTRUCTIONS.md) explain why two simpler inequalities fail. One uses a prescribed input, and the other tests a single state. Neither is a periodic solution of the autonomous system.
- [Global stability near the threshold](FILTERS.md) covers every fixed $a,p,\gamma$ in the remaining region when $R_0$ is sufficiently close to 1 from above. A second criterion in the same note works far from threshold for some parameters.
- [Two further sufficient conditions](LIMITS.md) use bounds on the limit set. The note includes exact examples showing why dropping both restrictions from the original argument without changing the proof cannot work.

These supplements are separate from the main note submitted in [Left to Solve biology PR 245](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/245). They are written mathematical arguments. The pull request is a contribution for human review.

## Reproduce the calculations

The manifest pins Lean 4.33.1 and Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. In a Lean environment with Lake, run the following from this directory. The cache step downloads Mathlib build artifacts on a fresh machine.

```sh
lake exe cache get
lake build
lake env lean FilterGlobal.lean
lake env lean Above.lean
lake env lean Below.lean
lake env lean Joint.lean
python3 -I -B check.py
python3 -I -B weighted.py
python3 -I -B filters.py
python3 -I -B limits.py
python3 -I -B joint.py
python3 -I -B reciprocal.py
python3 -I -B rescale.py
python3 -I -B logbound.py
python3 -I -B excursions.py
python3 -I -B holder.py
```

The build reports the axiom dependencies of the main declarations. The checked declarations use only `propext`, `Classical.choice` and `Quot.sound`.

- `Above.derivative` differentiates the energy along the normalized rates, including the integral term. `Above.loss_nonneg` proves that its negative derivative is nonnegative. The derivative can vanish away from the equilibrium. `Above.loss_eq_zero_iff` identifies this curve. `Above.zero_loss_orbit` proves that a positive solution staying on it throughout a neighborhood of a time must be at equilibrium then, assuming the auxiliary coordinate implication $r=z\implies y=z$. These last two lemmas extend the original submission's algebra.
- `ReducedModel.derivative` gives the derivative in Section 3. `ReducedModel.dissipation` and `ReducedModel.pairing_neg` establish strict decrease away from equilibrium. The Lean expression uses $y-z-(s+t)zB_t$ for $(s+t)z(B_{s+t}-B_t)$.
- In [Joint.lean](Joint.lean), the three Reciprocal lemmas check the pairing in Section 6, the weighted square inequality and the final adverse case. Five Joint lemmas check the joint-filter identity and coefficient, the mixed-quadrant square bound, the frozen-coordinate identity and the quadratic correction estimate. Two LogFilter lemmas prove the scalar square comparisons and the polynomial estimate for the logarithmic bound. These are algebraic results under explicit hypotheses. Section 7 is a written proof.
- [Stability.lean](Stability.lean) combines the original field, normalization, compactness, stability and convergence for $p+\gamma\ge1$, zero saturation or equal rates. [Band.lean](Band.lean) extends this to the interval above. The submitted [note](NOTE.md) describes an earlier stage of the verification. [FilterGlobal.lean](FilterGlobal.lean) adds all larger rate ratios. The remaining formal gap is confined to positive saturation, $p+\gamma<1$ and $\delta<\mu$ outside that interval.

The Python checks use only the standard library. Run with assertions enabled. [Expected output for Section 2](check.txt) includes an exact polynomial identity with 22 monomials per side and 1,856 numerical derivative comparisons. [Expected output for Section 4](weighted.txt) covers 52,500 rational cases. [Filter checks](filters.txt) include 144 exact linearizations. The [limit-set calculations](limits.txt) combine two rational counterexamples with numerical sign tests. [Joint filter tests](joint.txt) cover the region constants, 729 sampled bounds and 2,187 substitutions. [Section 6 tests](reciprocal.txt) check 112,732 exact rational cases. [Section 7 tests](rescale.txt) cover 192 scalar comparisons and two obstructions. [Logarithmic bound checks](logbound.txt) reproduce the floor and endpoint constants. [Excursion checks](excursions.txt) verify rational bounds for the exponential and the scaling constants. [Hölder checks](holder.txt) cover all seven parameter rows. Finite checks help detect errors in the formulas. They do not establish global stability.

## Scope and attribution

[bdolan02](https://github.com/bdolan02) · 12 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6). The note and proof guide record contributions from Gabriel, theopavlove, Sy-Zhang and Taprooted, the hypotheses of each argument, and the remaining gap. Independent external review is welcome.

The claims concern the limiting autonomous ODE only. No experimental or clinical inference is made. This repository is separate from the [official verification process](https://lefttosolve.com/biology/verify).
