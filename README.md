# Stability of the reduced prion model

When does every positive solution of the autonomous moment equations converge to the endemic equilibrium? This repository gives partial analytical results for the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) based on [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789).

**Main result.** With $R_0>1$ and $p\ge0$, the [research note](NOTE.md) proves global asymptotic stability throughout $p+\gamma\ge1$, with no restriction on the positive ratio $\delta/\mu$. A weighted argument reaches part of $p+\gamma<1$. The full question remains open in this work.

| Argument | Range | Supporting files |
| --- | --- | --- |
| Relative entropy with an integral correction | $p>1$, every $\gamma>0$ | [Lean](Above.lean) · [polynomial and numerical checks](check.py) |
| Strict Lyapunov function using a power inequality | $0\le p<1$, $\gamma\ge1-p$ | [Lean](Below.lean) |
| Weighted entropy | Additional sufficient conditions in [Section 4](NOTE.md) | [Rational checks](weighted.py) |
| Planar entropy and a linear filter | $p=1$ or zero saturation | [Section 5](NOTE.md#5-continuation-stability-and-the-planar-boundary-cases) |

[Nondecreasing denominators](DENOMINATORS.md) extends the first argument to an abstract family with plateaus, including a constant denominator. It is a separate written result.

## Reproduce the calculations

The manifest pins Lean 4.33.1 and Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. In a Lean environment with Lake, run the following from this directory. The cache step downloads Mathlib build artifacts on a fresh machine.

```sh
lake exe cache get
lake build Above Below
lake env lean Above.lean
lake env lean Below.lean
python3 -I -B check.py
python3 -I -B weighted.py
```

The Lean files print their axiom dependencies. The checked declarations use only `propext`, `Classical.choice` and `Quot.sound`.

- `Above.derivative` differentiates the energy along the normalized rates, including the integral term. `Above.loss_nonneg` proves that its negative derivative is nonnegative. The derivative can be zero at points other than the equilibrium. Section 2 identifies the largest invariant subset.
- `ReducedModel.derivative` gives the derivative in Section 3. `ReducedModel.dissipation` and `ReducedModel.pairing_neg` establish strict decrease away from equilibrium. The Lean expression uses $y-z-(s+t)zB_t$ for $(s+t)z(B_{s+t}-B_t)$.
- These theorems assume the normalized coordinate relations and rates. The change of variables, compactness, invariance and convergence are written proofs. No complete Lean proof of the registered theorem is claimed.

Both Python checks use only the standard library. Run with assertions enabled. [Expected output for Section 2](check.txt) includes an exact polynomial identity with 22 monomials per side and 1,856 numerical derivative comparisons. [Expected output for Section 4](weighted.txt) covers 52,500 rational cases. Finite checks help detect errors in the formulas. They do not establish global stability.

## Scope and attribution

[bdolan02](https://github.com/bdolan02) · 12 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6). The note records overlapping results from Gabriel, Sy-Zhang and Taprooted, the hypotheses of each argument, and the remaining gap. Independent external review is welcome.

The claims concern the limiting autonomous ODE only. No experimental or clinical inference is made. This repository is separate from the [official verification process](https://lefttosolve.com/biology/verify).
