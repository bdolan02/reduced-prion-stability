# Global attraction from arbitrarily small positive exponents through 1/1250

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

In [Pierre Gabriel’s autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789), fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. Vary only $\gamma$.

**Result.** For every $0<\gamma\le 1/1250$ and every strictly positive initial state, the solution exists for all forward time and converges to the Lyapunov stable equilibrium $(4202496/257,1,1/514)$.

The [new proof](EXTENSION.md) supplies the missing interval between [the small-exponent energy argument](../periodic-fold/ENERGY.md) and [the result starting at 1/10000](../ten-thousand/EXTENSION.md). Its closed interval $[1/131328,53/525312]$ meets the former endpoint exactly and overlaps the latter. A new integral inequality estimates how far a trajectory would have to climb before it could turn around. It lets us exclude all possible recurrent sets away from the equilibrium without a bound on their periods.

## Where can global attraction first fail?

[Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) supplied the periodic counterexample at $\gamma=1/640$ and the scaled chart. On this same line the [least failure](../witness-line/TRANSITION.md) satisfies
$$
  1/1250 < \gamma_* \le \gamma_f < 0.000828765891437608503155,
$$
where $\gamma_f$ is the [previously enclosed fold of periodic solutions](../periodic-fold/PROOF.md). Equality of $\gamma_*$ with $\gamma_f$ remains open. Global attraction already fails in general. The explicit numerical interval here is for one line in the abstract ODE.

## How sensitive is this conclusion?

The [perturbation theorem](ROBUSTNESS.md) gives one relative open neighborhood of the four normalized parameters in which every $0<\gamma\le1/1250$ is still stable, including for small positive $p$. The proof gives some extra width above $1/1250$ without a numerical value. In that neighborhood the periodic fold also persists, with two cycles of different stability types between the fold and $1/640$ for exponents strictly above the fold. We have no explicit size for the neighborhood.

## Rate and dependence on the starting state

* The [sharp exponential rate](RATE.md) in original time changes between a real eigenvalue and a complex pair twice. It is asymptotic to $257\gamma$ as $\gamma$ tends to zero. There is no single positive rate on the whole interval.
* Even when the rate follows the parameter, the [best multiplier in the original coordinates](UNIFORMITY.md) stays bounded as $\gamma$ tends to zero on a fixed compact set of positive starts exactly when all its starts have $W_0=1$. The proof gives its order for sets with $W_0\le1$ and a limit after exponential rescaling if some $W_0>1$.

## Checking the result

Use the [verification guide](VERIFICATION.md) for one command to rebuild all five primary calculations, the energy comparisons and the rate bounds. The new interval has a [primary arithmetic argument](VALIDATION.md) and a [separate calculation in a different time variable](rescaled/README.md). Both start from the same analytical reduction. Two further AI reviewers checked the mathematics and the computations in different ways. The extension is a computer-assisted written proof without Lean certification or human peer review.
