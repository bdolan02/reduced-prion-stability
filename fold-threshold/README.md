# The exact first failure of global attraction

[bdolan02](https://github.com/bdolan02) · 14 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6)

In [Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789), fix
$$
 \lambda=\mu=M_p=1,\quad \delta=1/16384,\quad
 \tau=1/8192,\quad \omega=512,\quad p=0
$$
and vary $\gamma>0$. This is the line through [Taprooted's periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The equilibrium $e=(4202496/257,1,1/514)$ remains locally asymptotically stable. The [first loss of global attraction](THEOREM.md) occurs exactly at the fold of periodic orbits,
$$
 \boxed{\gamma_*=\gamma_f},\qquad
 0.000828765891437608503154<\gamma_f<0.000828765891437608503155 .
$$

This identifies **where** the first failure occurs and **what obstructs convergence**. At equality the fold cycle is the only nonempty compact invariant set in the positive octant avoiding the equilibrium. Every strictly positive initial state approaches that cycle or $e$. An open set approaches the cycle. This loss occurs while all sufficiently small perturbations of $e$ still decay.

![Global attraction below the fold and coexistence above it](threshold.svg)

| Exponent on this line | Conclusion for positive states |
|---|---|
| $0<\gamma<\gamma_f$ | Every solution converges to $e$. |
| $\gamma=\gamma_f$ | Exactly one nonconstant periodic orbit. Two modes of approach to it, with different rates and phase behavior. |
| $\gamma_f<\gamma\le 0.00082882080078125$ | Exactly two cycles. Every solution approaches $e$, the attracting cycle or the saddle cycle. The states approaching the saddle separate the two basins. |
| $0.00082882080078125<\gamma\le1/640$ | At least two cycles by the [previous continuation](../periodic-fold/CONTINUATION.md). No full count is asserted here. |

Cycles are counted up to time shift. The proof neither assumes nor deduces monotonicity of failure for all larger exponents. The previously open interval from $1/1250$ to the fold is closed by two arguments.

1. [Through 13/16000](../upper-strip/EXTENSION.md), maxima and a second surface suffice to exclude every compact obstruction.
2. [At and just below the fold](THEOREM.md), one must allow arbitrarily many oscillations. Instead of waiting for them to end, minimize a scalar over crossings on a compact set. Away from the fold a validated comparison contradicts minimality. Near it a strict return inequality works right up to equality. The possible equality case determines the entire invariant set.

## Further results

* [Nearby lines](NEARBY.md) have a smooth first-failure threshold given by the moving fold, including for some positive incidence exponents. [Sensitivity](SENSITIVITY.md) gives the four first derivatives in normalized parameters. All four are positive at the central point. The neighborhood size is unspecified.
* [Basins and connections](BASINS.md) and the [explicit two-cycle interval](TWO_CYCLES.md) identify the common boundary and give orbits from the saddle to each attractor. [The basin geometry](GEOMETRY.md) shows that the common boundary is a smooth cylinder at and just above the fold.
* [Delay and phase](DELAY.md) explain how long oscillations can precede convergence from below. If $g=\gamma_f-\gamma$, the leading time to reach a small attracting neighborhood of $e$ can be about $280.139/\sqrt g$, half as large, or bounded. The choice depends on the initial state's fate at the fold.
* A [uniform formula](PROFILE.md) describes moving initial states across the boundary. For fixed initial states on the boundary the next term is about $784.116\log(1/g)$. The remaining error is bounded on compact sets after the indicated corrections.
* Fixing $\gamma=1/640$ instead gives a [second fold along the incidence parameter](incidence/README.md). For every $0\le p<p_c$, where $p_c\approx0.00706475660828$, at least two positive cycles coexist. They merge at $p_c$. This does not locate a global stability transition in $p$.

## Checking the argument

See the [reproduction guide](VERIFICATION.md), [section enclosures](VALIDATION.md), [second clock](rescaled/README.md) and [integer checker](fixed/README.md). The [earlier intervals](earlier/README.md) can also be covered with the same integer method. From the repository root, the command below reproduces the new computations using the earlier lower-interval result.

~~~sh
python3 -I -B fold-threshold/verify_all.py --route update --jobs 2
~~~

For a full route including the earlier interval proofs use the primary or integer option in the guide.

## Credit and limits

[Gabriel](https://arxiv.org/abs/1406.1807) supplied the mathematical model. [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) supplied a periodic counterexample to unrestricted global attraction and the section coordinates behind this study. That earlier counterexample already suffices to refute the universal stability assertion. The fixed-line threshold question is a further problem. This work builds on [earlier proofs by bdolan02](https://github.com/bdolan02/reduced-prion-stability/tree/22d74115d7d2843eb1b6b80741e6be3bc991d76d). Those historical files retain the open questions as they stood at the time.

These are computer-assisted mathematical arguments with separate AI checks. The new results have no Lean formalization or human peer review. They concern the autonomous limiting ODE, with no conclusion about measured biological responses or the full growth-fragmentation equation. Other parameter families and the global dynamics above the stated counting range remain subjects for investigation.
