# Stability on the closed interval $[0.0001,0.0008]$

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematical research with OpenAI Codex (GPT-6)

For [Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789), fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. Only the exponent $\gamma$ varies on this line through [Taprooted’s periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453).

**Every positive solution exists globally forward and converges to $(4202496/257,1,1/514)$ for $1/10000\le\gamma\le1/1250$.** The equilibrium is also Lyapunov stable. This interval includes both endpoints and every exponent between them.

| Closed interval | Proof |
|---|---|
| $[1/10000,71/320000]$ | [New extension](EXTENSION.md) |
| $[71/320000,1/2500]$ | [Previous extension](../lower-extension/EXTENSION.md) |
| $[1/2500,3/4000]$ | [Lower interval](../lower-band/LOWER.md) |
| $[3/4000,1/1250]$ | [First interval below the fold](../first-loss/ATTRACTION.md) |

## Why the smaller exponents require another argument

Failure of convergence would give a compact recurrent set away from equilibrium. Consider the maximum of $x=\log(2W^{1/\gamma}Q)$ on that set. The [new local estimate](ENTRY.md) forces the maximum above $-2$. It admits the additional strip from $-2$ to $-1$, which we check explicitly. The estimate includes two ways to verify strict energy decay. A separate upper estimate in [Section 2](EXTENSION.md) gives $x<8.525$ on compact positive sets invariant in both time directions for **all** positive exponents on this line.

Following a putative maximum backward must preserve its upper bound on $x$. When the second coordinate becomes very small, we can transfer the test to a boundary crossing. An exact relation between the coordinates gives $x>-520$ at such a crossing. We retain the wider range down to $-618$ as a check. The [calculation](VERIFICATION.md) treats parameter intervals as a third coordinate, so the conclusion covers a continuum. See [arithmetic and guards](VALIDATION.md), [rational checks](bounds.txt) and the [transcript](cover.txt). A [second calculation](rescaled/README.md) uses a new time variable, the exact coordinate relation and its own subdivision.

## How fast solutions approach equilibrium

The [rate theorem](RATE.md) gives a sharp quantitative consequence. On any compact set of positive starting states, the distance from equilibrium is bounded by the initial distance times $C_K e^{-\rho(\gamma)t}$ in the original model time. The constant $C_K$ can be chosen uniformly on the stability interval and must depend on the starting set. The best common exponent is approximately $0.000050013149849$. [Exact comparisons](rate.txt) give rational brackets.

[Gabriel’s Proposition 10](https://arxiv.org/pdf/1406.1807#page=9) supplies the earlier local stability result. On this fixed line the sharp local decay rate increases strictly from $\gamma=1/10000$ through $\gamma=1/640$. The slowest linear mode changes near $\gamma=0.00012230896418$. This change happens **inside** the stability interval. Even the periodic example has a locally attracting equilibrium.

## Where attraction can first fail

Together with [the small-exponent energy theorem](../periodic-fold/ENERGY.md) and [the periodic orbit at the fold](../periodic-fold/PROOF.md), the result locates the [first failure of global attraction](../witness-line/TRANSITION.md) in
$$
 \boxed{\displaystyle
 \gamma_\ast\in\left(\frac1{131328},\frac1{10000}\right)
 \ \cup\ \left(\frac1{1250},\gamma_f\right],\qquad
 \gamma_f\approx0.00082876589144.}
$$

Earlier loss followed by recovery remains possible. These results do not establish monotonicity or identify the first failure with the fold.

This is a written computer-assisted proof for the reduced system. Its conclusions concern the mathematics of that system alone. Separate AI reviewers examined the analysis and the numerical method. The new result has no Lean certification or human peer review.
