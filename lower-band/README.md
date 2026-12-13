# Global stability on a longer interval below the fold

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematical research with OpenAI Codex (GPT-6)

**Every positive solution converges to the positive equilibrium for $0.0004\le\gamma\le0.0008$** on the line through [Taprooted's periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). We vary only $\gamma$ in [Pierre Gabriel's reduced autonomous ODE](https://doi.org/10.3934/mbe.2015.12.789), with $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$.

The [new proof](LOWER.md) covers $[1/2500,3/4000]$. The [previous proof](../first-loss/ATTRACTION.md) covers $[3/4000,1/1250]$. The common endpoint belongs to both, so the combined interval is eight times as long as the previous one.

If a trajectory failed to converge, there would be a compact recurrent set away from equilibrium. On it the quantity $x=\log(2W^{1/\gamma}Q)$ has a maximum $M$. A candidate maximum fails if its own past contains a larger value of $x$. There is also a useful alternative for $M\le3$. Whenever $y=\log(2Q)$ gets below $-18$, an earlier crossing of $y=-18$ must satisfy an energy test. We can exclude **all** such crossings separately. This removes the need to follow nearly stationary candidates for very long times. To handle slower changes of $y$ as $\gamma$ decreases, we prove new comparison estimates and extend the checked range of $x$ on that boundary to $-258$.

[Validation](VALIDATION.md) explains how we check entire boxes. [Reproduction instructions](VERIFICATION.md) describe the [scalar checks](bounds.py) and the [full calculation](cover.txt). The result is a written computer-assisted proof with internal AI review. It concerns the limiting ODE alone. It has no new Lean certification or external peer review.

## Where can global attraction first fail?

Write $\gamma_\ast$ for the [least failing exponent](../witness-line/TRANSITION.md) on this line. Combine the new result with the [small-exponent theorem](../periodic-fold/ENERGY.md) and [existence of a periodic orbit at the fold](../periodic-fold/PROOF.md), where $\gamma_f\approx0.00082876589144$. The remaining possibilities are
$$
 \boxed{\displaystyle
 \gamma_\ast\in
 \left(\frac1{131328},\frac1{2500}\right)
 \ \cup\
 \left(\frac1{1250},\gamma_f\right].}
$$

The first interval is still open for investigation. A failure there could precede recovery of global attraction by $1/2500$. The proof gives no monotonicity in $\gamma$ and leaves the equality $\gamma_\ast=\gamma_f$ unresolved.

