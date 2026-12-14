# A larger interval of global attraction

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Every positive solution of [Gabriel's autonomous limiting ODE](https://doi.org/10.3934/mbe.2015.12.789) converges to the positive equilibrium on the closed interval $0.000221875\le\gamma\le0.0008$** when $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. We vary only the exponent on [Taprooted's parameter line](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The equilibrium is Lyapunov stable throughout.

| Closed interval | Argument |
|---|---|
| $[71/320000,1/2500]$ | [New theorem](EXTENSION.md), including $1/4500$ and $1/4000$ |
| $[1/2500,3/4000]$ | [Earlier extension](../lower-band/LOWER.md) |
| $[3/4000,1/1250]$ | [First interval below the fold](../first-loss/ATTRACTION.md) |

The new lower endpoint is exact. In the scaled parameter used in the calculation it is $40000\gamma=71/8$, which can be represented exactly in binary. It lies below both target values.

## How the proof works

A failure of convergence would give a compact recurrent set disjoint from equilibrium. Pick a point where $x=\log(2W^{1/\gamma}Q)$ takes its largest value on that set. We can rule out the point by finding **any earlier time** with a larger value, or by showing that some other necessary bound must fail. The proof covers nonperiodic recurrent sets as well.

The [new attracting neighborhood](ENTRY.md) keeps the maximum above $-1$ even at these smaller exponents. During a large excursion, one of the coordinates can change slowly. Integrating a bound for its effect gives a tighter estimate than charging the worst value for the entire trip. A second argument bounds the squared speed and shows when the proposed maximum would have to be exceeded. The [verified calculation](VERIFICATION.md) applies these tests to entire parameter boxes. [Arithmetic details](VALIDATION.md) and [the full transcript](cover.txt) accompany the proof.

## What remains

Together with [attraction for $0<\gamma\le1/131328$](../periodic-fold/ENERGY.md) and [a periodic orbit at the fold](../periodic-fold/PROOF.md), the result restricts the [least failing exponent](../witness-line/TRANSITION.md) to
$$
 \boxed{\displaystyle
 \gamma_\ast\in
 \left(\frac1{131328},\frac{71}{320000}\right)
 \ \cup\
 \left(\frac1{1250},\gamma_f\right],\qquad
 \gamma_f\approx0.00082876589144.}
$$
There may be an earlier loss followed by recovery. These results do not imply monotonicity or identify the first loss with the fold.

This is a written computer-assisted result for the autonomous system. It makes no claim about the full structured equation or experimental phenomena. The new extension has been checked by the producing AI with repeated builds and additional diagnostics. It has no independent reviewer sign-off, human peer review or Lean certification.
