# An interval of global attraction below the fold

[bdolan02](https://github.com/bdolan02) · AI-assisted research with OpenAI Codex (GPT-6)

**Every positive solution converges to the equilibrium for $0.00075\le\gamma\le0.0008$** on the line through [Taprooted's periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). This includes $\gamma=1/1280$. We vary only $\gamma$ in [Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789), keeping $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$, $p=0$.

A failure of attraction would leave a compact recurrent set away from equilibrium. Pick a point of the set where $x=\log(2 W^{1/\gamma}Q)$ is largest. Even if the set has no period, its entire past must respect the same maximum. The proof rules out every possible position of this point. When $y=\log(2Q)$ is very negative, an energy estimate transfers the test to $y=-18$. This avoids putting an arbitrary cutoff on a positive variable.

| Result | Where to look |
|---|---|
| An attracting neighborhood and a necessary upward crossing of $x=-1$ | [Local and recurrent dynamics](TRAP.md) |
| Global attraction on the closed interval | [Proof](ATTRACTION.md), [arithmetic](ARITHMETIC.md) and [cover](cover.txt) |
| A bound on time spent near the fold and a leading asymptotic constant | [Local passage](passage/PASSAGE.md) and [checks](passage/CHECKS.md) |
| Rebuild instructions and limitations | [Verification](VERIFICATION.md) |

**Where the first failure can still occur.** Write $\gamma_\ast$ for the [least failure](../witness-line/TRANSITION.md) and $\gamma_f\approx0.00082876589144$ for the [fold](../periodic-fold/PROOF.md). Combining this work with the [smaller-exponent result](../periodic-fold/ENERGY.md) and the [periodic branches](../periodic-fold/CONTINUATION.md) gives
$$
 \gamma_\ast \in
 \left(\frac1{131328},\frac3{4000}\right)
 \ \cup\
 \left(\frac1{1250},\gamma_f\right].
$$
The gap between the two attraction results matters. These arguments do not establish that attraction varies monotonically with the exponent or that the fold is the first loss.

**Slow passage.** For every $0<\gamma<\gamma_f$ an orbit that enters the specified neighborhood on the marked return section must leave it within $130/\sqrt{\Delta}$ returns, with $\Delta=6400(\gamma_f-\gamma)$. For the stated entry strip the number of returns needed to cross the middle grows as $C_\ast/\sqrt{\Delta}$, where $14.4778<C_\ast<14.4779$. This describes long transients in the equations. The orbit might later re-enter the neighborhood. This local result uses the earlier validated branch. The global attraction proof above is independent of that calculation.

These are written, computer-assisted mathematical proofs. They carry no new Lean certification, human peer review or platform credit claim. The conclusions concern only the specified autonomous ODE. They give no experimental result and do not establish the corresponding dynamics of the full structured equation.
