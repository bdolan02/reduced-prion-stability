# What the new bounds establish

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · Research with OpenAI Codex (GPT-6) and separate AI review

The [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) asks whether all positive solutions of the autonomous limiting equations in [Pierre Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789) converge to the endemic equilibrium when $R_0>1$. The [original equations and change of variables](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/NOTE.md#1-statement-and-normalization) fix the hypotheses. We use $a=\delta/\mu$, $b=Q_\ast/V_\ast$, $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$ and positive $\gamma$. Here $\beta$ measures normalized saturation. Earlier work includes Gabriel's local and cooperative results, boundary cases and restricted ranges in [Sy-Zhang's contribution](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/221), the related calculations of theopavlove and Taprooted referenced in the [earlier notes](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/README.md), and the [previous one-thirteenth proof](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/THIRTEENTH.md).

**Result.** Under the same assumptions, each of the following conditions suffices for Lyapunov stability and attraction of every positive solution, with no further restriction on $p\ge0$.

| Condition | Coverage | Evidence |
| --- | --- | --- |
| $a\ge1/14$ | Every $b>0$, $\gamma>0$, $0\le\beta<1$. The new interval has width $1/182$. | [Written proof with finite checks](strip/FOURTEENTH.md) and [reproduction guide](strip/REPLAY.md) |
| $\gamma\le\max(10^{-7}b^4,10^{-9}b^3)$ | Every $a>0$ and every admissible saturation. For example $b=10^{-4}$ gives $\gamma\le10^{-21}$. | [Fourth power](POLYNOMIAL.md) and [third power](CUBIC.md), analytical proofs |
| $\gamma\ge1/k$ for fixed integer $k\ge2$ and either sufficiently small $b$, sufficiently small $\beta$ or sufficiently large $\beta$ near one | All $a>0$. The three widths depend only on $k$. The weak saturation width is explicit. | [Uniform estimates](UNIFORM_RATES.md), analytical proof |

Section 2 of [the cubic proof](CUBIC.md) also gives $\gamma\le10^{-7}b^3$ when $a+b\ge\sqrt b$. For $0<b<1/100$ the universal cubic term improves the fourth-power term by a factor $1/(100b)$. See the [verification guide](CHECKS.md).

**What this changes for the unrestricted question.** Define $m=\min(b,\gamma,\beta,1-\beta)$. For every $\eta>0$ there is $\epsilon>0$ such that $m\le\epsilon$ and $\max(a,b,\gamma)\ge\eta$ imply convergence. See [the combined theorem](SMALL_EXPONENT.md#3-consequence-for-any-sequence-escaping-the-previous-bounds). Thus a sequence of counterexamples with $m\to0$ must have $a,b,\gamma$ all tending to zero. The new explicit inequalities further require $\gamma>\max(10^{-7}b^4,10^{-9}b^3)$ along that sequence.

An individual counterexample would have to satisfy at least
$$
 0<a<1/14,\quad 0<\gamma<1-p,\quad
 0<b<0.216216595502(1-\gamma),\quad
 0<\beta<1 ,
$$
as well as the new lower restriction on $\gamma$ and earlier necessary conditions. The bound on $b$ uses [the divided-difference theorem](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/DIVIDED.md). Interior parameters and the simultaneous limit remain open. In particular, the statement about sequences cannot be used to dismiss a sequence with only $a$ tending to zero.

**Why iteration stops being sufficient.** A [pointwise obstruction](BARRIER.md) rules out a direct extension of the old profile test for all integers $n$. A [new history inequality](high/PAST.md) excludes some of the offending states from complete compact positive trajectories. A second pair of tests shows that even this single inequality and elementary support together cannot justify that energy at every remaining state. These are tests of an argument. They exhibit no periodic orbit.

**Interpretation and limits.** Within each established region the autonomous model predicts a unique long-term endemic state, ruling out sustained nonconstant positive periodic solutions. The estimates allow long transients. They give no clinical predictions, experimental evidence or theorem for the full growth-fragmentation equation. The proof notes and programs are intended for mathematical review. No independent human refereeing, Lean certificate for the new results, priority finding, or solution to the unrestricted problem is claimed.

