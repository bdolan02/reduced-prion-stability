# Formal stability and attraction

[ReducedModel.stability_envelope](PowerGlobal.lean) proves Lyapunov stability and attraction of positive forward solutions under the union of ten sufficient alternatives. The [last alternative](POWER.md#a-sharper-test-when-p-is-positive) is `envelopeCondition`. It uses two scalar inequalities with the auxiliary coefficient eliminated. Lean checks the equivalence in `envelope_iff` and the full segment of examples in `envelope_segment` and `stability_envelope_segment`.

[ReducedModel.stability_power](PowerGlobal.lean) retains every earlier formal alternative and adds the [product criterion](POWER.md). For $0<a<1$, $0<\gamma\le1$ and $\sigma=\min(a,\gamma)$ use

$$
 K_1=(1-a)b/a^2+\beta(1-p)/\gamma,\qquad K_0=(1-a)b/a^2+\beta/\sigma.
$$

The extra alternative in the remaining exponent range is $K_1\le1$ and $K_1K_0\le1$. The latter condition implies the former since $0<K_1\le K_0$ there. The theorem `stability_power_threshold` needs only $(1-\min(a,\gamma))R_0\le1$ in addition to the common assumptions. If $K_1<1$, the first-contact proof of stability uses $2L<1-K_1$. When $\beta>0$ and $K_1=K_0=1$, equality forces $p=0$ and $\gamma\le a$. The formal proof uses a separate local entropy in that case. Zero saturation is covered independently. Both cases use the same attraction proof. The formal endpoint example checks the product equality at $K_1=9/10$ and excludes all eight preceding alternatives. The second example, `power_double_endpoint`, checks the simultaneous equality case. `power_double_facts` verifies the exact coefficients, the uniform endpoint and the eight exclusions.

[ReducedModel.stability_log](LogGlobal.lean) proves Lyapunov stability and attraction of every positive forward solution in the original variables under any preceding alternative or the following [logarithmic criterion](LOG_FACE.md). Use $a=\delta/\mu$, $b=Q_\ast/V_\ast$, $\beta=1-1/(1+\omega M_p Q_\ast)$ and $R_0=\lambda\tau/(\delta\mu)>1$.

$$
 a<1,\qquad \gamma\le1,\qquad
 (1-a)b/a^2+\beta(1-p)/\gamma\le1-\beta .
$$

`stability_log_weighted` suffices when $(1-a)(R_0-1)\le a$ and $(1-p)(R_0-1)\le\gamma$. In particular `stability_log_threshold` works throughout $1<R_0\le1+\min(a,\gamma)$. These corollaries use the existing exponent and rate results in the cases outside the first two inequalities.

`log_example` verifies the original center $(1,1,1/900000)$ at $(\lambda,\delta,\mu,\tau,h,\gamma,p)=(90001/900000,1/10,1,10000/9901,89100000/9901,1/100,0)$. The exact endpoint check `log_separation` excludes all seven earlier formal alternatives. The argument uses forward comparison for $\log y-f+1$ even when $f$ starts negative. A last-crossing estimate bounds the loss in $\log y$ without assuming a strictly positive lower limit. First contact gives stability separately.

[ReducedModel.stability_wide](WideGlobal.lean) adds a formal proof of the first [two-filter criterion](FILTERS.md). With the ratios below and $R_0>1$, the corollary `stability_by_ratio` requires only $\beta\le b(2-1/a)$ in addition to the basic sign conditions. This formalizes an earlier written range. At $a\ge1$ the existing theorem already applies.

The concrete instance `wide_endpoint` takes $(\lambda,\delta,\mu,\tau,h,\gamma,p)=(8/5,3/5,1,3/2,1/2,1/100,0)$, so $R_0=4$ and the center is $(1,1,1)$. Here $(a,b,\beta)=(3/5,1,1/3)$. The declaration `wide_separation` checks equality-case coverage and exclusion from all six alternatives of `stability_square`. This distinguishes the formal criteria. Other written arguments also cover the example.

[ReducedModel.stability_square](SquareGlobal.lean) proves stability and attraction of every positive forward solution in the original variables when $R_0>1$ and any earlier alternative holds or

$$
 a=\delta/\mu\le3/7,\qquad
 \frac{(1-a)(b+a\beta)}{a^2}+\frac{a\beta}{b}\le1,\qquad
 b=Q_\ast/V_\ast,\quad \beta=1-\frac1{1+\omega M_p Q_\ast}.
$$

This condition works for all $p\ge0$ and $\gamma>0$. The [comparison proof](SQUARE.md) uses the lower and upper limits of $y$ on a forward path. The affine filter can start negative. The lower limit of $y$ can initially be zero in the argument. A quadratic correction gives incompatible inequalities for two distinct limits. A separate first-contact argument gives arbitrarily small trapping neighborhoods, including at equality. The step from $1/3$ to $3/7$ in Lean uses a sharper coefficient estimate described in the guide.

Three declarations quantify what this adds.

* `stability_square_family` checks the whole family $b=a^2$, $\beta\le a^2/(2-a)$ in the displayed rate range.
* `square_separation` rules out every disjunct of the preceding theorem for $0<a\le3/7$, $b>0$, $0<\gamma<1/4$, $p+\gamma<1$ and $h=\omega M_p>0$. This compares sufficient conditions only.
* `square_endpoint` proves stability and attraction at $(\lambda,\delta,\mu,\tau,h,\gamma,p)=(101/10000,1/100,1,19900/19899,10000/19899,1/100,0)$. The center is $(1,1,1/10000)$. Here $(a,b,\beta)=(1/100,1/10000,1/19900)$, and the inequality is an equality.

[ReducedModel.stability_quarter](QuarterGlobal.lean) adds $\gamma\ge1/4$, $\beta\le1/2$, $b\ge1/10$ and $a\ge b/(b+9/10)$ as a sufficient set of conditions. The [fourth-root argument](QUARTER.md) uses a continuous piecewise correction and a [kernel-checked certificate](PACKING.md) for a quadratic in the signed sum. The formal statement assumes a positive forward solution. The written argument for continuation is separate.

[ReducedModel.stability_box](BoxGlobal.lean) combines the previous cases with an [eventual region](BOX.md). [ReducedModel.stability_family](BoxFamily.lean) supplies explicit witnesses for all $b>0$ when $0<u\le1/2$, $a\ge u$, $\gamma\ge 1-u$ and $\beta\le 2u^2/3$. The proof uses successive forward bounds on the sum, ratio, normalized state and delayed coordinate.

[ReducedModel.stability_uniform](UniGlobal.lean) checks the combined criterion. The [two-weight proof](UNIFORM.md) uses a continuously differentiable piecewise penalty on a signed coordinate. Its quadratic branch remains defined throughout the transient even when the coordinate is below $-1$. A tangent inequality proves strict decrease on its other branch. The proof uses only forward trajectories.

[ReducedModel.stability_threshold](SlowThreshold.lean) gives a [closed formula](SIGNED.md) for a sufficient rate ratio below one. [ReducedModel.stability_signed](SlowGlobal.lean) accepts more general witnesses for the same derivative estimate. These proofs build on [ReducedModel.stability_filter](FilterGlobal.lean), which combines the three constructions below with the [two-sided interval](BAND.md) and the [forward argument for $\delta>\mu$](FILTER.md).

## Base theorem

[ReducedModel.stability](Stability.lean) proves both Lyapunov stability and global attraction for the positive forward solutions of the original autonomous system. Assume the parameters of [Section 1](NOTE.md), including $R_0>1$. The additional hypothesis is

$$
p+\gamma\ge1 \quad\text{or}\quad \omega M_p=0 \quad\text{or}\quad \delta=\mu .
$$

Every other parameter can range over its full allowed set. In particular the theorem includes $p=0$ and $p=1$ where the displayed condition holds. The [unequal-rate extension](BAND.md) widens the third case to a two-sided interval. All of these theorems have additional parameter hypotheses. A positive solution on the full forward half-line is an input, just as in [theopavlove's proposed statement](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/32). Existence from each positive initial state is addressed separately in the written note.

## What Lean checks

[Forward.lean](Forward.lean) defines the original field on $(V,W,Q)$ with $h=\omega M_p$. A solution is an integral curve on $[0,\infty)$ that stays in the open orthant. The derivative at the initial time is relative to this interval. For every $\varepsilon>0$ a single positive initial tolerance works for all such solutions and all $t\ge0$. In addition every such solution converges to the equilibrium. The metric is the product metric on three real coordinates.

[Bridge.lean](Bridge.lean) verifies the equilibrium identities and the transformed rates in time $u=\mu t$. [Forward.lean](Forward.lean) transfers both conclusions back through the time change and the continuous normalization and recovery maps. The proof starts from the original field, so the normalized dynamics are consequences of the hypotheses.

The common argument in [Attraction.lean](Attraction.lean) uses a nonnegative energy $V$ with unique zero at equilibrium, compact trapping sets for its sublevels, and continuous rate $D\le0$. A positive energy margin outside each ball gives stability. For convergence it suffices to have an auxiliary function $J$ with continuous rate $B$ strictly negative wherever $D=0$ away from equilibrium. If the path avoids a chosen ball, its compact trapping set outside the ball has a positive minimum $c$ of $-D+\max(-B,0)$ and an upper bound $M\ge0$ for $B$. Then

$$
\frac{d}{du}\left[(1+M/c)V+J\right]\le -c
$$

along the path. This contradicts boundedness below. Entry into a sufficiently small ball and the energy margin give eventual confinement. The argument needs no backward extension of a solution.

## Three constructions

**Below one with $p+\gamma\ge1$.** For $h>0$ and $0\le p<1$, [Below.lean](Below.lean) and [LowPower.lean](LowPower.lean) prove strict decrease and compact trapping for the energy in Section 3. To bound each coordinate from $L(q)=q-1-\log q\le C$, the proof uses $e^{-C-1}\le q\le 2(C+\log 2)$. A continuous inverse maps a closed box to a compact subset of the state domain. This proof includes $p+\gamma=1$.

**At or above one.** To the energy in Section 2 add $(a+b)L(1/w)/(2\gamma)$. Here $w=W$, $P=x/D$ and $D=\alpha+\beta r$ have the meanings in Section 1. The correction supplies a bound on $w$ even at $p=1$ or $\beta=0$. Its effect on the rate is controlled by

$$
\frac{(P-1)^2}{P}-\frac{w-1}{w}(P-w)=L(P/w)+L(w)+L(1/P).
$$

At zero dissipation $P=w=1$. On this set $x=D$, $y=r=z$, $r'=0$ and the auxiliary function $J=(x-D)(y-1)$ satisfies $J'=-(a\beta+b)(z-1)^2$. Thus the only common zero is the equilibrium. At zero saturation the original field is independent of $p$, so the $p=1$ proof suffices for every exponent. See [Above.lean](Above.lean), [the definitions](HighDefs.lean), [continuity](HighContinuous.lean), [the rate estimate](HighSign.lean), [compactness](HighBounds.lean), [differentiation](HighBridge.lean) and [Global.lean](Global.lean).

**Equal rates.** It remains to handle $0\le p<1$, $0<\gamma\le1$ and $0<\beta<1$ at $a=1$. Set $S=x-1+b(y-1)$, $Y=y^\gamma$, $Z=z^\gamma$, $s=(1-p)/\gamma$ and $D_1=\alpha+\beta z^{1-p}$. Then $S'=-S$ and $Z'=\gamma(Y-Z)$. A strict energy that includes the whole transient is

$$
U=\frac{L(Y)}{\gamma}+\frac{S^2}{2b\alpha}
+\frac{\beta}{\gamma}\int_1^Z\frac{t^s-1}{\alpha+\beta t^s}\,dt
+\frac b{4\gamma}L(Z).
$$

The first and last entropies and the square give compact bounds in $(S,Y,Z)$, even on the enlarged domain where $x$ may be any real number and $w,z$ must remain positive. Differentiation and the pointwise sign estimate give

$$
U'\le -\frac{S^2}{2b\alpha}
-\frac b4\frac{(Y-1)(y-1)}D
-\beta\frac{(z^{1-p}-1)(Z-1)}{D_1}.
$$

The mixed product is controlled using $(Y-1)^2\le(Y-1)(y-1)$ and $D\ge\alpha$. The extra boundary term uses $(Z-1)(Y-Z)/Z\le(Y-1)(y-1)/D$. When its left side is positive, either $1<z<y$ and $D\le y$, or $y<z<1$ and $D\le1$. Finally, $(r-1)/D$ increases as a function of $r$, and $r-z^{1-p}$ has the weak sign of $y-1$. These give the last term above. All three terms can vanish together only at equilibrium.

See [the primitive](EqualIntegral.lean), [the energy and rate](EqualDefs.lean), [the sign](EqualSign.lean), [compactness](EqualBounds.lean), [differentiation](EqualRates.lean) and [the conclusion](Stability.lean).

## Check the proposed formulation

The checked [adapter generator](pr32_adapter.py) takes the exact [source of PR 32](https://github.com/theopavlove/left-to-solve-biology/blob/a96234015b014d156d15c82b1c70e53bd811cbd9/Statements/prion-general-incidence-global-stability.lean) as input. It checks the byte count and SHA-256 before extracting the definitions. It omits the proposed theorem, imports our proof, rewrites the equilibrium using associativity, and proves the following restricted implication in that namespace.

```lean
∀ P : Params, P.Legal → 1 < R0 P →
  (1 ≤ P.p + P.gamma ∨ P.omega * P.Mp = 0 ∨ P.delta = P.mu) →
  GloballyAsymptoticallyStable P
```

With the raw UTF-8 source saved outside the checkout as proposal.lean, run the following from this repository after the usual Mathlib cache setup.

```sh
lake build
python3 -I -B pr32_adapter.py ../proposal.lean > ../Comparison.lean
lake env lean ../Comparison.lean
```

The same script also checks the extended disjunction in `band_statement`, replacing the equality of rates by `ReducedModel.inBand`. The third comparison, `filter_statement`, uses the following condition.

```lean
1 ≤ P.p + P.gamma ∨ P.omega * P.Mp = 0 ∨ P.mu ≤ P.delta ∨
  ReducedModel.inBand P.lambda P.delta P.mu P.tau (P.omega * P.Mp) P.gamma
```

The fourth comparison, `signed_statement`, also allows `ReducedModel.signedCondition`. The fifth, `threshold_statement`, uses just

```lean
1 ≤ P.p + P.gamma ∨ P.omega * P.Mp = 0 ∨
  ReducedModel.Slower.cutoff
    (ReducedModel.bridgeQ P.lambda P.delta P.mu P.tau (P.omega * P.Mp) /
     ReducedModel.bridgeV P.lambda P.delta P.mu P.tau (P.omega * P.Mp)) P.gamma ≤
  P.delta / P.mu
```

The sixth comparison, `uniform_statement`, checks the combined theorem with

```lean
1 ≤ P.p + P.gamma ∨ P.omega * P.Mp = 0 ∨
  min (1 / (1 + P.gamma))
    (ReducedModel.Slower.cutoff
      (ReducedModel.bridgeQ P.lambda P.delta P.mu P.tau (P.omega * P.Mp) /
       ReducedModel.bridgeV P.lambda P.delta P.mu P.tau (P.omega * P.Mp)) P.gamma) ≤
  P.delta / P.mu
```

The seventh comparison, `box_statement`, adds the alternative `ReducedModel.boxCondition` from [BoxGlobal.lean](BoxGlobal.lean) to the sixth comparison. The eighth, `family_statement`, quantifies over every real $u$ satisfying the four [explicit inequalities](BOX.md). In both comparisons $\beta=1-1/(1+\omega M_p Q_\ast)$ with the same equilibrium as the proposal.

The ninth comparison, `quarter_statement`, adds `ReducedModel.quarterCondition` to the seventh disjunction. The family in the eighth comparison remains a consequence of the seventh. The tenth comparison, `square_statement`, adds `ReducedModel.squareCondition` to the ninth disjunction. The eleventh comparison, `wide_statement`, adds `ReducedModel.wideCondition` to the tenth disjunction. The twelfth, `log_statement`, adds `ReducedModel.logCondition` to the eleventh disjunction. The thirteenth and fourteenth, `log_threshold_statement` and `log_weighted_statement`, check the two corollaries directly in terms of `R0 P`. The fifteenth comparison, `power_statement`, adds `ReducedModel.powerCondition` to the twelfth disjunction. The sixteenth, `power_threshold_statement`, checks the uniform interval. The seventeenth, `interpolated_statement`, uses the adjustable coefficient. The eighteenth, `envelope_statement`, adds the explicit two-inequality test to the fifteenth disjunction. Lean 4.33.1 checked the new modules and the separate comparison file against the pinned dependencies. All eighteen comparisons report only `propext`, `Classical.choice` and `Quot.sound`. This comparison is specific to the pinned proposal. [PR 78](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/78) uses different trajectory hypotheses. Neither proposal is assumed as a theorem.

## Local verification on 12 December 2026

Lean 4.33.1 compiled all 84 project modules from source into an empty output directory, using the pinned dependency objects. No previous project objects were on the search path. A separate process then compiled the regenerated file containing all 18 comparisons. All 85 checks completed without warnings. Of 371 distinct declarations with explicit axiom reports, 355 used only `propext`, `Classical.choice` and `Quot.sound`, and 16 used `propext` alone. The checks include `stability_envelope` and `stability_envelope_segment`. These are local companion checks. The [official biology contract](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) requires a proof of the reviewed unrestricted statement.

## Scope and prior work

The remaining formal case has $h>0$, $p+\gamma<1$ and $a<\min\{1/(1+\gamma),a_0\}$ using the [threshold notation](SIGNED.md), with no witnesses for the [eventual region](BOX.md) and outside the [fourth-root criterion](QUARTER.md), [formal quadratic criterion](SquareGlobal.lean), [filter criterion](WideGlobal.lean), [logarithmic comparison](LOG_FACE.md), [product criterion](POWER.md) and [interpolated criterion](POWER.md#a-sharper-test-when-p-is-positive). The [other analytical arguments](README.md#further-written-results) cover some additional cases. At unequal rates the same sum deviation satisfies $S'=-aS+b(a-1)(y-1)$. The final term creates a mixed product of indefinite sign in the equal-rate proof. The extension bounds it when the rate ratio is sufficiently close to one. Section 6 handles $a\ge1$ analytically using a filtered coordinate and bounds on complete limit trajectories. The [formal proof](FILTER.md) replaces the argument on complete trajectories with a forward entry estimate and combines the two exponent ranges in one inequality.

[Gabriel](https://doi.org/10.3934/mbe.2015.12.789) gives the model and earlier results. [Sy-Zhang's PR 221](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/221) includes equal rates and other overlapping cases. [Taprooted's desk notes](https://lefttosolve.com/api/desk/board?problem=prion-general-incidence-global-stability), including 1803, 1852, 1920, 1935 and 1981, describe related analytical regions. The formal work here is a proof of the indicated restricted proposition, with no claim of priority for every underlying case. It has no implication for experiments or treatment and does not extend the result to the original nonautonomous system.
