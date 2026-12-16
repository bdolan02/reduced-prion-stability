# When does a record determine the outcome?

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Verification](VERIFICATION.md)

## 1. The change of question

A pairwise experiment asks whether two specified launches have separated. Here the observer knows the equations, parameters and observation times, but the initial state can be **any** point of the positive octant $`\Omega`$. Even the starting phase, gap and sign need not be disclosed. The requested answer is the eventual label $`e`$, $`A`$ or $`S`$. These labels designate convergence to a state or to a periodic orbit as a set. They do not specify a phase of convergence.

Use the scalar output $`Y=\log(2Q)`$, as in Paper II. Fix $`0<b\le\log 2`$. Each observation may have additive error of magnitude at most $`b/2`$. There are no other error constraints. This is a deterministic allowance in log units. For the numerical illustrations at 1%, $`b=\log(1.01)`$, so two model readings whose ratio is exactly 1.01 have touching error intervals.

For a true initial state $`X`$, let $`h_X(t)`$ be the exact output at elapsed time $`t`$. Given observed values $`z(t)`$ on the chosen schedule through $`H`$, write

```math
 C_H(z)=\{Z\in\Omega:\ \|h_Z(t)-z(t)\|_\infty\le b/2
                        \text{ at every observation through }H\}.
```

Let $`\ell(X)`$ denote the label and $`B_i`$ the set with label $`i`$. Thus $`B_S=\Sigma`$. Use two horizon infima.

* $`T_b(X)`$ uses **every admissible record**. It is the infimum of $`H\ge0`$ for which $`C_H(z)\subset B_{\ell(X)}`$ for every $`z`$ with $`X\in C_H(z)`$.
* $`T^0_b(X)`$ uses the **centered record** $`z=h_X`$, still allowing $`b/2`$ error when testing alternatives. It obeys $`T^0_b\le T_b`$.

An empty infimum is infinite. The data up to a given time remain available. At an infimum itself a touching pair may still be feasible. For each finite horizon, failure of the first test is equivalent to

```math
 \exists\, Z\notin B_{\ell(X)}:\quad
 \|h_Z(t)-h_X(t)\|_\infty\le b\quad
 \text{at every observation through }H.                              \tag{1}
```

Indeed the midpoint record suffices, and conversely apply the triangle inequality. Failure for the centered record replaces $`b`$ on the right by $`b/2`$. The alternative in (1) must work for the entire prefix. It can change when a longer prefix is tested.

## 2. The theorem

Let $`K\Subset\Omega`$ be any compact set of possible **true** starts. No compact prior is imposed on the competing states $`Z`$. Let $`D(X)=\operatorname{dist}(X,\Sigma)`$ in the physical coordinates $`(V,W,Q)`$, $`\log^+s=\max(0,\log s)`$, and $`\kappa=P/\log\Lambda=2978.18330\ldots`$ in original time. The normalization of distance matters only up to bounded additive errors on fixed compact sets.

For every fixed $`b`$ as above and $`X\in K\setminus\Sigma`$,

```math
 \boxed{\quad T^0_b(X),\ T_b(X)
       =\kappa\log^+\!\frac{1}{D(X)}+O_{K,b}(1).\quad}               \tag{2}
```

Each expression on the left satisfies this estimate. The constants can depend on the fixed class of schedules below. They are uniform over all starts in $`K`$ and all schedules in that class. For $`X\in\Sigma`$ both horizons are infinite.

The following schedules qualify. Delays and spacings use original time. An irregular schedule here is increasing and unbounded with the first delay included in the gap bound.

1. Continuous observation.
2. Regular observations with a fixed maximum step $`G\le P`$ and arbitrary first offset from zero through one step.
3. Irregular observations with gaps at most $`P`$.

These are sufficient classes for this fixed-error argument. [Uniformity as the error tends to zero](PRECISION.md) requires more care.

For a launch of sign $`j`$, let

```math
 r_j(\theta,d)=\frac1P\operatorname{dist}_{\rm circle}
       \big(\theta,\{\theta_{1,j}(d),\theta_{2,j}(d)\}\big).
```

Use only the **two edges for that sign**, even inside a band where both perturbed starts approach $`A`$. For every $`0<d\le10^{-6}`$ and every phase off the two edges, (2) becomes

```math
 T^0_b,\ T_b=\kappa\log\!\frac1{d\,r_j}+O_b(1).                     \tag{3}
```

In particular a record of a single launch can take arbitrarily long to determine its outcome at a fixed $`d`$. On its own edge the launch tends to $`S`$. There no finite uniform decision is possible. Its companion, at the same phase, has a finite horizon.

**Improving the readout.** For continuous observation, the [stronger theorem](PRECISION.md) proves, uniformly over **all** $`0<b\le\log2`$,

```math
 \boxed{\quad T^0_b,\ T_b=\kappa\log^+\!\frac{b}{D(X)}+O_K(1)
       =\kappa\log^+\!\frac{b}{d\,r_j}+O(1)\quad\text{on the launches}.\quad}       \tag{4}
```

The first equality applies throughout $`K\setminus\Sigma`$. The second uses the chosen launch family. It also applies to regular steps up to any fixed bound strictly below $`P`$. A reduction in initial uncertainty and a reduction in observation error enter on opposite sides of the logarithm. The equations do not give a numeric decision deadline by dropping the remainder in (2)–(4).

## 3. Two consequences for the original phase experiment

At either response zero $`r_j\asymp d`$ for both copies, so each identification time is $`2\kappa\log(1/d)+O_b(1)`$. The [finite comparisons](OBSERVATIONS.md) illustrate how two signals can remain mutually compatible even after all remaining candidates have the same label.

The proof also makes a quantitative statement about which initial states can remain ambiguous. For large $`H`$, on each compact true family, the ambiguous set for the centered record contains a neighborhood $`D(X)\le c_b e^{-H/\kappa}`$ intersected with that family. The ambiguous set for *some* record is contained in $`D(X)\le C_b e^{-H/\kappa}`$ there. With the uniform version (4), replace these radii by $`c b e^{-H/\kappa}`$ and $`C b e^{-H/\kappa}`$. One may shrink $`c`$ and enlarge $`C`$ to avoid equality conventions. On a launch circle replace $`D`$ by $`d\,r_j`$. The two constants need not agree, and the sets need not be intervals.

## 4. Uniform local passage

We give details because a limit with the wrong time parameter could change an observation claim. In this note $`\phi_t`$ always denotes the original-time flow. Use the [global basin theorem](../witness-count/README.md) at the fixed parameters. In particular $`\Sigma`$ is smooth, relatively closed and properly embedded. It is the common boundary of the open basins and agrees locally near $`S`$ with the stable surface.

In a small marked section use smooth coordinates $`(U,B)`$ straightening the stable curve to $`U=0`$ and the local unstable curve to $`B=0`$. The transverse intersection of the two invariant curves gives these coordinates by using their respective defining functions. Orient $`U`$ toward $`e`$. The return and its return time are smooth. By invariance its form is

```math
 U_1=U L_1(U,B),\qquad B_1=B L_2(U,B),\qquad
 \mathcal T=P+O(|U|+|B|).
```

On a sufficiently small neighborhood $`L_1(0,0)=\Lambda>1`$, $`L_1\ge l>1`$, $`|L_2|\le q<1`$ and $`|\partial_B(B L_2)|\le q<1`$ after enlarging $`q`$ if needed. The multiplier and duration estimates are at the fixed model parameter. The projected launches are $`O(d)`$ from the mark and take bounded time. Signed projection near the seam can equivalently use a later mark by adding one return. In these coordinates $`U`$ is the detector of the phase proof times a smooth positive factor bounded above and below.

Near each $`X_0\in K\cap\Sigma`$ choose a fixed future visit to a marked section sufficiently close to the saddle mark, and continue the hitting time smoothly on an open neighborhood. The differential of this projection has rank two by transversality. Its $`U`$ coordinate has nonzero differential and vanishes precisely on the local portion of $`\Sigma`$. The time to the mark is bounded on a smaller closed neighborhood. Shrink again so that the mark and the one with $`U`$ replaced by zero both have inverse flights of that duration in the positive octant. These assertions are consequences of smooth dependence on a finite compact flight, including in reverse for that flight. Finitely many such neighborhoods suffice. By the local graph representation of the proper surface, on the smaller boxes

```math
                  |U_0|\asymp_K D(X).                               \tag{5}
```

If a sequence in a smaller box had a closer piece of $`\Sigma`$ from outside the graph, compactness and relative closedness would put a second piece through a point in the graph patch. Shrinking the patch and working near $`K\cap\Sigma`$ rules this out. The remaining compact part of $`K`$ is a positive distance from $`\Sigma`$.

Choose a fixed small exit radius $`a`$. While $`0<|U|<a`$ the preceding estimates give a growing factor at least $`l>1`$ and at most $`l_1`$, a contracting coordinate with factor $`q<1`$ and a return time $`P+O(|U|+|B|)`$. The initial stable size is bounded by a small constant here. It need not be proportional to $`D`$. For the first marked exit with $`|U|\ge a`$,

```math
  \sum |U_i|\le C a,\qquad \sum |B_i|\le C|B_0|,\qquad
  E(X)=\kappa\log^+\!\frac1{D(X)}+O_K(1).                           \tag{6}
```

The first sum includes the bounded overshoot. To see the time estimate, sum $`\log(|U_{i+1}|/|U_i|)=\log\Lambda+O(|U_i|+|B_i|)`$ and the return times up to the exit. In the fixed compact exit annulus $`a\le|U|\le l_1 a`$ the stable coordinate is small, so the two closed sides are compact subsets of their respective open basins. Take $`E=0`$ on the compact remainder of $`K`$. This gives two common compact sets of exit states $`C_e\Subset B_e,C_A\Subset B_A`$.

Two refinements are useful. Up to the exit, after the first mark, for original times $`t`$,

```math
              D(\phi_t X)\asymp_K D(X)e^{t/\kappa}.                \tag{7}
```

Use the same partial sums and the bounded smooth flights with bounded inverses between marks. In particular the local surface has a defining coordinate comparable to distance also during each flight. If $`t\to\infty`$ while $`D(X)e^{t/\kappa}\to0`$, then $`\phi_t X`$ approaches $`S`$ because both section coordinates tend to zero. For any smaller exit radius $`a'\le a`$, the time to the first $`|U|\ge a'`$ is $`\kappa\log^+(a'/D(X))+O_K(1)`$ uniformly in $`a'`$. Include immediate exits if the inequality already holds at the first mark.

For the launch family, the signed test in [the phase proof](PHASE_PROOF.md) is a smooth defining function after projection. It has magnitude comparable to $`d\,r_j`$ near the two simple signed roots. The derivative bounds there give this comparison even at distances much smaller than $`d^2`$. Away from both arcs it is comparable to $`d`$, and $`r_j`$ is bounded below. The mark choice can be adjusted by one return at a seam. This changes the coordinate by a smooth factor bounded away from zero. Compactness away from small gaps and the simple roots gives

```math
                       D(X_j)\asymp d\,r_j                          \tag{8}
```

for the whole launch family. Its closure, including $`d=0`$, is compact in $`\Omega`$.

## 5. Why an accurate record can remain ambiguous

Use at the same section time the companion $`(0,B_0)`$, pulled back to an initial point $`Z\in\Sigma`$ as in §4. Up to the section time the state discrepancy is $`O_K(D(X))`$. From that mark let $`\bar B_i`$ denote the companion's stable coordinate. Smoothness and contraction give

```math
 |B_{i+1}-\bar B_{i+1}|\le q|B_i-\bar B_i|+C|U_i|.
```

Through the first exit at the reduced radius $`a'`$, provided $`|U_0|\le a'`$, summing this recurrence gives $`\sum_i |B_i-\bar B_i|\le C'a'`$. The sum of the differences of each return duration is bounded in absolute value by $`C''a'`$ by Lipschitz continuity. Comparing the finite flights **at equal elapsed time** costs this same order. One can extend the flights a small fixed length beyond their endpoints when the two mark times differ. All output functions used here are smooth on the resulting compact sets. Thus the discrepancy throughout the prefix is at most $`C_K a'`$.

Take $`a'=c b`$ with $`c>0`$ sufficiently small so $`a'\le a`$ and the discrepancy is strictly below $`b/2`$. This single $`Z`$ is compatible even with the centered record. It can also be moved a little into the opposite open basin on every fixed finite prefix, by continuity and strict slack. When $`|U_0|>a'`$ or $`X`$ lies away from the graph boxes, $`\log^+(b/D(X))`$ is already uniformly bounded. This proves

```math
             T_b\ge T^0_b\ge \kappa\log^+(b/D(X))-C_K               \tag{9}
```

for all the schedules, without any sampling-density hypothesis. At $`X\in\Sigma`$, use points of either open basin arbitrarily close to $`X`$. Even the centered record remains ambiguous on every finite prefix. This proves the infinite assertion. The same argument gives a lower bound for any fixed record with positive uniform slack in its allowed error, replacing $`b/2`$ by the slack.

## 6. Controlling every positive competitor from the record

We cannot impose any bound on the alternative's initial $`V,W`$ simply because the truth lies in a compact region. Here is a direct entry estimate. Take a gap bound $`G`$ with the same bound on the initial delay. Continuous data permit $`G=0`$. The forward $`Y`$ values of true starts in a compact set lie in a common $`[m,M]`$ by the [confinement result](../witness-count/README.md#1-the-two-local-returns).

For the competing state use the [physical-time equations](HYPOTHESES.md), with $`y=Y`$, $`x=y+640\log W`$, $`v=V/8192`$, $`D_y=1+256 e^y`$. Then

```math
 \dot y=W-1,\quad \dot x=v/D_y-1,\qquad
 16384\dot v=2-v-e^x v/D_y.
```

Both $`\dot y,\dot x`$ are at least $`-1`$. Put

```math
 A_0=m-b-G,\quad B_0=M+b+G,\quad J=B_0-A_0,\quad
 H=2(J+1),\quad \tau=G+H+1 .
```

In this paragraph $`B_0`$ is a bound on $`y`$, unrelated to the stable coordinate. If (1) holds through $`\tau+1+G`$, use a preceding and a following reading at distance at most $`G`$. Then $`A_0\le y(t)\le B_0`$ on $`[G,\tau+1]`$ even between observations. On any subinterval of length $`s`$ inside this interval, the integral of $`W`$ lies between $`s-J`$ and $`s+J`$.

For $`t\in[\tau-1,\tau]`$, over the following unit interval $`x\ge x(t)-1`$. Since $`W=\exp((x-y)/640)`$, the upper integral bound yields

```math
 x(t)\le X_+=B_0+1+640\log(1+J).
```

Over the preceding $`H`$ units $`x\le x(t)+H`$. The mean of $`W`$ there exceeds $`1/2`$. Thus

```math
 x(t)\ge X_-=A_0-H-640\log2.
```

These bounds put $`W,Q`$ inside positive bounded ranges. Integrating $`\dot x`$ over $`[\tau-1,\tau]`$ gives

```math
 \int_{\tau-1}^\tau v\le(1+256e^{B_0})(1+X_+-X_-).
```

Since $`\dot v\le2/16384`$, adding $`2/16384`$ to the right side bounds $`v(\tau)`$. On the same interval $`\dot v\ge(2-(1+e^{X_+})v)/16384`$ gives the positive lower bound

```math
 v(\tau)\ge\frac{2}{1+e^{X_+}}
  \left(1-\exp\{-(1+e^{X_+})/16384\}\right).
```

Thus at this common time every still-compatible state belongs to one compact subset of $`\Omega`$. The same holds at all later times by forward confinement. The constants are deliberately loose. Using $`b=\log2`$ in the box works simultaneously for all smaller allowances.

## 7. Why a wrong outcome is eventually excluded

Restart §6 at the time $`E(X)`$ of §4, with the two compact true exit sets. A tail of any permitted schedule still has bounded initial delay. If the records are still compatible beyond the fixed entry time, the true state at $`E+\tau`$ belongs to $`\phi_\tau C_i\Subset B_i`$, where $`i=e`$ or $`A`$. The competitor belongs to the compact box of §6 **outside** $`B_i`$, since its label is invariant under forward time. This last part is a closed subset of the box because $`B_i`$ is open.

Every fixed pair in this compact product separates strictly in a finite future record. For $`e`$ against either cycle, $`y_e=-\log257`$ and both cycles have $`Y<-8`$ by [the chart bounds](results/charts.out). For $`A`$ against $`S`$ use [the spacing result](SPACING.md). A solution tending to either hyperbolic cycle converges to a translate of its signal on the original clock. In the section this follows by geometric decay of the mark errors, hence summability of the return-time errors. Small tracking errors preserve the strictly visible windows or samples. For the continuous, regular or irregular schedules in this section, a closed interval of length $`P`$ with strict excess suffices. The same interval works for all nearby pairs by continuous dependence. A finite subcover gives a uniform time beyond $`E`$ by which all wrong candidates are excluded. Include the finite buffer $`1+G`$ of §6.

This proves the upper bound in (2), for the one-coordinate record. The argument works even if the competitor can take arbitrarily long to approach its own limit. It never assumes uniform convergence over all wrong initial conditions.

## 8. Reading the guarantee correctly

Equation (2) gives the waiting scale for a bounded-error guarantee. Its upper bound applies to **every** allowable record. Its lower bound uses even the uncorrupted record when alternatives may incur error. Individual records can be easier, for instance if the observed errors saturate the box in informative directions. With known exact continuous data and **zero** allowed error, $`\dot y`$ recovers $`W`$ and $`\dot W`$ then recovers $`V`$, so any positive observation interval determines the initial state in this idealization. This is why $`b=0`$ is excluded. Parameter uncertainty, unknown time scale, stochastic error assumptions, finite computational resources for an actual estimator and clinical interpretation are separate questions.
