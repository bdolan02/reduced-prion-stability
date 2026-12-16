# A decision interval shorter than one revolution, at every starting phase

[Paper II](../../Paper-II.pdf) · [Supplement](../README.md) · [Proof map](../GUIDE.md) · [Verification](../VERIFICATION.md)

## 1. Statement and use

Consider **one** of the two signed launches at any phase, $`0<d\le10^{-6}`$. Use $`Y=\log(2Q)`$ with known error at most $`b/2`$ per reading, $`b=\log(1.01)`$. Keep the whole record. We allow every positive initial state of the known system as an explanation. The observer uses the known equations, parameters and clock. No initial phase or launch constraint is imposed on alternative explanations.

Use continuous observations or any regular grid of step 64, with **any** offset in $`[0,64)`$. The bounds apply also to a schedule containing one of these grids. Put $`m=1`$ for the centered record and $`m=2`$ for a guarantee against every allowed error pattern. Write $`\mathcal T_1=T_b^0`$, $`\mathcal T_2=T_b`$. By [the overlap test](../INVERSE.md#1-the-change-of-question), a competing trajectory with a different label must stay within $`mb/2`$ of the true output at every observation for the corresponding guarantee to fail.

**On the separator** neither guarantee ever holds at a finite time. This occurs at two phases for each sign, given by [the phase proof](../PHASE_PROOF.md). **At all other phases** use the following rule for each $`m`$ separately.

1. Take the first marked projection of the launch near time $`P-\theta`$ as mark zero. Use the same local projection as in the phase proof, including its small signed correction at the phase seam. Then use successive marked returns of this trajectory. Write $`H_i`$ for the value of $`H`$ at mark $`i`$, $`H_s`$ for its value on the exact separating oscillation.
2. Take the first $`i\ge0`$ with $`z=1000|H_i-H_s|/m\ge1.02`$. The time in the table is measured from the **nominal** mark $`t_*=(i+1)P-\theta`$, using the exact saddle period $`P=1587.244755\ldots`$.
3. The decision time is strictly above $`t_*+L`$ and at most $`t_*+U`$.

| Value of $`z`$ | $`L`$ | $`U`$ | Width |
|---|---:|---:|---:|
| $`1.02\le z<1.13`$ | 1,335 | 2,850 | 1,515 |
| $`1.13\le z<1.31`$ | 1,215 | 2,790 | 1,575 |
| $`1.31\le z<1.41`$ | 1,165 | 2,725 | 1,560 |
| $`1.41\le z<1.752`$ | 1,065 | 1,495 | 430 |

Thus the widest interval is shorter than a single revolution of $`S`$. The decision index itself can be arbitrarily late at a fixed gap. The table gives **widths of enclosures**. It does not cap the waiting time by 1,575. It does not say that two specified copies separate in the indicated interval. They can remain compatible forever if they share the same outcome.

**A second way to locate the window** uses the horizontal distance $`D_0`$ from the initial section point to the confined graph at fixed $`v`$, defined below. Replace $`|H_i-H_s|`$ in step 2 by $`\Lambda^i D_0`$, with $`\Lambda=1.703964125\ldots`$ the exact saddle multiplier. Then the same table holds with the resulting $`i,z`$. In particular one may compute

```math
 i=\left\lceil\frac{\log(.00102\,m/D_0)}{\log\Lambda}\right\rceil .
```

This rule needs no long forward flight once $`D_0`$ is known. The two rules need not choose the same index or row. Either is sufficient. Both concern the true launch, so they are forecasts of the information required. They are not algorithms requiring an observer to know an unmeasured state to rule out another outcome.

Averaging these windows gives [a mean formula valid to within half a turn for every gap](MEAN.md). A separate [phase-length estimate](LENGTH.md) bounds how much of the starting circle still needs a longer record after a given number of turns.

The result is a numerical strengthening at one error level of the [general waiting law](../PRECISION.md). All times use the original clock. The assumptions refer to the mathematical ODE alone.

## 2. Tracking the signed displacement

Use the section coordinates $`u=H+4.304472026,\ v=y+8.944704379-.403u`$ at $`x=-1,H<0`$ and let $`(u_s,v_s)`$ be the exact saddle mark. Write $`U=u-u_s,\ V_c=v-v_s`$. Here $`V_c`$ is a section coordinate. The [confined graph](../PHASE_PROOF.md#2-the-local-section-really-determines-the-global-outcome) is $`u=c(v)`$. Start a reference trajectory at $`(c(v_0),v_0)`$ and compare marks at the same **index**, using superscript $`c`$ for the reference. Let

```math
 \delta u_k=u_k-u_k^c,\quad \delta v_k=v_k-v_k^c,\quad
 D_k=|\delta u_k|,\qquad C_k=.000501(.054)^k .
```

Thus $`D_0=|u_0-c(v_0)|`$ and $`\delta v_0=0`$. The reference tends to $`S`$. On the section the sign of $`\delta u_0`$ distinguishes the two attracting outcomes for the given launches.

[displacement.cpp](displacement.cpp) reuses the whole 512-panel phase calculation, including the projection and the signed and differentiated response bounds. With $`r_\pm`$ the normalized phase distance to the nearer of the **two roots for this sign**,

```math
 D_0<192d,\qquad 383\,d\,r_\pm\le D_0\le4359\,d\,r_\pm .                 \tag{1}
```

Use the full secant estimate $`.590 D_0\le |F|\le.602D_0`$ in [the displacement argument](../WINDOWS.md#2-measuring-displacement-at-each-mark). For the absolute upper bound integrate the enclosure of $`l_H`$ from zero kick to the signed kick. Away from the two transition arcs one can divide the two-sided enclosure by the interval for $`r_\pm`$, taking both edges and the translates by $`0,\pm P`$. Within an arc integrate the derivative in [the phase proof, equation (1)](../PHASE_PROOF.md#3-a-signed-test-at-every-starting-phase) from the root for the specified sign. For a panel within 72 panels of either root panel, the program also checks uniqueness of the nearer signed edge and takes the hull of the derivatives multiplied by $`V`$ on the entire intervening panel union. The signed edge is enclosed on the indicated root panel for all gaps. The factor for integration in normalized phase is $`P/128^2`$. Intersect the resulting bounds. The [output](displacement.out) gives the constants in (1). The distance to the whole shared-outcome region would be inappropriate in (1).

From [the cone and graph estimates](../WINDOWS.md#3-growth-and-timing), while $`D_k<.0036`$, the current and next marks obey

```math
 |v_k^c-v_s|\le C_k,\quad |u_k^c-u_s|\le1.70 C_k,\quad
 |\delta v_k|\le sD_k,\qquad s=.0025,
```

```math
 1.692D_k\le D_{k+1}\le1.716D_k,\quad
 |\delta v_{k+1}|\le sD_{k+1}.
```

The sign is preserved. Index zero is covered by the direct bounds $`|u_0|<.000341,\ |v_0|<.0005`$. For later inputs, $`C_k+sD_k+10^{-9}<.0005`$ and $`D_k+1.70C_k<.0045`$. These bounds place each segment inside the required section domains. The cone step is an induction until the threshold is exceeded. In particular a nonzero initial displacement grows until the required decision window is reached.

Write $`\tau_k,\tau_k^c`$ for actual and reference mark times, initially identical, and $`\iota=\operatorname{sign}\delta u_0`$. For all the flight starts used below,

```math
 |\tau_k-((k+1)P-\theta)|<1.2,\qquad
 220(D_k-D_0)\le M_k:=\iota(\tau_k^c-\tau_k)\le230D_k .                \tag{2}
```

For the first comparison use the initial scaled projection error $`.000103`$, the [return-time gradient](../results/flight.out), the sum of earlier $`D`$'s bounded by $`.0036/.692`$ for $`D_k<.0036`$, and $`\sum C_j\le.000501/.946`$. The original time bound is

```math
 128\left(.000103+(1.33+.61s)\frac{.0036}{.692}
 +(1.33\cdot1.70+.61)\frac{.000501}{.946}\right)<1.2 .
```

For the second, on $`|U|\le.0045,\ |V_c|\le.00051`$ the [tighter return calculation](growth.out) gives $`-1.237<T_u<-1.235,\ |T_v|<.516`$ in scaled time. One increment of $`M_k`$ lies between $`128(1.235-.516s)D_k`$ and $`128(1.237+.516s)D_k`$. Compare with the increment of $`D_k`$, which lies between $`.692D_k`$ and $`.716D_k`$, and sum.

## 3. Why the initial distance alone suffices

This part proves the second rule. The first rule only needs the cone, time bounds and a small estimate for the reference $`u`$ coordinate.

Write the next section mark as $`(P_1,P_2)`$, set $`q=h'(y_s)`$ from the [normal calculation](../results/phase.out) and $`p=q/(1-.403q)<1.673`$. The return's stable tangent has $`du/dv=p`$. Thus $`(1,-p)`$ is a left eigenvector with eigenvalue $`\Lambda`$. For $`G=P_1-pP_2`$, [growth.cpp](growth.cpp) gives the following absolute bounds on the same rectangle used for the clock.

```math
 |G_{uu}|<1.452,\quad |G_{uv}|<3.552,\quad |G_{vv}|<4.501 .
```

The calculation propagates first and second **fixed-time** derivatives in $`u,v`$, with the initial variation of $`y`$ including $`.403\,du`$. The polynomial duration predictor is only a point at which to evaluate these jets. A bracket of radius $`.00003`$ in scaled time and the $`x`$ residual enclose the root correction. This crossing is the published return. Both times lie in the descending strip of [the flight check](../WINDOWS.md#3-growth-and-timing) containing all possible return times. For fixed-time state derivatives $`z_a,z_{ab}`$ at the root and vector field $`f`$, use $`T_a=-(z_a)_x/f_x`$ and project

```math
 z_{ab}+Df\,z_aT_b+Df\,z_bT_a+Df\,f T_aT_b
```

along $`f`$ onto the section. The projection includes the missing $`fT_{ab}`$ term. Higher-order coefficient bounds and time remainders use the same [arithmetic](FINITE.md#enclosed-maps) as the observation maps.

For $`D_0>0`$, set $`N_k=\delta u_k-p\delta v_k`$. The cone bound gives $`|N_k|\ge (1-1.673s)D_k>0`$ at each step. Along the line from the confined to the actual mark the **average** absolute displacements from the saddle are at most $`1.70 C_k+D_k/2,\ C_k+sD_k/2`$. Applying the Hessian bounds to the change in the gradient along this segment gives

```math
 \left|\frac{N_{k+1}}{\Lambda N_k}-1\right|
 \le
 \frac{(1.452+3.552s)(1.70 C_k+D_k/2)+(3.552+4.501s)(C_k+sD_k/2)}
      {1.70396(1-1.673s)}
 <3.57 C_k+.434D_k .
```

Up to any index with all displacements so far below $`.0036`$, the sum of earlier right sides is less than $`.00416`$. A product of factors $`1+e_k`$ with this bound on $`\sum |e_k|`$ is between $`1-.00416`$ and $`1/(1-.00416)`$. Since $`|N_0|=D_0`$ and $`|N_k|/D_k\in[1-1.673s,1+1.673s]`$,

```math
 .991\,\Lambda^k D_0 < D_k < 1.009\,\Lambda^k D_0.                    \tag{3}
```

For **either** rule, let $`i`$ and $`z`$ be obtained as stated in §1. At the triggering index

```math
 .991\,z/1000 < D_i/m < 1.009\,z/1000,\qquad
 D_k/m\le1.009(.00102)\quad (0\le k<i).                               \tag{4}
```

For the multiplier rule use (3). A first violation of $`D_k<.0036`$ by or before the trigger would require the preceding $`D`$ to exceed $`1.009(2)(.00102)`$, impossible. The overshoot is bounded by $`1.02\Lambda<1.74`$ in the units of $`z`$.

For the return rule, the initial mark is bounded directly, and $`D_k\le.000192(1.716)^k`$ afterwards until the trigger. Neither rule can trigger before index 4 for $`m=1`$ or 5 for $`m=2`$. For the return rule use $`|U_k-\delta u_k|\le1.70 C_k`$, which is less than $`.00000014`$ from index 3 on. At indices 1 and 2 use $`D_k+1.70C_k`$ directly. This proves (4) also for the return rule, with $`z<1.752`$ after the possible one-step overshoot. The same first-violation argument justifies all cone bounds used to reach this index. On the separator $`D_0=0`$. The confined marks remain below the trigger and the infinite-horizon statement follows from continuity and nearby opposite basins, as in [the inverse theorem](../INVERSE.md).

## 4. Why the record cannot settle the outcome earlier

A single alternative gives the lower bound throughout the prefix. Use the confined reference from §2 with its clock advanced by $`\iota\, .224m`$ original time units. Its label is $`S`$. On the true flight starting at $`\tau_k`$ the comparison is between the true offset $`a`$ and the reference offset $`a+\iota(.224m-M_k)`$. Comparing along the straight line in the two initial section coordinates and the time offset places $`\iota(Y_{\rm true}-Y_{\rm shifted\ reference})/m`$ in the range of

```math
        Y_u X+Y_v \xi X + Y_t(Z-.224),
 \qquad X=D_k/m,\quad Z=M_k/m,\quad |\xi|\le s .                      \tag{5}
```

Here derivatives of $`Y`$ are in the initial section coordinates and original elapsed time. Use the fundamental theorem of calculus on the line. No assumption on the sign of $`Y_t`$ is needed.

By (2) the admissible polygon for $`0\le X\le B`$, $`B\ge.000192`$, is contained in the quadrilateral with vertices

```math
 (0,0),\quad (.000192,0),\quad (B,220(B-.000192)),\quad (B,230B).
```

For each fixed choice of the derivatives and $`\xi`$ the expression is linear plus a constant, so the four vertices suffice. The interval calculation takes both endpoints of $`Y_u,Y_t`$ and adds $`sX\sup|Y_v|`$. On the possible initial partial flight **before** mark zero use $`Z=0,\xi=0,X\le.000192`$. This also constructs the positive initial state of the alternative, by flowing from its confined mark to the required offset.

[shadow.cpp](shadow.cpp) encloses the full derivatives in two-unit panels for positive offsets to 1,600 and negative offsets back to $`-1592`$. Both calculations bound $`|V_c|\le.00051`$. The forward input radius in $`U`$ is $`.0045`$ and the backward radius $`.0012`$. The first partial flight needs only that smaller box, since $`|U_0|<.000342`$ and $`|u^c_0-u_s|\le1.70 C_0`$. Each bounding tube is **symmetric** about its computational start point. At zero the forward tube covers offsets in $`[-2,2]`$ even on the larger domain. The negative-index panel ending at zero does the same on the smaller domain. Thus the proof covers a clock shift crossing the start of a flight. The shifts in (5) have magnitude less than .5 in original time. Full flights last less than $`12.46(128)`$, and the earliest initial offset including the shift exceeds $`-1592`$. Physical positivity holds throughout the tubes.

The [full panel transcript](shadow.out) and [rational vertex tests](margins.py) give these bounds. The panel starting at a stated partial-flight cutoff is included.

| Segment | Maximum $`X`$ used | Absolute difference divided by $`m`$, less than |
|---|---:|---:|
| Before mark zero | .000192 | .004948 |
| Every complete earlier flight | .001029180 | .004962 |
| Current flight through 1,340, row 1 | .001140170 | .004900 |
| Current flight through 1,220, row 2 | .001321790 | .004922 |
| Current flight through 1,170, row 3 | .001422690 | .004860 |
| Current flight through 1,070, row 4 | .001767768 | .004781 |

The caps come from (4). All six bounds are strictly below $`b/2`$. Even **continuous** observation cannot guarantee the label through these times. For $`m=1`$ the alternative fits the true readings themselves. For $`m=2`$ the midpoint of the two outputs is a common admissible record. Applying the first inequality of (2) leaves a positive buffer to each lower endpoint $`t_*+L`$.

## 5. Why every different outcome has been excluded by the upper time

### A short segment of the grid

Put $`K=m+4`$ and $`n=i+1-K`$. We established $`n\ge0`$ and

```math
 D_n\le\frac{1.009(.001752)m}{1.692^{K-1}}<.00026 .
```

Move the clock temporarily to the **true** mark $`n`$. This is for analysis. The observer does not need to locate it. A grid with any offset has samples at each required time $`t+\psi`$ in this clock, where $`t`$ is the listed multiple of 64 and a common $`|\psi|\le32`$ is chosen. All times used occur after the actual launch, even in the phase seam case.

At this mark the true state satisfies $`|U|\le.000342,\ |V_c|\le.000502`$ by the direct projection if $`n=0`$ and the contracted reference otherwise. The [entry proof](ENTRY.md) applies to both the true and the competing state, with no prior bounds on the latter. Its 12 grid observations yield the initial difference box at time **896 in the new clock**. The computations then use the variables and matrices of [the fixed-mark proof](FINITE.md#4-the-finite-system-of-constraints), now taking the **difference** between the competitor and the true solution in every equation.

In this local sequence, call the displacements at 896 from the saddle at 896 the stage-zero variable. For stage $`l\ge1`$ use $`(U,V_c,\eta)`$ at the next projected marks, with $`\eta=lP-t_{\rm hit}`$ relative to the new clock. The true variables lie in boxes centered at zero with the following radii.

| Stage | First coordinate | Second | Third |
|---|---:|---:|---:|
| 0, at time 896 | .003073 | .000335 | .001644 |
| 1 | .000493 | .000029 | .098 |
| 2 | .000769 | .000004 | .184 |
| 3 | .001315 | .000004 | .315 |
| 4 | .002255 | .000006 | .539 |
| 5 | .003869 | .000010 | .923 |
| 6 | .006639 | .000017 | 1.583 |

Stage zero uses direct integration of the entire true initial box. The other rows use $`D_{n+l}\le.00026(1.716)^l`$, $`|v^c_{n+l}-v_s|\le C_l`$, $`|\delta v_{n+l}|\le sD_{n+l}`$ and the accumulated time gradient bound $`128(1.33|U|+.61|V_c|)`$ per flight. All **input** marks through stage 5 stay in the middle cone rectangle. Stage 6 is an output. It is not used to continue this cone estimate.

The true crossings enclosed by these bounds agree with the local projections in [fit.hpp](fit.hpp). Indeed the prediction formulas plus the $`.00065(128)`$ bracket and the displayed clock radii place a fitted crossing within four original units of the supplied one, inductively. At the supplied mark $`x=-1,-4.32<H<-4.29,-8.95<y<-8.94`$. Over $`[-1.4,-.6]\times[-4.4,-4.2]\times[-9.1,-8.8]`$, $`x'<0`$ and the absolute scaled velocities are less than $`10,1.04,2`$. The box contains the flow for at least $`4/128`$ scaled units in both directions by the first-exit bound. This proves local uniqueness. [The time comparison](../review/numerical/check_decisions.py) and [rational checks](margins.py) give the margins. For a competing state, any constructed mark is sufficient.

### Intervals of offsets

The program [uniform.cpp](uniform.cpp) covers $`[-32,32]`$ by 32 closed intervals of radius $`w=1`$. This is a finite cover of every possible sampling offset. It does not assume that a satisfactory test at the centers extends automatically.

At a panel center, each output is a polynomial with uniform error over a specified box. Denote the linear part of the polynomial for $`x-y`$ by $`L`$ and the absolute bound after removing its constant and linear parts by $`E`$. In this paragraph let $`\Delta Z`$ be the input difference vector, not the log readings. The two states have a common formula, so the difference in $`x-y`$ at the center is bounded by $`|L|\,|\Delta Z|+2E`$. Since $`\dot y=W-1`$, the extra allowance at the center for a measurement taken elsewhere in this offset panel is at most

```math
 w\,\frac{\sup W}{640}\left(|L|\,|\Delta Z|+2E\right)
 +\frac{w^2}{2}\operatorname{diam}\{\ddot y\}.                           \tag{6}
```

Use the hull of the common state tube for both derivatives and $`\ddot y=W(\dot x-\dot y)/640`$. Equation (6) is Taylor's theorem for the **difference**, so a large common phase velocity cancels.

Subtracting the two systems in [the fixed-mark elimination](FINITE.md#keeping-dependencies-through-several-returns) cancels each map constant. In a current difference box $`B`$ with true box $`A`$, enclose the nonlinear residual separately on $`A+B`$ and on $`A`$ and subtract. The program checks both domains before using them. Include the allowance (6) on the observation right sides. This proves that each intersection retains every feasible difference. The first four triples use the third time 896 and first two times $`(704,1088),(512,1216),(384,1344),(256,1408)`$, each shifted by $`\psi`$.

The main chain uses $`256,1472`$ and one further time. Start with $`896,3008,4608,6208`$ in order as third times. Next use 7,808. This already supplies the centered bound for row 4. The other centered rows use one selected later time in place of 9,344. For the full guarantee, use 9,344 after 7,808, completing row 4. The three other full guarantees use one further selected time. Every quantity here is shifted by the common $`\psi`$. The [calculation](uniform.cpp) and [time margins](../review/numerical/check_decisions.out) show which data are available for each test.

### Putting the competitor in the correct basin

Write $`A_2,B_2`$ for the upper bounds on absolute **differences** in $`U,V_c`$ at stage 2. This mark corresponds to true index $`n+2`$. The true stage-2 box and the **final stage-2** enclosures of the competing states in all eight tests lie within the first rectangle of [the half-orbit section proof](../review/max/REVIEW.md), $`|u|\le.0015,\ |v|\le.00025`$. For instance the upper bounds are less than $`.001281`$ and $`.000019`$, including the offsets between the printed and exact origins. It is important here to use that larger rectangle. The graph separates all three possible outcomes there. Intermediate bounds can be wider and are used only to refine the estimates.

For any different label, the signed displacement of the competitor from $`c`$ at **its own** stage-2 crossing must be zero or opposite in sign to that of the true trajectory at **its own** stage-2 crossing. This compares two signs. Neither trajectory passes through the invariant graph. The reference-to-actual signed displacement has magnitude at least $`(1-1.70s)D_{n+2}`$ after comparison at fixed $`v`$. The competitor can reduce it by at most $`A_2+1.70 B_2`$. Since $`i-(n+2)=K-3`$, the correct side is therefore forced if

```math
 \frac{D_i}{m}>
 \frac{(A_2+1.70 B_2)1.716^{K-3}}{(1-1.70s)m}.                         \tag{7}
```

All rows of [the program output](uniform.out) and [exact comparisons](margins.out) give the following. The two right-hand sides of (7) are rounded **up**. Compare with the lower bound from (4).

| Row | Last time, centered | Last time, full | Required, centered | Required, full | Available |
|---|---:|---:|---:|---:|---:|
| 1 | 9,152 | 10,752 | .000989 | .001000 | .00101082 |
| 2 | 9,088 | 10,688 | .001109 | .001115 | .00111983 |
| 3 | 9,024 | 10,624 | .001296 | .001292 | .00129821 |
| 4 | 7,808 | 9,344 | .001387 | .001360 | .00139731 |

These times are relative to true mark $`n`$ **before** adding the grid offset. They do not apply directly from launch. If the listed time is $`t`$, the actual clock from launch is at most $`t_*+t+32+1.2-(K-1)P`$. This is less than $`t_*+U`$ in each case. All positive competing states with a different label, including those on the separating surface, have therefore been excluded by the upper endpoint. A continuous record contains such a grid. This completes the proof.

## 6. What is numerical and what is asymptotic?

The window uses no unknown additive constant. It is proved for the stated tolerance and schedules. The [earlier two-scale theorem](../PRECISION.md) covers a larger set of error levels, schedules and true starts with a bounded remainder. The ceiling formula here explains the factor $`P/\log\Lambda`$ and why phase distance matters even at a fixed gap. At exactly the boundary the division by $`D_0`$ is undefined and the separate infinite-time conclusion applies. In a true two-copy experiment **each sign has its own** index, distance and decision window.

The numerical proof is conditional on the earlier basin and section classification. See [the reproducibility guide](../VERIFICATION.md) for the seven interval programs, rational checks, alternate calculations and scope of the evidence. Run `python3 -I -B decision/reproduce.py --full` from `paper-ii/` for this supplement. See [the worked examples](EXAMPLES.md) for separate validated applications of the multiplier rule.
