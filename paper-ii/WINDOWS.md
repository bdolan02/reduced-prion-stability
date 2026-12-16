# Section displacement and the return clock

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Verification](VERIFICATION.md)

The [timing proof](decision/UNIVERSAL.md) uses the comparison of **each trajectory with its own reference** in parts 2 and 3. The sum $`B_i`$ is convenient for pairs on opposite sides. The one-trajectory bounds on displacement, growth and duration apply separately on either side whenever the indicated rectangles contain the two points and the segment joining them.

## 1. Notation

Throughout this note keep the exact marked center, $`0<d\le10^{-6}`$ and a phase giving **different attracting outcomes**, or any of the four edge phases. Write $`R`$ for the right-hand side of the marked stable graph (including the graph itself) and $`L`$ for the left. Here the letters label trajectories. The $`R`$ trajectory approaches $`e`$ or, at the edge, $`S`$. The $`L`$ trajectory approaches $`A`$. Either can be the higher-$`V`$ start. Let $`r`$ be the distance, in fractions of a period, to the closed intervals in [the phase proof](PHASE_PROOF.md), so $`r=0`$ at an edge.

Let $`N_*`$ be the least nonnegative integer for which

```math
 (810d^2+1.4\,d r)\,1.692^{N_*}\ \ge\ .00425.
```

One may always set $`r=0`$ for a common bound. We write $`P`$ for the exact saddle period in original model time.

## 2. Measuring displacement at each mark

Use the section coordinates $`u,v`$ from [the section lemma](PHASE_PROOF.md#2-the-local-section-really-determines-the-global-outcome). The mark of index zero is the short projection near $`\sigma=L_s-\theta/128`$, where $`L_s=P/128`$ denotes the scaled period. We allow a short negative correction, even at the seam. All observation intervals used below are at strictly positive elapsed times. The index is incremented at each subsequent first return. The projection time differs from $`L_s-\theta/128`$ by at most $`.000103`$ in scaled units, and $`|u_0|<.000341, |v_0|<.0005`$ by [the projection transcript](results/phase.out).

For each member separately put a reference point at $`(c(v_0),v_0)`$ on the confined graph $`u=c(v)`$. Carry this reference forward by its own marked returns. Use superscript $`c`$ for these confined points. The derivative of the graph is in $`(1.646,1.70)`$ for $`|v|\le.0005`$. The [tight tile](results/charts.out) gives

```math
 |v^c_{i+1}-\tilde v^c_{i+1}|\le .054\,|v^c_i-\tilde v^c_i|
```

by $`.003956\cdot1.70+.04671<.054`$. Its image stays on the graph in the small range. The true saddle mark has both coordinates smaller than $`10^{-9}`$ in absolute value. Thus $`|u_i^c|<.000851`$, $`|v_i^c|\le.0005`$, and for the two confined references

```math
 |v^c_{R,i}-v^c_{L,i}|\le e_i,\qquad e_i=.001(.054)^i.
```

Write $`\delta u_i=u_i-u_i^c`$, $`\delta v_i=v_i-v_i^c`$ for an individual trajectory and

```math
 B_i=|\delta u_{R,i}|+|\delta u_{L,i}|.
```

This $`B_i`$ is a sum of section displacements. The observable ratio in the experiment is written with a time argument $`B(t)`$. Initially $`\delta v_0=0,\ \delta u_{R,0}\ge0,\ \delta u_{L,0}<0,\ B_0<.002384`$. The exact detector $`F=H-h(y)`$ satisfies

```math
 .59|\delta u_0|\le |F|\le .602|\delta u_0|
```

because the derivative at constant $`v`$ is $`1-.403 h'`$. The secant bounds on $`c`$ give the stated slope bounds on the graph up to both ends. For the short segment at fixed $`v`$ the $`y`$ arguments range between the confined value and the evaluated value with $`|y-y_s|<.000408`$. Both lie in the graph's $`y`$ range.

Here are explicit initial lower bounds.

* Off the two transition arcs, $`|l_H|>.0022`$ with a fixed sign on each signed segment by [the full phase cover](results/phase.out). Integrating up and down from the central orbit gives $`B_0>.4d`$.
* On a transition arc the derivative in equation (1) of [the phase proof](PHASE_PROOF.md) has absolute value at least $`a=.35`$ or $`3`$ respectively. With $`\theta`$ in original units and $`V\ge7500`$, the bound for each signed launch is $`|F_j|\ \ge\ (7500/128^2)\,a\,d\,|\theta-\theta_{i,j}|`$.

  Integrate from its own edge. Outside the open same-cycle interval the two distances sum to at least $`2Pr`$ plus the interval width. The width is at least $`6002d`$ or $`355.18d`$.

Consequently $`B_0\ge810d^2+840d r`$ on the transition arcs. Everywhere in the stated domain $`B_0\ge810d^2+1.4d r`$, since $`r<.27`$ from the locations of the two enclosed zeros.

## 3. Growth and timing

For an individual displacement suppose $`|\delta v|\le s|\delta u|`$. At a common return **index** compare each trajectory with its confined reference. Write the two return coordinates as $`U,V_{\rm sec}`$. From bounds $`a<U_u<b,\ |U_v|<p,\ |(V_{\rm sec})_u|<q,\ |(V_{\rm sec})_v|<w`$ on the containing rectangle, the mean value inequality gives

```math
 (a-ps)|\delta u|\le|\delta u'|\le (b+ps)|\delta u|,\qquad
 |\delta v'|\le(q+ws)|\delta u|.
```

Primes here mean the next mark. The sign of $`\delta u`$ is preserved if $`a>ps`$, including a zero displacement. The following table gives invariant ratios and lower and upper growth factors for each displacement, hence also for $`B_i`$.

| Input rectangle $`(\lvert u\rvert,\lvert v\rvert)`$ | $`a,b`$ | $`p,q,w`$ | $`s`$ | Growth factors |
|---|---|---|---:|---|
| $`.0003,.00002`$ | $`1.703,1.705`$ | $`2.80,.0004,.045`$ | $`.00025`$ | $`1.702,1.706`$ |
| $`.006,.0005`$ | $`1.69974,1.70838`$ | $`2.796,.003956,.04671`$ | $`.0025`$ | $`1.692,1.716`$ |
| $`.04,.004`$ | $`1.67,1.734`$ | $`2.88,.027,.084`$ | $`.018`$ | $`1.61,1.79`$ |

See [the two smaller tiles](results/charts.out), [the original full tile](../witness-count/charts.txt) and [the interval construction](../witness-count/CHARTS.md). Moving to a wider ratio maintains inclusion.

Let $`N`$ be the first index such that $`B_N\ge .00425`$. The middle row applies until index $`N-1`$: $`|u_i|\le .000851+B_i<.006`$, and for $`i>0`$, $`|v_i|\le10^{-9}+.054(.000501)+.0025B_i<.0005`$. At zero the initial box is known directly. By induction $`2\le N\le N_*`$. The full row applies for two more steps. All marks through $`N+2`$ satisfy

```math
 B_i<.00425\cdot1.716\cdot1.79^2<.024,\quad
 |u_i|<.032,\qquad |v_i|<.0012 .
```

Let $`T(u,v)`$ be the next marked duration in scaled units and $`Y_s(u,v)`$ the log coordinate $`y`$ at **fixed original** elapsed offset $`s`$ after the mark, whether or not there was an intervening return. On $`|u|\le.040,\ |v|\le.0012`$ we use

| Quantity | Range or lower bound |
|---|---|
| $`T_u,\ T_v`$ | $`(-1.33,-1.15),\ (.44,.61)`$ |
| $`(Y_s)_u,\ \lvert (Y_s)_v\rvert`$ for $`984\le s\le1584`$ | $`(1.75,5),\ <3`$ |
| $`dy/d\sigma`$ for $`984\le s\le1616`$ | $`(0,3)`$ |
| $`(Y_s)_u`$ for $`1420\le s\le1476`$ | $`>4.13`$ |
| $`dy/d\sigma`$ for $`1420\le s\le1508`$ | $`>2.54`$ |

The [flight check](flight.cpp) tiles the $`u`$ range in eight, using two degree-four Taylor model variables for the initial $`u,v`$. It carries their ordinary fixed-time derivative columns. Each duration-two panel uses a Picard tube on the state and both columns and a Taylor remainder of order 18. The [output](results/flight.out) takes interval hulls over **entire** panels for all fixed-offset statements. The marked duration falls in $`128(12.34,12.46)\subset[1576,1596]`$ in original units by the imported return test. On all ten panels covering this range, $`x'<0`$ and $`T_j=-x_j/x'`$ at the crossing for $`j=u,v`$, with $`x'=dx/d\sigma`$. No differentiation of a rounded time predictor is used.

Let $`t_{j,k}`$ denote original elapsed time of the $`k`$th mark on side $`j=R,L`$ and $`D_k=(t_{L,k}-t_{R,k})/128`$. For all the indicated indices through $`N+2`$,

```math
 |t_{j,k}-((k+1)P-\theta)|<8,\qquad
 D_k\ge 1.13\sum_{i<k} B_i-.00214.                         \tag{1}
```

For the first bound compare each flight with its confined flight and that flight with $`S`$. An upper bound in scaled time is

```math
 .000103+(1.33+.61\cdot.018)\frac{.024}{1.61-1}
 +(1.33\cdot1.70+.61)\frac{.000501}{1-.054}<8/128.
```

For the second, the left displacement lengthens its flight and the right shortens its flight, each by at least $`(1.15-.61\cdot.018)|\delta u_i|`$. The derivative of the duration along the confined graph is $`T_uc'+T_v`$, negative and bounded in magnitude by $`1.33\cdot1.70-.44`$. Thus the combined possible opposing error is at most $`.000206+(1.33\cdot1.70-.44)\,.001/(1-.054)<.00214`$. Both comparisons also hold for any prefix using these rectangles and growth factors with $`B_k<.024`$.
