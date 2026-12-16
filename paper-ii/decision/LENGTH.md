# How much of the starting circle takes a long time?

[Paper II](../../Paper-II.pdf) · [Supplement](../README.md) · [Proof map](../GUIDE.md) · [Verification](../VERIFICATION.md)

## 1. A result in phase length

There is **no finite worst-case wait**, even for a fixed nonzero launch gap. However, every very long wait is confined to short arcs around the two boundary phases of the observed sign. We can bound their length without treating a grid of phase samples as representative.

Fix either signed launch, a full relative gap $`0<d\le10^{-6}`$ and a schedule in [the timing theorem](UNIVERSAL.md#1-statement-and-use). Use $`\log(2Q)`$ with error at most $`\log(1.01)/2`$, retaining the whole record. Take $`m=1`$ for the centered record or $`m=2`$ for a guarantee against every allowed error pattern. Denote the corresponding time infimum by $`T`$. The observer considers all positive initial states. Use normalized Lebesgue length on the circle, parametrized by $`f=\theta/P`$ with $`0\le f<1`$. This becomes a probability only if phase is chosen uniformly in the original time along the saddle oscillation.

For $`n\ge1`$ integer, put

```math
 M_n=\big|\{f:T(f)>nP\}\big|,\qquad x_n=\frac{m}{1000\,d\,\Lambda^{n-1}}.
```

The integer counts elapsed saddle periods from launch, regardless of the phase. The following constants apply to both signs and every such $`d`$.

```math
 \boxed{\qquad .007 x_n < M_n < .0107 x_n\quad
               \text{when }x_n\le .2 .\qquad}                        \tag{1}
```

These bounds also hold for the phase length **still ambiguous through** $`nP`$, including an exact observation at the end if the schedule places one there. We prove the assertions for both conventions because in general attainment of an infimum needs checking.

For instance at $`d=10^{-6}`$, $`m=2`$, the following fractions of the starting phases still require more time. They are given separately for either choice of sign. The cutoffs refer to one trajectory's label, even in a region where the two prescribed copies share a destination.

| Elapsed periods | Time, rounded | Lower bound on late phase length | Upper bound |
|---:|---:|---:|---:|
| 8 | 12,698 | 35.27% | 56.68% |
| 10 | 15,872 | 11.62% | 17.69% |
| 15 | 23,809 | .798% | 1.233% |
| 20 | 31,745 | .0560% | .0857% |
| 25 | 39,681 | .00390% | .00597% |
| 30 | 47,617 | 2.715 parts per million | 4.151 parts per million |

The [integer-period table](../tables/late_fraction.csv) encloses the fractions through 64 periods for four gaps, using whole phase intervals. [Coverage by turn](../tables/coverage_turns.csv) gives brackets for the first integer turn reaching each coverage target. At $`d=10^{-6}`$ and $`m=2`$ the first integer turn at which 99.9% of phase length is covered is 19 or 20. [A finer calculation](../tables/phase_duration.csv) brackets the 99.9% coverage time between 29,252.280 and 31,000.966 model units and the phase average between 12,620.215 and 13,933.369. These are enclosures, with no assertion that the lower or upper endpoints themselves occur.

## 2. Turning the four timing rows into a length test

Use the initial horizontal distance $`D_0`$ in [the multiplier rule](UNIVERSAL.md#1-statement-and-use). Put

```math
  s=\frac{D_0/d}{x_n}=\frac{1000\Lambda^{n-1}D_0}{m},
  \qquad r=fP,\qquad \lambda_0=1.02\,\Lambda .
```

For the trigger index $`i`$ and its row variable $`z`$, we have $`z=s\Lambda^{i+1-n}`$ and $`1.02\le z<\lambda_0<1.752`$. Between indices the timing limits are ordered. Both lists $`(1335,1215,1165,1065)`$ and $`(2850,2790,2725,1495)`$ decrease down the rows. On increasing $`D_0`$ through a change to the preceding index, 1,065 changes to $`1,335-P`$ and 1,495 to $`2,850-P`$, both downward jumps.

The two sufficient tests are

```math
 s<a(r)\ \Longrightarrow\ T>nP,\qquad
 s\ge b(r)\ \Longrightarrow\ \text{all different outcomes are excluded by }nP.
                                                                    \tag{2}
```

Here $`b(r)`$ is a cutoff function local to this proof. It has no relation to the log tolerance $`b`$ in the observation model.

| Range of $`r`$ | $`a(r)`$ | Range of $`r`$ | $`b(r)`$ |
|---|---:|---|---:|
| $`[0,1065)`$ | $`1.02\Lambda`$ | $`[0,2725-P)`$ | $`1.41\Lambda`$ |
| $`[1065,1165)`$ | $`1.41`$ | $`[2725-P,2790-P)`$ | $`1.31\Lambda`$ |
| $`[1165,1215)`$ | $`1.31`$ | $`[2790-P,2850-P)`$ | $`1.13\Lambda`$ |
| $`[1215,1335)`$ | $`1.13`$ | $`[2850-P,1495)`$ | $`1.02\Lambda`$ |
| $`[1335,P)`$ | $`1.02`$ | $`[1495,P)`$ | $`1.41`$ |

To verify the first implication, if $`s<1.02`$ then $`i\ge n`$. At $`i=n-1`$ compare $`L`$ to $`r`$. The strict lower bound on $`T`$ gives the implication even at equality $`L=r`$, although the table conservatively discards it. For the second implication $`i=n-1`$ can work in row 4 at $`r\ge1495`$. At $`i=n-2`$ compare $`U`$ to $`P+r`$. At all earlier indices $`U<2P`$. The timing proof gives actual exclusion by its upper endpoints. Nonexistent negative indices are never needed. At $`D_0=0`$ the first implication holds by the infinite-time result. Thus (2) works for both the infimum and the actual observation prefix.

## 3. Bounding the late arcs

Write $`F`$ for the detector in [the phase proof](../PHASE_PROOF.md#3-a-signed-test-at-every-starting-phase). For sign $`j`$ put $`w(f)=F/(jd)`$ using the projected start for that phase. The [secant estimate](../WINDOWS.md#2-measuring-displacement-at-each-mark) and [initial size bound](UNIVERSAL.md#2-tracking-the-signed-displacement) give

```math
 .590\,D_0/d\le |w(f)|\le .602\,D_0/d,\qquad
 383\,r_j\le D_0/d\le4359\,r_j,\qquad D_0/d<192,                     \tag{3}
```

where $`r_j`$ measures distance in fractions of a turn to the nearest **signed** edge. Each sign has two such edges, one near each zero of the linear response. The two signs generally have different edges. No signed detector is assumed periodic across the phase seam with this choice of reference mark.

[fractions.cpp](fractions.cpp) reuses [the full phase cover](../phase.cpp). It bounds $`w`$ on each closed panel by multiplying the enclosed $`H`$ derivative by $`V_a/128`$ and integrating across the signed kick. Its derivative with respect to **normalized phase** equals the right side of equation (1) of the phase proof multiplied by $`V_a P/128^2`$. The [512 pairs of enclosures](fractions.out) include the variation throughout each panel, all gaps and both signs. The [checks](phase_length.py) verify that the preceding phase transcript agrees byte for byte.

When $`x_n\le.2`$, the second implication in (2) and the lower bound $`383r_j`$ place every possible late phase within $`1.41\Lambda(.2)/383<.00126`$ of its signed edge. These neighborhoods are disjoint. The edge shifts relative to the response zeros are at most $`3015d`$ and $`178d`$ in original time. Hence the first neighborhood fits within panels 209 through 211, the second in panels 479 and 480, with zero-based indices. The time cutoffs and derivative bounds are

| Region | Time position | $`a`$ | $`b`$ | Bounds on $`\lvert w'\rvert`$ |
|---|---|---:|---:|---:|
| First | $`r<1065`$ | $`1.02\Lambda`$ | $`1.41\Lambda`$ | 293.81387 to 313.54957 |
| Second | $`1335<r<1495`$ | $`1.02`$ | $`1.02\Lambda`$ | 2,486.96132 to 2,571.67456 |

The derivative has one strict sign in each region. From the signed zero, integration of these bounds and (3) put the late set between two open intervals of respective radii

```math
   .590\,a\,x_n/\sup |w'|\qquad\text{and}\qquad
   .602\,b\,x_n/\inf |w'|.
```

The radii fit inside the given neighborhoods. This is inclusion between inner and outer covers. The late set itself need not be an interval. Summing both sides of both neighborhoods gives a lower coefficient above .00700890 and an upper coefficient below .01068684, using the full [rational calculations](phase_length.out). This proves (1). For $`x_n>.2`$ the same inner intervals calculated at .2 still prove a lower bound of $`.007(.2)`$, since the test $`s<a`$ only becomes easier. The comparison is made for the **same** $`d`$ and its actual signed edges.

### Consequences for arbitrary times

For fixed $`d,m`$ the bounds and monotonicity in time imply, for all sufficiently large $`t`$,

```math
 |\{f:T(f)>t\}|\ \asymp\ \frac{m}{d}e^{-t/\kappa},
 \qquad\kappa=\frac{P}{\log\Lambda}.
```

In particular $`-t^{-1}\log|\{T>t\}|`$ tends to $`\log\Lambda/P`$. The fraction can vary within these bounds. We claim neither a limiting prefactor nor a fixed contraction factor at every turn. From (1) alone the ratio $`M_{n+1}/M_n`$ lies between .383 and .898 when $`x_n\le.2`$. All positive power moments of $`T`$ with respect to phase length are finite. For positive $`c`$, the integral of $`e^{cT}`$ is finite precisely when $`c<1/\kappa`$, by integration of $`c e^{ct}|\{T>t\}|`$. The two infinite values at the edges have measure zero.

For a fixed schedule these sets are measurable. The two attracting basins are open in the positive octant and the separator is relatively closed. They are all countable unions of compact sets. The phase interval is also such a union. Restrict to any two unequal labels for the true and competing launch. Within each compact piece of their product the discrepancy inequalities through a fixed horizon are closed by continuous dependence, even for an arbitrary intersection of observation times. Projecting compact pieces onto phase gives a countable union of compact sets. The overlap test justifies the same argument for full error guarantees. Finally $`\{T>t\}`$ is the union of prefix failures at rational horizons strictly larger than $`t`$. This is why one may integrate these waiting times.

## 4. Whole-circle calculations

The program [phase_length.py](phase_length.py) divides each of the 512 panels into 16 cells, using 512 cells instead on the five panels in §3. These 10,672 cells cover the full revolution. Shared endpoints have length zero. All following arithmetic on the printed input bounds uses exact fractions.

For each panel take the interval for $`w`$ and that for $`w'`$. Intersect adjacent value enclosures at each internal node. At panels 210 and 480 also bound both nodes by multiplying the derivative interval by the signed distance from the enclosed edge where $`w=0`$. Propagate interval values by integrating the derivative across each panel in both directions, with intersections. On each cell intersect the original value range with the expansions from the two nodes. The latter multiply the derivative by the **whole interval of offsets**, using negative offsets from the right endpoint. Take the absolute value and use the first inequality in (3). Intersect with the two other estimates in (3), enclosing $`r_j`$ by distances to both edge boxes and their translates by $`0,\pm1`$. This supplies bounds $`l\le D_0/d\le h`$ on that cell.

Choose $`a_-`$ a lower bound for $`a`$ on the cell and $`b_+`$ an upper bound for $`b`$, using the extreme phases and directed enclosures of the constants. Therefore

* if $`h/a_-<x_n`$ the **whole cell** is late,
* if $`l/b_+\ge x_n`$ the **whole cell** has decided.

These statements use only sufficient tests. Sum lengths of the first set of cells for a lower bound and subtract lengths of the second set from one for an upper bound. Each cell has an integral number of units of length $`1/262144`$. Sorted lists of the two thresholds with these multiplicities count the lengths exactly. For $`x_n`$ use its lower enclosure for the first test and the upper enclosure for the second. Intersect with §3 wherever applicable.

The sorted lists also give universal sufficient and insufficient scales for a target late fraction $`1/p`$. For a zero-based index $`k=\lfloor262144/p\rfloor`$, $`x_n`$ at most entry $`k`$ on the $`l/b_+`$ list gives at most $`k`$ late units. Strictly above entry $`k`$ on the $`h/a_-`$ list there are at least $`k+1`$ late units. The [printed cutoffs](phase_length.out) include the additional tail bounds. For four fixed gaps the [turn brackets](../tables/coverage_turns.csv) instead use the direct tests at consecutive integer turns. A label such as `earliest_possible_turn` denotes a lower bound on that integer. It does not assert attainability.

The mean in turns lies between $`\sum_{n\ge1}M_n`$ and $`1+\sum_{n\ge1}M_n`$. This follows by integrating the decreasing fraction of unsettled phases over time in units of $`P`$. For each of the four tabulated gaps and either value of $`m`$, sum through $`n=64`$, then use (1) for the geometric tail, starting with $`x_{64}/\Lambda`$ and ratio $`1/\Lambda`$. The [resulting mean bounds](../tables/mean_duration.csv) provide a check on the more precise integration below.

## 5. Direct timing and quantiles within a turn

[durations.py](durations.py) computes the full timing windows on these same cells **for the four tabulated gaps** $`d=10^{-6},10^{-7},10^{-8},10^{-9}`$ and $`m=1,2`$. The cutoff and small error below are specific to these eight cases. Express the time in turns and truncate it at 64 for the calculation. With $`\delta=D_0/d`$ the input to the trigger is $`1000d\delta/m`$. For each $`0\le i<64`$, the four lower cutoffs on this input are

```math
  (1.02,1.13,1.31,1.41)/\Lambda^i .
```

Order them by decreasing $`i`$ and then increasing row number. They form a strictly increasing list since $`1.41<1.02\Lambda`$. The last cutoff no greater than the input gives $`i`$ and the row. Below the whole list the truncated time is 64. Equality belongs to the row that starts at that cutoff.

For a selected row use $`i+1-f+L/P`$ and $`i+1-f+U/P`$, truncated at 64. Both decrease weakly as the input or multiplier increases. Indeed each cutoff moves down as the multiplier grows, and the endpoints decrease across a change of index by §2. Thus the lower time uses the upper input, upper multiplier, upper phase fraction and upper period. The upper time uses the opposite extremes. Round down and up to $`10^{-9}`$ of a revolution. Weight by the exact cell lengths. To the upper mean only add at most

```math
  .0107\,x_{64}\frac{\Lambda}{\Lambda-1}<10^{-9}
```

for the tail, using $`M_{64}`$ for the first omitted strip. The [transcript](durations.out) checks every mean against the integer-period result.

For a desired coverage $`1-1/p`$, sort each list of cell times and take the first time at which its cumulative weight reaches that proportion. These two weighted quantiles bound the true quantile by pointwise ordering. All reported upper quantiles are below 64, so truncation has no effect on them. Every contributing early cell has actual exclusion by its upper time. There is no assertion of a continuous distribution, an exact quantile or a common adverse error sequence across starts.

## 6. Reproduction

From `paper-ii/` run `python3 -I -B decision/check_length.py` to verify the stored inputs and all rational calculations. Add `--full --ubsan` to rebuild the interval inputs in a clean stage with runtime checks. The program checks [20 further hashes](length-pins.sha256), the common decision and baseline manifests, the four length and timing transcripts, two separate rational audit outputs and all four CSV tables. See [the all-gap mean](MEAN.md) for a uniform mean formula with a movable cutoff and the additional time needed for a full guarantee. See also [the analytic calculation](../review/analytic/length/bounds.py) and [the separate arithmetic reconstruction](../review/max/length/check.py). The result remains conditional on the [timing theorem](UNIVERSAL.md), including the earlier mathematical classification and the trust assumptions of the [numerical verification](../VERIFICATION.md).
