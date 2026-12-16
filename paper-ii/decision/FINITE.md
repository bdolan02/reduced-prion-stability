# At which reading does the outcome become certain?

[Paper II](../../Paper-II.pdf) · [Supplement](../README.md) · [Proof map](../GUIDE.md) · [Verification](../VERIFICATION.md)

## 1. Two exact decisions

Consider either sign of the [specified launch](../HYPOTHESES.md) at $`\theta=0,d=10^{-6}`$. Use only $`Y=\log(2Q)`$ at times $`64n`$ for integers $`n\ge0`$. Each reading has permitted absolute error $`b/2`$, $`b=\log(1.01)`$. All laws, parameters and times are known. The state giving rise to a competing explanation can be any positive state.

| Data required to settle the outcome | Last ambiguous index | First deciding index | First deciding time |
|---|---:|---:|---:|
| The exact model output, with competing states tested at the stated tolerance | 143 | 144 | 9,216 |
| A guarantee for every allowed error pattern | 169 | 170 | 10,880 |

Both rows are exact for **each** of the two true launches considered separately. The higher-$`V`$ launch approaches equilibrium. The lower approaches the attracting oscillation. For the first row $`T_b^0=9216`$. For the second $`T_b=10880`$. Index 144 means **145 readings** including the initial one. Index 170 means 171 readings. The additional time for a guarantee against every error pattern is 1,664, or 26 sampling intervals. An individual erroneous record can settle earlier.

By [the overlap equivalence](../INVERSE.md#1-the-change-of-question), a wrong outcome remains possible in the first test precisely when some such trajectory stays within $`b/2`$ of every true reading. In the second test use $`b`$ in place of $`b/2`$. A midpoint record then fits both. Equality counts as compatible in both comparisons.

The theorem assumes the [published cycle and basin classification](../../witness-count/README.md) for Gabriel's equations, [the exact center](../results/seed.out) and the [local section proof](../PHASE_PROOF.md#2-the-local-section-really-determines-the-global-outcome).

## 2. A real alternative through the preceding sample

[record.cpp](record.cpp) generates rigorous [enclosures of the two true records and the saddle](record.out) in the coordinates of [the experiment](../HYPOTHESES.md). It initializes the true launches with $`H_s\pm10^{-6}V_s/128`$ and the same $`x_s,y_s`$. The state is propagated with the [block integrator](../enclosure.hpp) in four-unit steps. The fixed center is the exact one within the verified return-seed interval. The intervals printed for $`Y`$ are rounded outward. The stored integration extends beyond the deciding prefixes.

Use these four **exact decimal** initial states in $`(x,H,y)`$ coordinates. The sign in the first column names the true launch.

| Sign | Comparison | $`x`$ | $`H`$ | $`y`$ |
|---|---|---:|---:|---:|
| + | $`b/2`$ | -.970203041641441 | -4.301038153719908 | -8.944645639841634 |
| − | $`b/2`$ | -1.029702277377266 | -4.307860220786528 | -8.944793281887258 |
| + | $`b`$ | -1.030007762825166 | -4.302049344828909 | -8.938946618597878 |
| − | $`b`$ | -.970064097879098 | -4.306854978137419 | -8.950488263427913 |

The four proposed points are inputs to the verification. [lower.cpp](lower.cpp) checks their positivity and all 628 comparisons using the lower bound $`.009950330853167<b`$. It brackets a descending mark near time 6,348 on each trajectory using a symmetric time tube of radius .016 in scaled time. The signed velocity is bounded away from zero. Twelve interval Newton refinements retain the crossing, using midpoints and the speed enclosure on the original slab. At the crossing the state lies in the small section rectangle, and the sign of $`H-H_s-q(y-y_s)`$ is opposite to the sign of the true launch for every $`.989\le q\le1.009`$. This is sufficient by the section lemma. All four alternatives are in the **opposite attracting basin**.

The [interval transcript](lower.out) gives the smallest certified slack above $`.00000456`$ on the two prefixes through 9,152, and above $`.0000908`$ on the two through 10,816. Thus alternatives persist even for strict comparison. The next reading's failure to fit these particular trajectories would say nothing about the other possible states. The next two sections exclude all of them.

## 3. Getting from all positive states to a bounded set

The upper argument uses $`b<.009950330853169`$ and keeps every equality case. Each true sign enlarged by this full allowance fits within $`.0105`$ of the saddle's exact $`Y`$ values at all the samples from 192 to 1,472. This is checked from the same outward transcript. [The twelve-reading entry proof](../review/analytic/finite/PROOF.md) therefore gives

```math
 |x(896)-x_S(896)|<.027,\qquad
 |H(896)-H_S(896)|<.032,\qquad
 |y(896)-y_S(896)|\le .0105.
```

It uses the measured points from 512 through 1,216. It controls the unmeasured states by the equation, first with a convexity inequality and then by inverting two weighted means. Its [exact checks](../review/analytic/finite/check.py) are separate. For the computation we enlarge the first two bounds to $`.10,.18`$.

A second proof of localization, with somewhat larger bounds, is [available for arbitrary offsets](ENTRY.md). It applies to the actual common time within the launch window specified there. The present fixed-time calculation uses the preceding twelve-reading proof.

## 4. The finite system of constraints

### Enclosed maps

[fit.hpp](fit.hpp) constructs two sorts of variables. The initial variable $`Z_0`$ is the displacement at 896 from the saddle at 896, in $`(x,H,y)`$. For $`i\ge1`$ the three coordinates of $`Z_i`$ are

```math
 U_i=H_i-H_s,\quad V_i=y_i-y_s-.403U_i,\quad \eta_i=iP-t_i ,
```

at a descending mark $`x=-1`$. Here $`V_i`$ is a section coordinate, not the physical first state variable. The map from $`Z_0`$ to the first such mark starts at time 896. Subsequent maps take one marked flight. An observation at time $`t`$ assigned to stage $`i\ge1`$ uses elapsed time $`t-iP+\eta_i`$ from its mark. The sign of the clock correction follows from this identity. A sample at stage zero uses duration $`t-896`$, possibly negative.

The inputs of each map lie in a specified box with radii $`r_l`$. Write each coordinate as $`r_l\xi_l`$, $`|\xi_l|\le1`$. The [published arithmetic](../../first-loss/passage/model3.hpp) carries polynomials through total degree four and a uniform absolute remainder. It uses the same directed fixed-point products and exponential estimates as [the earlier calculations](../VERIFICATION.md). Each ordinary step in the scaled clock uses a two-sided interval tube, a degree-19 time Taylor polynomial and an interval remainder of order 20. The short correction and the offset calculation in the companion proof use their separate orders in the code. A duration depending on the input variables is itself a polynomial with remainder. Its whole range is used in the tube and last coefficient. Integrations extending backwards stay in the positive chart by the tube bounds.

The linear predictions in `firstMark` and `nextMark` only locate the center of a search. About the predicted time use a symmetric tube of radius $`.00065`$ in the scaled clock. The program checks $`x'<0,H<0`$ and $`|x+1|<.00065\inf|x'|`$ at the predicted endpoint with speed on this tube. This gives a unique crossing by continuity. The four polynomial corrections are arbitrary candidates. At the last candidate the residual divided by the speed bounds the remaining time error. Integrating the other two velocity intervals over that error gives a full enclosure. Dropping a predictor remainder never drops any uncertainty from the final proof. Any such crossing of the alternative is enough, since its basin is constant along the trajectory.

### Keeping dependencies through several returns

For each stage map, split off its constant and linear coefficients. All higher monomials are bounded on the current box, retaining the entire original uniform error. The program [match.hpp](match.hpp) obtains affine relations with interval right-hand sides. On a chain ending at stage $`n`$ write these as

```math
 Z_{i+1}=L_i Z_i+w_{i+1},\qquad
 aZ_0=f_1,\quad b_1 Z_0=f_2,\quad c Z_n=f_3 .
```

Here $`a,b_1,c`$ are row vectors, $`f`$ is the allowed observation box with the constant and nonlinear contributions subtracted, and each $`w`$ includes its map constant and nonlinear contribution. For $`T_{ij}=L_{i-1}\cdots L_j`$ when $`i>j`$, set $`T_{ii}=I,\ T_{ij}=0`$ for $`i<j`$. Write

```math
 M=\begin{pmatrix}a\\b_1\\cT_{n0}\end{pmatrix},\qquad R_i=T_{i0}M^{-1}.
```

The determinant avoids zero in every computation. Substitution gives the exact identity

```math
 Z_i=R_i f+\sum_{j=1}^m \left(T_{ij}-(R_i e_3)cT_{nj}\right)w_j ,
```

where $`m=n`$ or $`n+1`$ and $`e_3`$ is the third coordinate vector. The extra stage allows one further crossing to be enclosed without using a later observation. Keeping the common coefficients before enclosing the right-hand sides preserves cancellations. Intersect the resulting boxes with the previous ones and repeat. This procedure is an inclusion test. Neither convergence to a unique fit nor a numerical inverse initialized near a fitted point is assumed.

### Actual chronology and terminal decision

At stage zero the [upper calculation](upper.cpp) uses triples at $`(704,1088,896)`$, $`(512,1216,896)`$, $`(384,1344,896)`$ and $`(192,1472,896)`$. In the next sequence the first two times stay at 192 and 1,472. The third time at stages 0 through 6 is respectively 896, 2,880, 4,480, 6,080, 7,680, 9,216 and 10,880. The outer passes include both signs and use hulls enclosing the full allowance. For the final decision they use the specified true sign and tolerance. At stage 5 the centered test completes before the code reads later constraints into the chain. At stage 6 all the earlier outer constraints used the full allowance. Grouping data in a different order does not change the prefix to which they belong.

The mark at stage 2 is checked against the small section rectangle. The original section origins differ from the exact saddle coordinates by less than $`10^{-9}`$. For every retained box the signed expression

```math
 \operatorname{sign}_{\rm launch}
 \left[(1-.403q)U_2-qV_2\right],\qquad .989\le q\le1.009,
```

has a strictly positive lower bound. The mean value theorem for $`h`$ gives the claimed side. If a box is inconclusive the algorithm bisects one of the three closed observation intervals and retains both halves, including their common endpoint. The bounds on the split depth are failure guards. An unresolved branch fails the test.

The [final transcript](upper.out) gives a single covering box per sign at 9,216 with signed margin above $`10^{-5}`$. At 10,880 each sign has 16 terminal boxes, with a minimum margin above $`3.5\cdot10^{-7}`$. Thus neither the opposite basin nor the separating surface can explain the complete data through these times. This proves the exact two rows by the preceding lower witnesses.

## 5. Limits

This calculation answers the fixed-grid question at a particular signed pair. It does not interpolate these exact indices to other phases, gap sizes, sample spacings or error levels. The [uniform result](UNIVERSAL.md) supplies a separate interval guarantee at every phase. A single observed record may be easier than the worst pattern. The mathematical error allowance has no experimental calibration.

Run `python3 -I -B decision/reproduce.py --full` from `paper-ii/`. See [verification](../VERIFICATION.md) for the clean and instrumented replays and the earlier mathematical dependencies.
