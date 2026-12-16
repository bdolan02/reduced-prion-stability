# What changes when measurement error shrinks?

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Verification](VERIFICATION.md)

## 1. A uniform two-variable estimate

Work at the same fixed parameter point with any compact set $`K\Subset\Omega`$ of true initial states. The competing starts still range over all positive states. Write $`D(X)`$ for distance to the separating surface, $`P=1587.244755\ldots`$ for one turn of its saddle cycle, and $`\kappa=P/\log\Lambda`$. In this note $`b`$ is twice the permitted absolute error in each log reading. Both the centered-record horizon $`T_b^0`$ and the worst-case horizon $`T_b`$ satisfy

```math
 \left|T-\kappa\log^+\!\frac b{D(X)}\right|\le C_K
       \qquad (X\in K\setminus\Sigma,\quad 0<b\le\log2).             \tag{1}
```

Here $`T`$ stands for either horizon. The constant can depend on the fixed class of admissible schedules. It does **not** depend on the error, the individual schedule or the true point in $`K`$. The following are sufficient classes. For irregular sampling the first delay obeys the same bound as later gaps.

| Readings | Continuous | Regular with arbitrary first offset | Irregular |
|---|---|---|---|
| $`Q`$ | Yes | Any fixed upper bound $`G<P`$ on the step | Any fixed gap bound $`G<P/2`$ |

The [necessity argument](#6-why-the-two-strict-limits-are-necessary-for-one-reading) treats the **class of all steps or schedules** up to each limit. It does not exclude a better estimate at a particular step.

For the phase experiment replace $`D(X)`$ by $`d\,r_j`$ as defined in [the inverse theorem](INVERSE.md#2-the-theorem). The errors remain bounded independently of the phase and the gap. Thus the allowed readout error $`b`$ and the launch's own transverse distance appear as a ratio. At a fixed nonzero $`b`$ the earlier inverse theorem allows much coarser schedules for $`Q`$ alone. The difference here is uniformity down to arbitrarily small $`b`$.

## 2. Why only the separating cycle needs a fine-scale test

The [shadowing argument](INVERSE.md#5-why-an-accurate-record-can-remain-ambiguous) already gives the uniform lower bound with the stronger centered record. For the upper bound, suppose (1) fails. Put $`D_n=D(X_n)>0`$, and pass to failures of identification through

```math
 H_n+n,\qquad H_n=\kappa\log^+(b_n/D_n).
```

For each $`n`$ a wrong-label competitor $`Z_n`$ obeys (1) of [the inverse proof](INVERSE.md#1-the-change-of-question) throughout the observations in this prefix. If a subsequence has $`b_n`$ bounded away from zero, the fixed-threshold upper bound applied at the **largest** allowed $`b`$ suffices, since replacing $`b_n`$ by that value changes $`H_n`$ by a bounded amount. The same upper bound gives a contradiction if $`D_n`$ stays bounded away from zero. Hence $`b_n,D_n\to0`$.

Set $`s_n=\max(D_n,b_n)`$ and choose

```math
   t_n=H_n+\min\left(n/2,\ \tfrac12\kappa\log(1/s_n)\right).
```

The available times before and after $`t_n`$ both tend to infinity. We have $`D_ne^{t_n/\kappa}\to0`$ and $`D_ne^{t_n/\kappa}/b_n\to\infty`$. For a regular grid move $`t_n`$ forward to the next sample. This changes it by a bounded amount. By [the local passage estimate](INVERSE.md#4-uniform-local-passage), the translated true points $`X_n'=\phi_{t_n}X_n`$ tend in distance to $`S`$, and

```math
                 D(X_n')/b_n\longrightarrow\infty .                 \tag{2}
```

The choice of times really is before the fixed-radius exit for large $`n`$, by the bound on $`D_ne^{t_n/\kappa}`$.

By [the compact entry lemma](INVERSE.md#6-controlling-every-positive-competitor-from-the-record) used with the maximum error in the class, the translated competitors $`Z_n'=\phi_{t_n}Z_n`$ lie in a fixed compact subset of $`\Omega`$. They do so on every fixed interval before and after the translated origin for large $`n`$. Pass to convergent subsequences of the states. Continuous dependence gives limits of the translated trajectories on every bounded time interval. For the competitors the limit is a full trajectory in a compact set, by the uniform bounds also on the growing backward intervals. Equivalently, use a diagonal subsequence on the intervals $`[-k,k]`$ and uniqueness on their overlaps.

Use the following observation inheritance throughout.

* With continuous observation the limiting outputs agree everywhere.
* With varying irregular schedules of gap at most $`G`$, every open interval of length greater than $`G`$ contains an exact agreement in the limit. Take a slightly shorter closed interval still longer than $`G`$, select one observation in it for each $`n`$, and pass to a subsequence of its times.
* For regular steps converging to $`\Delta>0`$ with the origin at a sample, agreement holds at each integer multiple of $`\Delta`$. If the steps tend to zero, the continuous conclusion holds.

A limiting competitor converging to $`e`$ or $`A`$ is impossible by [strict separation from the saddle profile](SPACING.md). For the irregular case use a strict interval longer than the permitted gap. The limiting competitor must therefore have label $`S`$. Its full orbit is in $`\Sigma`$, as is its compact closure by relative closedness. The [basin theorem](../witness-count/README.md) states that $`S`$ is the only nonempty compact invariant set disjoint from $`e`$ and $`A`$. Thus the limiting competitor also lies **on** $`S`$.

## 3. The exact measurements and the three linear modes

Write $`s(t)`$ for the marked saddle motion and $`Y_S(t)=\log(2Q(s(t)))`$. Let the three solutions of the variational equation be generated by eigenvectors of the period derivative at the mark, for multipliers

```math
                 1,\qquad \Lambda=1.7039641\ldots,\qquad
                 \mu=0.0405482\ldots .
```

Here $`\mu`$ denotes the stable multiplier of $`S`$ only. Write the three first variations of the output $`Y`$ as $`D_1(t),D_\Lambda(t),D_\mu(t)`$. They are real and satisfy $`D_m(t+P)=mD_m(t)`$. The neutral mode is a fixed positive multiple of $`Y_S'`$. The following [calculations](results/modes.out) will be used.

| Mode | First zero panel | Second zero panel | Sign after the first |
|---|---:|---:|---|
| Neutral | 30 | 311 | Negative |
| Expanding | 33 | 267 | Negative |
| Contracting | 13 | 422 | Positive |

Panel $`k`$ is the closed time interval $`[kP/512,(k+1)P/512]`$. Each listed zero is simple and interior to its panel. There are no other zeros in one turn. In particular, no pair of zeros of the **same mode** is separated by $`P/2`$ modulo $`P`$, and each mode has a zero-free interval longer than $`P/2`$.

There is one more test. If $`s,r`$ are distinct phases with

```math
       Y_S(s)=Y_S(r),\qquad Y_S(s+P/2)=Y_S(r+P/2),                  \tag{3}
```

then for each $`m=\Lambda,\mu`$ the matrix

```math
       \begin{pmatrix}
       D_m(s)&D_m(r)\\ D_m(s+P/2)&D_m(r+P/2)
       \end{pmatrix}                                               \tag{4}
```

has nonzero determinant. With ordered representatives in $`[0,P)`$, the first phase is in panels 172 through 178 and the second in 428 through 434. The bounds in the output are lower estimates for the absolute determinants with the stated normalizations. Altering a phase representative by a whole turn rescales its column by a nonzero factor.

### Verification of the data

[modes.cpp](modes.cpp) starts from the [enclosed periodic mark](results/seed.out) and uses [the same jets](phase.hpp) and 224-bit integer endpoints as [the phase proof](PHASE_PROOF.md). Fixed-time flow derivatives at the nodes use Taylor order 44 on the 512 panels. A Picard inclusion encloses the local derivative everywhere on each panel, with identity initial matrix. Multiplying the successive endpoint matrices gives the full fixed-time derivative $`J`$. Write $`f`$ for the scaled vector field at the mark. Project coordinates 1 and 2 of $`J`$ along $`f`$ to the section with coordinate 0 fixed. Denote the two projected rows by $`H,Y`$. The two return multipliers follow from the quadratic formula on the section columns. For an eigenvector $`v=(0,h,y)`$ of that projected return, the full eigenvector for $`m\ne1`$ is

```math
                      v+\frac{(Jv)_0}{f_0(m-1)}f .
```

Indeed $`Jf=f`$ and the projection removes exactly $`((Jv)_0/f_0) f`$. One section vector uses $`h=1,y=(\Lambda-H_1)/H_2`$ and the other uses $`h=H_2/(\mu-H_1),y=1`$. The neutral vector is $`f`$. Each normalization has a denominator separated from zero.

Propagate the directions at the exact panel endpoints, using the full inclusion on each intervening panel. The scaled derivative of the output variation is $`W(\delta x-\delta y)/5`$. Every panel on which $`\delta y`$ could vanish has $`\delta x-\delta y`$ of strict sign. The node signs therefore give the complete zero count, including the endpoint convention.

The neutral calculation proves one maximum and one minimum of $`Y_S`$, with strict monotonicity in between. At distinct times with equal value the two slopes are nonzero and of opposite sign. To enclose (3), examine every ordered pair of panels with $`j\le k`$. Test interval overlap of values and possible opposite signs of $`x-y`$ for both the original panels and the ones 256 panels later, reducing indices modulo 512. These are necessary tests for distinct phases, even if the two times lie in one panel. Eleven pairs survive. Compute the interval determinants in (4) over all of them, multiplying the second-row value by its multiplier on crossing the period seam. All absolute determinants exceed 41 and .026 respectively. These tests discard no possible distinct-phase solution of (3).

### Consequences for matching phases

Two distinct translates of $`Y_S`$ coincide at exactly two instants per turn, both transverse. Here strict monotonicity on each branch comes with a nonzero slope away from its endpoints. To see this, follow an increasing branch up from the minimum and measure the forward time to the decreasing branch at the same level. This time decreases continuously and strictly from $`P`$ to 0. For a shift $`h\in(0,P)`$ use once the directed time $`h`$ and once $`P-h`$, starting from the decreasing branch for the second match. When $`h=P/2`$ these use the two different points of one level.

## 4. When the limiting phases agree

The phases must agree under continuous observation or irregular gaps bounded by $`G<P/2`$, since two matches leave an open gap of length at least $`P/2`$. For regular $`\Delta>0`$ with $`\Delta<P`$ and distinct phases, the order of $`\Delta/P`$ on the circle would have to be at most two. Only $`\Delta=P/2`$ remains possible. Section 5 handles that case.

Suppose the two translated states converge to the same point of $`S`$. Use the smooth $`(x,H,y)`$ coordinates and put $`M_n=\|X_n'-Z_n'\|`$ there. From (2), $`M_n/b_n\to\infty`$. Indeed a wrong-label state cannot belong to the physical ball of radius $`D(X_n')`$ around the truth. A line segment inside the positive octant joining different labels meets the separator. Coordinate comparisons on the compact neighborhoods cost bounded factors.

Pass to a unit limit of the normalized state differences. By differentiability of the flow, the normalized output differences converge uniformly on compact time intervals to a nonzero-initial-data variational observation. Its $`Y`$ component is a linear combination of the three modes. Observation inheritance now forces zeros of this linear observation, since $`b_n/M_n\to0`$.

Translate the limiting variational solution forward by integer periods and divide by the largest multiplier with a nonzero coefficient, raised to that integer power. On each compact interval this converges to a nonzero multiple of the corresponding single mode. For irregular schedules the property of having a zero in every interval longer than $`G`$ survives this limit, by the closed-subinterval argument. For $`Q`$ alone the zero-free interval of length greater than $`P/2`$ gives a contradiction. Continuous data are included.

For the regular case the zero schedule may translate by different offsets. Pass to a subsequence of the offsets modulo $`\Delta`$ before taking the last limit. The surviving mode must then vanish on an entire regular grid. For $`Q`$ alone and $`0<\Delta<P`$ the phase orbit on the circle either has at least three positions or consists of two antipodal positions. Neither can be contained in this mode's two nonantipodal zeros. This completes the common-phase argument.

## 5. The regular half-period ambiguity

It is important to handle (3) even if the actual discrete step only **approaches** $`P/2`$. Let the translated states converge to distinct phases $`s,r`$ and $`\Delta_n\to P/2`$. At each phase a smooth local coordinate system is given by phase and coefficients of the two transported transverse eigenvectors. For example add their linear combination to the phase point in the chart. The three tangent directions are independent and give a diffeomorphism locally. Use lifts $`s_n\to s,r_n\to r`$ and transverse coordinates $`u_n,v_n,\tilde u_n,\tilde v_n`$. Set

```math
 M_n=\max(|u_n|,|v_n|,|\tilde u_n|,|\tilde v_n|,|\Delta_n-P/2|).
```

Again $`M_n/b_n\to\infty`$ by (2), because the true point's distance to $`\Sigma`$ is at most its distance to its phase point on $`S`$ up to a constant. Pass to limits $`u,v,\tilde u,\tilde v,\epsilon`$ of these five signed quantities divided by $`M_n`$. Their maximum absolute value is one.

For each fixed $`k`$ subtract the $`k`$th output discrepancy from the $`(k+2)`$nd. Its magnitude is at most $`2b_n`$. Expand the finite-time flows about the **moving** phase representatives $`s_n,r_n`$, then divide by $`M_n`$ and take the limit. The zeroth-order phase terms at times $`kP/2`$ and $`(k+2)P/2`$ cancel by periodicity for every $`n`$. The remaining time shift contributes $`2\epsilon`$ times the velocity difference. No bound on $`|s_n-s|/M_n`$ or $`|r_n-r|/M_n`$ is needed. For $`k=2j+i`$, $`i=0,1`$, writing $`s_i=s+iP/2,r_i=r+iP/2`$, the result is

```math
\begin{aligned}
 0={}&2\epsilon\big(Y_S'(s_i)-Y_S'(r_i)\big)\\{}
 &+(\Lambda-1)\Lambda^j\big(u D_\Lambda(s_i)-\tilde u D_\Lambda(r_i)\big)\\{}
 &+(\mu-1)\mu^j\big(v D_\mu(s_i)-\tilde v D_\mu(r_i)\big).
\end{aligned}
```

For each parity the sequences $`1,\Lambda^j,\mu^j`$ are independent, already for $`j=0,1,2`$. The velocity difference is nonzero by strict opposite signs. Hence $`\epsilon=0`$ and (4) forces all four amplitudes to vanish. This contradicts their normalization and proves (1).

## 6. Why the two strict limits are necessary for one reading

The following examples use the prescribed launch family for the **true** initial point. The competitors, as in the theorem, can be any positive states. In both examples $`T^0_b`$ can exceed any preassigned number of turns while $`b/D(X)`$ stays bounded. We use differentiability for a fixed finite list of times, then choose the gap small enough for that list. We do not extrapolate a finite Taylor expansion to an infinite observation period.

**Regular step $`P`$.** Start at a phase where the growing mode has zero $`Y`$ variation, for instance the root in panel 33. This is away from both [response zeros](results/phase.out), which are in panels 210 and 480. The $`V`$-launch curve has distance comparable to $`d`$ from $`\Sigma`$. At $`d=0`$ decompose its derivative into the phase, contracting and growing directions. Choose a smooth curve on $`\Sigma`$ through the same point with the same phase and contracting components. Such a curve exists since these directions span its tangent plane. At each sample $`kP`$ the first-order difference of $`Y`$ is zero, since the growing output variation there is $`\Lambda^k`$ times its initial zero. For any fixed $`N`$ all differences through $`NP`$ are $`O_N(d^2)`$. Set $`b=d`$ and take $`d`$ small enough for every difference to be strictly below $`b/2`$. The centered record is ambiguous. A nearby point of the opposite open basin also works by continuity. By the strict margins one may approximate $`P`$ from below on each finite test. Thus allowing the entire open range $`0<\Delta<P`$ with no fixed buffer cannot give a single constant.

**Irregular gap $`P/2`$.** Use the first zero-response phase $`\theta_1`$. The [launch perturbations](PHASE_PROOF.md) of either sign have distance comparable to $`d^2`$ and tend to $`A`$. Their first derivatives at $`d=0`$ are tangent to $`\Sigma`$. Each derivative has a nonzero contracting component because its $`Y`$ component is zero while the phase velocity $`Y_S'(\theta_1)`$ is nonzero. Changing the kick sign reverses both tangent coefficients.

At $`d=0`$ take the competitor on $`S`$ shifted forward by $`P/2`$. The two profiles agree transversely at times $`\psi+kP/2`$, with $`0<\psi<P/2`$. Indeed $`\theta_1`$ is in panel 210, outside the alias ranges in §3, so agreement does not occur at time zero. Continue the competitor in $`\Sigma`$ with the same infinitesimal phase shift as the truth and a freely chosen contracting coefficient. The times of the first two matches are smooth functions of $`d`$ by transversality. If the common phase coefficient is $`c`$ in original time units, their derivatives consist of a common $`-c`$ and a pair of linear combinations of the two contracting amplitudes. The latter map is invertible by (4) for $`m=\mu`$, with a possible column sign, nonzero column scaling due to phase lifts, and row division by the nonzero velocity differences.

Choose $`q\in(\mu,1)`$ for which the vector $`(1,q)`$ requires a nonzero true contracting coefficient. At most one value is excluded by invertibility. Choose the kick sign and a positive $`C`$ so that the required true coefficient for $`C(1,q)`$ equals the one available. Use the associated competitor coefficient. At the later matches, the derivatives of their times are therefore

```math
      -c+C\mu^k,\qquad -c+Cq\mu^k,\qquad k=0,1,\ldots .
```

They are strictly decreasing. For any fixed number of turns and sufficiently small positive $`d`$, all continued match times are increasing with gaps strictly below $`P/2`$ and the first delay is also strictly smaller. Take observations at those exact matches and extend the schedule afterward with any permitted spacing. This centered prefix works even with $`b=d^2`$, hence bounded $`b/D(X)`$. A small change of competitor into the $`e`$ basin is again possible on the finite prefix.

The schedule can vary with the experiment. The failure concerns a uniform guarantee over the whole class of schedules with a prescribed upper bound. Since all the finitely many inequalities were strict, the same obstruction applies to the union of all classes with bounds strictly less than $`P/2`$ without a fixed buffer. If one insists on a compulsory time-zero measurement, translating both starts to their first match gives the same obstruction for a compact family of true states. That translation changes the prescribed launch family.
