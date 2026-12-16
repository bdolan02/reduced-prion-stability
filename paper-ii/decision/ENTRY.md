# How twelve readings control an unknown state

[Paper II](../../Paper-II.pdf) · [Supplement](../README.md) · [Proof map](../GUIDE.md) · [Verification](../VERIFICATION.md)

## Statement

Place time zero at a true descending mark with $`|H-H_s|\le.000342`$ and $`|y-y_s-.403(H-H_s)|\le.000502`$. Let $`|\psi|\le32`$. Any positive trajectory satisfying

```math
 |y_{\rm other}(t)-y_{\rm true}(t)|\le.010,\quad
 t=512+64i+\psi,\quad i=0,\ldots,11,
```

has differences strictly below $`(.078,.109,.015)`$ in $`(x,H,y)`$ at time **896**, with no shift. The competitor need only exist throughout this time window. It need not cross the section at its beginning. The observer does not know the phase.

## 1. No prior bound on the competitor

Use the variables $`v=V/8192,\ D=1+256e^y,\ E=e^x`$ and original clock as in [the fixed-mark derivation](../review/analytic/finite/PROOF.md). In particular $`\dot v\le(2-v)/16384`$, $`\dot x=v/D-1`$, $`\dot y=W-1`$. The first two lines of [the uniform transcript](uniform.out) and the checks within [uniform.cpp](uniform.cpp) give the following on the **true** trajectory.

* On $`[480,1248]`$, $`-17<y<-12.75`$, $`|\dot y|<.014`$.
* On $`[480,672]`$, $`\dot x<.008`$. On $`[1056,1248]`$, $`\dot x>.030`$.
* On $`[672,1120]`$, $`-22<x<-12`$ and $`y<-15.10`$.

They are verified on symmetric tubes around points spaced four model units apart, including the entire initial rectangle.

For either solution, $`e^{(t+y)/640}`$ is convex. Its derivative is $`e^{(t+x)/640}/640`$, increasing since $`1+\dot x>0`$. On an interval of length 64 between samples this gives $`y\le\max(y_i,y_{i+1})+.8`$. Indeed the log of a convex combination of $`1`$ and $`e^s`$ has second derivative at most $`1/4`$, so its excess above the linear term for $`s=.1`$ is at most $`s^2/8`$. Hence $`D<1.0017`$ on the observation window.

For each interval define the number $`X_i`$ by

```math
 e^{X_i/640}=\frac{e^{.1}e^{y_{i+1}/640}-e^{y_i/640}}{e^{.1}-1}.
```

The right side is a normalized weighted mean of $`e^{x/640}`$ with weight $`e^{t/640}`$ on that interval. Each $`X_i`$ lies in the range of $`x`$ there. Between the two trajectories $`|X_i^{\rm other}-X_i^{\rm true}|<.21`$. In fact the relative change on the right is bounded by

```math
 (e^{.010/640}-1)(a+1)/(a-1),\qquad a=e^{.1\cdot.986}.
```

This follows from $`|\dot y_{\rm true}|<.014`$ in the numerator. Convert back to log units using [the exact check](margins.py).

Translation of the weights by 64 now bounds the competitor's $`(X_1-X_0)/64`$ from above by $`.008+.42/64`$ and $`(X_{10}-X_9)/64`$ from below by $`.030-.42/64`$. It follows that

```math
 .98<v<1.062\quad\text{on }[640+\psi,1088+\psi].
```

For if $`v\ge1.062`$ somewhere there, it is at least $`2-.938e^{576/16384}`$ throughout the first two intervals, using the scalar comparison backwards. Then $`\dot x`$ throughout them exceeds the first upper bound, which is impossible by translating the means. If $`v\le.98`$, the last two intervals have $`v\le2-1.02e^{-576/16384}`$, and $`\dot x`$ contradicts the second bound. This works for the true trajectory as well.

On the inner window $`[704+\psi,1088+\psi]`$, $`|\dot x|<.062`$ and the ranges of the $`X_i`$ give $`-27<x<-7.8`$. The convexity estimate gives $`y<-14.29`$. At $`y\le-17.01`$ we have $`\dot y\ge(x-y)/640>-.016`$, hence $`y>-19`$ by the preceding sample. Throughout the inner window on both trajectories

```math
 E<.0007,\qquad D-1<.00025,\qquad |W-1|<.025.
```

## 2. Comparison in scaled time

Write $`s=(t-896-\psi)/128`$ on the inner window, $`|s|\le1.5`$. Use signed differences $`X=\Delta x,\ B=\Delta H,\ Z=\Delta y`$. Write $`A,R,Y`$ for the suprema of their absolute values, $`a=|X(0)|,\ c=|B(0)|`$ and $`\epsilon=.010`$. By direct subtraction,

```math
 |X'-B|\le F=.00025(R+136Y)+.0007A/128,\quad
 |B'|\le J=R/128+.0007A,\quad
 |5Z'-(X-Z)|\le .025(|X|+|Z|).
```

In the first estimate $`128v<136`$. This gives the first two inequalities

```math
 A\le a+1.5(R+F),\qquad R\le c+1.5J.
```

In original time, $`\ddot y=W(\dot x-\dot y)/640`$. The difference of these accelerations is at most $`1.025[(R+F)/128+1.12(A+Y)/640]/640`$ since $`|2W-v/D|\le1.12`$ along the segment in $`(W,v/D)`$. Linear interpolation between consecutive samples has error at most $`64^2/8`$ times this bound. Hence

```math
 Y\le \epsilon+.8(1.025)\left((R+F)/128+1.12(A+Y)/640\right).
```

To bound the two center values, put $`p=1/(1-e^{-.3}),\ q=p-1`$, $`k=1.5p-5,\ l=5-1.5q`$. Both $`k,l`$ are positive and below $`.8`$, and $`k+l=1.5`$. Multiplying $`5Z'+Z`$ by the integrating factor on each half interval gives

```math
 pZ(1.5)-qZ(0)=X(0)+kB(0)+e_+,\qquad
 pZ(0)-qZ(-1.5)=X(0)-lB(0)+e_-.
```

The signed mean times are $`k,-l`$. Use $`|X(s)-X(0)-sB(0)|\le |s|(F+.75J)`$ and $`|X(s)|\le a+|s|(R+F)`$ to get

```math
 |e_\pm|\le C=.8(F+.75J)+.025\{a+.8(R+F)+Y\}.
```

Subtracting the two equations eliminates $`X(0)`$. Averaging with weights $`l/1.5,k/1.5`$ eliminates $`B(0)`$ while retaining the common central value $`Z(0)`$. Collect its signed coefficient **before** taking absolute values. The sums of absolute coefficients then give

```math
 a\le4.01\epsilon+C,\qquad c\le 2(6.72\epsilon+C)/1.5.
```

The five right sides are monotone affine functions $`T`$ of $`(A,R,Y,a,c)`$. At $`b_*=(.24,.12,.012,.046,.107)`$ the [rational check](margins.out) gives $`T(b_*)<b_*`$ componentwise. These bounds hold for every candidate. Otherwise the largest ratio of an actual component to the corresponding test component would be some $`\rho\ge1`$. Then the actual vector is bounded by $`T(\rho b_*)\le\rho T(b_*)<\rho b_*`$, a contradiction. This step rules out large feasible states without assuming beforehand that the solutions are close.

Finally the displacement back to unshifted time 896 is at most $`1/4`$ scaled unit in either direction. Use

```math
 |X|\le a+(R+F)/4,\quad |B|\le c+J/4,\quad
 |Z|\le \epsilon+1.025\{a+(R+F)/4+Y\}/20.
```

The upper bounds are $`.076110,.107277,.014516`$, rounded up, inside the claimed starting box. The [independent check](../review/analytic/uniform/PROOF.md) gives a stronger enclosure by using more of the readings. The proof of the [all-phase decision interval](UNIVERSAL.md) needs only the larger box.
