# Positive exits from the local saddle section

[Paper II](../../../Paper-II.pdf) · [Supplement](../../README.md) · [Proof map](../../GUIDE.md) · [Verification](../../VERIFICATION.md)

This argument identifies the global basin of a point on the positive side of the separator in the small section boxes below. It is used in [the phase proof](../../PHASE_PROOF.md). The conclusion does not extend by this argument to every initial point in the larger return box.

## Section lemma

Take $`p=0,\ \gamma=1/640`$ and the other fixed parameters of [witness-count/README.md](../../../witness-count/README.md), lines 9–21. Use forward time $`\sigma=t_{\rm orig}/128`$. On the section $`x=-1`$ use the published saddle coordinates

```math
 u=H+4.304472026,\qquad v=y+8.944704379-.403u .
```

The closed return box $`R_S`$ has $`|u|\le.04,\ |v|\le.004`$. For each of the following closed initial boxes about its interior fixed point $`s`$ the argument gives the same conclusion.

| Box | Bound on $`\lvert u\rvert`$ | Bound on $`\lvert v\rvert`$ | Derivatives used for the first two returns |
|---|---:|---:|---|
| 1 | $`.0015`$ | $`.00025`$ | Public full box |
| 2 | $`.001`$ | $`.0005`$ | Public full box |
| 3 | $`.0012`$ | $`.0005`$ | New smaller one-turn box |

There is a continuous strictly increasing graph $`u=c(v)`$ of points staying in $`R_S`$ at every forward marked return. Within each displayed initial box it is precisely the whole global basin boundary $`\Sigma`$ intersected with the section. Points below the graph in $`u`$ leave $`R_S`$ by a negative first exit and approach $`A`$. Points above it in $`u`$ leave by a positive first exit and approach $`e`$. Equality belongs to the saddle basin. In box 2 each of the bands $`.00094\le u\le.001`$ and $`-.001\le u\le-.00094`$ therefore has a single basin for every allowed $`v`$. The signed assignment and a tighter cutoff of $`.00085`$ are proved below. The sign refers to the first **marked return outside the closed box**, including the possibility of a previous mark exactly on a face. The graph is distinct from the scalar nullcline $`P(u,v)=u`$.

## 1. Why three full low-energy flights are available

The public [charts.txt](../../../witness-count/charts.txt) and [CHARTS.md](../../../witness-count/CHARTS.md) give $`|u_s|,|v_s|<10^{-9}`$ at this exact parameter. The local calculations give first positive marked returns, with time in $`(12.34,12.46)`$ for all $`R_S`$. The raw outward derivative bounds in `charts.txt` imply the componentwise absolute difference bound

```math
 \binom{|\Delta P|}{|\Delta V|}
 \le B\binom{|\Delta u|}{|\Delta v|},\qquad
 B=\begin{pmatrix}1.734&2.88\\.027&.084\end{pmatrix}.
```

Here $`V`$ denotes the second return coordinate. The upper bound on $`P_u`$ and the signed bound $`P_v<-2.69`$ used below come from the actual transcript. Its decimal endpoints are outward by [periodic-fold/validate.hpp](../../../periodic-fold/validate.hpp), lines 9–20.

The [chart program](../../charts.py) and [its transcript](../../results/charts.out) give a one-flight estimate for $`R_0=\{|u|\le.006,\ |v|\le.0005\}`$. The same transcript gives the tighter componentwise bound $`B_0`$ on that box.

```math
 B^2=\begin{pmatrix}3.084516&5.23584\\.049086&.084816\end{pmatrix},
 \qquad B_0=\begin{pmatrix}1.709&2.796\\.004&.047\end{pmatrix}.
```

Let $`r`$ denote the vector of two initial radii and $`a=(10^{-9},10^{-9})^T`$. For boxes 1 and 2, $`a+B^j(r+a)`$ for $`j=1,2`$ lies strictly inside the pair of radii of $`R_0`$. For box 3 use $`B_0`$ in the same order, first establishing inclusion after one turn before applying it again. For example, for box 1 the second return satisfies $`|u|<.005936`$, $`|v|<.000095`$. For box 3 the corresponding bounds are $`.005974`$ and $`.000016`$. Thus each of the first three flights **starts** in $`R_0`$ and the third return need not land back there. See [exact rational checks](constants.py) and [results](constants.out).

For clarity on continuous coverage, write $`m=1/128`$, $`\ell=1-m^2`$, $`E=e^x`$, $`X=H-mE`$, $`K=32768e^y`$, $`D=1+mK`$, $`h=H-m`$, $`t=1-E`$, $`P_0=1-m^2 E`$, and

```math
 \mathcal E=h^2/2-t-x-m^2t^2/2,\quad
 A_0=m[(P_0+mh)t^2+h^2],\quad B_*=t(P_0+m\ell h)-m^2h^2.
```

In forward scaled time $`D\dot{\mathcal E}=KB_*-A_0`$. The new small-box calculation starts each of 420 panels with an enclosure of $`\mathcal E`$. It checks $`P_0+mh>0`$ on the Picard tube, allowing $`-A_0`$ to be discarded for an upper bound. Integrating the interval $`KB_*/D`$ with a nonnegative interval of lengths from zero to the panel upper duration bounds every time, including when the derivative bound is negative. The reported upper bound is $`20.935415197`$. A crossing bracket can extend past the last panel. Its extra test $`-1.1<x<-.9`$, $`-5<H<-3`$ gives $`\mathcal E\le(5+m)^2/2+1.1<21.5`$ there too. The lower bound on one panel-start $`x`$ exceeds $`3.00986516`$. Every panel start precedes the marked return because the bracket radius is smaller than one panel by [charts.cpp](../../../witness-count/charts.cpp), lines 60–69 and 89–110. Starting from $`x=-1`$, the mean value theorem gives an earlier forward time $`\sigma_a`$ with $`\dot x>0`$. The high point and the positive velocity need not occur simultaneously.

Writing $`\sigma_j`$ for cumulative return times, we have

```math
 0<\sigma_a<\sigma_1<\sigma_2<24.92,\qquad
 \sigma_3>37.02,\qquad x(\sigma_2)>y(\sigma_2).
```

The last sign holds at any $`R_S`$ mark. We have $`\mathcal E<43/2`$ throughout $`[0,\sigma_3]`$. The same one-flight bound applies on all of $`S`$ since $`s\in R_0`$ is a fixed mark with one period per return.

## 2. What the signed transfers imply on a half-orbit

The [history calculation](../../history.py) gives [the six-root output](../../results/history.out). The additions sum each affine duration over the same normalized coordinates and in the same checker evaluating the spatial tests. Each radius is bounded by the original model norm, and the raw elapsed-model norm is at most $`2000\cdot4\cdot2^{72}<2^{97}`$. The sign is reverse scaled time by [fixed/flow.hpp](../../../right-recovery/fixed/flow.hpp), lines 46–75. The signed projection correction, either direction, has magnitude below $`1/249=.01/2.49`$ by [VALIDATION.md](../../../witness-count/VALIDATION.md), lines 75–86.

Each strip transfer is therefore forward by more than $`8-1/249>0`$, including projection. On roots 2 and 3 every O leaf checks a **uniform** strictly positive lower bound for the increase of $`u`$ on its entire accepted cell. The minimum over these finitely many leaves is positive. Successive O transfers cannot continue indefinitely in the bounded strip. Hence any $`D_+`$ mark reaches a point of energy strictly greater than $`43/2`$ at a finite positive elapsed time by P. This uses [check.cpp](../../../witness-count/check.cpp), lines 145–163. Alternatively, maximize $`u`$ on the intersection of the compact closed forward tail with $`D_+`$. The closure is forward invariant and a strict energy increase beyond the cap in that closure also holds at some actual finite time by continuity.

The negative strip lies in $`B_A`$ by the published result. More quantitatively the two opposite strict sign tests on every N leaf of roots 0, 1 give a uniform positive decrease of $`(u+13/8)^2`$ by finiteness. Thus a finite forward chain reaches L and $`R_A`$. For the auxiliary observation estimate the new $`y<-7`$ at all these panel starts plus the prior tube bound $`|\Delta y|<.5`$ gives $`y<-6.5`$ throughout. The terminal bound $`y<-7`$ before projection and the projection pad $`<.01`$ preserve it. The four $`R_A`$ tiles and their terminal slabs then give $`y<-8.1`$ on every later return segment. Consecutive signed segments, even when moving in opposite directions, contain the whole real time interval between their initial and final times.

For a signed transfer only the **net** time matters for an endpoint argument. The checked finite segments all lie on a single maximal orbit by uniqueness in the smooth extended chart. If a partial sum goes back past $`\sigma=0`$, no inequality about the physical half-orbit is used at that intermediate point. The nonnegative final time, or a separate earlier physical marked point whose positive forward trajectory is known, supplies the required physical interpretation. No estimate should assume that all partial sums obey the terminal bound.

## 3. Rebuilding the maximum argument with finite past

Assume for contradiction that a start in one of the three boxes belongs to $`\Sigma`$ and first exits with $`u>.04`$. By the [published classification](../../../witness-count/README.md), lines 19–20 and 75–88, the forward trajectory is precompact in the open octant and tends in distance to $`S`$. Its closure $`K_+`$ consists of the forward orbit and $`S`$. It is disjoint from both attracting basins and forward invariant. The stopping arguments below are needed because $`K_+`$ has no assumed two-sided invariance.

By §2 the first positive exit enters $`D_+`$ and forces energy above $`43/2`$. The maximum $`C`$ on $`K_+`$ is thus strictly greater than $`43/2`$. It lies away from $`S`$ and the initial three flights. It occurs at a finite interior time $`\sigma_*>\sigma_3>37`$. Both stationarity and nonpositive second derivative hold there.

### Endpoint checks for the a priori bounds

Apply [CONTACT.md](../../../right-recovery/CONTACT.md), §§1, 3–4, with the replacement constants from [witness-count/VALIDATION.md](../../../witness-count/VALIDATION.md), lines 9–43. Use $`g=.00155`$, $`\gamma=1/640`$, $`h_0=.00160`$, ceiling $`c_0=-4.5`$. The original parameter interval in CONTACT itself does not contain this $`\gamma`$. At extrema lying on $`S`$, the published compact-invariant estimates hold directly with $`M_S\le M=\max_{K_+}x`$. Equivalently follow the complete cycle for those arguments. The other extrema are handled here.

1. $`M>2.9`$ by the first flight. Positivity gives $`X>-128`$. At $`\sigma=0`$, $`H<0`$, $`X>-4.35`$, $`-9<y<-8`$. At a positive-time maximum of $`H`$, $`\dot H=1-mH-\ell E=0`$ implies $`H<128`$. Thus $`X<H<128`$ on $`K_+`$, also giving $`w=(1+mX)257/513<514/513=\Xi`$ for the equilibrium entry test.
2. Write $`f(x)=e^x-1-x`$, $`\Phi(X)=X/m-\log(1+mX)/m^2`$ and $`U=f(x)+\Phi(X)`$. Use the identities of CONTACT (3) with reverse time denoted by $`s_r`$. At an interior positive maximum $`M`$ start with $`X=K`$. While $`x\ge0,\ X\ge K`$, we have $`K_{s_r}<0`$ and $`X_{s_r}\ge mX>0`$, so these conditions persist until $`x=0`$. This must occur before the initial time since $`x(0)=-1`$. Along the segment $`x_{s_r}\le0`$ and $`U_{s_r}>0`$, proving $`f(M)<\Phi(128)<5028`$ and $`M<8.525`$.
3. At a negative minimum of $`X`$ in the positive-time interior, $`X_{s_r}=0`$ implies $`x>0`$. In reverse time while $`X<0,\ x\ge0`$, both $`U`$ and $`x`$ increase strictly. Therefore $`X=0`$ must be reached before $`\sigma=0`$, since $`x(0)=-1`$. This bounds $`\Phi(X_{\min})\le f(M)`$. If the minimum is at time zero, use instead

```math
 \Phi(X(0))\le\frac{4.35^2}{2(1-4.35m)}<10<f(2.9)<f(M).
```

The integral form $`\Phi(X)=X^2\int_0^1 t/(1+mXt)\,dt`$ proves the first inequality. Since $`\Phi`$ decreases for negative $`X`$, the bound applies to every negative $`X`$. Consequently $`X>-76`$ and every sharper row $`X>-L`$ used with a validated $`M\le M_0`$ is justified. The code checks the downward series for $`\Phi(-L)`$ against the required upper bound. A peak proposal smaller than $`273/32`$ is valid since it checks $`\mathcal E(M_0,0)>C`$ in $`(x,h)`$ coordinates, and $`\mathcal E(x,0)`$ increases for $`0<x\le273/32`$.
4. A high $`y`$ maximum exceeding $`-\log256`$ cannot be initial. Follow the reverse height argument of CONTACT §3 up to $`y=-\log256`$. The threshold is crossed before time zero since $`y(0)<-8`$. With $`u_1=x+\log257`$, $`v_1=y+\log257`$, $`\nu=\log(257/256)`$, this is the segment where $`u_1\ge v_1\ge\nu`$. The bound $`u_1<14.1`$ gives the secant $`1.02`$ there. The lower bound $`J(1)\ge1/4-1/96>1.02 h_0(14.1)^2/2`$ gives $`y<1-\log256<-4.5`$, hence $`K<365`$. No claim about a preceding contact $`y=-28`$ is needed.
5. At an interior minimum of $`y`$, $`x=y`$. For $`x\le0`$, $`\mathcal E\ge-1-x-m^2/2`$ and for $`x>0`$ the needed lower bound on $`x+C`$ is immediate. At an initial minimum use $`y(0)>-9`$ and $`C>21.5`$. Thus $`y+C>-1.001`$ throughout, including the limit cycle. The necessary lower bound $`C>79/8`$ already follows from the stronger cap violation.

### Stationarity and the short backward comparisons

At $`\sigma_*`$ the identity $`D\dot{\mathcal E}=KB_*-A_0`$ gives $`A_0,B_*>0`$, $`x<0`$, $`K=A_0/B_*`$, $`y>-15.5`$ exactly as in [longer-recovery/README.md](../../../longer-recovery/README.md), lines 59–73. In particular $`P_0+mh>.4`$ and $`P_0+m\ell h>.399`$ from the height bounds, and $`A_0=0`$ would force $`C=0`$. The curvature tests there at lines 92–101 are local. They remain necessary at this interior maximizer. For the lower bound on $`x`$ use the substituted $`-112`$ threshold of witness-count, with the following finite-history rule.

**Flight rule.** Start a reverse comparison at any forward time $`\sigma_b>\sigma_2`$. If the target $`Y\le c_0`$ already holds there, no flight is required. Otherwise the checked flight test needs $`x\le x_U<y_L\le y<Y`$. While $`d=y-x>0`$ and $`y<Y`$, integrate CONTACT (7) or its retained-log variant, using

```math
 \frac{d(y+\Psi)}{dy}=\frac{e^{\gamma d}(1+mX)}{1+256e^y},
 \qquad \Psi=(e^{\gamma d}-1-\gamma d)/\gamma .
```

The strict gain leaves $`\Psi`$ uniformly positive until the target. In particular $`d`$ cannot vanish. A failure to hit the target by the second mark would contradict $`x(\sigma_2)>y(\sigma_2)`$. This argument includes the limiting case of a first touch at the mark. A starting bound $`H\le H_b\le126`$ persists because at that face $`H_{s_r}\le126m-1+e^{-4.5}<0`$. A flight seeking only the impossible ceiling does not require that extra $`H`$ hypothesis. At $`\sigma_*`$ taking $`x_U=-112`$, $`y_L=-15.5`$, $`L=76`$, $`g=.00155`$, $`Y=c_0`$ passes the flight inequality, so necessarily $`x>-112`$. The maximum thus lies in one of the covered N or P stationary domains.

**Speed rule.** At a barrier endpoint passing the speed and reach tests, apply the rule immediately if $`y\ge Y`$, or after the flight with the same $`H_b`$ bound. The starting forward time of the speed comparison exceeds $`\sigma_2`$ in both cases. The precise hypotheses, including checks on any shifted proposals, are

```math
 2\le M_0\le273/32,\quad M\le M_0,\quad
 -28\le b<Y<c_0,\quad H\le H_b\le126,\quad y\ge Y,
```

```math
 k=32768e^b>H_b,\quad D_b=1+mk,\quad
 R=(k-H_b)^2-2D_b\ell e^{M_0}>0,\quad
 P_b=M_0-b<37,\quad \gamma\le a_+\le .00160 .
```

Use either of the two strict inequalities

```math
 (Y-b)\sqrt{2\ell e^{M_0}/D_b}>140a_+(P_b^2/2+1.39P_b),\qquad
 (Y-b)\sqrt R>140a_+D_bP_b^2/2 .
```

Here $`p=0`$ so $`K\ge k`$ whenever $`y\ge b`$ regardless of $`x-y`$. While $`H<k`$ and $`y\ge b`$, $`x_{s_r}\ge(k-H)/D_b>0`$ and $`H_{s_r}\le\ell e^x`$. Hence

```math
 \frac{d}{dx}\frac{(k-H)^2}{2D_b}\ge-\ell e^x,\quad
 (k-H)^2\ge R+2D_b\ell(e^{M_0}-e^x).
```

This preserves $`H<k`$. The constant or variable speed estimate in CONTACT §4 bounds the cumulative downward variation of $`y`$ on **every prefix**, since it falls only for $`x>y\ge b`$ and $`128e^{37h_0}<140`$. The chosen strict comparison gives loss below $`Y-b`$, ruling out a first hit of $`b`$. The lower speed bound $`\sqrt R/D_b>0`$ therefore persists as far back as $`\sigma_a`$ unless $`x`$ has already exceeded its global upper bound. But $`x_{s_r}(\sigma_a)=-\dot x(\sigma_a)<0`$. This supplies the contradiction without an infinite reverse continuation.

### Why the times suffice for every code

[check.cpp](../../../witness-count/check.cpp), lines 166–206, and [rules.hpp](../../../right-recovery/fixed/rules.hpp), lines 18–65, give the following alternatives. The new timing guards are attached directly to the same accepted transfers.

| Codes | Reason excluded |
|---|---|
| A, B, D, K | Local energy, admissibility and curvature at the interior maximum. |
| C, I | Entry into the attracting trap using $`Q_0\le.19`$, denominator $`.00155`$ and $`w<\Xi`$. The start belongs to $`\Sigma`$. The I endpoint has forward time $`>37-33>0`$. |
| E, F, H | E uses zero duration. All three barrier times are $`>37-6=31>24.92>\sigma_2`$. Either state bounds already fail or the finite flight and speed rules apply. |
| G, J | The endpoint time exceeds $`37-33>0`$, so both $`\mathcal E\le C`$ and $`y+C>-1.001`$ hold there. |
| L, N | The projected mark has time $`>37-33-1/249>0`$. It lies in $`R_A`$ or $`D_-`$, hence $`B_A`$, contrary to the chosen half-orbit. |
| M, O | From an N or P stationary root the verified implication includes the bound $`C\le43/2`$ on the **starting maximum**, already impossible. |

No other terminal can occur on a stationary root. This rules out a point of $`\Sigma`$ starting in a displayed small box and subsequently exiting positively.

## 4. Global confined graph and local side assignment

A positive exit outside $`\Sigma`$ initially has two possible attracting destinations. To identify it, use the confined graph and connectedness inside the **same** tested rectangle.

Write $`F=(P,V)`$ for the return on $`R_S`$ and $`s=(u_s,v_s)`$ for its fixed point. A finite positive or negative exit is an open condition relative to $`R_S`$. In fact before a strict exit all earlier marks except possibly the immediately preceding one have $`|u|<.04`$. A touch $`u=\pm.04`$ forces a strict exit of that same sign at the very next return by $`|P-1.704u|<.013`$. If the penultimate mark is on such a face, nearby initial data either exit there on the same side or stay in $`R_S`$ there and exit on that side next. The bound $`|V|<.002`$ precludes a later touch of the other faces $`v=\pm.004`$. Initial faces present no difficulty in the relative topology.

On each closed horizontal interval with fixed $`v`$, the two ends exit with opposite signs. Connectedness therefore gives at least one start with all future returns confined. For a difference $`(d,f)`$ of two points and their next difference $`(d_1,f_1)`$, the public derivative bounds give

```math
 |d|\ge6|f|,\quad d\ne0\quad\Longrightarrow\quad
 \operatorname{sgn}(d_1)=\operatorname{sgn}(d),\quad
 |d_1|\ge1.19|d|,\quad 6|f_1|\le.246|d|.
```

Thus the cone is preserved, and two distinct confined points must satisfy $`|d|<6|f|`$. Uniqueness per slice and continuity of the confined graph $`u=c(v)`$ follow. Comparing a point with the confined point at the same $`v`$ shows that the sign of $`u-c(v)`$ gives the sign of its first exit. If it never exits, its mark sequence converges to $`s`$ and the continuous orbit approaches $`S`$ by the published result.

### Full-box secants and the $`.00094`$ intercept

For any two distinct confined starts let $`f>0`$ by ordering the pair. Then $`d>0`$. Otherwise $`P_v<-2.69`$ and $`P_u>1.67`$ imply $`|d_1|\ge1.67|d|+2.69f>6|f_1|`$, impossible even if the next two points coincide. Let $`G`$ be the supremum of $`|d/f|`$ over all such pairs, so $`G\le6`$. The returned pair is confined, giving $`|d_1|\le G|f_1|`$ including at coincidence. By integrating the derivative bounds along the segment between any pair,

```math
 (1.67-.027G)|d|\le(2.88+.084G)|f|.
```

Consequently $`q(G)\le0`$ for the concave polynomial $`q(r)=r(1.67-.027r)-(2.88+.084r)`$. Since $`q(1.877)=.001797517>0`$ and $`q(6)>0`$, we have $`G<1.877`$. Another use of the signed $`P_v`$ bound gives

```math
 \frac d f\ \ge\ \frac{2.69-.084G}{1.734+.027G}>1.418.
```

Because $`H=u-4.304472026`$ and $`y=v-8.944704379+.403u`$, these estimates imply $`.90<\Delta H/\Delta y<1.07`$ along the graph. In particular for $`|v|\le.0005`$,

```math
 |c(v)|\le |u_s|+G|v-v_s|<
 10^{-9}+1.877(.0005+10^{-9})=.000938502877<.00094.
```

The looser constant $`1.88`$ alone would leave a small seed-offset error at this cutoff. The strict bound above works on the two endpoint slices as well. It shows the graph lies strictly between the two vertical faces of every small box in the statement.

### Tighter result from the small return tile

The following strict bounds follow from the outward decimal enclosures in [charts.out](../../results/charts.out), lines 4–8. For code using the tight tile only, the last column can be implemented with exact rational endpoints.

| Quantity | Printed closed enclosure | Safe strict bounds |
|---|---:|---:|
| $`P_u`$ | $`[1.699749349,1.708377923]`$ | $`(1.699,1.709)`$ |
| $`P_v`$ | $`[-2.795231218,-2.768270962]`$ | $`(-2.796,-2.768)`$ |
| $`V_u`$ | $`[-.003836165,.003955182]`$ | $`(-.004,.004)`$ |
| $`V_v`$ | $`[.034193965,.046703550]`$ | $`(.034,.047)`$ |
| $`V`$ | $`[-.000081834,.000081834]`$ | $`(-.000082,.000082)`$ |

Restrict the confined graph to $`|v|\le.0005`$. By the full-box intercept this graph lies in $`R_0`$. Its returned points are confined and satisfy $`|V|<.000082`$, so the **restricted graph** maps into itself. The whole small tile is not required to be invariant. The line segment between any two such starts lies in the convex $`R_0`$, where the tighter derivative estimates hold.

Let $`g_*,G_*`$ denote the infimum and supremum of the signed secants $`d/f`$ in this restricted graph. For $`r=d/f`$, $`f>0`$, we have $`f_1/f\ge.034-.004r>0`$ since $`r<1.877`$. For the upper bound use

```math
 1.699 r-2.796\ \le\ d_1/f\ \le\ G_*(.004r+.047).
```

Taking the supremum gives $`q_*(G_*)\le0`$, with $`q_*(r)=r(1.699-.004r)-(2.796+.047r)`$. This polynomial is concave and positive at $`1.6998`$ and $`1.877`$. At $`1.6998`$ it equals $`.00051231984`$. For the lower bound use

```math
 1.709r-2.768\ \ge\ d_1/f\ \ge\ g_*(.034-.004r).
```

Thus $`(1.709+.004g_*)g_*\ge2.768+.034g_*`$. The difference of the two sides is strictly increasing for nonnegative argument and equals $`-.000112736`$ at $`1.646`$. Together these imply

```math
 1.646<g_*\le G_*<1.6998,\qquad .989<\Delta H/\Delta y<1.009.
```

In particular

```math
 |c(v)|<10^{-9}+1.6998(.0005+10^{-9})
       =.0008499026998<.00085.
```

These are secant bounds. No differentiation of an initially unknown graph is needed. Where smoothness is used, the public embedded surface is transverse to the section since its tangent contains the flow with nonzero $`x`$ component there. The resulting smooth intersection has no vertical tangent in the graph parametrization because the secants are bounded.

### Which basin lies on each side

The negative side lands in $`D_-`$, hence $`B_A`$. By §3 the positive side misses $`\Sigma`$. It is connected in each small box since every horizontal fiber to the right of $`c(v)`$ can be joined horizontally to the right face, and this whole face lies on the positive side. The side meets the positive local unstable branch. Indeed its tangent has a nonzero horizontal component with $`|f/d|<.027/(1-.084)<1/6`$ by the second eigenvector equation, so sufficiently near $`s`$ its positive direction gives a strict positive horizontal cone difference relative to $`s`$. These points exit positively, and the branch belongs to $`B_e`$ by [the published geometry argument](../../../witness-count/README.md), lines 75–88. As $`B_A`$ and $`B_e`$ are disjoint and open, the whole connected positive side is in $`B_e`$. Confined points approach $`S`$, so no second sheet of $`\Sigma`$ can occur in a tested box.

In particular all starts with $`|v|\le.0005`$ and $`.00094\le u\le.001`$ are in $`B_e`$, and those with $`-.001\le u\le-.00094`$ are in $`B_A`$. The new small-tile argument permits replacing both unsigned lower cutoffs by $`.00085`$. All these comparisons include equality at the stated cutoffs. A sign of $`u`$ alone near zero does not determine a basin.

For the rational margins see [the calculation](constants.py) and [its output](constants.out). The inputs include the [chart bounds](../../results/charts.out) and the [transfer times](../../results/history.out). See the [verification guide](../../VERIFICATION.md) for the flow and covering programs.
