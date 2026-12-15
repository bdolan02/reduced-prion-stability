# Six interval covers near the witness

[bdolan02](https://github.com/bdolan02) · Computer-assisted proofs with OpenAI Codex (GPT-6)

These checks supply the finite implications in the [global argument](README.md) for [Gabriel's autonomous equations](https://doi.org/10.3934/mbe.2015.12.789) at the rates and in the coordinates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). We verify a full closed interval, $q=40000\gamma\in[31999/512,32001/512]$. The [local calculations](CHARTS.md) are separate.

## 1. Necessary conditions

Let $\mathcal K$ be a nonempty compact invariant set disjoint from the positive equilibrium and the attracting cycle. Invariance throughout this proof includes both time directions. We describe the substitutions in the earlier analytical estimates explicitly. In these estimates $\mathcal K$ only needs to avoid the equilibrium.

**Trap.** In [the trapping lemma, §§1–4](../right-recovery/TRAP.md) use
$$
 g=.00155,\quad h_0=.00160,\quad P=.19,\quad
 i=.995,\quad o=1.005,\quad k_+=16 .
$$
Here $g,h_0$ bound $\gamma$ and $q$ inside that lemma denotes its own state coordinate. Leave $l=5/8,J=6,r=4,L=16.8,m_0=140,J_0=5.73$ unchanged. All formulas and sign arguments there apply with the following margins from the [rational checks](bounds.txt). The two faces exceed $16.963$ and $22.260$, the entry estimate is below $16.658$, the two reduced coefficients exceed $.431$ and $.000413$ respectively, and four times the determinant exceeds $.000666$. Thus $M=\max_{\mathcal K} x>-.61$. The entry test [in the maximum argument, (11)](../longer-recovery/README.md#3-a-sharper-test-for-a-trajectory-to-enter-the-trapping-region) uses the same formula except that $Q_0\le.19$ and the divisor $.00213$ becomes $.00155$. Its upper bound $.504$ on the half-secant remains valid.

**Trajectory bounds.** Use
$$
 m=1/128,\quad l_1=1-m^2,\quad E=e^x,\quad t=1-E,\quad
 K=32768e^y,\quad X=H-mE,\quad h=H-m .
$$
The [maximum and contact bounds, §§1, 3–4](../right-recovery/CONTACT.md) now give
$$
 M<8.525,\qquad -76<X<H<128,\qquad
 y<-4.5,\qquad K<365 .
$$
Indeed §1 only needs the given lower bound on $M$. The height proof in §3 works with the smaller $h_0$ and $t_0=1$. The speed test in §4 still works since $128\exp(37h_0)<140$. No conclusion requiring an earlier contact with $y=-28$ is used. The earlier table for negative $X$ is independent of $\gamma$. Its selected row is also checked by the finite logarithm lower sum in the integer code.

**Maximum.** On the set take a maximum $C$ of
$$
 \mathcal E=h^2/2-t-x-m^2t^2/2.
$$
The [stationary calculation, §2](../longer-recovery/README.md#2-one-surface-replaces-the-different-types-of-contacts) applies unchanged through (7). In particular $C>79/8$ and $y+C>-1.001$ on the whole set. With $P_0=1-m^2E$,
$$
 A_0=m\big[(P_0+mh)t^2+h^2\big],\qquad
 B_0=t(P_0+ml_1h)-m^2h^2 .
$$
At a maximizer both are positive, $x<0$, $K=A_0/B_0$ and $y>-15.5$. If $x\le-112$, [the flight test, (7)](../right-recovery/CONTACT.md) with $d_0=96.5,\ g_0=g,\ L=76$ would force $y$ to reach $-4.5$. In fact
$$
 g\,96.5^2(1/2+g\,96.5/6)>(76/128)11+(52/128)(11/8).
$$
We therefore need the two full rectangles $N,P$ in the next table. The stationary and cleared curvature tests (9)–(10) from the same calculation are necessary throughout this parameter interval. The tests use the actual $\gamma$ in the box.

## 2. Domains and terminal conclusions

All six roots include the entire indicated $q$ interval as their last factor. Maximum domains use coordinates $(x,h)$, setting the remaining state coordinate by the logarithm of $A_0/(32768B_0)$. The other four roots use the [saddle chart](CHARTS.md) on $x=-1$. Their independent inputs are $u$ and $z_0\in[-1,1]$, with
$$
             v=\text{width}\cdot z_0-\frac{.095u^2}{1+.3u}.
$$

| Root | First range | Second range | Width on the section |
|---|---|---|---|
| N | $[-112,0]$ | $[-77,0]$ | |
| P | $[-112,0]$ | $[0,128]$ | |
| 0 | $[-2,-31/32]$ | $[-1,1]$ | $1/16$ |
| 1 | $[-31/32,-5/128]$ | $[-1,1]$ | $1/512-u/16$ |
| 2 | $[5/128,39/32]$ | $[-1,1]$ | $1/512+u/16$ |
| 3 | $[39/32,17/4]$ | $[-1,1]$ | $5/64$ |

The two widths on each side meet exactly. The latter four domains therefore cover $D_-$ and $D_+$ completely.

The first eleven codes A through K on the two maximum domains have the same mathematical meanings as in [the earlier validation, §3](../longer-recovery/VALIDATION.md#3-local-tests-on-the-stationary-surface), with the bounds from §1 here. Each gives a contradiction. The remaining five are as follows. $R_A$ and $R_S$ denote the two rectangles of CHARTS. For a point in $\mathcal K$, every signed step stays on its complete trajectory. The four strip tests make no assumption of disjointness or membership in $\mathcal K$. They concern finite segments in the smooth extended field. Section endpoints are physical marks, and the [comparison proof](README.md#2-comparing-different-marks-on-an-entire-trajectory) explains why this suffices.

| Code | Possible starting roots | Conclusion |
|---|---|---|
| L | N, P, 0, 1 | A mark in $R_A$ |
| M | N, P | A mark in $R_S$ and $C\le43/2$ |
| N | N, P, 0, 1 | A mark in $D_-$. From 0 or 1 the value of $\lvert u+13/8\rvert$ strictly decreases. |
| O | N, P, 2, 3 | A mark in $D_+$. From N or P also $C\le43/2$. From 2 or 3 the value of $u$ strictly increases. |
| P | 2, 3 | A point of energy strictly greater than $43/2$ |

The names of the roots and terminal letters are separate fields. Code N on 0 or 1 checks that the difference and sum of the old and new translated coordinates have opposite signs, using new minus old as the difference. This is exactly the strict comparison of their squares. In code O on 2 or 3 the difference of the first coordinates is strictly positive. The direction of integration and the ordinal number of a crossing play no role, since every point on the complete trajectory belongs to the same invariant set.

## 3. Mark projection

After the proposed signed steps put $d=\sup|x+1|$. For codes L through O the checker requires
$$
 d<.01,\quad -7<H<-.01,\quad -11.7<y<-7.4,\qquad
 H<-2.5\quad\text{or}\quad y>-9.25 .
$$
Allow changes of $d$ in $H,y$ until the section is reached. On the padded domain $x\in[-1.01,-.99]$ we have $-7.01<H<0$, $-11.71<y<-7.39$ and either $H<-2.49$ or $K>32768\exp(-9.26)>3$. Using the displayed field of CHARTS,
$$
            -x'>2.49,\qquad 0<H'<1.06,\qquad 0<y'<2.4 .
$$
For the first bound use $(K-X)/(1+mK)$, either $X<-2.49$ or $K>3$ with $X<0$. For the last one $x-y\le10.72$. Each point reaches $x=-1$ in the appropriate direction, with elapsed magnitude at most $d/2.49$. Neither padded coordinate can exit first, as each changes by strictly less than $d$ when $d>0$. If $d=0$ use the starting mark. The checker enlarges both $H,y$ by the full $d$ and recomputes each destination, including the nonlinear correction and its width. This proves the section statements on the complete boxes.

## 4. Validation software

The [integer verifier](check.cpp) takes the root and a prefix as arguments, reconstructs the exact dyadic input set and checks the entire subtree. All state enclosures use the [previous integer grid and flow arithmetic](../right-recovery/fixed/README.md), with 72 fractional bits in signed 128-bit arithmetic. The previously proved tube constant 204 applies by $128\exp(1/4+84.5 h_0)<204$. The stationary graph uses the earlier positive reciprocal scaling and logarithm remainder. Each duration is a signed affine polynomial with integer coefficients as in [the maximum check](../longer-recovery/VALIDATION.md). Every resulting interval must pass the tube, error and terminal tests.

For the added comparisons the positive chart offsets are represented by flooring their billionths times $2^{72}$ divided by $10^9$, with one grid unit of error. The integer numerator is below $2^{106}$. The correction uses only positive denominators, checked by the inverse test. The largest new integer multiplier is 403. The root numerators in units of $2^{-72}$ before division by 128 are bounded by $544\cdot2^{72}$. All added shifts, sums and scalar side tests are within the grid bounds of the earlier analysis. The time counter is at most $2000$ per leaf with a limit of five million leaves per piece, well within an unsigned 64-bit counter. The recursive depth cap is 56. The verifier checks both children, a total weight $2^{56-d_0}$ for each entire prefix of depth $d_0$, and end of input.

[Build instructions](build.py) copy seven [pinned headers](inputs.sha256) and modify only the floating proposal code. [The supplier](suggest.cpp) proposes splits, time steps and comparisons. Its arithmetic is unnecessary for soundness. [The driver](verify.py) checks a complete prefix decomposition, input and result histograms, depths and the complete output against [the expected table](cover.txt). Root order and counts match §2. Even an incorrect proposal must yield a verified complete cover to be accepted. Use the commands in the [main guide](README.md). The scalar program uses 48 Taylor terms after the constant, with an upper tail from the term of degree 49 and a geometric ratio at most $x/50$ for $0\le x\le10$. See [the program](bounds.py) and [output](bounds.txt).
