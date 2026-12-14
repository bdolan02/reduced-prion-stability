# Global attraction through a wider range of small exponents

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** In the autonomous limiting system of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789) set $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. For all
$$
 \boxed{\frac{71}{320000}\le\gamma\le\frac1{2500}}
$$
the positive equilibrium $(4202496/257,1,1/514)$ is globally asymptotically stable in the positive octant. Both $1/4500$ and $1/4000$ belong to this interval.

The parameters and chart come from [Taprooted's counterexample at $1/640$](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). We use the earlier [energy argument](../periodic-fold/ENERGY.md), [attracting neighborhood construction](../first-loss/TRAP.md) and [maximum and boundary argument](../lower-band/LOWER.md). The changes are new parameters for the attracting neighborhood, an integrated bound on reverse motion, and a comparison of squared speeds that applies on either side of $x=y$. The last comparison develops an estimate from bdolan02’s preceding AI-assisted interval study. All finite decimals in the inequalities are exact. [Scalar calculations](bounds.py) and a [finite cover](cover.txt) are part of the proof.

## 1. The necessary maximum

The equations here are
$$
 \dot V=1-\delta V-\frac{\tau V W^{1/\gamma}Q}{1+512Q},\qquad
 \dot W=\gamma W\left(\frac{\tau V}{1+512Q}-W\right),\qquad
 \dot Q=Q(W-1).
$$
The first section of [ENERGY.md](../periodic-fold/ENERGY.md) gives local asymptotic stability, global forward existence and compact positive omega-limit sets for all $\gamma>0$. A failure of convergence gives a nonempty compact minimal invariant set $\mathcal K$ disjoint from equilibrium. Indeed a nonconvergent orbit cannot accumulate on the locally attracting equilibrium, and its omega-limit set contains such a minimal set. On it each point lies on an entire orbit with both limit sets equal to $\mathcal K$.

Put
$$
 m=1/128,\quad l=1-m^2,\quad x=\log(2W^{1/\gamma}Q),\quad
 y=\log(2Q),\quad E=e^x,\quad K=32768e^y,\quad D=1+mK,
$$
$$
 X=(\tau V-1)/m,\quad H=X+mE,\qquad G=128(e^{\gamma(x-y)}-1).
$$
Write $M=\max_{\mathcal K}x$. We need $M>-1$ at exponents **below** the previous second row. The new [entry estimate](ENTRY.md) gives $257e^M>95$, sufficient since $257/e<95$.

Now use [Sections 1 and 2 of the preceding proof](../lower-band/LOWER.md). Once $M>-1$ is supplied, the upper bound on $y$ uses only $\gamma\le1/1250$. The small-$K$ energy estimates have no separate lower bound on the exponent. In particular
$$
 -128<X<H<128,\qquad y<-4.75,\qquad -1<M<10.
$$
At any maximum $X=K>0$, $y<-5.5$, $K+128E\ge128$ and $K(m+G)+E\ge1$. For clarity, the first inequality on $K,E$ follows by comparing $H$ to its minimum. The second follows by the second derivative test.

## 2. Two tests suffice

Define
$$
 f(x)=e^x-x-1,\qquad \Phi(s)=s/m-\log(1+ms)/m^2 .
$$
The earlier energy argument supplies $\Phi(X)\le f(M)$ when $X<0$. At $y=-18$ write $A=x\le-18$, $B=H$, $u_0=B-me^A$ and
$$
 Z_0=f(A)+\Phi(u_0)-u_0/500.
$$
Call such a point admissible if $f(M)\le Z_0$. The two implications proved there are essential.

* If $y<-18$ at a maximum, the nearest preceding crossing of $y=-18$ is admissible. This follows from forward decay of the corrected energy above 2 while $y\le-18$, and visits to $y>-18$ arbitrarily far in the past.
* If $M\le3$, **any** point with $y<-18$ suffices for such a crossing, since $f(M)\le\max(f(-1),f(3))<17-128/500<Z_0$.

The same earlier argument discards $B\le-52$ by the gain of $f(x)+\Phi(X)$ in reverse time up to $x=0$, using only $K<284$. Section 3 below discards $A\le-378$ for $B\ge-52$. Thus it suffices to exclude, in this logical order,

1. admissible boundary points $(x,H,y)=(A,B,-18)$ for $-378\le A\le-18$, $-52\le B\le128$,
2. maxima $x=M$ on $[-1,10]\times[-18,-5.5]$ in $(x,y)$, with $H=K+me^x$.

Following the candidates backwards for positive times is legitimate on $\mathcal K$. No period bound is needed.

## 3. Reaching a prescribed level

For the remainder of the proof primes denote derivatives in **reverse** scaled time, the negative of $mt$. Thus
$$
 x'=(K-H+mE)/D,\qquad H'=mH-1+lE,\qquad y'=-G .
$$
For $d=y-x\ge0$ put $v_\gamma(d)=128(1-e^{-\gamma d})$. On each closed panel use the following constants.

| $40000\gamma$ | $C$ | $J$ |
|---|---:|---:|
| $[14,16]$ | 48 | 2.25 |
| $[12,14]$ | 56 | 2.625 |
| $[10,12]$ | 66 | 3.1875 |
| $[8.875,10]$ | 74 | 3.5625 |

At each lower endpoint, $Jv_\gamma(20)>2$ and $Cv_\gamma(360)>720$. Monotonicity and concavity give
$$
 y'\ge 2/J,\qquad y'\ge 2\min(d,360)/C\qquad(d\ge20).
$$
Suppose $x\le x_U\le y_L\le y$ and $H_L\le H$. For a target $Y>y_L$ let
$$
 a=Y-y_L,\quad d_0=\min(360,y_L-x_U),\quad L(t)=\max(0,Jt-H_L+.01).
$$
Let $B_Y>128\log(1+256e^Y)$. A sufficient condition to reach $y\ge Y$ while $x\le y$ is
$$
 d_0>20,\qquad d_0^2>400+C\left(B_Y+\frac a2[L(0)+L(a)]\right). \tag{1}
$$
If the actual $y$ already exceeds or equals $Y$, we are done. Otherwise continue until $d=20$ or $y=Y$, which takes at most $Ja/2$. At rise $t$ above the actual starting level the elapsed time is at most $Jt/2$. Since $H'\ge-2$, one has $H\ge H_L-Jt$. Thus $x'\le K/D+L(t)$ since $me^x<.01$. Almost everywhere
$$
 \frac{d}{dy}\min(d,360)^2\ge-C(K/D+L(t)).
$$
Below the clipping level use $2d(1-x'/y')$. Above it the derivative is zero. The primitive of $K/D$ is $128\log(1+256e^y)$. The nonnegative convex function $L$ lies below its chord on $[0,a]$, so its integral on any initial part is at most $a[L(0)+L(a)]/2$. Condition (1) therefore prevents reaching $d=20$ first.

For $Y=-4.75$ and $B_Y=150$ the target contradicts Section 1. At the boundary of Section 2 take $y_L=-18$, $H_L=-52$, $x_U=-378$. Here $d_0=360$ and (1) holds on all four panels, even using 401 in place of 400. This proves the cutoff. For targets used below, any upper bound $H\le h\le100$ persists throughout the approach while $x\le y$, since $mh-1+e^{-4.75}<0$.

## 4. A speed comparison on either side of $x=y$

Suppose $M\le M_0$ with $2\le M_0\le10$. At a current point suppose $H\le h$ and $y\ge Y$. Fix $-20\le b<Y<-4.75$ and set
$$
 k=32768e^b,\qquad D_b=1+mk,\qquad V_b=\sqrt{2l e^{M_0}/D_b}.
$$
Such a point is impossible if the following strict inequalities hold.
$$
 \begin{aligned}
 k&>h,\qquad (k-h)^2>2D_b l e^{M_0},\\
 (Y-b)V_b&>.053\left((M_0-b)^2/2+1.39(M_0-b)\right).
 \end{aligned} \tag{2}
$$
There is no initial restriction on $x-y$ in this test.

**Proof.** Continue in reverse time while $y\ge b$, $H<k$ and $x\le M_0$. For fixed $X>-128$ the function $(K-X)/(1+mK)$ increases in $K$ since $1+mX>0$. Hence $x'\ge(k-H)/D_b>0$. Also $H'\le l e^x$. Dividing by the positive speed gives
$$
 \frac{d}{dx}\frac{(k-H)^2}{2D_b}\ge -l e^x.
$$
After integration from $x_0$ the left-hand quantity $(k-H)^2/(2D_b)$ is at least $(k-h)^2/(2D_b)-l(e^x-e^{x_0})$. In particular it exceeds $l(e^{M_0}-e^x)$ by a fixed positive margin. Thus $H=k$ cannot be reached, and the speed has a positive lower bound even at $M_0$, with
$$
 x'> V_b\sqrt{1-e^{x-M_0}} .
$$

For $x\ge y$, $0\le x-y\le M_0-b\le30$, and $128\gamma e^{30\gamma}<.053$. For $x<y$ the coordinate $y$ increases. In both cases $-y'\le.053\max(0,x-b)$. The total possible decrease in $y$ up to $M_0$ is bounded above by
$$
 \frac{.053}{V_b}\int_b^{M_0}\frac{x-b}{\sqrt{1-e^{x-M_0}}}\,dx.
$$
Writing $T=M_0-b$, the integral is bounded by $T^2/2+2T\log2$. Indeed, subtract 1 from the reciprocal square root, bound its nonnegative coefficient $x-b$ by $T$ and use
$$
 \int_0^\infty\left((1-e^{-s})^{-1/2}-1\right)ds
 =2\int_0^1\frac{dt}{1+t}=2\log2<1.39,
 \qquad t=\sqrt{1-e^{-s}}.
$$
Thus (2) prevents a first exit through $y=b$. The positive speed would carry $x$ past $M_0$ in finite time, a contradiction.

### How the rows are chosen and checked

In [levels.hpp](levels.hpp) row $i=0,\ldots,16$ has $M_0=2+i/2$. Column $j$ uses the corresponding integer upper bound $h$ from the array of 19 heights. The checker takes the first available upper bound in each direction. A nonzero entry $n$ of the levels array gives $Y=n/16$. The corresponding floor entry divided by 32 supplies $b$. The cost at index $n+320$ supplies $B_Y$ for (1). These are dyadic thresholds and integer bounds. If there is no available row or column or the cell is zero, this test gives no conclusion. No interpolation between entries is used.

[The rational checks](bounds.py) parse the actual arrays, check all 245 primitive bounds and prove (2) for all 279 nonzero pairs. For example the first squared inequality uses the lower endpoint for $k-h$ after checking its sign, and upper endpoints for $D_b$ and $e^{M_0}$. The second uses a lower endpoint for $e^{M_0}$ and an upper endpoint for $D_b$ after squaring. All quantities compared by squaring are positive.

## 5. Finishing the exclusion

[The program](cover.cpp) uses the validated arithmetic in [VALIDATION.md](VALIDATION.md), with these reasons for excluding a whole closed box.

| Code | Reason |
|---|---|
| 1 | A necessary condition at a maximum from Section 1 fails. |
| 2 | On the maximum surface, the current $x$ exceeds the starting value. On the boundary, $H<0$ and $\Phi(H)>Z_0$, impossible since $\Phi(H)\le\Phi(X)\le f(M)\le Z_0$. |
| 3 | $H$ leaves $[-128,128]$. |
| 4 | The upper bound on $y$ fails. |
| 5 | The speed comparison (2) applies immediately. |
| 6 | The gap comparison (1) implies (2) will apply. |
| 8 | The gap comparison forces $y\ge-4.75$. |
| 9 | On the boundary, $x>0$ and $f(x)>Z_0$, contrary to $f(x)\le f(M)\le Z_0$. |
| 10 | A maximum with $M\le3$ has an earlier point with $y<-18$, forcing an admissible boundary point. |

Code 7 is unused. The bounds on $\Phi(H)-\Phi(u_0)$ and $Z_0$ are the same as in [Section 4 of the preceding proof](../lower-band/LOWER.md), since $u_0\ge-52-me^{-18}$ is unchanged. If the bound on $Z_0$ is less than $83,237,657,1790,4900$, respectively, then $M$ is below $4.5,5.5,6.5,7.5,8.5$, respectively. This follows by comparing $f$ at these five positive thresholds and using its increase there.

The [complete transcript](cover.txt) covers each of eight starting rectangles throughout each of four adjoining closed exponent intervals. The boundary roots use no transfers. They therefore exclude all admissible points independently of the maximum roots. This justifies code 10 in the latter. No possible maximum remains on $\mathcal K$. The hypothesized failure of convergence is impossible and the stated local stability gives the theorem.
