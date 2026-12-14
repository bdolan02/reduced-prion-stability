# Global asymptotic stability down to $\gamma=1/10000$

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** In the autonomous limiting system of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789) set $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. For all
$$
 \boxed{\frac1{10000}\le\gamma\le\frac{71}{320000}}
$$
the positive equilibrium $(4202496/257,1,1/514)$ is globally asymptotically stable in the positive octant. The upper endpoint is the lower endpoint of the [previous theorem](../lower-extension/EXTENSION.md). Together with the adjoining results this gives the closed interval $[1/10000,1/1250]$.

The parameters and chart come from [Taprooted's counterexample at $1/640$](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). We use the earlier [energy argument](../periodic-fold/ENERGY.md), [attracting neighborhood construction](../first-loss/TRAP.md) and [maximum and boundary argument](../lower-band/LOWER.md). We adapt the [integrated gap and speed comparisons](../lower-extension/EXTENSION.md) to this smaller range. The new proof needs a weaker but uniform lower bound on a maximum, an extra rectangle for this maximum, a longer range for boundary crossings, and new scalar constants. All finite decimals in the inequalities are exact. [Scalar calculations](bounds.py) and a [finite cover](cover.txt) are part of the proof.

## 1. The necessary maximum

The equations here are
$$
 \dot V=1-\delta V-\frac{\tau V W^{1/\gamma}Q}{1+512Q},\qquad
 \dot W=\gamma W\left(\frac{\tau V}{1+512Q}-W\right),\qquad
 \dot Q=Q(W-1).
$$
For these parameters $R_0=2$. At equilibrium $W=1$, $\tau V=1+512Q$ and $\delta V+Q=1$, giving the stated unique positive equilibrium. The first section of [ENERGY.md](../periodic-fold/ENERGY.md) gives local asymptotic stability, global forward existence and compact positive omega-limit sets. Although the theorem there addresses a smaller interval, the following parts of its proof work for every fixed $\gamma>0$.

* In the normalized coordinates of [ENTRY.md](ENTRY.md), temporarily write $x_N=V/V_*$, $y_N=W^{1/\gamma}Q/Q_*$, $z_N=Q/Q_*$. The inverse uses $W=(y_N/z_N)^\gamma$. With $a=1/16384$, $b=1/8404992$, $\beta=256/513$, the sum $S=x_N+by_N$ satisfies $\dot S=a+b-ax_N-by_N\le a+b-aS$. Also $\frac{d}{dt}(z_N^\gamma)=\gamma(y_N^\gamma-z_N^\gamma)$. These give upper bounds for all three variables along the solution. Since $1-\beta+\beta z_N>1/2$, the linear equation for $x_N$ bounds it away from zero. Both logarithmic velocities for $y_N,z_N$ are at least $-1$, giving continuation.
* During any excursion with $y_N\le1/4$, one has $\dot x_N\ge a+b-(a+b/2)x_N$. While $z_N\ge1/2$, also $\frac{d}{dt}\log z_N\le2^{-\gamma}-1<0$. If the excursion lasts long enough, both $x_N\ge1$ and $z_N\le1/2$ hold and persist until exit, forcing $\frac{d}{dt}\log y_N\ge0$. The waiting time is bounded in terms of the upper bounds and the fixed parameters. The logarithmic lower velocity bound up to that time bounds $y_N$ away from zero, and the filter equation for $z_N^\gamma$ does the same for $z_N$. Thus the positive forward orbit has compact closure inside the positive region.
* The characteristic polynomial is monic cubic with coefficients $A_1=a+b+\gamma$, $A_2=(a+b)\gamma+b+\beta\gamma$, $A_3=\gamma(b+a\beta)$. They are positive and
$$
 A_1A_2-A_3=A_1(a+b)\gamma+(a+b)b+b\beta\gamma+\beta\gamma^2>0 .
$$
The cubic Hurwitz criterion proves local asymptotic stability. Both changes of coordinates are smooth with smooth inverses on their positive-state domains, so the stability and convergence conclusions hold in the original coordinates.

A failure of convergence gives a nonempty compact minimal invariant set $\mathcal K$ disjoint from equilibrium. Indeed a nonconvergent orbit cannot accumulate on the locally attracting equilibrium, and its omega-limit set contains such a minimal set. On it each point lies on an entire orbit with both limit sets equal to $\mathcal K$.

Put
$$
 m=1/128,\quad l=1-m^2,\quad x=\log(2W^{1/\gamma}Q),\quad
 y=\log(2Q),\quad E=e^x,\quad K=32768e^y,\quad D=1+mK,
$$
$$
 X=(\tau V-1)/m,\quad H=X+mE,\qquad G=128(e^{\gamma(x-y)}-1).
$$
Write $M=\max_{\mathcal K}x$. A lower bound on $M$ is essential for a finite calculation. The [entry estimate](ENTRY.md) gives $257e^M>35$, so $M>-2$ since $257e^{-2}<35$. Here $257e^x=W^{1/\gamma}Q/Q_*$ is the normalized variable of that estimate.

Now use [Sections 1 and 2 of the preceding proof](../lower-band/LOWER.md). The upper bound on $y$ uses $M<10$ and $\gamma\le1/1250$. It is independent of the lower bound on $M$. For clarity, the argument at small $K$ is revisited below. In particular
$$
 -128<X<H<128,\qquad y<-4.75,\qquad -2<M<10.
$$
At any maximum $X=K>0$, $y<-5.5$, $K+128E\ge128$ and $K(m+G)+E\ge1$. Indeed, in forward scaled time $\sigma=mt$ we have
$$
 \frac{dx}{d\sigma}=\frac{X-K}{D},\qquad
 \frac{dX}{d\sigma}=1-mX-\frac{E(1+mX)}D,\qquad
 \frac{dH}{d\sigma}=1-mH-lE,\qquad \frac{dy}{d\sigma}=G .
$$
The maximum of $H$ is strictly below $128$ since $E>0$. At a maximum of $x$, the equality $X=K$ implies $e^M<16384$ and $y<-\log256$. Compare $H=K+me^M$ with its minimum, at least $128(1-le^M)$, to get $K+128E\ge128$. Finally, $d^2x/d\sigma^2\le0$ there gives $1-mK-E-KG\le0$.

## 2. Two tests suffice

Define
$$
 f(x)=e^x-x-1,\qquad \Phi(s)=s/m-\log(1+ms)/m^2 .
$$
In forward scaled time $\sigma=mt$, define $U=f(x)+\Phi(X)$ and $Z=U+X\max(-1,\min(1,x))/500$. The [energy argument](../first-loss/ATTRACTION.md) uses
$$
 \frac{dU}{d\sigma}=-\frac{2mX^2}{1+mX}+\frac{K(1+mX-E)}{D}.
$$
It gives $\Phi(X)\le f(M)$ when $X<0$ and $U\le f(M)$ when $X\le0$, $x\ge0$. Indeed trace backwards from a negative minimum of $X$, where $x>0$, or from any $X<0$, $x\ge0$. Up to $X=0$ the coordinate $x$ increases and $U$ cannot decrease in reverse time. Such a crossing exists by recurrence near the maximum of $x$. At $X=0$ on that segment, $0\le x\le M$. Use the decrease of $\Phi$ on $(-128,0]$ to pass from a minimum of $X$ to any negative value of $X$.

Where $y\le-18$ and $Z\ge2$, the corrected energy $Z$ strictly decreases forward. Here are the details from [the small-$K$ estimate](../first-loss/ATTRACTION.md). Write $\chi(x)=\max(-1,\min(1,x))$. We have $K<.0005$ and $\chi\,dX/d\sigma\le2$. The latter follows from $dX/d\sigma\le2$ for $x\ge0$ and $dX/d\sigma\ge -2mX$ for $x\le0$.

* For $|X|\ge1$ the loss in $dU/d\sigma$ is at least $X^2/128$. The other three terms are bounded above in sum by $.001+2/500+1.0005 X^2/500<X^2/128$, using $0\le\chi'\le1$.
* For $|X|\le1$ and $|x|\le1$ we would have $Z<2$ since $\Phi(X)\le X^2/[2(1-m)]$. For $x\ge1$ both $1+mX-E$ and $dX/d\sigma$ are negative. For $x\le-1$ one has $dX/d\sigma>.6$ and $.6/500>.0005(1+m)$.

These bounds hold along the absolutely continuous composition with the clamp. At a corner in the region $Z\ge2$ the bounds allow both one-sided slopes.

### An analytic upper bound on the maximum

On any nonempty compact set of positive states invariant in both time directions on this parameter line, **for every $\gamma>0$**, one in fact has $M<341/40=8.525$. The primary calculation still covers maxima up to 10. The [second calculation](rescaled/README.md) uses the sharper bound.

Use reverse scaled time, denoting its derivative by a prime in this paragraph. Take a point with $x_0>0$ and $X_0\ge K_0$. At any such point $K\le X<128$, so $y<-\log256<0$. While $x\ge0$ and $X\ge K$, we have
$$
 x'=(K-X)/D,\qquad K'=-GK<0,\qquad
 X'=mX-1+E(1+mX)/D\ge mX>0.
$$
Thus $X-K$ increases, and the orbit reaches $x=0$ in finite reverse time. Otherwise $X$ would grow past 128. Denote the value there by $X_1$. Along that segment
$$
 U'+\frac{2mX}{1+mX}x'=\frac{K(E-1+mX)}{D}>0 .
$$
Using $x'\le0$ and the increase of $2mX/(1+mX)$, integration gives
$$
 f(x_0)+\Phi(X_0)+\frac{2mX_0}{1+mX_0}\,x_0
     <\Phi(X_1)<\Phi(128)=16384(1-\log 2)<5028 .
$$
For the last inequality use $\log 2>2\sum_{j=0}^3 3^{-(2j+1)}/(2j+1)$ from integrating the geometric series for $1/(1-t^2)$ up to $1/3$. Also $f(341/40)>\sum_{j=2}^{21}(341/40)^j/j!>5029$. At a positive maximum $x_0=M$ one has $X_0=K_0$. The asserted bound follows by strict increase of $f$ for positive arguments. Only $H<128$, the reverse equations and compact invariance were needed.

### An exact relation between the two coordinates

There is a second way to control distant crossings. Put $d=y-x$ and
$$
 \Psi_\gamma(d)=\frac{e^{\gamma d}-1-\gamma d}{\gamma},
 \qquad T=y+\Psi_\gamma(d).
$$
In reverse scaled time we have the cancellation
$$
 T'=y'+(e^{\gamma d}-1)(y'-x')
    =(e^{\gamma d}-1)\frac{128+X}{D}.
$$
On any nonempty compact positive set invariant in both time directions, $T$ takes its extrema at $d=0$, since $X>-128$. The extrema of $y$ also occur at $d=0$, and there $T=y$. Thus $T$ and $y$ have identical extrema, for every $\gamma>0$. In particular
$$
                 \Psi_\gamma(y-x)\le\max y-y .
$$

**Scope of this identity.** The common extrema also follow directly from the two original equations for $W,Q$, even with the other parameters allowed to vary. Keep the same definitions of $x,y$ and fix any $\gamma,\mu>0$. Write $I=\tau V/(1+\omega M_p W^{p/\gamma}Q)>0$, so that $\dot W=\gamma W(I-\mu W)$ and $\dot Q=\mu Q(W-1)$. Then in the original forward time
$$
 T=x+\frac{W^{-1}-1}{\gamma},\qquad
 \dot x=I-\mu,\qquad
 \dot T=I(1-W^{-1}),\qquad \dot y=\mu(W-1).
$$
On a compact positive set invariant in both time directions, an extremum of either $T$ or $y$ forces $W=1$, where both values agree. This proves the extrema statement without restrictions on the incidence exponent or saturation beyond positivity of $I$. The numerical bounds and the global stability theorem below retain the fixed parameter line.

For $0<\gamma\le71/320000$ on this line we can improve $\max y$ to $-5.2$ as a strict upper bound. Indeed write $u=x+\log257$, $v=y+\log257$, $\nu=\log(257/256)$. Then $u<14.1$ by the preceding bound and $\log257<5.57$ (sum through degree 12 for $e^{5.57}$). As in [the earlier comparison](../lower-band/LOWER.md), in forward scaled time we have $du/d\sigma\le-128\tanh((v-\nu)/2)$ since $X<128$. From a maximum $v_0>\nu$, trace backward while $v>\nu$. There $u\ge v_0\ge v$ and $0\le dv/d\sigma\le128\cdot1.02\gamma u$. The lower end has $v=\nu$ or $v\to\nu$ in the past by boundedness of $u$. Hence
$$
 \int_0^{v_0-\nu}\tanh(t/2)\,dt
 \le 1.02\,\gamma(14.1)^2/2
 < .31^2/4-.31^4/96
 \le \int_0^{.31}\tanh(t/2)\,dt .
$$
The first inequality follows by differentiating the integral up to $v-\nu$ plus $1.02\gamma u^2/2$. The last uses $\tanh(t/2)\ge t/2-t^3/24$. Consequently $v_0<\nu+.31$, also true if $v_0\le\nu$. Since $\log256=8\log2>5.54$, we have $y< -5.2$.

At $y=-18$ on the new exponent interval, $x\le-520$ would give $d\ge502$ and
$$
 \Psi_\gamma(d)\ \ge\ \frac{502^2}{2\cdot10000}
                  +\frac{502^3}{6\cdot10000^2}>12.8 .
$$
This contradicts $T\le\max y< -5.2$. Thus $x>-520$ at such crossings. Both finite calculations start with the larger rectangle down to $-618$. The integrated estimate in Section 3 also gives that more conservative cutoff and supplies intermediate stopping tests.

### Boundary crossings and transferred maxima

Some point has $y>-18$, since otherwise at a maximum of $y$ one has $x=y\le-18$ and $Z>16$. A maximum of $Z$ would then contradict strict decrease on an entire orbit. Any point with $y<-18$ consequently has a nearest preceding crossing of $y=-18$. There $dy/d\sigma\le0$, hence $x\le-18$. At $y=-18$ write $A=x\le-18$, $B=H$, $u_0=B-me^A$ and
$$
 Z_0=f(A)+\Phi(u_0)-u_0/500.
$$
Here $Z_0>17-128/500$ since $A\le-18$ and $u_0<128$. Call such a point admissible if $f(M)\le Z_0$. The following two cases account for the enlarged range of maxima.

* If $y<-18$ at a maximum, the nearest preceding crossing of $y=-18$ is admissible. For $M>0$ one has $X=K>0$ there and $Z\ge f(M)$. From the crossing to the maximum, $Z$ cannot rise above its initial value $Z_0>2$. For $M\le0$, use the next case.
* If $M\le3$, **any** point with $y<-18$ suffices for such a crossing, since convexity and $M>-2$ give $f(M)\le\max(f(-2),f(3))<17-128/500<Z_0$. This also covers the new strip $[-2,-1]$.

Here is why $B\le-52$ is impossible at an admissible crossing. In reverse time until $x=0$, $X$ remains at most $-52$ by $dX/d\sigma\ge-2mX$ for $x\le0$. The reverse speed $(K-X)/D$ lies between 52 and 128, so this crossing occurs in finite time and takes at least $18/128$. Since $y<-4.75$ implies $K<284$, the reverse derivative of $U$ is at least
$$
 \frac{2m\,52^2}{1-52m}-\frac{284}{1+284m}(1-52m)>17 .
$$
Its gain exceeds $17\cdot18/128>128/500$, giving $U>Z_0$ at $x=0$, contrary to $U\le f(M)\le Z_0$.

Section 3 below discards $A\le-618$ for $B\ge-52$. Thus it suffices to exclude, in this logical order,

1. admissible boundary points $(x,H,y)=(A,B,-18)$ for $-618\le A\le-18$, $-52\le B\le128$,
2. maxima $x=M$ on $[-2,10]\times[-18,-5.5]$ in $(x,y)$, with $H=K+me^x$.

Following the candidates backwards for positive times is legitimate on $\mathcal K$. No period bound is needed.

## 3. Reaching a prescribed level

For the remainder of the proof primes denote derivatives in **reverse** scaled time, the negative of $mt$. Thus
$$
 x'=(K-H+mE)/D,\qquad H'=mH-1+lE,\qquad y'=-G .
$$
For $d=y-x\ge0$ put $v_\gamma(d)=128(1-e^{-\gamma d})$. On each closed panel use the following constants.

| $40000\gamma$ | $C$ | $J$ |
|---|---:|---:|
| $[7.5,8.875]$ | 89 | 4.25 |
| $[6.25,7.5]$ | 105 | 5.125 |
| $[5,6.25]$ | 130 | 6.375 |
| $[4,5]$ | 162 | 8 |

At each lower endpoint, $Jv_\gamma(20)>2$ and $Cv_\gamma(600)>1200$. Monotonicity and concavity give
$$
 y'\ge 2/J,\qquad y'\ge 2\min(d,600)/C\qquad(d\ge20).
$$
Suppose $x\le x_U\le y_L\le y$ and $H_L\le H$. For a target $Y>y_L$ let
$$
 a=Y-y_L,\quad d_0=\min(600,y_L-x_U),\quad L(t)=\max(0,Jt-H_L+.01).
$$
Let $B_Y>128\log(1+256e^Y)$. A sufficient condition to reach $y\ge Y$ while $x\le y$ is
$$
 d_0>20,\qquad d_0^2>400+C\left(B_Y+\frac a2[L(0)+L(a)]\right). \tag{1}
$$
If the actual $y$ already exceeds or equals $Y$, we are done. Otherwise continue until $d=20$ or $y=Y$, which takes at most $Ja/2$. At rise $t$ above the actual starting level the elapsed time is at most $Jt/2$. Since $H'\ge-2$, one has $H\ge H_L-Jt$. Thus $x'\le K/D+L(t)$ since $me^x<.01$. Almost everywhere
$$
 \frac{d}{dy}\min(d,600)^2\ge-C(K/D+L(t)).
$$
Below the clipping level use $2d(1-x'/y')$. Above it the derivative is zero. The primitive of $K/D$ is $128\log(1+256e^y)$. The nonnegative convex function $L$ lies below its chord on $[0,a]$, so its integral on any initial part is at most $a[L(0)+L(a)]/2$. Condition (1) therefore prevents reaching $d=20$ first.

For $Y=-4.75$ and $B_Y=150$ the target contradicts Section 1. At the boundary of Section 2 take $y_L=-18$, $H_L=-52$, $x_U=-618$. Here $d_0=600$ and (1) holds on all four panels, even using 401 in place of 400. With $a=13.25$, even the largest right side is bounded by $401+162[150+a(52.01+4a)]$, less than $600^2$ by over $109895$. This proves the cutoff. For targets used below, any upper bound $H\le h\le100$ persists throughout the approach while $x\le y$, since $mh-1+e^{-4.75}<0$.

## 4. A speed comparison on either side of $x=y$

Suppose $M\le M_0$ with $2\le M_0\le10$. At a current point suppose $H\le h$ and $y\ge Y$. Fix $-20\le b<Y<-4.75$ and set
$$
 k=32768e^b,\qquad D_b=1+mk,\qquad V_b=\sqrt{2l e^{M_0}/D_b}.
$$
Such a point is impossible if the following strict inequalities hold.
$$
 \begin{aligned}
 k&>h,\qquad (k-h)^2>2D_b l e^{M_0},\\
 (Y-b)V_b&>.029\left((M_0-b)^2/2+1.39(M_0-b)\right).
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

For $x\ge y$, $0\le x-y\le M_0-b\le30$, and $128\gamma e^{30\gamma}<.029$. For $x<y$ the coordinate $y$ increases. In both cases $-y'\le.029\max(0,x-b)$. The total possible decrease in $y$ up to $M_0$ is bounded above by
$$
 \frac{.029}{V_b}\int_b^{M_0}\frac{x-b}{\sqrt{1-e^{x-M_0}}}\,dx.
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

[The rational checks](bounds.py) parse the actual arrays, check all 245 primitive bounds and prove (2) for all 280 nonzero pairs. For example the first squared inequality uses the lower endpoint for $k-h$ after checking its sign, and upper endpoints for $D_b$ and $e^{M_0}$. The second uses a lower endpoint for $e^{M_0}$ and an upper endpoint for $D_b$ after squaring. All quantities compared by squaring are positive.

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

Code 7 is unused. We detail the energy bounds from [Section 4 of the preceding proof](../lower-band/LOWER.md). For code 2 on the boundary put $r=(H-u_0)/(1+mu_0)$, $z=-mr$. Then
$$
 \Phi(H)-\Phi(u_0)=r u_0+r^2\int_0^1\frac{t}{1-zt}\,dt
 \ge r u_0+r^2(1/2+z/3+z^2/4+z^3/5).
$$
The omitted integrand is $z^4t^5/(1-zt)\ge0$ since a point of the invariant set has $H>-128$ and $u_0>-128$. Thus no restriction $|z|<1$ is needed. For code 9 and the upper bounds on $M$, use
$$
 Z_0\le f(A)-u_0/500+u_0^2(1/2-mu_0/3+(mu_0)^2/2).
$$
Indeed $\Phi(u_0)=u_0^2\int_0^1t/(1+mu_0t)\,dt$. Subtracting $t-mu_0t^2$ leaves $(mu_0)^2t^3/(1+mu_0t)$, with denominator above $1/2$ since $u_0\ge-52-me^{-18}$. The following implications come from $f(M)\le Z_0$ and monotonicity of $f$ on the positive half-line.

| If the bound on $Z_0$ is below | 83 | 237 | 657 | 1790 | 4900 |
|---|---:|---:|---:|---:|---:|
| Then $M$ is below | 4.5 | 5.5 | 6.5 | 7.5 | 8.5 |

The [primary transcript](cover.txt) covers each of nine starting rectangles throughout each of four adjoining closed exponent intervals. The boundary roots use no transfers. They therefore exclude all admissible points independently of the maximum roots. This justifies code 10 in the latter. No possible maximum remains on $\mathcal K$. The hypothesized failure of convergence is impossible and the stated local stability gives the theorem.
