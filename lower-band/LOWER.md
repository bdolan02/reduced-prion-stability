# Global attraction down to the exponent $1/2500$

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematical research with OpenAI Codex (GPT-6)

**Theorem.** In [Pierre Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789) fix $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$ and $p=0$. For every
$$
 \boxed{1/2500\le\gamma\le3/4000}
$$
the unique positive equilibrium $(4202496/257,1,1/514)$ is globally asymptotically stable in the positive octant. Combining this with the [adjoining interval](../first-loss/ATTRACTION.md) gives the full closed interval $[1/2500,1/1250]$.

We use [Taprooted's parameter line and chart](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). This written computer-assisted argument extends a previous maximum argument by accounting for slower changes of one coordinate, proving a second way to use the boundary test and enclosing all remaining possibilities. No classification by period or assumption of monotonicity in $\gamma$ enters the proof.

## 1. What a failure would imply

The system on this line is
$$
 \dot V=1-\delta V-\frac{\tau V W^{1/\gamma}Q}{1+512Q},
 \qquad
 \dot W=\gamma W\left(\frac{\tau V}{1+512Q}-W\right),
 \qquad
 \dot Q=Q(W-1).
$$
Use the compactness and local stability conclusions of [the energy argument, Section 1](../periodic-fold/ENERGY.md), valid for every positive exponent. Every positive solution exists globally forward and its omega-limit set is compact in the positive region. A nonconvergent solution has an omega-limit set disjoint from the equilibrium by local attraction. It contains a nonempty minimal compact invariant set $\mathcal K$. Through each point there is an entire orbit in $\mathcal K$, with both limit sets equal to $\mathcal K$ by minimality. In particular every relatively open nonempty part of the set is visited arbitrarily far in the past.

As in [the earlier exclusion argument, Sections 1–2](../first-loss/ATTRACTION.md), set
$$
 m=1/128,\quad l=1-m^2,\quad x=\log(2W^{1/\gamma}Q),\quad
 y=\log(2Q),\quad E=e^x,\quad K=32768e^y,
$$
$$
 X=(\tau V-1)/m,\quad H=X+mE,\quad D=1+mK,\quad G=128(e^{\gamma(x-y)}-1).
$$
In forward scaled time $\sigma=mt$ the equations become
$$
 x'=(X-K)/D,\quad H'=1-mH-lE,\quad y'=G,\quad
 X'=1-mX-E(1+mX)/D. \tag{1}
$$

Write $M=\max_{\mathcal K}x$. The **second** row of [the attracting neighborhood theorem](../first-loss/TRAP.md) applies, including at $\gamma=1/2500$. Its normalized population variable is $257e^x$. Consequently $257e^M>95>257/e$, which gives $M>-1$. We use none of the cuts requiring the third row.

Everywhere $-128<X<H<128$ by positivity and the maximum of $H$. At a maximum of $x$ one has $X=K>0$, hence $M<10$ and $y<-\log256<-5.5$. The minimum of $H$ is at least $128(1-le^M)$, and $x''\le0$ at the maximum. Thus at that point
$$
 H=K+mE,\qquad K+128E\ge128,\qquad K(m+G)+E\ge1. \tag{2}
$$
Also $y<-4.75$ everywhere. The comparison in Section 1 of the earlier proof only uses $x+\log257<16$ and $0<\gamma\le1/1250$. In detail, put $u=x+\log257$, $v=y+\log257$ and $\nu=\log(257/256)$. If $\max v=v_0>\nu$, then $u=v_0$ there. Going backwards while $v>\nu$, $u\ge v_0\ge v$ by $u'\le-128\tanh((v-\nu)/2)$. There $0\le v'\le128\cdot1.02\gamma u$. Hence $\int_0^{v-\nu}\tanh(t/2)\,dt+1.02\gamma u^2/2$ is nonincreasing forward. At the earlier end $v$ reaches or tends to $\nu$, since a larger past limit would force $u$ unbounded. Therefore $\int_0^{v_0-\nu}\tanh(t/2)\,dt\le1.02\gamma 16^2/2$. The integral up to $.75$ is at least $.75^2/4-.75^4/96$ by $\tanh t\ge t-t^3/3$ for $t\ge0$, so $v_0<\nu+.75$ as claimed.

## 2. Two ways to reach the same boundary test

Use
$$
 f(x)=e^x-x-1,\qquad \Phi(X)=X/m-\log(1+mX)/m^2,\qquad
 U=f(x)+\Phi(X),\quad Z=U+\frac{X}{500}\max(-1,\min(1,x)).
$$
We use the following consequences of [the small-$K$ argument, Section 2](../first-loss/ATTRACTION.md). They depend only on (1), the bounds above and recurrence. In particular the derivative identity
$$
 U'=-2mX^2/(1+mX)+K(1+mX-E)/D
$$
has no explicit exponent dependence.

* If $X<0$, then $\Phi(X)\le f(M)$. If $X\le0$ and $x\ge0$, then $U\le f(M)$. The backward comparison with $X=0$ is available since $X>0$ near the maximum. At a negative minimum of $X$ one has $E>1$, and $x$ increases backwards as long as $X<0$.
* Where $y\le-18$ and $Z\ge2$, $Z$ strictly decreases forward, using $K<.0005$ and the one-sided slopes of the clamp. Some point has $y>-18$. Otherwise at a maximum of $y$ one has $x=y\le-18$ and $Z>16$, contradicting strict decrease at a maximum of $Z$ on an entire orbit.

At any point with $y<-18$, go backwards to the nearest preceding $y=-18$. Such a time exists by minimality and continuity. The forward derivative of $y$ is nonpositive there, so at that crossing write
$$
 A=x\le-18,\qquad B=H,\qquad u_0=B-me^A,\qquad
 Z_0=f(A)+\Phi(u_0)-u_0/500>17-128/500 .
$$
Call the crossing **admissible** when
$$
                    f(M)\le Z_0. \tag{3}
$$
Two sufficient cases will be needed.

1. If $y<-18$ at the maximum of $x$, apply the construction to that point. For $M>0$ one has $X=K>0$ there and $Z\ge f(M)$. Throughout the intervening segment $Z$ cannot rise above $Z_0$, because $Z_0>2$ and the derivative is strictly negative above 2. For $M\le0$ use $M>-1$.
2. **If $M\le3$, any point with $y<-18$ suffices.** By convexity $f(M)\le\max(f(-1),f(3))<17-128/500< Z_0$. The point need not maximize $x$. This is why we may stop following a small maximum as soon as the integration reaches $y<-18$. The boundary test below never invokes this stopping rule.

At an admissible crossing $B\le-52$ is impossible. Until $x=0$ in reverse time, $X\le-52$ since $X'\ge-2mX$ forward for $X<0$, $x\le0$. The reverse $x$ speed lies in $[52,128)$ and the reverse derivative of $U$ is at least
$$
 \frac{2m\,52^2}{1-52m}-\frac{284(1-52m)}{1+284m}>17
$$
by $K<284$. The gain at $x=0$ therefore exceeds $17\cdot18/128>128/500$. This gives $U>Z_0\ge f(M)$ there, a contradiction. Section 3 excludes $A\le-258$ when $B\ge-52$. Thus it suffices first to rule out all admissible points of
$$
 \mathcal B:\quad (x,H,y)=(A,B,-18),\qquad -258\le A\le-18,\quad -52\le B\le128,
$$
then to rule out maxima meeting (2) on
$$
 \mathcal A:\quad x=M\in[-1,10],\qquad -18\le y\le-5.5,\qquad H=K+me^x .
$$

## 3. A reverse-time estimate uniform on each closed interval

Here and below use reverse scaled time. Thus
$$
 x'=(K-H+mE)/D,\qquad H'=mH-1+lE,\qquad y'=-G .
$$
For $d=y-x\ge0$ put $v_\gamma(d)=128(1-e^{-\gamma d})$. The slower rise of $y$ for small $\gamma$ requires new constants. For $q\le40000\gamma\le q+2$ take the following pair.

| $q$ | 28 | 26 | 24 | 22 | 20 | 18 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C$ | 25 | 27 | 29 | 31 | 34 | 38 | 42 |
| $J$ | 1.13 | 1.22 | 1.32 | 1.44 | 1.58 | 1.75 | 2 |

At $\gamma=q/40000$, $Jv_\gamma(20)>2$ and $Cv_\gamma(240)>480$ by [rational estimates](bounds.py). By monotonicity and concavity, for all $d\ge20$ on that interval,
$$
 y'\ge 2/J,\qquad y'\ge 2\min(d,240)/C.
$$

Suppose we know upper and lower bounds $x\le x_U\le y_L\le y$ and $H_L\le H$. We aim to reach a level $y\ge b$ with $x\le y$. If $y_L\ge b$ we are already there. Otherwise form
$$
 a=b-y_L,\quad d_0=\min(240,y_L-x_U),\quad L=\max(0,Ja-H_L+.01).
$$
Given $B_b>128\log(1+256e^b)$ it suffices that
$$
 d_0>20,\qquad d_0^2>400+C(B_b+aL). \tag{4}
$$
Indeed, if starting below $b$, stop at $y=b$ or $d=20$. This takes at most $Ja/2$. Since $H'\ge-2$, we have $H\ge H_L-Ja$. Also $me^x<.01$ for $x\le y$, giving $x'\le K/D+L$. Almost everywhere,
$$
 \frac{d}{dy}\min(d,240)^2\ \ge\ -C(K/D+L).
$$
For $d<240$ this follows from $2d(1-x'/y')$ and the speed bounds. Above 240 the clipped value is constant. Integrate using the primitive $128\log(1+256e^y)$ of $K/D$. By (4) the squared gap stays strictly above 400, so the level is reached. The same conclusion holds if the actual starting level is already high enough.

Use the following four rows, with the indicated upper bounds on $M$ and on the current $H$ in the first three.

| $b$ | $B_b$ | $M_0$ | $h_0$ | $v$ | $s$ |
|---:|---:|---:|---:|---:|---:|
| $-6.25$ | 52 | 4.5 | 8 | 20 | .35 |
| $-5.75$ | 77 | 5.5 | 18 | 30 | .25 |
| $-5.25$ | 110 | 6.5 | 40 | 35 | .24 |
| $-4.75$ | 150 | | | | |

The last level contradicts the global upper bound on $y$. In particular for $A\le-258$, $y=-18$, $H_L=-52$, we have $d_0=240$. Even the largest $C,J$ give
$$
 240^2>401+42\left(150+13.25(2\cdot13.25+52+.01)\right),
$$
which proves the cutoff in Section 2.

The upper bound $H\le h_0$ in each of the first three rows holds throughout the approach to the target as long as $x\le y$. At $H=h_0$ one has $H'=mh_0-1+le^x\le mh_0-1+e^{-4.75}<0$, including before $y$ reaches $b$.

In any of the first three rows assume the stated bounds on $M,H$ and $x\le y$ with $y\ge b$. Write $M_0,h_0$ for the row's bounds. Up to $x=y$, $y$ is nondecreasing, $H\le h_0$ persists and $x'\ge (32768e^b-h_0)/(1+256e^b)>v$. Since $y$ is bounded above, equality $x=y$ occurs in finite time unless a contradiction has already been reached.

From there continue while $x'\ge v$, $x\le M_0$ and $y\ge b-s$. We have $x\ge y$, $H'\le E$ and $G\le.104(x-y)$ since $x-y<16$ and $\gamma\le1/1250$. Let $T=M_0-b$. Starting at $x=y$, the differential inequality $d(x-y)/dx\le1+.104(x-y)/v$ implies the drop in $y$ is at most
$$
 \frac{.104}{2v}T^2 e^{.104 T/v}<s .
$$
Also $H\le h_0+e^{M_0}/v$. For each row
$$
 (1-mv)32768e^{b-s}>v+h_0+e^{M_0}/v.
$$
It follows that $x'>v$ persists, since $x'=(K-H+mE)/(1+mK)$. The trajectory would exceed $M_0$, a contradiction. These strict estimates justify the continuation and also apply if the initial point has $x=y$.

## 4. Finite cover and conclusion

[The checker](cover.cpp) encloses the two surfaces throughout each closed parameter interval from Section 3. It bisects boxes and follows their reverse orbits with interval Taylor models as detailed in [the validation argument](VALIDATION.md). Every accepted box has one of the following reasons.

| Code | Exclusion |
|---|---|
| 1 | On $\mathcal A$, the initial $H$ or one of (2) is impossible. |
| 2 | On $\mathcal A$, $x$ exceeds its starting value. On $\mathcal B$, $H<0$ and $\Phi(H)> Z_0$, impossible since $X<H<0$ implies $\Phi(H)\le\Phi(X)\le f(M)$. |
| 3 | $H$ leaves $[-128,128]$. |
| 4 | $y>-4.75$. |
| 5–8 | Respectively the four rows of Section 3. |
| 9 | On $\mathcal B$, $x>0$ and $f(x)>Z_0$, contradicting $x\le M$ and (3). |
| 10 | On $\mathcal A$, $M\le3$ and $y<-18$. Section 2 gives an admissible crossing, already excluded by the boundary argument. |

As in [Section 4 of the earlier proof](../first-loss/ATTRACTION.md), code 2 on $\mathcal B$ uses $r=(H-u_0)/(1+mu_0)$, $z=-mr$. Then
$$
 \Phi(H)-\Phi(u_0)=r u_0+r^2\int_0^1\frac{t}{1-zt}\,dt
 \ge r u_0+r^2(1/2+z/3+z^2/4+z^3/5).
$$
The remainder integrand is $z^4 t^5/(1-zt)\ge0$ since $H>-128$. For code 9 and the $M$ bounds in Section 3 we use
$$
 Z_0\le f(A)-u_0/500+
 u_0^2\left(1/2-mu_0/3+(mu_0)^2/2\right).
$$
This follows by expanding $t/(1+mu_0 t)$ through its linear correction and bounding the integral of the remainder, since $1+mu_0t>1/2$ throughout the enlarged rectangle by $u_0\ge-52-me^{-18}$. Values below $83,237,657$ imply respectively $M<4.5,5.5,6.5$ by (3) and direct comparison with $f$ at those bounds.

The [transcript](cover.txt) covers each of eight rectangles on each of seven adjacent parameter intervals. First read the four boundary rectangles on every interval. These exclude every admissible crossing without using code 10. The four maximum rectangles then exclude every remaining maximum, including those transferred by code 10. This eliminates $\mathcal K$ and proves convergence. Local stability completes the proof.
