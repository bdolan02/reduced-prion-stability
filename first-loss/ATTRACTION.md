# Global attraction on an interval below the periodic fold

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematical research with OpenAI Codex (GPT-6)

**Theorem.** In the autonomous limiting ODE of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789), take $\lambda=\mu=M_p=1$, $\delta=1/16384$, $\tau=1/8192$, $\omega=512$, $p=0$. For every
$$
 \boxed{\quad 3/4000\le\gamma\le1/1250 \quad}
$$
the positive equilibrium $(V,W,Q)=(4202496/257,1,1/514)$ is globally asymptotically stable in the positive octant. In particular this holds at $1/1280$.

The proof combines a local attraction argument, estimates on entire solutions and a finite interval calculation. The new idea here is to follow a possible **global maximum on a compact invariant set backwards**. One earlier point above that maximum suffices for a contradiction. When one logarithm at the maximum can be very negative, a separate energy comparison moves the test to a bounded region.

The parameter line and the scaled chart come from [Taprooted's counterexample at $1/640$](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). We use [the earlier compactness and local stability argument](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/ENERGY.md) and the new [attracting neighborhood](TRAP.md). The [certified fold](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/PROOF.md) near $.00082876589144$ provides context only. The theorem does not assume a classification of periodic solutions, a universal period bound or a global return to the chart of that fold.

## 1. Reduction to one maximum

With the parameters above the equations are
$$
 \dot V=1-\delta V-\frac{\tau V W^{1/\gamma}Q}{1+512Q},\quad
 \dot W=\gamma W\left(\frac{\tau V}{1+512Q}-W\right),\quad
 \dot Q=Q(W-1).
$$
Section 1 of the earlier energy proof gives global forward existence, compact positive omega-limit sets and local asymptotic stability. These arguments there hold for every $\gamma>0$. If a solution fails to converge, its omega-limit set avoids the equilibrium and contains a nonempty minimal compact invariant set $\mathcal K$ by compactness and nested intersections. Every point of $\mathcal K$ lies on an entire solution in $\mathcal K$. Its alpha and omega limits are both $\mathcal K$, by minimality. We will rule out this possibility.

Use $m=1/128$, $l=1-m^2$, $\sigma=mt$ and
$$
 x=\log(2W^{1/\gamma}Q),\quad y=\log(2Q),\quad E=e^x,\quad K=32768e^y,
 \quad X=(\tau V-1)/m,\quad H=X+mE .
$$
In these coordinates, independent of the lower-case notation in [TRAP.md](TRAP.md), put $D=1+mK$, $g(z)=128(e^{\gamma z}-1)$. Direct differentiation gives
$$
 x'=(X-K)/D,\quad H'=1-mH-lE,\quad y'=g(x-y),\quad
 X'=1-mX-E(1+mX)/D. \tag{1}
$$
Primes use $\sigma$. Throughout $\mathcal K$, $-128<X<H<128$ by positivity and the maximum of $H$. Write $M=\max_{\mathcal K}x$. By the third row of the trap argument, $257e^M>140$, so $M>-1$. At a maximizer, $X=K>0$, hence $E<16384$, $M<10$ and $y<-\log256<-5.5$. Moreover
$$
 H=K+mE,\qquad K+128E\ge128,\qquad K(m+g(x-y))+E\ge1. \tag{2}
$$
For the second inequality compare $H$ with its minimum, at least $128(1-le^M)$. The last follows from $x''\le0$ at $x'=0$.

We also have $y<-4.75$ **everywhere** on $\mathcal K$. For detail, let $u=x+\log257<16$, $v=y+\log257$, $\nu=\log(257/256)$. Then $u'\le-128\tanh((v-\nu)/2)$. If the maximum $v_0$ exceeds $\nu$, start there and trace backwards while $v>\nu$. At the maximum $u=v_0$. On that segment $u\ge v_0\ge v$, $0\le v'\le128\cdot1.02\gamma u$. Thus with $J(s)=\int_0^s\tanh(t/2)\,dt$, the quantity $J(v-\nu)+1.02\gamma u^2/2$ is nonincreasing forward. The lower end of the segment has $v=\nu$ or $v\to\nu$ in the infinite past, since a larger past limit would contradict boundedness of $u$. Hence $J(v_0-\nu)\le1.02\gamma 16^2/2<J(.75)$ using $J(s)\ge s^2/4-s^4/96$ for $s\ge0$. This last inequality follows by integrating $\tanh t\ge t-t^3/3$, itself a consequence of $\tanh t\le t$. Now $\log256>5.5$ gives the claim.

If $y\ge-18$ at a maximizer, (2) puts the point on the first of our two test surfaces,
$$
 \mathcal A\colon\quad -1\le x\le10,\quad -18\le y\le-5.5,\quad H=K+me^x .
$$
Here $x=M$. The other surface handles $y<-18$.

## 2. Transfer through the small-$K$ region

Put
$$
 f(x)=e^x-x-1,\qquad
 \Phi(X)=X/m-\log(1+mX)/m^2,\qquad U=f(x)+\Phi(X).
$$
Then $\Phi'(X)=X/(1+mX)$, $\Phi\ge0$ and
$$
 U'=-\frac{2mX^2}{1+mX}+\frac{K(1+mX-E)}{D}. \tag{3}
$$
At any point with $X<0$, one has $\Phi(X)\le f(M)$. In fact the minimum of $X$, if negative, occurs with $E=(1-mX)D/(1+mX)>1$. Trace backwards from that minimum up to $X=0$, reached since a neighborhood of the maximizer with $X>0$ is visited in the past. During this part $x$ increases backwards and $U'\le0$ by (3). Thus $U$ at the minimum is bounded by $f(M)$, which proves the claim by monotonicity of $\Phi$ on negative arguments. The same argument gives $U\le f(M)$ whenever $X\le0$ and $x\ge0$.

For $y\le-18$ we have $K<.0005$. Define
$$
 \chi(x)=\max(-1,\min(1,x)),\qquad Z=U+X\chi(x)/500 .
$$
Whenever $Z\ge2$ here, its forward derivative is strictly negative. At a corner use either one-sided slope. Indeed the added derivative is $(\chi X'+\chi' X x')/500$. If $|X|\ge1$, the negative term of (3) has magnitude at least $X^2/128$. The three upper costs are $.001$, $2/500$ and $1.0005X^2/500$, whose sum is smaller. Here $\chi X'\le2$ follows from (1) separately for $x\ge0$ and $x<0$. For $|X|\le1$ and $|x|\le1$, $Z<2$ by $\Phi(X)\le X^2/[2(1-m)]$. For $|X|\le1$ and $x\ge1$ both $1+mX-E$ and $X'$ are negative. For $|X|\le1$ and $x\le-1$, $X'>.6$ dominates the cost $.0005(1+m)$ in (3) after multiplication by $1/500$. This proves the assertion, also in the sense of integration along absolutely continuous trajectories.

The entire set cannot have $y\le-18$. Otherwise $x=y\le-18$ at a maximum of $y$, giving $Z>16$ there. A maximum of $Z$ on the set would contradict the strict decrease on entire trajectories. If a maximizer of $x$ has $y<-18$, follow its orbit backwards to the first $y=-18$, which exists by minimality. Write $A=x$, $B=H$, $u_0=B-me^A$ at that point. The forward derivative of $y$ is nonpositive there, so $A\le-18$. Moreover
$$
 f(M)\le Z_0=f(A)+\Phi(u_0)-u_0/500 . \tag{4}
$$
Indeed $Z_0>16$. If $M\le0$, $-1<M\le0$ suffices. Otherwise $Z$ at the maximizer is at least $f(M)$ since $X=K>0$. Forward from the boundary $Z$ cannot exceed $Z_0$ before the maximizer by the decrease just proved.

We can discard $B\le-52$. In reverse time until $x=0$ one has $X\le-52$, since $X'\ge-2mX$ for $x\le0$ and $X<0$. The reverse speed of $x$ is at least $52$ and less than $128$. Equation (3) gives reverse growth of $U$ at least
$$
 \frac{2m\,52^2}{1-52m}-\frac{284}{1+284m}(1-52m)>17
$$
using $K<284$. The travel time is at least $18/128$. Hence $U$ at $x=0$ exceeds $Z_0$, contradicting $U\le f(M)$ there. Section 3 below also discards $A\le-200$ when $B\ge-52$. We are left with
$$
 \mathcal B\colon\quad -200\le A=x\le-18,\quad -52\le B=H\le128,\quad y=-18,
 \qquad f(M)\le Z_0 .
$$

## 3. Bounds used to stop a backwards integration early

All derivatives in this section refer to **reverse** scaled time. Only the indicated compact set is under consideration. A contradiction at any earlier time rules out the starting point. We give the intermediate inequalities because these tests save much of the computation for large excursions.

### From a large difference to a specified level of $y$

Suppose $x\le y$ and let $b$ be a target. Use lower bounds $y_L,H_L$ and an upper bound $x_U\le y_L$ at the current point. If $y_L\ge b$ we have already reached the target. Otherwise set
$$
 a=b-y_L,\quad d_0=\min(160,y_L-x_U),\quad L=\max(0,1.06a-H_L+.01).
$$
For each row below $128\log(1+256e^b)<B_b$. The sufficient test is
$$
 d_0>20,\qquad d_0^2>400+23(B_b+aL). \tag{5}
$$

| $b$ | $B_b$ | upper bound on $M$ | upper bound on $H$ | speed $v$ | drop $s$ |
|---:|---:|---:|---:|---:|---:|
| $-6.25$ | 52 | 4.5 | 8 | 20 | .35 |
| $-5.75$ | 77 | 5.5 | 18 | 30 | .25 |
| $-5.25$ | 110 | 6.5 | 40 | 35 | .24 |
| $-4.75$ | 150 | unrestricted | unrestricted | | |

To prove (5) suffices, start below $b$, write $d=y-x$ and continue until $d=20$ or $y=b$. While $d\ge20$,
$$
 y'=128(1-e^{-\gamma d})\ge1.9,\qquad y'\ge .09\min(d,160).
$$
Use concavity in $d$ and $\gamma\ge3/4000$. Since $H'\ge-2$, $H\ge H_L-1.06a$ on this part. Also $me^x<.01$, so $x'\le K/(1+mK)+L$. Differentiation with respect to increasing $y$ gives
$$
 \frac{d}{dy}\min(d,160)^2\ge-23\left(\frac{K}{1+mK}+L\right)
$$
almost everywhere. Integrate using the primitive $128\log(1+256e^y)$. Condition (5) prevents reaching $d=20$ before the target. During $x\le y$ any upper bound on $H$ from the first three rows persists, because $H'=mH-1+le^x$ points strictly down there at that bound. The last target contradicts $y<-4.75$ directly. In particular (5) with $y=-18$, $H_L=-52$, $x_U=-200$ proves the cutoff used in Section 2.

### From a level to a larger $x$

In any of the first three rows assume the stated bounds on $M,H$ and $x\le y$ with $y\ge b$. Write $M_0,h_0$ for the row's bounds. Up to $x=y$, $y$ is nondecreasing, $H\le h_0$ persists and $x'\ge (32768e^b-h_0)/(1+256e^b)>v$. Since $y$ is bounded above, equality $x=y$ occurs in finite time unless a contradiction has already been reached.

From there continue while $x'\ge v$, $x\le M_0$ and $y\ge b-s$. We have $x\ge y$, $H'\le E$ and $g(x-y)\le.104(x-y)$ since $x-y<16$. Let $T=M_0-b$. Starting at $x=y$, the differential inequality $d(x-y)/dx\le1+.104(x-y)/v$ implies the drop in $y$ is at most
$$
 \frac{.104}{2v}T^2 e^{.104 T/v}<s .
$$
Also $H\le h_0+e^{M_0}/v$. For each row
$$
 (1-mv)32768e^{b-s}>v+h_0+e^{M_0}/v.
$$
It follows that $x'>v$ persists, since $x'=(K-H+mE)/(1+mK)$. The trajectory would exceed $M_0$, a contradiction. These strict estimates justify the continuation and also apply if the initial point has $x=y$.

## 4. The finite exclusion calculation

The [checker](cover.cpp) works on closed boxes in $(x,y,40000\gamma)$ for $\mathcal A$ and $(A,B,40000\gamma)$ for $\mathcal B$. The third coordinate always starts in $[30,32]$. It integrates (1) in reverse, with the indicated starting $H$ or $y$, and requires a contradiction for every point. All boxes include their faces. Individual initial states can be tested at different positive reverse times. The [validation rules](ARITHMETIC.md) explain the interval arithmetic and the proof of coverage.

| Code | Exclusion |
|---|---|
| 1 | On $\mathcal A$, the initial $H$ or one of (2) is impossible. |
| 2 | On $\mathcal A$, $x$ exceeds its starting value. On $\mathcal B$, $H<0$ and $\Phi(H)> Z_0$, impossible since $X<H<0$ implies $\Phi(H)\le\Phi(X)\le f(M)$. |
| 3 | $H$ leaves $[-128,128]$. |
| 4 | $y>-4.75$. |
| 5–8 | Respectively the four rows of Section 3. |
| 9 | On $\mathcal B$, $x>0$ and $f(x)>Z_0$, contradicting $x\le M$ and (4). |

For clarity, code 2 on $\mathcal B$ uses $r=(H-u_0)/(1+mu_0)$, $z=-mr$. Then
$$
 \Phi(H)-\Phi(u_0)=r u_0+r^2\int_0^1\frac{t}{1-zt}\,dt
 \ge r u_0+r^2(1/2+z/3+z^2/4+z^3/5).
$$
The remainder integrand is $z^4 t^5/(1-zt)\ge0$ since $H>-128$. For code 9 and the $M$ bounds in Section 3 we use
$$
 Z_0\le f(A)-u_0/500+
 u_0^2\left(1/2-mu_0/3+(mu_0)^2/2\right).
$$
This follows by expanding $t/(1+mu_0 t)$ through its linear correction and bounding the integral of the remainder, since $1+mu_0t>1/2$ on the boundary rectangle. Values below $83,237,657$ imply respectively $M<4.5,5.5,6.5$ by (4) and direct comparison with $f$ at those bounds.

All eight starting boxes have full coverage in [the transcript](cover.txt). The [rational checks](bounds.py) include the constants in Sections 1–4. No candidate minimal set survives either surface. Thus every positive solution converges, and local stability completes the proof.

This interval is disjoint from the earlier sufficient range $0<\gamma\le1/131328$. It excludes first loss anywhere on the new closed interval. The least failure could still lie below it or above it up to and including the fold. No monotonicity of global attraction in $\gamma$ is assumed.
