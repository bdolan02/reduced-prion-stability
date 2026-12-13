# Why a repeated pointwise argument cannot prove every strip

This diagnostic addresses the proposed extension for every integer $n$. It concerns a proof method. No cycle, nonconvergent solution or point on a compact invariant set is exhibited.

Take $n\ge19$, $a=1/n$, $\lambda=a/b=3$, $p=0$, $0<\gamma\le1/200$ and $\beta=1/2$. At the positive state
$$
 x=2/5,\qquad y=z=1
$$
one has $D=D_1=1$, $R=0$, $X=1-x=3/5$, $y'=x-1<0$. Thus the forward derivative at the join uses the low branch. The [low-side derivative calculation](strip/FOURTEENTH_LOW.md) applies with the general root $t=y^{1/n}$, $F=tc(t)$, $g=Fm/(n\gamma)$, $m=(y^\gamma-1)/(y-1)$ with its continuous extension. Suppose $0<g(1)\le1$ and $\eta=tF'(t)/F(t)\ge1$ at the join from the left. These conditions apply to the nondecreasing positive profiles used for the one-thirteenth proof. The argument permits different profiles for every parameter choice. The high correction may be arbitrary provided it vanishes at the join and is absent below it.

Put $h=\lambda Xg(1)\in(0,9/5]$, $J=1+h$, $Q=X^2/x$. At this state $\ell=-ym'/m=(1-\gamma)/2$, so
$$
 \frac{\mathcal V'}{\lambda Qm/J}
 = X \big[\eta(I_1-I_2)+n\ell I_2\big]-\frac43,\qquad
 I_j=J\int_0^1\frac{xv}{(1-Xv)(1+hv)^j}\,dv .
$$
Here $I_1\ge I_2$. The first integral increases with $h$ directly in the integrand. The second decreases since for $u=x/J$ it equals $\int_0^1 uv/[1-(1-u)v]\,dv$, increasing in $u$. The formulas are
$$
 I_1=\frac{xJ}{X+h}\left(\frac{\log(1/x)}X-\frac{\log J}h\right),
 \qquad I_2=\frac{xJ}{X+h}\left(\frac{\log(J/x)}{X+h}-\frac1J\right)
$$
with the limit at $h=0$. For $h\le3/2$ we have $I_1\ge0.351$ and $I_2\ge0.225$. For $h\ge3/2$ we have $I_1\ge0.436$ and $I_2\ge0.2117$. The [rational check](analysis/join_barrier.py) uses the atanh expansion through degree 79 with geometric tail and proves the following lower bounds using $n\ell\ge19\cdot199/400$.
$$
 \frac{\mathcal V'}{\lambda Q m/J}
 \ge \frac35[I_1+(n\ell-1)I_2]-\frac43
 \ge\min\{881/48000,\ 114193/60000000\}>0.
$$
For $n\ge22$ even the weaker condition $\eta\ge0$ suffices for failure, by retaining only $n\ell I_2$. See [the output](analysis/join_barrier.txt).

The state obeys the elementary history condition $k^n\le y(1+\lambda)^{n-1}$ since $k=14/5$ and $(14/5)^{19}<4^{18}$. It also has $k>ay$. This proves a strict obstruction to extending the pointwise sign test under those conditions alone. The current low test for $D>x$ normally starts its history exclusion when a lower bound on $D$ reaches one. At this state the unrelaxed instantaneous coefficient $A=T/a-1/(\lambda X)$ already has $(1-x)A>1$. Hence $A/[(A-1)/x]<1$. The simple history trigger fails precisely where one would want to use it.

**Implication.** A proof for all $n$ by this route needs further restrictions on actual past histories or a different energy at and below the join. The same family with $\gamma=1/(200n)$ also approaches the simultaneous small-parameter regime. Individual numerical failure to cover a box would be weaker evidence than this strict analytic obstruction.

## Relaxed profiles and the role of the past

The one-fourteenth proof needs only $\eta\ge0$, as a decrease in $c$ is permissible while $F$ increases. A stronger obstruction to this wider class comes from changing $\lambda$ to $5/2$. Then $0<h\le3/2$ and the constant term in the normalized derivative is $-1-1/\lambda=-7/5$. Therefore for $n\ge21$,
$$
 \frac{\mathcal V'}{\lambda Qm/J}\ge
 \frac35\cdot21\cdot\frac{199}{400}\cdot\frac{225}{1000}-\frac75
 =\frac{833}{80000}>0.
$$
Here $k=5/2$ and $(5/2)^{21}<(7/2)^{20}$. The elementary history condition again holds. A [separate check](review/join.py) bounds the integrals by rational rectangle sums.

For $\gamma=1/(200n)$ a [stronger necessary condition](high/PAST.md) in fact rules out both examples on a compact positive trajectory. Its proof uses the entire weighted integral of $y$ over the past, without imposing the earlier trigger on $D$. The exclusion extends to the region $0<x\le2/5$, $1\le y\le z$ under the conditions in that note. The argument does not exclude every state of either instantaneous sign failure family when $0<\gamma\le1/200$.


## Two tests that the necessary history inequality cannot settle

A further obstruction applies to **any finite left slope**, even negative. Fix $n\ge600$, $a=b=1/n$, $\lambda=1$, $p=0$, $\beta=1/2$ and $0<\gamma\le1/200$. Let $0<g=g(1)\le1$. Suppose $F$ is positive and continuously differentiable up to the join from the left, with $\eta=F'(1-)/F(1)$ unrestricted. Use the same low energy as above with a correction confined to $y\ge1$ and zero at one. The normalized drift from the low formula, in the limit $y\uparrow1$, is
$$
 (1-P)\left[\eta(I_1-I_2)+n\ell I_2-1/X\right]-1
 -\frac{xJ}{X^2}\frac{(1-D)(1-z^\gamma)}{\gamma D},\qquad J=1+Xg .
$$
This follows from (1) of [the main calculation](strip/FOURTEENTH.md) replacing 14 by $n$. The following tests use the same parameters and the same profile.

* **State A.** Let $X=20/n$, $z=1$. Here $P=x$, $I_2\ge x/(2J)\ge9/22$, and $I_1-I_2\le JXg/3$ since $x/(1-Xv)\le1$. Nonpositive drift requires $\eta(I_1-I_2)+n\ell I_2\le 2/X=n/10$. But $\ell I_2-1/10\ge(199/400)(9/22)-1/10>1/10$. Therefore $\eta<0$ and $-\eta g>3n^2/220$.
* **State B.** Let $X=1/4$, $z=1/4$. Here $D=5/8$, $P=6/5$, $I_2\le1/2$ by its transformed integral, and $I_1-I_2\ge xXg/(3J)\ge g/20$. The last cost in the displayed formula has magnitude at most $15(3/5)\log4<27/2$. The condition forced by State A makes the drift at B strictly greater than
$$
 \frac15\left(4+\frac{3n^2}{4400}-\frac n4\right)-1-\frac{27}2>0 .
$$
This quadratic is increasing and positive for $n\ge600$. If the drift at A is already positive, B is unnecessary.

For both states $k\le5/4$, so $k^n<2^{n-1}$, and $c=k-1/n>1$. As $x\ge3/4$, we have $\log(1+\theta c/x)\le\log(8/3)<1$ for **every** $0<\theta<1$. The right side of [the necessary history inequality](high/PAST.md) is therefore above one. Its left side is at most $D\le1$ whenever defined. All these tests persist for $y<1$ sufficiently close to one. So does a strict positive low derivative, which avoids any issue about the entering or leaving side of the join. The actual $y$ derivative at B points upward.

For a simpler example with $\eta\ge0$, keep $X=1/10$ and $z=1$. Starting at $n=100$, the normalized drift is at least $31/880>0$ by the same $I_2$ bound. This state also passes the two necessary conditions. [Rational calculations](analysis/two_states.py) · [Output](analysis/two_states.txt)

The conclusion is limited. Even the new single necessary inequality together with elementary support cannot give the desired pointwise sign everywhere for this profile family. Further restrictions on histories could exclude these states. An alternative is to change the energy below one or prove an integrated decrease. None of these examples establishes a counterexample to global convergence.

