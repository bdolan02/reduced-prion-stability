# An explicit polynomial condition in the coupling alone

13 December 2026 · AI-assisted mathematical argument for review

**Theorem.** In the positive autonomous equations of [Pierre Gabriel (2015)](https://arxiv.org/abs/1406.1807), with $R_0>1$ and [the usual normalization](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/NOTE.md), the endemic equilibrium is Lyapunov stable and attracts every positive solution if
$$
 \boxed{0<\gamma\le 10^{-7} b^4.}
$$
Here $a>0$, $b>0$, $p\ge0$, $0\le\beta<1$ are arbitrary. This makes the width in [the small-exponent theorem](SMALL_EXPONENT.md) explicit even when both $a$ and $b$ tend to zero. It is a sufficient condition with conservative constants.

Use the preliminary cases and [large-coupling bound](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/DIVIDED.md) to reduce to $0<a,b\le1$, $0<\gamma<1-p\le1$ and $0<\beta<1$. Write $d=1-p$, $D(q,z)=1-\beta+\beta q^p z^d$, $D=D(y,z)$, $P=x/D$, $A=a+b$, $S=x+by$. On any complete trajectory in a compact positive omega-limit set $K$,
$$
 x'=a(1-x)+b(1-yP),\qquad (\log y)'=P-1,\qquad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma),\qquad S'=A-ax-by .
$$
The [positive orbit and local stability facts](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/FILTERS.md) allow us to work exclusively on $K$.

## 1. An average at the maximum of z

Put $X_m=\max(1,\max_K x)$, $M=\max(1,\max_K y)$ and $Z=\max(1,\max_K z)$. Initially $X_m\le101$. Indeed if $a\ge b/100$ this follows from $X_m\le1+b/a$. Otherwise $a,\gamma\le b/100$, and [the first comparison in Section 1](SMALL_EXPONENT.md#1-bounds-from-an-average-and-an-excursion) with $B=b$ gives $X_m\le100$. That comparison uses no unspecified small width. At a maximum of $S$ we have $S=(1-a)x+A\le X_m+b$, hence $S\le102$, $Z\le M\le102/b$.

We claim $Z\le1+b/4$. Suppose instead that $z(0)=Z>1+b/4$ on a complete trajectory in $K$. Then $y(0)=Z$. For $0<s\le T=4096/b^3$, use a bar for the average over $[-s,0]$. As long as $z\ge1$ throughout this interval, the filter equation gives
$$
 \overline{y^\gamma}=\overline{z^\gamma}+\frac{Z^\gamma-z(-s)^\gamma}{\gamma s}
 \ge\overline{z^\gamma}\ge1.
$$
For $p\ge\gamma$, Jensen gives $\overline{y^p}\ge1$. For $p<\gamma$ use $y^p\ge M^{-\gamma}y^\gamma$. Since $P>0$ and $z\ge1$, we have $x\ge P(1-\beta+\beta y^p)$. The primitive
$$
 J(v)=\int_1^v(1-\beta+\beta q^p)\,\frac{dq}{q}
$$
has $J(y(0))\ge0$ and $J(y(-s))\le M$, because $p\le1$. Using $P=1+(\log y)'$ now gives
$$
 \overline x\ge M^{-\gamma}-M/s\ge 1-\gamma\log M-M/s .
$$
Thus integration of $S'$ gives the key estimate
$$
 \int_{-s}^0 y\,dt\le(1+\gamma\log M/b)s+(M+102)/b . \tag{1}
$$
The bound $z'\le\gamma(y-z)$ follows by concavity. Hence
$$
 Z-z(-s)\le\gamma\left[(1+\gamma\log M/b)T+(M+102)/b\right]<b/8 .
$$
Indeed $\gamma\log M/b\le102\cdot10^{-7}b^2$ and $(M+102)/b\le204/b^2$. This prevents any first contact with $z=1$ up to lag $T$. It even gives $z>1+b/8$ throughout. At $s=T$ the average of $y^\gamma$ and Jensen imply $\bar y>1+b/8$, whereas (1) gives $\bar y\le1+102\cdot10^{-7}b^2+204b/4096<1+b/8$. This proves the claim.

## 2. Bounds in logarithmic coordinates

When $y\le1/4$, the variable $V=S-b/4\le x$ satisfies $V'\ge a(1-V)+3b/4\ge b/4$ while $V\le1+b/2$. From entry at $y=1/4$ it reaches $1+b/2$ within $6/b$ units if the excursion persists, and stays above that level. Then $x>D$ because $D\le1+b/4$. An excursion extending indefinitely into the past satisfies the same comparison from arbitrarily early times by boundedness. A minimum below $1/4$ thus occurs within $6/b$ of an entry. Since $(\log y)'\ge-1$ and $y=z$ at a minimum of $z$,
$$
 \min_K y,\ \min_K z\ge \tfrac14 e^{-6/b}.
$$
For $x>2Z$, $(x-b\log y)'<0$ by $(1+y)P\ge x/Z>2$. Comparing the maximum of this expression with its value at maximal $x$ gives
$$
 X_m\le 2Z+6+b\log(4M)\le5/2+6+\log408<16 .
$$
Here $b\log(408/b)$ increases up to one. The bounds imply $|\log(y/z)|\le 6/b+\log(408/b)\le13/b$.

## 3. A normalized frozen energy

Use $\ell=\log z$. For each $0<z\le1+b/4$ let $Y$ be the unique root of
$$
 aD(Y,z)+bY=A,\qquad X=D(Y,z).
$$
We have $1/2<Y\le A/b\le2/b$, because $D(1/2,z)\le1+b/4$ and $a\le1$. At $z=1$ we have $Y=X=1$. Increasing $z$ decreases $Y$ weakly and increases $X$ weakly. Hence $0<X\le5/4$ using $Y\le1$ for $z\ge1$. This interval includes every intermediate value between the current $z$ and one. Implicit differentiation gives
$$
 0\le X_\ell=\frac{bD_\ell(Y,z)}{b+aD_y(Y,z)}\le X,\qquad Y_\ell=-aX_\ell/b .
$$

Put $U=x/X$, $u=(U-1)/\sqrt U$, $\xi=x-X$, $\zeta=y-Y$, $n=\xi+b\zeta$, $R=(u^2+n^2)^{1/2}$. Thus $|\xi|\le\sqrt{20}|u|$ and $|\zeta|\le6R/b$. Use the energy from [the frozen calculation](SMALL_EXPONENT.md#2-restoring-the-slow-variable) with a specified quadratic correction,
$$
 E=X(U-1-\log U)+b\int_Y^y\left(q-\frac{Y D(q,z)}X\right)\frac{dq}{q}
       +\frac A{40}n^2 .
$$
With $\ell$ fixed, the first two terms have derivative
$$
 -A u^2-bY(D_f-1)(y/(YD_f)-1)\le-A u^2,\qquad D_f=D(y,z)/X .
$$
Monotonicity of $D(q,z)$ and $q/D(q,z)$ gives the sign. Also $n'=-n+(1-a)\xi$ at fixed $\ell$, so $(n^2)'\le-n^2+\xi^2$. Hence
$$
 E'_{\rm fixed}\le-AR^2/40 . \tag{2}
$$

The key point is that the $\ell$ derivative can be estimated without dividing by the exponentially small lower state bound. Let $r=\log(y/Y)$. We have
$$
 |r|\le (20/b)|\zeta|\le 120R/b^2 . \tag{3}
$$
For $y\ge Y$ use $\log(y/Y)\le(y-Y)/Y$. For $y<Y$ write $v=\log(Y/y)\le6/b+\log(8/b)\le9/b$ and use $v/(1-e^{-v})\le1+v$.

The derivative of the first term of $E$ is $-X_\ell\log U$ with absolute value at most $(5/4)|u|$, because $|\log U|\le |u|$. The lower endpoint term of the integral vanishes. At fixed $q$ the logarithmic derivative in $\ell$ of $Y D(q,z)/X$ has absolute value at most $|Y_\ell|/Y+1$. Indeed $D_\ell/D,X_\ell/X\in[0,1]$. Also $Y D(q,z)/X\le\max(Y,q)$ by monotonicity. The absolute derivative of the integral including its factor $b$ is therefore bounded by
$$
 b\left[(|Y_\ell|+Y)|r|+(|Y_\ell|/Y+1)|\zeta|\right]
 \le b\left[\frac{9A}{4b}\frac{20}{b}+\frac{7A}{2b}\right]|\zeta|
 \le 291 A R/b^2 .
$$
Here $|Y_\ell|\le5a/(4b)$. Finally $|n_\ell|=(1-a)X_\ell\le5/4$. Since $b\le A\le2$ and $b\le1$, these bounds imply
$$
 |E_\ell|\le 300 A R/b^2 . \tag{4}
$$

## 4. Restoring the filter

Write $v=\ell-\log Y(e^\ell)$, using $Y$ as a function of $z$. The variable $v$ has the sign of $\ell$, vanishing only at zero. Add a slow energy with derivative adapted to this graph,
$$
 \mathcal H=E+\frac{5A}{2}\int_0^\ell \big[s-\log Y(e^s)\big]\,ds .
$$
We have $\ell'=\gamma k(r-v)$ where $k=\int_0^1\exp(t\gamma\log(y/z))\,dt\in[1/2,2]$ by Section 2. Equations (2)–(4) give
$$
 \mathcal H'\le-\frac{A}{40}R^2+
 \gamma k A\left[36000 R^2/b^4+600R|v|/b^2-\tfrac52v^2\right]
 \le A\left(-\frac1{40}+72000\gamma k/b^4\right)R^2 .
$$
The last inequality completes the square. For $\gamma\le b^4/10^7$ the coefficient in parentheses is at most $-53/5000$, by the [rational check](review/polynomial_exact.py). When $R=0$ and $v\ne0$ use the first bound for strict decrease. At $R=v=0$ we have $x=y=z=1$.

A minimum of $\mathcal H$ on $K$ must therefore be the endemic equilibrium. Local asymptotic stability completes the proof. Only the autonomous limit and positive initial conditions are covered. No claim of sharpness or priority is made.

