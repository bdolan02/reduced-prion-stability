# Extending the quadratic argument to saturation through five sixths

**Theorem.** In the setting of the [integrated potential](INTEGRATED.md), the conclusion holds throughout
$$
 \boxed{\quad 1/2\le a/b\le1,\qquad 0<\beta\le5/6,\qquad
 b>0,\qquad 0<\gamma\le b/200,\qquad p\ge0.\quad}
$$
This strengthens the bound on saturation. For example it proves convergence when $a=b/2$ and $\gamma=b/200$ with any such saturation. As in the previous proof, we may suppose $0<b\le1/6$ and $0\le p<1$ by the prior results. We use the same notation and energy as in (3), with $\kappa=1/16$. The following estimates replace those that used $\beta\le1/2$.

## 1. Maximum of the filtered coordinate

We adapt the maximum-interval estimate of the companion argument for all saturations. Put $S=x+by$, so $S\le3$ still holds and $y\le M=3/b$. If the maximum $Z=z(0)$ on the compact limit set exceeds $1.003$, take any interval $[-l,0]$ on which $z\ge1.003$. The average of $y^\gamma$ is at least one by integration of the equation for $z^\gamma$ and maximality at zero. Jensen gives the same for $y^p$ if $p\ge\gamma$. Otherwise use $y^p\ge M^{-\gamma}y^\gamma$. Integrating $x\ge P(\alpha+\beta y^p)$ with $P=1+s'$ yields
$$
 \int_{-l}^0 x\,dt\ge(1-\gamma\log M)l-M .
$$
Indeed the primitive $\int_1^y(\alpha+\beta q^p)dq/q$ is nonnegative at the final $y=Z$ and at most $M$ at entry. Use $z'\le\gamma(y-z)$ and the integral of $S'$ to obtain
$$
 Z-z(-l)\le\sigma\,[b(\lambda\gamma\log M-.003)l+\lambda b M+3] .
$$
Here $\gamma\log M\le.005\cdot.49<.003$ and $\sigma\le.005$. An interval reaching indefinitely far into the past is impossible, since eventually the right side would be negative. The first past contact with $1.003$ therefore proves
$$
 z\le1.033,\qquad w\le.033 .
$$
This step uses only $0<\beta<1$.

While $y\le1/4$ we have $D\le1.033$. The same excursion estimate as for [the quadratic proof](QUADRATIC.md#1-bounds-independent-of-the-size-of-the-rates), this time for duration $1.2/b$, gives
$$
 S\ge(1+3/(4\lambda))(1-e^{-1.2\lambda})>1.12.
$$
As before the minimum is at one of the two endpoints. Hence $x\ge S-b/4>D$ for the rest of the excursion. Thus $bs_-\le1.2+b\log4<1.45$. Also $bs_+\le.49$, and (2) of [the integrated proof](INTEGRATED.md) still follows. The maximum argument for $D\le3.5$ is unchanged except that $d\le(5/6)1.033 e^{ps}$, still giving $ps>1$ when $d>2.5$.

## 2. Dissipation and negative log ratio

In (3) the cost of the first two terms after completing the square is bounded by
$$
 \frac{\kappa^2}{4}\frac{L}{L-\kappa}
 \left[b(1+6y)s^2+p s^2 d/D\right].
$$
Here $D\ge1/6$, $L\ge1/12+y$, and $p s^2 d/D\le5.17 A$ for $s<0$ by $d/D\le5.17 e^{-p|s|}$. For $s\ge0$ use $p s^2 d/D\le A$.

* If $s\le-1$, then $L/(L-\kappa)\le4$ and $1+6y\le3.21$. The cost is at most $\kappa^2[3.21(1/6+1.45)+5.17]A\le.041 A$.
* If $-1<s<0$, then $L/(L-\kappa)\le1.17$ and $s^2\le2A$. The cost is at most $.009 A$.
* If $s\ge0$, then $L/(L-\kappa)\le16/15$ and $s(1+6y)/(y-1)\le 7+6s$. The cost is at most $.0055 A$.

Consequently at least $.021 A+\beta B/32$ of normalized dissipation remains for $s<0$, and at least $.057 A+\beta B/32$ for $s\ge0$.

For both signs of $r$, $R\le.001 T$ as before. If $w>0$ use $D_0-1\le .033\rho\beta$. For $r<0$, $q=-r\le4$, use $\rho q^2\le10A+2B$. If $q>4$ use $A>.85 q$ and $\gamma q<.02$. For $r\ge0$ and $w>0$ use $r^2\le A$. For $w\le0$ the term is nonpositive.

For $r<0$, keep (4) from [the integrated proof](INTEGRATED.md). When $w\le0$, $d_w+d\le2\beta$, so the bracket is at most $\kappa p|w|$ directly, giving $I_K+I_h\le.001 A$. If $w>0$, $d_w\ge\beta$, so $1+d_w+d-2\beta\ge0$ and we may increase $\lambda$ to one. Using $u=pq$ and $\kappa/\beta\ge.075$, the bracket is at most
$$
 \beta[z-2+(z-.075)e^{-u}]\le\beta(2z-2.075)e^{-u}<0 .
$$
Thus $I_K+I_h\le0$ here. In the estimate of $I_e$ use $z\le1.033$ in place of $1.51$. In particular, for $s<0<w$,
$$
 q(z-y)\le1.033 A+2.033 w(1-y)+1.033w^2\le2.05(A+w^2) .
$$
The other two cases use $q(z-y)\le A$ if $w\le0$ and $q(z-y)\le1.033w^2$ if $0\le s<w$. In all cases $I_e\le.011 T$, giving $R+I\le.013 T$.

## 3. Nonnegative log ratio

Suppose $s\ge w$. Now $d_t\le\beta e^t$ and
$$
 e^t+K_t\le e^t+\tfrac53(e^t-1)_++\kappa p t_- .
$$
We sharpen the estimate of the first two terms by using the growth of $d_t$ in $t$. When $s>0$,
$$
 \int_w^s d_t e^t\,dt\le d\min\big(y-z,\ y/(1+p)\big).
$$
The combined contribution of $e^t$ and $2\lambda(D_t-1)$ is at most
$$
 1.02\sigma\rho r d\,[y-z+\tfrac53\mathbf1_{s>0}(y-1-s)] . \tag{6a}
$$
For $s\ge1$ improve this by using
$$
 D_t-1\le\beta[p(e^t-1)+\rho(z-1)]
$$
by the weighted arithmetic-geometric mean inequality. After integration the bound becomes
$$
 1.02\sigma\rho r d\left[\frac{1+(5/3)p}{1+p}y+.055s\right].
$$
Here the term involving $z-1$ needs attention only for $w>0$, where $r\le s$ and $z-1\le.033$. Since $\rho r d\le 3.5s+\beta/e\le3.81s$ and $y/(y-1)\le1.6$, the last bound is at most $.043 A$.

When $0\le s\le1$ and $w\ge0$, the bracket in (6a) is at most $2.92s$, using $y-z\le1.72s$ and $y-1-s\le .72s$. As $d\le2.72\beta$, (6a) is at most $.034 A$. When $0\le s\le1$ and $u=-w>0$, the bracket is at most $2.92s+u$. Now $d\le\beta e^p e^{-\rho u}$, and
$$
 \rho e^p\le1,\qquad \sqrt\rho e^p\le\sqrt{e/2}<1.17,
 \qquad \rho u^2 e^{-\rho u}\le B .
$$
The first two inequalities follow by maximizing in $p$. Hence
$$
 \rho e^{p-\rho u}(s+u)(2.92s+u)
 \le2.92 A+3.92\cdot1.17\sqrt{AB}+2.72 B
 \le5.79 A+4.56 B ,
$$
using $2\sqrt{AB}\le1.25 A+.8 B$. This gives (6a) at most $.025 A+.024\beta B$. For $s<0$ we retain the bound $.006\beta B$.

The $\kappa p t_-$ cost stays below $.001 T$ as before. For $I_h$, the same integral bounds apply. The two estimates for their last factors now read
$$
 \rho^2r^3d\le23 A+36\beta B\quad(p\le1/2),\qquad
 (\rho r)^2d\le7 A+6\beta B .
$$
Indeed the $s\ge1,d\ge\beta$ case is unchanged, while for $s\ge1,d<\beta$ the cubic bound is at most $8\beta(2+1.4)A\le23A$ and the square bound is at most $4\beta A$. For $s<1$ they are bounded by $12\beta(A+3B)$ and $6\beta(A+B)$ respectively. Thus $I_h\le.004T$.

For $s\ge0$, adding the costs gives $R+I\le.049 A+.030\beta B$. For $s<0$ the bound is $.012T$. In all cases
$$
 V'\le -b^2 T/1000 .
$$
The same equality and compactness argument as for [the integrated potential](INTEGRATED.md#5-conclusion-and-scope) proves the result.

Run `python3 -I -B extended.py` with `quadratic.py` in the same directory.

[Exact additional constant checks](extended.py) · [Output](extended.txt). This is an AI-assisted argument for the autonomous equations. It does not settle the unrestricted question and has no Lean certificate.
