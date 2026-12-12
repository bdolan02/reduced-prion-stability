# Two larger regions for the endemic equilibrium

**Theorem.** In [the positive autonomous problem](NOTE.md) with $R_0>1$, write $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)$. If $a\ge1/10$, either of the following is sufficient for Lyapunov stability and attraction of every positive solution.

| Range of $\gamma$ | Range of $\beta$ |
| --- | --- |
| $\gamma\ge1/10$ | $0\le\beta\le7/10$ |
| $\gamma\ge1/2$ | $0\le\beta<1$ |

Both rows permit every $p\ge0$ and $b>0$. The [two-sevenths result](SECANT.md) separately permits all $\gamma>0$ and $0\le\beta<1$ if $a\ge2/7$.

The [one-tenth theorem](TENTH.md) subsequently removed the restriction on $\beta$ in the first row. The proof below extends [the joint theorem](CURVED.md). It uses the same normalized equations and compact positive omega-limit set. Take $a<1$, $p+\gamma<1$, $\beta>0$ by the earlier cases. We give the changes in full, including the estimates that allow a larger saturation range. This is a computer-assisted written proof.

## 1. Retain more of the negative term

With $X=1-x$, $t=y^{1/10}$, $c=39/10$, $M(t)=\sum_{i=0}^9t^i$, use the energy in [CURVED, Section 1](CURVED.md) with
$$
 g(y)=ct\,m(y)/(10\gamma)\qquad\text{for all }y>0 .
$$
For $t<1/2$ this replaces the constant extension. The comparison $g\le ct/M(t)$ still holds below one, and $t/M(t)$ increases up to $1/2$ since $tM'(t)/M(t)\le1$ there. Thus $0<g\le1$ when $y\le1$. The second formula in CURVED (2) now holds everywhere on $x<1$. In particular $T\ge0$, and $T\le1/10$ for $t<1/2$ since $\ell\le1/10$ there.

For $D\le x<1$ use the argument of CURVED up to (3). As before, only $y<z<1$ remains. Write $\lambda=a/b$, $\Delta=1-D$, $Q=X^2/x$ and
$$
 C_0=\frac{1+\lambda-\lambda xg}{1+\lambda Xg},\qquad
 H(s)=\frac{1+\lambda s}{1+\lambda s+\lambda(1-s)(1-g)},\qquad
 f(s)=(1-\sqrt{1-s})^2 .
$$
Here $H$ is a scalar factor used in this section, distinct from the kernel of the integral. By completing the square,
$$
 X\Delta-C_0 DQ\le (X+x/C_0) f(\Delta)
 =H(X) f(\Delta)\le H(\Delta)f(\Delta). \tag{1}
$$
The difference in the first comparison is $[(x/C_0)(1-\sqrt D)-X\sqrt D]^2/(x/C_0)$. The last step uses $X\le\Delta$ and monotonicity in $s$.

## 2. The first row when $D\le x<1$

Write $u=z^{1/10}$, $v=z^{1-p}$, $P=1-D_1=\beta(1-v)$ and $q=D/D_1$. As in [CURVED, Section 2](CURVED.md), at fixed $y,z,v$ the expression
$$
 R/m(y)=(1-q)(1-y)+qP(1-z^\gamma)/m(y)
$$
is affine in $\Delta$ with slope at least $1-y$. For $P\le s\le\Delta\le(7/10)(1-y)$ we have
$$
 H'(s)=H(s)(1-H(s))\left(\frac{\lambda}{1+\lambda s}+\frac1{1-s}\right)
 \le \frac{1-H(s)}{s(1-s)} .
$$
Both $f'(s)$ and $f(s)/(s(1-s))$ are strictly below $1-y$. In fact these two ratios have numerator $s$ and denominators $\sqrt{1-s}(1+\sqrt{1-s})$ and $(1-s)(1+\sqrt{1-s})^2$, each larger than $7/10$ since $\sqrt{3/10}>27/50$. Thus $(Hf)'<1-y$.

It suffices to compare at $\Delta=P$. There $(1-z^\gamma)/m(y)\ge(1-u)M(t)$ as in CURVED. Put $P_0=(7/10)(1-u^{10})\ge P$. As $H(s)f(s)/s=H(s)s/(1+\sqrt{1-s})^2$ increases, it suffices to have
$$
 M(t)>\frac{(7/10) M(u) H(P_0)}{(1+\sqrt{1-P_0})^2}. \tag{2}
$$
The [rational checker](curved_lower.py) proves (2) as follows.

* For $t\ge1/2$ use $M(1/2)$ and $H\le1$.
* For $t\le1/2$, $\lambda\le4$, use $H\le1$ and restrict $u\le2/5+(129/100)t$. Indeed at a maximum $Y$ of $y$ one has $x=D\ge1-\beta$. The history identity $1+\lambda(1-x)\ge ay$ gives $Y\le38<(36/25)^{10}$. By the exponential average in CURVED, $u\le t(1+\log((36/25)/t))$. Its tangent at $t=2/5$ gives the required inequality because $\log(18/5)<129/100$ by the exponential series.
* For $t\le1/2$, $\lambda\ge4$, use $\lambda=4$ and $g=ct/M(t)$ to bound $H$ from above. It decreases with $\lambda$ and increases with $g$.

The initial intervals for $u$ and $t$ in the last two checks are $[0,1]$ and $[0,1/2]$. On a rectangle $[t_0,t_1]\times[u_0,u_1]$, use $M(t_0)$, $M(u_1)$, $P_0(u_0)$ and the upper estimate on $g$ at $t_1$. The first check just fixes $t=1/2$ in this comparison. Write $D_0=1-P_0(u_0)$, and $K$ for the upper bound on the numerator on the right of (2) divided by $M(t_0)$, minus $1+D_0$. The test is $K\le0$ or $K^2<4D_0$. Bisection with both endpoints retained yields [463 leaves](curved_lower.txt), including elementary exclusions.

## 3. The second row when $D\le x<1$

Here $y<z<1$ implies $m(y)\le1$ and $z^\gamma\le\sqrt z\le\sqrt{D_1}$. Also $y\le D$ and $D_1<1$. Therefore
$$
 R/m(y)>(1-q)(1-D)+q(1-\sqrt{D_1})^2\ge(1-\sqrt D)^2 .
$$
The strict comparison uses $1-D_1>1-\sqrt{D_1}$. The difference in the last comparison equals $\sqrt D(1-\sqrt q)[2-\sqrt D(1+\sqrt q)]\ge0$. This proves the needed sign for all positive saturation below one.

## 4. The common argument for $D>x$, $x<1$

Use [CURVED, Sections 3–4](CURVED.md) through (5). For $t<1/2$ the bound on $T$ in Section 1 suffices. For the remaining calculation substitute the constants below in the definitions of $A,E$ and the upper endpoint of the finite check.

| Case | $k$ in $E=ct/(kwX)$ | Cap on $b_0$ in $A$ | Endpoint | Boxes |
| --- | ---: | ---: | ---: | ---: |
| Earlier joint theorem | 5 | 8 | 26 | 4,783 |
| First row | 7 | 8 | 40 | 82,841 |
| Second row | 10 | 4 | 40 | 1,226 |

Here $k$ is local to this table and $w=\lambda Xg/(1+\lambda Xg)$. In the second row $\ell\le1-\gamma\le1/2$ by the integral representation of $m$, so $10\ell-1\le4$. This justifies replacing $b_0$ by $\min(b_0,4)$ in the upper bound on $T/a$. All other comparisons through CURVED (6) hold with the following new estimates for $r=1/D_1<1$.

* In the first row $z^{1-p}\ge1+10(1/r-1)/7$. At $s=1-r$ the derivative of $\log((1+3s/7)/(1-s))$ is $(10/7)/[(1+3s/7)(1-s)]\ge10/7$. Hence $\log z\ge10(1-r)/7$.
* In the second row $z^{1-p}\ge1/r$, so $\log z\ge1-r$.

As $(z^\gamma-1)/\gamma\ge\log z$, this gives exactly the two required values of $E$. Beyond the endpoint $t=40$ and when $A>1$, use $F(C,E)\ge ct/k$ as in CURVED. This exceeds $81/4$ in the first row and $25/4$ in the second. In these rows $A\le9\sqrt x$ and $A\le5\sqrt x$, respectively. Completing the square proves CURVED (7) there.

For the compact part, [the integer calculation](curved.py) and [the rational replay](curved_replay.py) use the same three cases in table order. Their [integer results](curved.txt) and [rational results](curved_replay.txt) agree on the count for each interval. Run all three scripts with ordinary Python 3 and assertions enabled.

```sh
python3 -I -B curved_lower.py
python3 -I -B curved.py
python3 -I -B curved_replay.py
```

This proves the strict derivative estimates on $x<1$. The energy on $x\ge1$ is unchanged, so [SECANT, Section 6](SECANT.md#6-conclusion-and-verification) gives the stated stability and convergence. Neither row has been formalized in Lean. The unrestricted question remains open.
