# A mixed energy weighted by $z$

**Result.** In the [normalized autonomous system](NOTE.md), the positive equilibrium is Lyapunov stable and attracts every positive forward solution when

$$
a=\frac{1}{10},\qquad b\ge\frac{1}{20},\qquad
\alpha=\beta=\frac12,\qquad \gamma=\frac{1}{100},\qquad p\ge0 .
$$

This includes $b=1/20$ and $p=0$. The [high-power theorem](Global.lean) covers $p\ge1$. The argument below treats $0\le p<1$, with the scalar estimates extended to $p=1$ to close the last interval. All finite decimals denote exact rationals.

This is a written proof with a computer-assisted inequality. The two Python scripts check the scalar estimates and a covering of the relevant parameter boxes. The orbit bounds, differentiation and convergence arguments are analytical. The combined result has no Lean verification here. The general stability question for lower rate ratios remains open.

## Bounds on complete orbits

Use [positive orbit bounds and local stability](FILTERS.md). The omega-limit set $K$ of a positive trajectory is compact in the positive orthant. Through every point of $K$ there is a complete trajectory that stays in $K$. Work on such trajectories and write

$$
r=y^p z^{1-p},\quad D=(1+r)/2,\quad P=x/D,\quad
Y=y-1,\quad Z=z-1,\quad q=100\big((y/z)^{1/100}-1\big).
$$

The equations in normalized time are

$$
x'=a(1-x)+b(1-yP),\qquad (\log y)'=P-1,\qquad z'=zq/100.
$$

Put $B=2b\ge0.1$ and $\lambda=9B\ge0.9$, where $\lambda$ is a coefficient local to this argument. For $N=x+by$ define the linear filter

$$
F(t)=\int_0^\infty a e^{-as}Y(t-s)\,ds.
$$

Solving $N'=a+b-aN-b(1-a)y$ on a bounded complete trajectory gives

$$
2(x-1)=-BY-\lambda F,\qquad F'=a(Y-F),\qquad
(1+r)(\log y)'=-BY-\lambda F-(r-1).
$$

In particular $F$ is a continuous function of the state on $K$.

At a maximum of $N$ on $K$, $N'=0$ gives $N\le1+b/a$. At a maximum of $y$, $x=D\ge1/2$, so $y\le10+1/(2b)\le20$.

To bound $z$, use the last estimate in [the Hölder comparison](HOLDER.md). Let $\langle g\rangle=\int_0^\infty\gamma e^{-\gamma s}g(t-s)\,ds$. Since $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$, we have $z^\gamma=\langle y^\gamma\rangle$. At a maximum of $z$ on $K$, $y=z$ and Jensen's inequalities give $\langle y\rangle\ge z$ and $\langle\log y\rangle\le\log z$. Hence

$$
\langle P-1\rangle=\gamma(\log z-\langle\log y\rangle)\ge0,
\qquad \langle x\rangle=\langle DP\rangle\ge1/2.
$$

Averaging the sum equation by parts yields

$$
a+b=\gamma N+(a-\gamma)\langle x\rangle+b(1-\gamma)\langle y\rangle
\ge (a-\gamma)/2+bz.
$$

It follows that $z\le1+0.055/b\le2.1$.

### Excursions below a threshold

While $y\le h$ with $0<h\le1/5$, the quantity $V=N-bh$ satisfies $x\ge V$ and

$$
V'=a(1-V)+b[1-ah-(1-a)y]\ge a(1-V)+b(1-h)\ge a(1.4-V).
$$

An excursion extending to the infinite past would give $x\ge1.4$ and $z\le h$ throughout it by scalar comparison and the filter for $z^\gamma$. Then $(\log y)'$ would be uniformly positive, contradicting compactness inside the orthant. Thus every excursion has a finite entrance with $V=x>0$. At elapsed time $t$ we have $x\ge1.4(1-e^{-t/10})$.

* For $h=1/5$, initially $D\le1.55$. While $z\ge1.8$, $(\log z)'\le9^{-1/100}-1<-0.02$. If the excursion lasts eight time units, then $z\le1.8$ by that time since $2.1e^{-0.16}<1.8$. The bound persists and gives $D\le1.4$. Thus $1-P$ is bounded above by $e^{-t/10}$ plus an extra $0.15/1.55$ during the first eight units. The total decrease of $\log y$ is at most $10+8(0.15/1.55)$, so $\log y\ge-13$.
* For $p\ge1/2$, take $h=1/8$. Then $r\le\max(y,\sqrt{yz})\le\sqrt{2.1/8}<0.6$, hence $D\le0.8$. Integrating the positive part of $1-1.75(1-e^{-t/10})$ bounds the decrease by $10[1-(3/4)\log(7/3)]<3.775$, since $\log(7/3)>0.83$. Thus $\log y\ge-6$.

The same lower bounds hold for $\log z$ by the filter identity. The log coordinates $u=\log y$ and $v=\log z$ therefore lie in $[-13,3]\times[-13,3/4]$ for all $p$ under consideration, and in $[-6,3]\times[-6,3/4]$ for $p\ge1/2$.

## Reducing the derivative to two coordinates

The [two-filter energy](JOINT.md) uses a quadratic term in the signed filter. Aranduil's [Left to Solve desk note 2052](https://lefttosolve.com/api/desk/board?problem=prion-general-incidence-global-stability) studies a constant quadratic weight and inspired the square completion here. We include a signed product of $Z$ and $F$ and multiply the entire bracket by $z$. Differentiating this weight contributes a favorable term when $y<z$.

Choose $\rho=0.7$ for $0\le p\le1/2$ and $\rho=0.5$ for $1/2<p\le1$. Define

$$
L(y)=y-1-\log y,\qquad G_p(y)=\int_1^y t^p(t-1)\,\frac{dt}{t},
\qquad k(z)=0.085+0.26z,\qquad \Phi'(z)=100k(z)Z .
$$

Take $\Phi(1)=0$ and set

$$
U=z\left[L(y)+z^{1-p}G_p(y)+\frac{\lambda}{2a}F^2+\frac{\rho}{a}ZF\right]+\Phi(z).
$$

The derivative of the first two terms inside the brackets with respect to $\log y$ at fixed $z$ equals $(1+r)Y$. Using $F'=a(Y-F)$ and $(zZ)'/z=(2z-1)q/100$, the two $\lambda FY$ terms cancel and we obtain

$$
\begin{aligned}
-U'/z={}&BY^2+(r-1-\rho Z)Y-k(z)Zq\\
&-\frac q{100}\left[L(y)+(2-p)z^{1-p}G_p(y)\right]\\
&+\lambda(1-q/20)F^2+\rho[Z-0.1q(2z-1)]F .
\end{aligned}
$$

Since $u-v\le16$, we have $q\le100(e^{0.16}-1)<20$. The coefficient of $F^2$ is strictly positive. Minimize the quadratic over all real $F$ and use $B\ge0.1$ and $\lambda\ge0.9$. This gives $-U'/z\ge E$, where

$$
\begin{aligned}
E={}&0.1Y^2+(1-\rho)ZY+(r-z)Y-k(z)Zq\\
&-\frac q{100}\left[L(y)+(2-p)z^{1-p}G_p(y)\right]\\
&-\frac{\rho^2}{3.6}\frac{[Z-0.1q(2z-1)]^2}{1-q/20}.
\end{aligned} \tag{1}
$$

## Positivity near the origin

Suppose $|u|,|v|\le0.001$. By the mean value theorem write $Y=Au$, $Z=Cv$, $q=J(u-v)$ and $r-z=pT(u-v)$. Each of $A,C,J,T$ belongs to $[0.998,1.002]$, including zero differences by continuity. In the last formula the intermediate exponent lies between $v$ and $(1-p)v+pu$. Also $0.344<k<0.346$ and $0.998<z<1.002$.

When $u\ne0$, substituting $t=e^w$ in $G_p$ makes $G_p(y)/L(y)$ a weighted average of $e^{pw}$ on the interval joining $0$ and $u$, with weights $|e^w-1|$. When $u=0$, both integrals vanish. Thus $0\le G_p(y)\le1.002L(y)$ here, and Taylor's theorem gives $L(y)\le u^2$. The absolute value of the term involving $q/100$ is at most $0.001u^2$.

The first four terms of (1) are

$$
(0.1A^2+pTA)u^2+kCJv^2+
\big[(1-\rho)CA-pTA-kCJ\big]uv .
$$

Here $0.342<kCJ<0.348$. The absolute mixed coefficient is bounded by $0.054+1.005p$ in the first branch and $1.005p-0.146$ in the second. Also

$$
|Z-0.1q(2z-1)|\le1.103|v|+0.101|u|,\qquad 1-q/20\ge0.999 .
$$

The last square therefore costs at most $0.137(1.103|v|+0.101|u|)^2$ or $0.070(1.103|v|+0.101|u|)^2$, respectively. Collecting terms gives

$$
E\ge (0.096+0.995p)u^2+
\begin{cases}
0.175v^2-(0.085+1.005p)|uv|,&0\le p\le1/2,\\
0.256v^2-(1.005p-0.130)|uv|,&1/2<p\le1.
\end{cases}
$$

Both quadratic forms in $|u|,|v|$ are positive definite. Four times the product of the diagonal coefficients minus the squared mixed coefficient is concave in $p$ on each branch. It is positive at both endpoints of each continuous extension. At $p=1/2$ the proof uses $\rho=0.7$. The additional check with $\rho=0.5$ there verifies the endpoint of the second extension. This proves $E>0$ except at $(0,0)$.

## Interval proof away from the origin

The [interval checker](zweight/interval.py) encloses (1) on closed boxes. The weighted average above implies that the expression

$$
L(y)+(2-p)z^{1-p}G_p(y)
$$

lies in the range of $L(y)[1+(2-p)\exp((1-p)v+pw)]$ as $w$ runs between $0$ and $u$. We enclose that entire range before multiplying by $q$, which can have either sign. We use $r-z=z[\exp(p(u-v))-1]$. Each half of the exponent range is split into eight closed slabs of width $1/16$. The log-coordinate rectangle is bisected along its longer side until the lower endpoint for $E$ is positive or the entire box lies in the analytic neighborhood.

All interval endpoints are integer multiples of $2^{-56}$. Multiplication rounds the four endpoint products outward. Division by a positive interval uses an outward enclosure of its reciprocal. For $|t|\le16$ the degree-12 Taylor polynomial for $\exp(t/128)$ has error at most $2/(8^{13}13!)<2^{-56}$. Seven squarings then enclose $\exp(t)$. The bound for $L(e^u)$ uses monotonicity on each side of zero. The program stops with an error if any unresolved box reaches depth 42.

The [scalar checker](zweight/scalar.py) verifies the orbit comparisons and local coefficients using rational arithmetic. For $0<x<10$ it sums the exponential series through degree 30 and bounds the tail by the first omitted term divided by $1-x/32$.

From the repository root, run both checks using Python 3 with the standard library and assertions enabled.

~~~sh
python3 -I -B zweight/scalar.py
python3 -I -B zweight/interval.py
~~~

The [scalar output](zweight/scalar.txt) gives all four endpoint determinants multiplied by four. The [interval output](zweight/interval.txt) reports 49,586 leaves certified positive, 344 leaves covered by the analytic estimate and maximum positive-leaf depth 37. Thus (1) is strictly positive on the required boxes away from the origin.

## Conclusion

The continuous function $U$ attains a minimum on $K$. Along a forward orbit starting at a minimum, $U$ is nonincreasing and remains at its minimum. This argument needs no sign assumption on $U$. By (1) we must have $y=z=1$ along that orbit. The original derivative identity then reduces to $0=\lambda F^2$, giving $F=0$ and hence $x=1$ by the sum identity. The equilibrium belongs to $K$. Since it is locally asymptotically stable, the original trajectory converges to it. This proves the stated result.
