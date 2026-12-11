# Global stability near the threshold

This supplement to [the main note](NOTE.md) concerns positive saturation, $0\le p<1$ and $0<\gamma\le1$. It reaches arbitrarily small positive $\gamma$ at any fixed $p$ in this range. These are analytical results, with finite algebraic checks and no Lean claim.

## The criteria

Use the normalization of Section 1 of the main note. Thus $a,b>0$, $\alpha,\beta>0$, $\alpha+\beta=1$, $D=\alpha+\beta r$, $P=x/D$, $r=y^p z^{1-p}$ and

$$
x'=a(1-x)+b(1-yP),\qquad
(\log y)'=P-1,\qquad (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
$$

Define

$$
\begin{aligned}
k&=\frac{b|1-a|}{a},\quad A=b+k+\beta,\quad s=\frac{1-p}{\gamma},\\
R_0&=\frac{1+b/a}{\alpha},\qquad
M_0=\frac{b/a+\beta}{b/\max(1,a)+\beta R_0^{-s}} .
\end{aligned}
$$

**Theorem.** Either inequality suffices for global asymptotic stability in the open positive orthant.

$$
\text{(I)}\quad b\ge k+\beta,\qquad\qquad
\text{(II)}\quad M_0(k/a+\beta s)A \le \alpha(b/a+\beta).
$$

In particular, for each fixed $a,p,\gamma$ in this range, (II) holds whenever $R_0>1$ is sufficiently close to 1, uniformly in the relative sizes of $b$ and $\beta$. Indeed $R_0-1=(b/a+\beta)/\alpha$, so $b,\beta\to0$ and $\alpha\to1$ as $R_0\downarrow1$. The ratios $M_0\le\max(1,1/a,R_0^s)$ and $A/(b/a+\beta)\le\max(1,a+|1-a|)$ stay bounded, while $k/a+\beta s\to0$. This gives no uniform neighborhood as $\gamma$ tends to zero.

## Positive orbit bounds

Every positive orbit has compact closure in the orthant. The identity $(x+by)'=a+b-ax-by$ bounds $x,y$ above. The filter for $z^\gamma$ then bounds $z$ above. With a common bound $B$, the inequalities $x'\ge a+b-(a+bB/\alpha)x$, $y'\ge-y$ and $z'\ge-z$ ensure continuation and bound $x$ away from zero.

Choose $0<e<\min(\alpha,1/2)$. On every excursion with $y\le e$, comparison with $x'\ge a+b-(a+be/\alpha)x$ forces $x>1$ after a uniform time if the excursion lasts that long. While $z\ge2e$ on the excursion, $(\log z)'\le2^{-\gamma}-1<0$, so $z$ reaches $2e$ from above in a bounded time and cannot cross back up. Thus after a fixed time $T$, one has $r\le2e<1$ and $y'>0$ until exit. Before time $T$ use $y'\ge-y$ from the entrance to each excursion. This gives $y\ge\min(e,y(0))\exp(-T)$, and the filter then bounds $z$ away from zero.

## The two averages

Let $K$ be the compact omega-limit set of one such orbit. Through each point of $K$ there is a complete trajectory staying in $K$, by taking limits of time translates on compact time intervals and using uniqueness. Write $m=\min_K y$, $M=\max_K y$, and $R=\max_K |y-1|$. Along any complete trajectory define

$$
f(t)=\int_0^\infty a e^{-au}y(t-u)\,du,\qquad
z(t)^\gamma=\int_0^\infty \gamma e^{-\gamma u}y(t-u)^\gamma\,du.
$$

Both $f,z$ lie in $[m,M]$, as does $r$. Solving the linear equation for $N=x+by$, namely $N'=a+b-aN+b(a-1)y$, on a bounded complete trajectory gives

$$
x-1=-b(y-1)+\frac{b(a-1)}a(f-1).
$$

Consequently, writing $h=(\log y)'$, we have

$$
Dh=-b(y-1)+\frac{b(a-1)}a(f-1)-\beta(r-1),\qquad |h|\le Q:=A R/\alpha. \tag{1}
$$

Suppose $R>0$. At a point attaining $R$ the complete trajectory has $h=0$. In the direction of $y-1$, the term $-\beta(r-1)$ is strictly less than $\beta R$. Indeed if $y=1+R$, then $z>1-R$ by continuity near the current time in its integral, and $r>1-R$. At $y=1-R$ the reverse strict inequality relative to $1+R$ holds. Thus (1) implies $bR<(k+\beta)R$. This proves the contradiction under (I).

## Near the threshold

For (II) first observe $x\le1+b/a$ on $K$ by evaluating $x'$ at a maximum. Thus $h\le R_0-1$. At a time $t$ attaining $M$, integration backwards gives $y(t-u)\ge M\exp(-(R_0-1)u)$. The expression for $z$ gives $z\ge M R_0^{-1/\gamma}$ and $r\ge M R_0^{-s}$. Since $h=0$, $x=\alpha+\beta r$. If $a\ge1$ use $f\le M$ to get $x\le1+(b/a)(1-M)$. If $a\le1$ use $f\ge0$ to get $x\le1+b/a-bM$. In either case $M\le M_0$.

Now $|y'|\le M Q$, so $|f-y|\le M Q/a$. At a maximum of $y$ the same exponential estimate with $Q$ in place of $R_0-1$ gives

$$
M-r\le M(1-(1+Q)^{-s})<MsQ .
$$

At a minimum, concavity gives $z\le\int_0^\infty\gamma e^{-\gamma u} y(t-u)\,du < m+MQ/\gamma$. The last inequality is strict since the linear upper bound is strict on the tail of the bounded history when $Q>0$. The weighted arithmetic-geometric mean inequality gives $r-m\le(1-p)(z-m)<MsQ$. At either extremum realizing $R$ we obtain from (1)

$$
(b/a+\beta)R\le k|f-y|+\beta|r-y|<M_0(k/a+\beta s)Q,
$$

contrary to (II). Thus $R=0$ in both arguments, forcing $y=1$ throughout $K$, then $f=z=x=1$. Compactness implies convergence.

## Local stability and checks

The characteristic polynomial at equilibrium is $X^3+c_1 X^2+c_2X+c_3$ with

$$
c_1=a+b+\gamma+p\beta,\quad
c_2=(a+b)\gamma+ap\beta+b+\beta\gamma,\quad
c_3=\gamma(a\beta+b).
$$

For example, in the $N,y,z$ coordinates the determinant expands to
$(X+a)[(X+b+p\beta)(X+\gamma)+\gamma\beta(1-p)]-(a-1)b(X+\gamma)$.
All coefficients are positive. The products $a\cdot\beta\gamma$ and $\gamma\cdot b$ in $c_1c_2$ already sum to $c_3$, with positive terms left over. The cubic Hurwitz criterion gives local exponential stability.

The [exact checks](filters.py) compare determinants at four values of $X$ for 144 rational parameter tuples. [Three examples](filters.txt) take $p=0,\gamma=1/100$. Condition (I) holds at equality for $(a,b,\beta)=(2,1,1/2)$. Condition (II) holds for $(1/10,10^{-6},10^{-4})$ despite (I) failing. Neither criterion covers $(1/10,1,1/2)$ at those exponents. The last example is a limitation of these bounds only.
