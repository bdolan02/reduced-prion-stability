# A logarithmic estimate for the two filters

For the [normalized equations](NOTE.md), put $a=\delta/\mu$, $b=Q_*/V_*$ and $\beta=1-\alpha$. The following region includes small $a$ and improves the lower bound on $b$ from the [joint energy example](JOINT.md) when $\gamma$ is small.

**Theorem.** For $R_0>1$, global asymptotic stability holds for every $p\ge0$ if

$$
0<\gamma\le\min(a,1/8),\qquad 0<a\le 1/\sqrt{10},\qquad
 b\ge 1/4,\qquad 0<\beta\le1/2 .
$$

It also holds for every $p\ge0$ when $a=1/10$, $b\ge1/5$, $0<\gamma\le1/40$ and $0<\beta\le1/2$.

## 1. The logarithmic bound

By the main note we need only consider $p+\gamma<1$. Let $K$ be the compact omega-limit set of any positive solution. Use the notation and energy of [the joint filter argument](JOINT.md), including $Y=y-1$, $Z=z-1$, $T=z'$ and $G(y)=\int_1^y q^p(q-1)\,dq/q$. Suppose $y\ge m$ on $K$, where

$$
0<m<1,\qquad Q=\frac{-\log m}{1-m}\le5 .
$$

Change only the branch of the primitive below one. Set

$$
\Phi'(z)=
\begin{cases}
Z/(3\gamma z)-(1-p)z^{-p}G(z),&z<1,\\
Z/(\gamma z),&z\ge1 .
\end{cases}
$$

Both expressions tend to zero at 1. The part of the derivative requiring a bound is still

$$
E=(y^p z^{1-p}-1)Y-T\big((1-p)z^{-p}G(y)+\Phi'(z)\big).
$$

We claim $E\ge-(3/8+\gamma)Y^2$. For $z\ge1$ the original proof gives $E\ge-\gamma Y^2$. For $z<1$ write $u=1-z$. The new contribution satisfies

$$
-\frac{TZ}{3\gamma z}=\frac{u}{3}\frac{(y/z)^\gamma-1}{\gamma}\ge\frac{u}{3}\log(y/z).
$$

If $z\le y\le1$, all contributions are nonnegative since $G$ decreases on $(0,1]$. If $y<z$, put $v=1-y$. Then $y^p z^{1-p}\le z$ and $-T(G(y)-G(z))\ge0$. Concavity of the logarithm gives $\log y\ge-Qv$ and $-\log z\ge u$. Hence

$$
E\ge uv+u(u-5v)/3=\frac{(u-v)^2-v^2}{3}.
$$

If $y>1$, then $y^p z^{1-p}\ge z$. Drop the nonnegative contribution from $G(z)$ and use the estimate $T(1-p)z^{-p}G(y)\le\gamma Y^2$ of the joint argument. Thus

$$
E+\gamma Y^2\ge -uY+\frac{u}{3}\log(y/z).
$$

The inequality $\log t\ge2(t-1)/(t+1)$ for $t\ge1$ follows by differentiating the difference. Its derivative is $(t-1)^2/[t(t+1)^2]$, so the inequality is strict for $t>1$. Applied at $t=y/z$, it gives $\log(y/z)\ge 2(Y+u)/(2+Y-u)$. If $Y\le u$ this is at least $Y+u$, so the right side is at least $((u-Y)^2-Y^2)/3$. If $Y\ge u$, the bound is at least $2u$ since $(1-u)(Y-u)\ge0$. The resulting expression is

$$
-uY+2u^2/3=(4u-3Y)^2/24-3Y^2/8 .
$$

This proves the claim. The estimate $E\ge-(3/8+\gamma)Y^2$ is strict for $Y\ne0$. In the last case the strict logarithm bound has positive multiplier $u/3$. In the other cases the costs are strictly smaller. For $a<1$ the derivative of the energy on $K$ therefore satisfies

$$
U'\le -[b-\beta(3/8+\gamma)]Y^2-\frac{b(1-a)}a F^2 ,
$$

where $F$ is the centered exponential average of $y$. If $b/\beta\ge3/8+\gamma$, strictness for $Y\ne0$ shows that a forward orbit through a minimum of $U$ in $K$ has $y=1$ and $F=0$, forcing $x=z=1$ by the equations. Local stability and convergence follow as in the joint argument.

## 2. A uniform floor on the limit set

For $0<\gamma\le a<1$ write $\langle q\rangle_\gamma=\int_0^\infty\gamma e^{-\gamma s}q(t-s)\,ds$ along a complete orbit in $K$. For $N=x+by$, integration of $N'=a+b-ax-by$ gives

$$
\gamma N(t)=a+b-(a-\gamma)\langle x\rangle_\gamma-b(1-\gamma)\langle y\rangle_\gamma .
$$

At a maximum of $z$ on $K$, $y=z$ and Jensen's inequality gives $z^\gamma=\langle y^\gamma\rangle_\gamma\le\langle y\rangle_\gamma^\gamma$. Consequently $a+b\ge\gamma bz+b(1-\gamma)z=bz$, and throughout $K$ we have $z\le1+a/b$.

During an interval with $y\le1/5$ put $V=N-b/5$. Since $a<1$,

$$
x\ge V,\qquad V'\ge a(1-V)+4b/5,\qquad D\le1+\beta a/b .
$$

Such an interval cannot extend to the infinite past. Otherwise boundedness gives $V\ge1+4b/(5a)$ throughout the interval and the filter gives $z\le1/5$. Then $(\log y)'$ has a uniform positive lower bound, contradicting compactness inside the orthant. At a finite entrance $V=x>0$.

Choose $X\le1+4b/(5a)$ and $D_0\ge1+\beta a/b$ with $r=D_0/X\le1$. Here $r$ is a bound ratio used only in this calculation. Comparison gives $x\ge X(1-\exp(-at))$ at elapsed time $t$ from the entrance. Thus the accumulated decrease of $\log y$ is at most

$$
L=\int_0^\infty\left(1-\frac{1-e^{-at}}{r}\right)_+dt
=\frac{1}{ar}\int_0^r\frac{r-s}{1-s}\,ds
=\frac1a\sum_{n=1}^\infty\frac{r^n}{n(n+1)}.
$$

The substitution is $s=1-e^{-at}$. The nonnegative series follows by expanding $1/(1-s)$ and integrating, also at $r=1$ by monotone convergence. If $L\le16/5$, the floor $m=\exp(-16/5)/5$ suffices. Indeed $m<1/50$ and $-\log m=16/5+\log5<4.9$, so $Q<5$.

## 3. Explicit ranges

For $b\ge1/4$, $0<\beta\le1/2$ and $a^2\le1/10$ choose $X=1+1/(5a)$ and $D_0=1+2a$. These satisfy the required bounds and $D_0\le X$. Since $\sum_{n\ge2}1/[n(n+1)]=1/2$,

$$
L\le\frac{r(1+r)}{2a}\le\frac{16}{5}.
$$

For the last step, clearing denominators gives

$$
\frac{32}{5}(a+1/5)^2-(1+2a)(1/5+2a+2a^2)
=\frac{267}{15625}+(8/25-a)(4a^2+22a/25+76/625)\ge0 ,
$$

using $a\le1/\sqrt{10}<8/25$. Finally $b/\beta\ge1/2=3/8+1/8$.

For $a=1/10$, $b\ge1/5$, $0<\beta\le1/2$, use $X=13/5$, $D_0=5/4$ and $r=25/52$. Keeping one more term gives

$$
L\le\frac r a\left(\frac12+\frac r6+\frac{r^2}3\right)
=\frac{222125}{70304}<\frac{16}5,\qquad b/\beta\ge2/5=3/8+1/40 .
$$

These bounds prove both assertions. [Lean](Joint.lean) checks the three square comparisons and the polynomial bound. [Arithmetic checks](logbound.py) verify the remaining constants. The limit-set and integration arguments are written proofs.
