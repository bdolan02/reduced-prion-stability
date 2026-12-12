# A stability region with no lower bound on the rate ratio

**Theorem.** In the [autonomous problem](NOTE.md) with $R_0>1$, put
$a=\delta/\mu$, $b=Q_*/V_*$ and $\beta=\omega M_pQ_*/(1+\omega M_pQ_*)$.
For **all** $a>0$, $p\ge0$ and $\gamma>0$, the endemic equilibrium is
Lyapunov stable and attracts every positive forward solution if
$$
 b\ge\max\{1/10,\beta\}.
$$
In particular $b\ge1$ permits the entire saturation range $0\le\beta<1$.
Both $b$ and $\beta$ may be fixed while $a$ and $\gamma$ tend to zero.
The conclusion is pointwise in the parameters.

The [one-third theorem](THIRD.md) covers $a\ge1/3$.
The [earlier results](FilterGlobal.lean) cover $\beta=0$ or $p+\gamma\ge1$.
Assume henceforth $0<a<1/3$, $0<\beta\le b$ and $0<\gamma<1-p$.
With $\alpha=1-\beta$, $r=y^p z^{1-p}$, $D=\alpha+\beta r$ and $P=x/D$,
the normalized equations are
$$
 x'=a+b-ax-byP,\qquad (\log y)'=P-1,\qquad
 (\log z)'=(y/z)^\gamma-1.
$$
We work on the compact positive omega-limit set $K$ of any positive
solution. The [compactness and local stability proof](FILTERS.md)
allows us to use bounded complete trajectories through points of $K$.

## 1. A lower bound needed only below $\gamma=1/10$

Assume $\gamma<1/10$. Write
$$
 X=\max_K x,\qquad Z=\max(1,\max_K z),\qquad D_0=1+\beta(Z-1).
$$
Then $D\le\max(D_0,y)$, because $r\le\max(y,z)$.
At a maximum of $x$, the equation gives $X\le1+b/a$.
We first establish
$$
 D_0-1\le\frac{\beta}{b}
 \begin{cases}
 a\beta+\gamma(1-\beta),&a\ge\gamma,\\
 a+(\gamma-a)X,&a<\gamma .
 \end{cases} \tag{1}
$$

There is nothing to prove if $Z=1$. Otherwise place time zero at a maximum
of $z$ and let angle brackets denote the past average with density
$\gamma e^{-\gamma s}$ for $s\ge0$. Then $y(0)=Z$,
$\langle y^\gamma\rangle=Z^\gamma$ by the linear filter equation for
$z^\gamma$, and Jensen gives $\langle y\rangle\ge Z$ and
$\langle\log y\rangle\le\log Z$. Integration by parts yields
$\langle P-1\rangle=\gamma(\log Z-\langle\log y\rangle)\ge0$, so
$\langle x\rangle\ge\alpha$. Now $N=x+by$ satisfies $N'=a+b-ax-by$,
whence
$$
 a+b=\gamma N(0)+(a-\gamma)\langle x\rangle
       +b(1-\gamma)\langle y\rangle
 \ge bZ+(a-\gamma)\langle x\rangle .
$$
Use $\alpha\le\langle x\rangle\le X$ to get (1).

During an excursion $y\le1/10$, set $V=N-b/10$. Then
$$
 x\ge V,\qquad V'\ge a(1-V)+9b/10.
$$
Put $l=.9b-a(D_0-1)$. This is strictly positive in both cases.
When $a\ge\gamma$, (1) gives $D_0\le1+a\le4/3$ and
$a(D_0-1)/b\le a(a+\gamma/b)\le4/9$.
When $a<\gamma$, combining (1) and $X\le1+b/a$ gives
$a(D_0-1)/b\le\gamma+a(\gamma/b-1)\le.1$, hence $l\ge.8b$.

An excursion cannot extend to the infinite past. The differential
inequality for $V$ would then imply $V\ge1+.9b/a>D_0$ throughout,
so $(\log y)'$ would have a positive lower bound, contradicting
compactness. At an entrance $V=x>0$. Until reaching $D_0$, we have
$V'\ge l+a(D_0-V)>0$, and $V$ cannot subsequently cross $D_0$ downwards.
Since $V>0$ and $D\le D_0$ on the excursion, integrating $(\log y)'\ge V/D_0-1$
and changing variables to $v=D_0-V$ bounds the total decrease by
$$
 R=\frac1{D_0}\int_0^{D_0}\frac{v}{l+av}\,dv
 \le\frac{D_0}{2l+aD_0}=\frac{D_0}{1.8b+a(2-D_0)}. \tag{2}
$$
The inequality is Jensen's inequality for a concave function on the
uniform interval. In particular $y\ge.1e^{-R}$ everywhere on $K$.
For $a\ge\gamma$ this already gives $R\le(4/3)/.18<8$.

For $a<\gamma$ we first have $R\le D_0/(1.6b)$. We claim
$$
 X\le2D_0+(a+b)(\log 5+R). \tag{3}
$$
Indeed if $X>2D_0$ then at a maximum of $x$ we have $yP<1$,
which forces $y<1/2$ by $D\le\max(D_0,y)$. Throughout the preceding
interval of length $(X-2D_0)/(a+b)$, $x\ge2D_0$ since $x'\le a+b$.
Wherever $y\le1$ on that interval, $(\log y)'\ge1$.
Thus $y<1$ throughout it by backward comparison. Integrating from the
left endpoint, where $y\ge.1e^{-R}$ by (2), proves (3).

Here $(\gamma-a)(a+b)\le\gamma b$ since $\gamma\le b$.
Insert (3) into (1), using $a+(\gamma-a)2D_0\le2\gamma D_0$.
We obtain
$$
 D_0\le1+.2\beta+(.2+.1/1.6)D_0,
$$
where $\log 5<2$ and $\beta/b\le1$ were used.
In particular $D_0<2$ and $D_0/b\le(10+.2)/(1-.2625)<14$.
Thus (2) gives $R\le D_0/(1.8b)<8$ in this case too.

As $\log 10<2.5$, we have proved
$$
 y\ge m=e^{-10.5},\qquad Q=\frac{-\log m}{1-m}<11 . \tag{4}
$$
All terminating decimals here are exact. The numerical log bounds follow from $e>8/3$, which also gives $e^{10.5}>22$.

## 2. The energy when $\gamma\le1/5$

Use the [joint energy](JOINT.md) with the [logarithmic correction](LOGBOUND.md)
below one, changing its coefficient to $1/5$. Explicitly, put
$$
 \begin{gathered}
 Y=y-1,\quad T=z',\quad \lambda=b(1-a)/a,\quad
 F=-(x-1+bY)/\lambda,\quad F'=a(Y-F),\\
 G(y)=\int_1^y q^p(q-1)\,\frac{dq}{q},\qquad
 \Phi'(z)=
 \begin{cases}
 (z-1)/(5\gamma z)-(1-p)z^{-p}G(z),&z<1,\\
 (z-1)/(\gamma z),&z\ge1 .
 \end{cases}
 \end{gathered}
$$
Both branches meet continuously. Take $\Phi(1)=0$. Direct differentiation of
$$
 U=\alpha(y-1-\log y)+\beta z^{1-p}G(y)+\lambda F^2/(2a)+\beta\Phi(z)
$$
gives
$$
 U'=-bY^2-\lambda F^2-\beta E,\qquad
 E=(r-1)Y-T\left((1-p)z^{-p}G(y)+\Phi'(z)\right).
$$
We prove $E\ge-Y^2$, strictly if $Y\ne0$.
For $z\ge1$ the unchanged [joint estimate](JOINT.md) gives $E\ge-\gamma Y^2$.
For $z<1$ write $u=1-z$. The new term from the first part of $\Phi'$ is
$$
 \frac{u}{5\gamma}\big((y/z)^\gamma-1\big)
 \ge\frac u5\log(y/z). \tag{5}
$$
If $z\le y\le1$, each contribution is nonnegative because $G$ decreases below one.

If $y<z<1$, put $v=1-y>u$. Then $(r-1)Y\ge uv$ and
$-T(G(y)-G(z))\ge0$.
For $\gamma\ge1/10$, use $(y/z)^\gamma\ge y$ directly in the left side of (5).
This gives $E\ge uv(1-1/(5\gamma))\ge-uv>-v^2$.
For $\gamma<1/10$, concavity of $\log$ on $[m,1]$ and (4) give
$\log y\ge-Qv$, while $-\log z\ge u$. Hence
$$
 E\ge uv+u(u-Qv)/5>(u^2-6uv)/5\ge-v^2 .
$$
The last step uses $(v-u)(5v-u)\ge0$.

If $y>1>z$ then $r\ge z$ and $T>0$. The [joint estimate](JOINT.md)
gives $T(1-p)z^{-p}G(y)\le\gamma Y^2$. Drop the nonnegative term involving
$G(z)$ to get
$$
 E+\gamma Y^2\ge-uY+\frac u5\log(y/z).
$$
As $y/z>1$, the strict logarithm bound from [the earlier proof](LOGBOUND.md)
gives $\log(y/z)>2(Y+u)/(2+Y-u)$.
If $Y\le u$ the rational bound is at least $Y+u$,
so $E+\gamma Y^2>(u^2-4uY)/5\ge-4Y^2/5$.
If $Y\ge u$ the rational bound is at least $2u$, so
$E+\gamma Y^2>-uY+2u^2/5\ge-5Y^2/8$.
This proves the claim including $\gamma=1/5$.

Since $b\ge\beta$ and $\lambda>0$, the energy is nonincreasing on $K$
and strictly decreases unless $Y=F=0$. At a minimum on $K$ its forward
orbit therefore has $y=x=1$. The equation for $y$ gives $D=1$ and
hence $z=1$. Local exponential stability now implies convergence of the
original solution and Lyapunov stability.

## 3. The remaining exponents

For $1/5\le\gamma\le1/2$, take the [joint criterion](JOINT.md) with
lower bound zero and $k=6\gamma/5$. Its first cost is $6(1-\gamma)/5<1$.
Its second cost is
$$
 \frac{5}{24\gamma}-\frac12+\frac{19}{10}\gamma-\frac35\gamma^2 .
$$
This is convex on the given interval by its second derivative, and is
strictly below one at both endpoints. For $1/2<\gamma<1$ choose $k=1$.
Then both costs $(1-\gamma)/\gamma$ and $(1+\gamma)/2$ are strictly below one.
The criterion applies since $b/\beta\ge1$.

This is a written proof for the autonomous equations. Codex agents
developed and checked the estimates. No external review, formal verification
of this extension or mathematical priority is claimed.
