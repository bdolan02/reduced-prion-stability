# Joint filter storage for all low exponents

This supplement to [the main note](NOTE.md) proves a sufficient condition in the remaining range. It includes all exponents in a common region of rates and saturation.

**Theorem.** Assume $0\le p<1$, $0<\gamma\le1-p$, $a,b>0$, $\alpha+\beta=1$, $\alpha,\beta>0$. Use the normalized system

$$
x'=a(1-x)+b(1-yP),\quad (\log y)'=P-1,\quad
z'=T=z^{1-\gamma}(y^\gamma-z^\gamma),\quad P=x/D,\quad D=\alpha+\beta r,\quad r=y^p z^{1-p}.
$$

Write $K$ for the omega-limit set of any positive solution. Put $Y=y-1$, $Z=z-1$, $L(t)=t-1-\log t$, $g(t)=(t^\gamma-1)/\gamma$, $H(t)=t-1-g(t)$ and $G(t)=\int_1^t v^p(v-1)\,dv/v$. Let $m\in[0,1)$ be any lower bound on $y$ on every positive limit set. One may always take $m=0$. Put $C=H(m)/(1-m)^2$, or any larger number, and $d=b/\max(1,a)$.

For any $0<k\le1$ a sufficient condition for global asymptotic stability in the positive orthant is

$$
\frac d\beta > \max\left\{kC,\ \frac{(1-k)^2}{4k}+\frac{k(1-\gamma)}{2}+\gamma\right\}. \tag{1}
$$

In particular the region $1/10\le a\le1,\ b\ge1,\ 0<\beta\le1/2$ is covered for **all** $p,\gamma$ in this range. The case $p=0$ needs no limiting argument.

## Proof

Positive orbit closures are compact in the positive orthant by the [two-filter argument](FILTERS.md), which also supplies the local exponential stability calculation. Along a bounded complete trajectory on the limit set,

$$
F(t)=\int_0^\infty a e^{-av}Y(t-v)\,dv,\quad F'=a(Y-F),\quad
x-1=-bY-\lambda F,\quad \lambda=b(1-a)/a .
$$

This follows by solving the linear equation for $x+by$. When $a\ne1$, $F$ is the continuous function $-(x-1+bY)/\lambda$ on this set. When $a=1$, all terms containing $F$ drop out. Thus $D(\log y)'=-bY-\lambda F-\beta(r-1)$.

Define $\Phi(1)=0$ by the continuous derivative

$$
\Phi'(z)=\begin{cases}
k z^{\gamma-1}Z/\gamma-(1-p)z^{-p}G(z),&z<1,\\
Z/(\gamma z),&z\ge1 .
\end{cases}
$$

For

$$
U=\alpha L(y)+\beta z^{1-p} G(y)+\frac{|\lambda|}{2a}F^2+\beta\Phi(z)
$$

direct differentiation gives

$$
U'=-bY^2-\lambda FY+|\lambda|F(Y-F)-\beta E\le -dY^2-\beta E,
$$

$$
E=(r-1)Y-T\big((1-p)z^{-p}G(y)+\Phi'(z)\big).
$$

The first three terms sum to $-bY^2-\lambda F^2$ for $a\le1$ and to $-(b/a)Y^2-|\lambda|(F-Y)^2$ for $a>1$.

**Reusable estimate.** If $y\ge\max(1,z)$ then $0\le G(y)\le y^p L(y)\le y^{p-1}Y^2$, using $\log y\ge1-1/y$. Hence

$$
0\le T(1-p)z^{-p}G(y)
\le (1-p)(z/y)^{1-p-\gamma}(1-(z/y)^\gamma)Y^2\le\gamma Y^2.
$$

For the last step put $j=(1-p)/\gamma\ge1$ and $v=(z/y)^\gamma\le1$. Convexity gives $jv^{j-1}(1-v)\le1-v^j\le1$.

**Case $z\ge1$.** If $y\le1$, then $r\le z$ and $-T\ge\gamma(z-y)$ by concavity. Thus $E\ge ZY+(z-y)Z/z\ge0$. If $1\le y\le z$, every term in $E$ is nonnegative. If $y\ge z$, then $r\ge z$, $T\le\gamma(y-z)$, and $(r-1)Y-T\Phi'(z)\ge Z(Y-(y-z)/z)\ge0$. The reusable estimate gives $E\ge-\gamma Y^2$.

**Case $z<1$, $y\le1$.** The product $T(G(y)-G(z))\le0$ since $G$ decreases below one. If $y\ge z$, then $(r-1)Y\ge0$ and $-kZ(g(y)-g(z))\ge0$. If $y<z$, then $r\le z$ and

$$
E\ge ZY-k Z(g(y)-g(z))
=kZg(z)+(1-k)ZY+kZH(y)\ge-kCY^2.
$$

Here $0\le H(y)\le CY^2$ since $H(1)=H'(1)=0$ and $H''(u)=(1-\gamma)u^{\gamma-2}$ decreases. The integral Taylor remainder gives this bound also when $m=0$ by continuity.

**Case $z<1<y$.** Now $r\ge z$ and $T>0$. Drop the nonnegative term $T(1-p)z^{-p}G(z)$ and apply the reusable estimate to $G(y)$. Then

$$
E\ge kZg(z)+(1-k)ZY+kZH(y)-\gamma Y^2.
$$

Use $Zg(z)\ge Z^2$ by concavity, $H(y)\le(1-\gamma)Y^2/2$ by Taylor's formula, and $Z\ge-1$. Completing the square in $Z$ gives

$$
E\ge-\left(\frac{(1-k)^2}{4k}+\frac{k(1-\gamma)}2+\gamma\right)Y^2.
$$

Consequently (1) forces $U'<0$ whenever $Y\ne0$. Choose a minimum of $U$ on the compact limit set. Its entire forward orbit lies in the set and must have constant $U$, so $y\equiv1$ there. If $a\ne1$, the retained negative square forces $F=0$ as well. Thus $x=1$ and $D=1$, which yields $z=1$. The equilibrium belongs to the limit set, so local asymptotic stability gives convergence of the original trajectory.

## A common region for all exponents

Suppose $1/10\le a\le1$, $b\ge1$, $0<\beta\le1/2$. On $K$ the sum $S=x+by$ satisfies

$$
S'=a+b-aS-b(1-a)y,\qquad S\le1+b/a
$$

by evaluating at a maximum. At a maximum of $y$, $x=D\ge\alpha$. Hence $y\le M=1/a+\beta/b$ on $K$. At a maximum of $z$ we have $z=y$, giving $z\le M$. Thus $D\le D_{\max}=1+\beta(1/a-1)+\beta^2/b$.

Put $e_0=9/100$. If $y\le e_0$ for ten units of time ending at a minimum of $y$, comparison yields

$$
S\ge [1+b/a-e_0 b(1-a)/a](1-\exp(-10a)).
$$

At that minimum,

$$
\begin{aligned}
\frac ab(x-D_{\max})&\ge 1-e_0-\left(a/b+1-e_0(1-a)\right)\exp(-10a)
-\frac{\beta(1-a)}b-\frac{a\beta^2}{b^2}\\
&\ge 0.41-(1+a)\exp(-10a)\ge 0.41-1.1/\exp(1)>0 ,
\end{aligned}
$$

contradicting $x=D$. The last inequality uses $\exp(1)>65/24$. Thus $y>e_0$ somewhere on the preceding interval. Since $(\log y)'\ge-1$, we have $y\ge e_0\exp(-10)>10^{-6}$ using $\exp(1)<3$.

For $\gamma\le1/3$, take $k=1/7$, $m=10^{-6}$ and $C=13$. The bound on $C$ follows from $H(m)\le L(m)$ and $\log10<2.31$. Both costs in (1) are strictly below $2\le d/\beta$. For $\gamma>1/3$, take $k=1$, $m=0$ and $C=1/\gamma-1<2$. The second cost is $(1+\gamma)/2\le1$.

Combining this with Sections 2, 3 and 5 of the main note covers every $p\ge0,\gamma>0$ in this region. In particular the example $a=1/10,b=1,\alpha=\beta=1/2,p=0,\gamma=1/100$ in [the earlier tests](FILTERS.md) now has a proof.

[Joint.lean](Joint.lean) checks the algebraic pairing, coefficient and mixed-quadrant square bound. [Reproducible tests](joint.py) check the numerical constants with fractions and test the formulas on a finite grid. The dynamical argument is a written proof.
