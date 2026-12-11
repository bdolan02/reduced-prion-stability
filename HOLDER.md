# A larger weighted region from the two filter kernels

This is a written argument. In the [normalized autonomous ODE](NOTE.md), suppose $0<\beta<1$, $0\le p<1$, $\theta=1-p-\gamma>0$, $\gamma>0$. Retain the shape condition of Section 4 of that note. In detail, for $v=(\theta-p)/\gamma>1$ assume $s=(1-p)/\gamma\ge\max(v(v+1)/2,2v-1/v)$. For $v\le1$ impose no additional requirement.

The rate condition $\theta\le a+b$ can be replaced by **either** of the following.

* $\theta\le 2a+b$.
* $a,b\ge 1/10$, $0<\beta\le1/2$ and $\gamma\ge1/10$.

In particular the second case applies for all $p\ge0$ at $a,b\ge1/10$, $0<\beta\le1/2$ and $\gamma\ge(3-\sqrt5)/2$, using the main note for $p+\gamma\ge1$. Indeed the shape test is automatic if $v\le1$, and for $v>1$ the two right sides decrease faster with $p$ than $s$ does. At $p=0$ we have $s=v+1$ and $v\le(1+\sqrt5)/2$ in this range.

## Criterion

On the compact omega-limit set $K$ as in [FILTERS.md](FILTERS.md), $x\le1+b/a$ by considering a maximum of $x$. Equation (4) of the main note suffices as soon as

$$
 (a+b)R(x)>\theta(1-x/D),\qquad
 R(x)=\frac{(x-1)^2}{xL(x)}=1+\frac{L(1/x)}{L(x)}
$$

for $x\ne1$ on $K$. Indeed the weighted energy derivative is then strictly negative away from equilibrium on $K$. Minimizing on $K$ gives the equilibrium there, so local stability yields convergence. For $x>1$, $R(x)\ge1+1/x$ by $(1+x)\log x\ge2(x-1)$. For $0<x<1$,

$$
 R(x)\ge6(1+x)/(1+5x)\ge2.
$$

To check this, set $u=1-x$. The difference $(1+5x)(x-1)^2-6x(1+x)L(x)$ equals $\sum_{n\ge5}6(n-4)u^n/[n(n-1)(n-2)]$ by the logarithm series. These bounds give $(a+b)R\ge 2a+b$ and prove the first claim.

For the second claim, the shape condition implies $\theta\le0.635$. In fact $2\theta=1+(v-1)\gamma$ and $2s=1/\gamma+1+v$. If $v\ge 1+\sqrt3$ use $1/\gamma\ge v^2-1$ to get $(v-1)\gamma\le1/(v+1)\le2-\sqrt3<0.27$. If $1<v\le1+\sqrt3$ use $1/\gamma\ge3v-1-2/v$ to get $(v-1)\gamma\le v/(3v+2)\le2-\sqrt3$. For $v\le1$ this is immediate.

For $a\ge1$ the first case suffices. When $a\le1$, the sum equation gives $x+by\le1+b/a$ on $K$. At a maximum of $y$, $x=D\ge1-\beta$, so $y\le1/a+\beta/b\le15$ and $z\le15$ by its filter. Hence $D\le8$. For $x\ge1$ use $1/x+x/4\ge1$ to obtain $R(x)\ge2(1-x/D)$, strictly when $x>1$ since the log inequality is strict then. For $x<1$ the result follows from $R\ge2$. Thus $a\ge0.225$ suffices since $2(a+b)\ge0.65$.

## Hölder comparison and finite arithmetic

Assume now $0.1\le a\le0.225$ and $\theta>0.3$, as smaller $\theta$ is already covered. Define $f=\int_0^\infty a e^{-at}y(\cdot-t)\,dt$. Hölder's inequality with exponents $1/\gamma$ and $1/(1-\gamma)$ applied to the filter for $z^\gamma$ gives

$$
 z\le\frac{\gamma}{a}\left(\frac{1-\gamma}{1-a}\right)^{(1-\gamma)/\gamma} f.
$$

Indeed the two factors of the integrand are $(ae^{-at}y(\cdot-t))^\gamma$ and $\gamma a^{-\gamma}e^{-\gamma(1-a)t}$. By the sum identity $x+by+b(1-a)f/a=1+b/a$, we get

$$
 y+z/c\le \frac{1-x}{b}+\frac1a\le10(1+(1-x)_+),\qquad
 c=\frac{\gamma}{1-a}\left(\frac{1-\gamma}{1-a}\right)^{(1-\gamma)/\gamma}.
$$

The weighted arithmetic-geometric mean bound gives $r=y^p z^{1-p}\le p^p[(1-p)c]^{1-p}(y+z/c)$, including $p=0$ by continuity.

Use the first applicable row in the appropriate rate group. In each row $A$ is the upper bound on $a$, $G$ bounds $p+\gamma$ from above, $H$ bounds $\theta$ from above, $B$ bounds $a+b$ from below.

| $a$ range | $A$ | $G$ | $H$ | $B$ | $k$ |
| --- | --- | --- | --- | --- | --- |
| $[.1,.12]$ | .12 | .4 | .635 | .2 | 1.35 |
| same | .12 | .5 | .6 | .2 | 1.7 |
| same | .12 | .7 | .5 | .2 | 3 |
| $[.12,.15]$ | .15 | .5 | .635 | .22 | 1.8 |
| same | .15 | .7 | .5 | .22 | 3.5 |
| $[.15,.225]$ | .225 | .5 | .635 | .25 | 2.5 |
| same | .225 | .7 | .5 | .25 | 3.5 |

In each row $c\le k/5$. To see this it suffices to test $a=A$ and $\gamma=0.1,G$, since $c$ increases in $a$ and $\partial_\gamma\log c=-\log((1-\gamma)/(1-a))/\gamma^2$. Also $p^p[(1-p)k/5]^{1-p}\le k/5$ on $[0,G-0.1]$ by convexity of its logarithm and the endpoint checks. Thus $D\le1/2+k(1+(1-x)_+)$. For $x<1$ put $D_*=1/2+k(2-x)$ and check

$$
6B(1+x)D_*-H(1+5x)(D_*-x)>0.
$$

For $x>1$ put $D_*=1/2+k$ and check

$$
 B(x+1)D_*-Hx(D_*-x)>0.
$$

The left sides are quadratics with positive leading coefficient and strictly negative discriminant, as verified in [holder.py](holder.py). These comparisons imply the criterion above, treating $x\ge D$ directly. This proves the second claim.

An additional bound for $\gamma\le a<1$ follows by averaging at a maximum of $z$. Write $\langle\cdot\rangle_\gamma$ for the exponential average with rate $\gamma$. Since $y=z$ at that maximum, $\langle (\log y)'\rangle_\gamma=\gamma(\log z-\langle\log y\rangle_\gamma)\ge0$ by Jensen on $z^\gamma=\langle y^\gamma\rangle_\gamma$. Therefore $\langle x\rangle_\gamma\ge\alpha$ and the averaged sum equation gives $z\le1+(a\beta+\gamma\alpha)/b$ throughout $K$.
