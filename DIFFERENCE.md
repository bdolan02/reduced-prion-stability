# An explicit bound for small coupling

This analytical result quantifies part of the range in [the qualitative small-coupling argument](COUPLING.md). It uses the normalized equations and bounded complete trajectories from [the two-filter guide](FILTERS.md). The [excursion bound](BARRIER.md) uses the same energy to cover a uniform range of rates. Both are written proofs for [Gabriel's autonomous reduction](NOTE.md), assuming $R_0>1$. Use $a=\delta/\mu$, $b=Q_\ast/V_\ast$, $\alpha=1/(1+\omega M_pQ_\ast)$ and $\beta=1-\alpha$.

Suppose $0<a<1$, $0<\gamma\le1$, $b>0$, $0<\beta<1$, $\alpha=1-\beta$. Write

$$
 d=b/a,\quad k=(1-a)d,\quad A=d+\beta,\quad R=(1+d)/\alpha,
 \qquad M=\frac{A}{b+ka/(a+R-1)+\beta R^{-1/\gamma}}.
$$

**Theorem.** Lyapunov stability and attraction of every positive forward solution hold for all $p\ge0$ if

$$
 kM\le\alpha\min(a,\gamma). \tag{1}
$$

One may replace $M$ by the larger and simpler $(1+d/\beta)R^{1/\gamma}$. For a fixed $0\le p\le1$ the exponent in the denominator of $M$ may be improved to $-(1-p)/\gamma$. A further sharpening is given below.

## Two ratios and a filter difference

For $p\ge1$ the [earlier theorem](FORMAL.md) applies. For $0\le p\le1$ put

$$
 D=\alpha+\beta y^p z^{1-p},\quad D_0=\alpha+\beta z,
 \quad h=(\log y)'=x/D-1,\quad j=(\log z)'=(y/z)^\gamma-1,
$$

$$
 f=(1+d-x-by)/k,\qquad q=\log(y/z),\qquad L=f-z .
$$

Then $f'=a(y-f)$, $q'=h-j$, $L'=a(y-z)-zj-aL$. In particular $L$ can have either sign. The key observation is

$$
 jh\le j(x/D_0-1),\qquad
 x-D_0=-A(z-1)-b(y-z)-kL. \tag{2}
$$

Indeed $D-D_0$ has the sign of $j$ or is zero and $x>0$.

On the compact positive omega-limit set, extrema are attained on complete trajectories. The minimum of $f$ is positive since there $f=y$. At a maximum of $x$, $x'=a+b-ax-byx/D$ gives $x\le1+d$. Thus $h\le R-1$. The logarithmic derivatives of $y/f$ and $w=(y/z)^\gamma$ are $h-a(y/f-1)$ and $\gamma(x/D-w)$, respectively. Evaluating each at its own maximum gives $f\ge ay/(a+R-1)$ and $w\le R$. At the maximum of $y$, $x=D$, so

$$
 A=by+kf+\beta y w^{-(1-p)/\gamma}\ge [b+ka/(a+R-1)+\beta R^{-(1-p)/\gamma}] y .
$$

Consequently $y,z\le M$, the latter by $z=y$ at its maximum. Also $M>1$ since $k>0$ and $R>1$.

Set $W=(y-z)/j$ for $j\ne0$, extended by $W=z/\gamma$ at $j=0$. Here $W$ is a divided difference, distinct from the original model coordinate. Put $B=aW-z$. Then $L'=Bj-aL$ and

$$
 -(1-a)M\le B\le aM/\gamma .
$$

In fact $W\ge z$ by comparing $t^\gamma$ with $t$ on either side of one for $t=y/z$. Also $W\le\max(y,z)/\gamma$ by the mean value theorem for $t^\gamma$.

## Energy

Put $C=\max(1,a/\gamma)$ and $\eta=k/(\alpha C M)$. Use

$$
 E=\frac{e^{\gamma q}-1}{\gamma}-q+
 A\int_1^z\frac{u-1}{u(\alpha+\beta u)}\,du+\frac{\eta}2 L^2.
$$

Each term is nonnegative, with common zero only at equilibrium. By (2),

$$
 E'\le -\left(1+\frac{bW}{D_0}\right)j^2
       -a\eta L^2+\left(\eta B-\frac{k}{D_0}\right)Lj. \tag{3}
$$

Here $|\eta B-k/D_0|\le2k/\alpha$ and (1) is exactly $a\eta\ge(k/\alpha)^2$. Completing the square leaves $E'\le-b(y-z)j/D_0\le0$, strictly if $j\ne0$. If $j=0$ then (3) is strictly negative unless $L=0$.

At a minimum of $E$ on the limit set the forward orbit must therefore have $j=L=0$ throughout. Hence $y=z=f$ and $z'=0$, so $h=0$ and (2) implies $z=1$. The minimum point is equilibrium. For stability the same nonincrease holds in a full neighborhood of equilibrium since $M>1$, and the positive minimum on any sufficiently small sphere prevents first exit from inside a lower sublevel. The original orbit therefore converges since its limit set contains the stable equilibrium.

## Sharper choice of coefficient

The bound on $B$ can be improved to $-uM\le B\le vM$ with

$$
 u=1-a,\qquad v=\max(a/(2\gamma),a/\gamma-1).
$$

For $y\le z$ use the concave tangent $j\le\gamma(y/z-1)$ and divide by negative $j$ when $y<z$. For $y>z$ use $j\ge\gamma\log(y/z)\ge2\gamma(y-z)/(y+z)$, where the latter inequality follows by differentiation. Thus $B\le a(y+z)/(2\gamma)-z$, giving the stated maximum according to the sign of the coefficient of $z$.

Let $\theta=\alpha/(\alpha+\beta M)$ and $\eta=\lambda k/(\alpha M)$. The absolute cross coefficient in (3) is at most $(k/\alpha)\max(1+\lambda u,\lambda v-\theta)$ since $\theta\le\alpha/D_0\le1$. Taking $\lambda=1/u$ or $(1+\theta)/(v-u)$ in the respective branches shows that the following condition also suffices.

$$
 kM\le a\alpha
 \begin{cases}
 1/u & v\le(2+\theta)u,\\
 4(1+\theta)(v-u)/(v+\theta u)^2 & v>(2+\theta)u .
 \end{cases}
$$

Each choice makes the squared cross coefficient at most $4a\eta$, preserving the strictly signed $b$ term.

## Examples

At $a=\gamma=1/100$ both pairs in the table satisfy (1) for all $p\ge0$. The [rational checks](extension_checks.py) bound $(1+d/\beta)R^{100}$ by the indicated ceiling.

| $b$ | $\beta$ | Ceiling | $k$ times ceiling | $\alpha a$ |
| --- | --- | --- | --- | --- |
| $10^{-9}$ | $1/10$ | $41000$ | $4059/10^6$ | $9/1000$ |
| $10^{-35}$ | $1/2$ | $13\cdot10^{29}$ | $1287/10^6$ | $1/200$ |

At $p=0$ both have $K_1=K_0>1$ in the [power comparison](POWER.md), $a\beta/b>1$ in the square test, and $a<1/2$ excludes the wide and rate alternatives. The earlier [kinetic certificate](KINETIC.md) misses both, since the first has $R<2$ and the second has $R\beta/k>100/9$.

A different regime is $a=\gamma=t\le1/16$, $\beta=t\log(1/t)$, $b=t^4/8$. Then $\beta<1/2$, $d=t^3/8<\beta$, and

$$
 R^{1/t}\le\exp((d+2\beta)/t)=e^{t^2/8} t^{-2}<2t^{-2}.
$$

Hence $M<4t^{-2}$ and $kM< t/2\le\alpha t$. This permits $\beta/a\to\infty$ with polynomially small $b$, while the product test at $p=0$ fails since $K_1\ge\beta/a>1$. These comparisons concern sufficient conditions only. No unrestricted claim is made.
