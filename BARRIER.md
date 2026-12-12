# A uniform small-coupling region from an excursion bound

**Theorem.** In [Gabriel’s autonomous reduction](NOTE.md) assume $R_0>1$ and the rate hypotheses there. Write $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. The positive equilibrium is Lyapunov stable and attracts every positive solution whenever

$$
 \boxed{\quad a\ge 1/10,\quad \gamma\ge 1/10,\quad
 0<b\le 1/1000,\quad 0\le\beta\le1/2,\quad p\ge0.\quad}
$$

The [small-coupling existence argument](COUPLING.md) left the size of the interval unspecified. Here both rates, the saturation fraction and $b$ can vary independently. The proof combines a differential inequality with a [rational interval certificate](barrier.py). It is a computer-assisted written proof. The continuous argument and the checker have no Lean verification.

For example, take $\lambda=101/1000$, $\delta=1/10$, $\mu=1$, $\tau=2$, $\omega M_p=1000$, $\gamma=1/10$ and $p=0$. Then $V_\ast=1$, $Q_\ast=1/1000$, $\beta=1/2$ and $R_0=101/50$. The [product test](POWER.md) gives $K_1=K_0=509/100$ and the [simple small-coupling criterion](DIFFERENCE.md) also fails. Both earlier tests are sufficient conditions. The theorem above establishes convergence at this point.

## 1. The energy test

The [earlier theorems](FORMAL.md) cover $a\ge1$, $\gamma\ge1$, $p+\gamma\ge1$ or $\beta=0$. Use the remaining range and the variables of [the filter difference argument](DIFFERENCE.md). In particular

$$
 \alpha=1-\beta,\quad d=b/a,\quad k=(1-a)d,\quad
 D_0=\alpha+\beta z,\quad h=(\log y)',\quad j=(\log z)'=(y/z)^\gamma-1 .
$$

On the compact positive omega-limit set of any orbit, $x\le1+d$, $1+j\le R_0$ and $y,z$ are bounded above as in that argument. The continuous divided difference $W=(y-z)/j$ has $W=z/\gamma$ at equality. Write

$$
 K_*=\frac{k}{4\alpha},\qquad \theta=\frac{\alpha}{D_0},\qquad
 \eta=\frac{(k/\alpha)^2}{4a}.
$$

The quadratic upper bound on $E'$ in [equation (3)](DIFFERENCE.md#energy) is negative definite in $(j,L)$ if

$$
 \left|K_*(W-z/a)-\theta\right|
       < \sqrt{1+(b/\alpha)\theta W}. \tag{1}
$$

Indeed, its cross coefficient is $(k/\alpha)[K_*(W-z/a)-\theta]$ and $4a\eta=(k/\alpha)^2$. It suffices to prove (1) on the limit set. The minimum argument there forces $j=L=0$ on an entire forward orbit, hence the equilibrium belongs to that set. At equilibrium the inequality is strict by the same bounds applied to the constant solution. Continuity gives a neighborhood on which the same energy proves Lyapunov stability. Thus the original orbit converges. Some parameter boxes use the simple criterion of [the same argument](DIFFERENCE.md) directly, with its own choice of $\eta$.

## 2. Bounds for a whole parameter box

Use subscripts $0,1$ on $a,g,b,\beta$ for lower and upper endpoints, with $g_0\le\gamma\le g_1$. The code uses rational constants

$$
 R=\frac{1+b_1/a_0}{1-\beta_1},\qquad c=1+\frac{1-a_1}{a_1+R-1},
 \qquad P\ge R^{1/g_0},\qquad
 K=\frac{(1-a_0)b_1}{4a_0(1-\beta_1)} .
$$

Here $R\ge R_0$ and $K\ge K_*$. The earlier bound on $y,z$ gives

$$
 y,z\ \le\
 \frac{b/a+\beta}{b[1+(1-a)/(a+R_0-1)]+\beta R_0^{-1/\gamma}}
 \ \le\ \frac{b/a_0+\beta}{bc+\beta/P}
 \ \le\ M:=\max\left(\frac1{a_0 c},\frac{b_0/a_0+\beta_1}{b_0 c+\beta_1/P}\right).
$$

The middle expression is a weighted average of $1/(a_0 c)$ and $P$ with weights $bc,\beta/P$. The fraction of the second weight is largest at $b=b_0,\beta=\beta_1$. All boxes have $\beta_1>0$. A zero lower endpoint for $b$ only enlarges the bound.

If $4KM\le1/10$ then $kM\le\alpha\min(a,\gamma)$, as required by the simple criterion. Every box touching $\beta=0$ passes this step. In the other boxes put

$$
 Z=1+\frac{b_1}{a_0\beta_0},\qquad
 r=\frac{1-\beta_0}{\beta_0},\qquad
 T(z)=\begin{cases}
 1&z\le Z,\\
 4Zz/(Z+z)^2&z>Z.
 \end{cases}
$$

Here $Z\ge1+d/\beta$ and $r\ge\alpha/\beta$.

## 3. A decreasing bound on upward excursions

Choose a rational $\nu>0$ such that

$$
 \nu\min\{R-1,(M/Z)^{g_1}-1\}<\min\{1,2Z/(Z+r)\}. \tag{2}
$$

We claim that on the part of the limit set where $y\ge z$,

$$
 y\le H(z):=M T(z)^\nu. \tag{3}
$$

At $y\ge z>Z$ we have $M/Z>1$, $0\le j\le\min\{R-1,(M/Z)^{g_1}-1\}$ and $D\ge D_0$. Consequently

$$
 h\le \frac{1+d}{\alpha+\beta z}-1
 \le-\frac{z-Z}{z+r}.
$$

Using $(z+Z)/(z+r)\ge\min\{1,2Z/(Z+r)\}$ for $z\ge Z$, we get

$$
 \left(\log\frac{y}{T(z)^\nu}\right)'=h+\nu j\frac{z-Z}{z+Z}<0 .
$$

A maximum of $y/T^\nu$ on this compact part cannot lie above $Z$. At an interior point a short backward step increases the ratio. At a boundary point $y=z>Z$, $j=0$ and $h<0$ imply $(y-z)'<0$, so a short backward step again stays in $y\ge z$ and increases the ratio. On $z\le Z$ the bound is just $y\le M$. This proves (3).

Set

$$
 \zeta=\min\left\{\frac{a_0}{(1-a_0)K}-r,\ \frac1{(10-1/a_1)K}\right\}.
$$

The checker verifies $\zeta\ge Z$ and $H(\zeta)\le\zeta$. At the maximum of $z$ we have $z=y$, so (3) and monotonicity of $H$ give $z\le\zeta$ on the entire limit set.

## 4. The two signs in (1)

The right side of (1) exceeds one. Since $W\ge z$, the lower side follows from

$$
 \theta-K_*(W-z/a)\le\frac{r}{r+z}+\frac{(1-a_0)K}{a_0}z\le1.
$$

The last step uses $r+z\le r+\zeta\le a_0/[(1-a_0)K]$. When $y\le z$, concavity gives $W\le z/\gamma\le10z$. Thus the upper side follows from $K(10-1/a_1)\zeta\le1$.

Now suppose $y\ge z$ and $z\in[l,u]\subseteq[0,\zeta]$. If $H(l)<l$ this is impossible by (3). Otherwise

$$
 W\le \frac{1}{10g_0}\sum_{i=0}^9 y^{i/10} z^{1-i/10}
 \le \frac{u}{10g_0}\sum_{i=0}^9 w_+^i=:\overline W,\qquad
 w_+\ge (H(l)/u)^{1/10}.
$$

The first step uses $t^\gamma-1\ge10\gamma(t^{1/10}-1)$ for $t=y/z\ge1$, by convexity in the exponent and $\gamma\ge1/10$. Apply the geometric sum and extend by continuity to equality. The second step uses monotonicity of each monomial in both variables, with $y\le H(l)$ and $z\le u$. The rounded root bounds the ratio at that corner of the rectangle. The actual $y/z$ elsewhere need not be bounded by $w_+^{10}$.

Write $\theta_-=(1-\beta_1)/(1-\beta_1+\beta_1 u)$. Since $b/\alpha=4aK_* /(1-a)\ge(4/9)K_*$, it suffices to check

$$
 K(\overline W-l/a_1)-\theta_-<
 \sqrt{1+(4/9)K\theta_-\overline W}. \tag{4}
$$

Indeed the upper-side difference with coefficient $4/9$ decreases with $\theta$, and $z/a\ge l/a_1$. For fixed $K_*\ge0$ its derivative in $W$ is at least $K_*(1-2/9)$. After these substitutions the difference is convex as a function of $K_*\in[0,K]$ because the square root is concave. It is negative at zero and by (4) at $K$, proving the upper side of (1).

## 5. Reproducing the finite inequalities

Run `python3 -I -B barrier.py` from this directory. The [checker](barrier.py) requires only the Python standard library. The [recorded output](barrier.txt) counts complete closed boxes and the final covering intervals.

1. `grid` checks the endpoints and ordering of four partitions. Taking the Cartesian product of adjacent closed intervals gives $3\cdot8\cdot12\cdot7=2016$ boxes. They include all endpoints. The ODE still requires $b>0$.
2. `upper_root` uses integer powers to round positive roots upward to a multiple of $2^{-16}$. It verifies the enclosing inequality before returning. This is used for $P$ and $w_+$.
3. The simple criterion handles 334 boxes. For each remaining box `certify` selects a rational $\nu$ by (2), raising positive terms to integer powers. If $\nu=m/n$, the function `height_power` evaluates $H(z)^n=M^n T(z)^m$ exactly.
4. Starting with $[0,\zeta]$, `cover` discards an interval only when $H(l)^n<l^n$. Otherwise it bounds $w_+$ using a $10n$-th root of $H(l)^n/u^n$. It tests (4) by sign and then, if necessary, squares positive sides. When inconclusive it checks both closed halves. Exhausting the depth limit raises an error.

The run covers 7,742 final intervals in the 1,682 remaining boxes. A separate arithmetic replay with individually enclosed monomials confirmed 320 exclusions and 7,422 strict upper bounds on the same partition. The computations test inequalities throughout each interval. They require no trajectory simulations.

The conclusion concerns the normalized autonomous system with the stated assumptions. It gives no estimate of convergence time and does not transfer by itself to the full growth-fragmentation equation or experimental systems.
