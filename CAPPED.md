# A positive exponent at equal rates

**Theorem.** For the [positive autonomous equations](NOTE.md) with $R_0>1$, the endemic equilibrium is Lyapunov stable and attracts every positive forward solution if
$$
 a=\delta/\mu=1/10,\qquad \gamma=1/10,\qquad
 \beta=1/2,\qquad p=1/20,\qquad b=Q_\ast/V_\ast\ge1/200 .
$$
The [zero-power result](BRIDGE.md) includes a neighborhood uniform over all $b>0$ without specifying its size. This theorem gives a particular positive exponent, including both $b=1/100$ and $b=1/200$. The [uniform small-coupling theorem](SMALL_UNIFORM.md) applies separately for sufficiently small $b$. The [subsequent theorem](CURVED.md) covers the intervening range and permits any $p\ge0$.

The proof uses the energy of [SECANT](SECANT.md) with a different weight. Two inequalities below use the [integer interval checker](capped.py). Its [output](capped.txt) covers continuous boxes, including the parameter intervals. This is a computer-assisted written proof without Lean verification.

## 1. Domain and energy

Keep the normalized equations and the compact positive omega-limit set of [SECANT, Section 1](SECANT.md). Write $\lambda=a/b\in(0,20]$, $X=1-x$, $k=1+\lambda X$, $Q=X^2/x$ and
$$
 Y=y^{1/20},\quad Z=z^{1/20},\quad
 D=(1+YZ^{19})/2,\qquad D_1=(1+Z^{19})/2 .
$$
On complete trajectories $k=y/10+9f/10$ where $f$ is the exponential average of $y$ at rate $1/10$. By the filter for $z^\gamma$ at the same rate, Jensen gives $z\le f$. Moreover $P=x/D<2(1+1/\lambda)$. At the maximum of $y/f$ we have $a(y/f-1)=P-1$. Use the resulting lower bound on $f/y$ at a maximum of $y$, where $x=D\ge1/2$. As in [the filter difference estimate](DIFFERENCE.md), this gives
$$
 y,z\le\frac{10+5\lambda}{1+0.9/(1.1+2/\lambda)}
 =\frac{(10+5\lambda)(11\lambda+20)}{20\lambda+20}\le63 .
$$
Indeed $55\lambda^2-1050\lambda-1060\le0$ at both endpoints and the quadratic is convex. In particular $0<Y,Z<5/4$.

Use $V_0$, $R$, $m(y)$ and the branch $x\ge1$ of [SECANT, Sections 2–4](SECANT.md). In the present variables
$$
 M=1/m(y)=\sum_{i=0}^9Y^{2i},\qquad
 \ell=-ym'(y)/m(y)=\frac{\sum_{i=0}^9 iY^{2i}}{10M}.
$$
Here $M$ denotes a polynomial. Both $M$ and $\ell$ increase with $Y$, since the derivative of the weighted mean in $\ell$ with respect to $\log Y$ is twice the corresponding variance. In particular $0\le\ell\le9/10$.

For $x<1$ take
$$
 g=\min(1,3m(y)),\qquad
 H(t,y)=\frac{m(y)}{1+\lambda t g},\qquad
 V=V_0+\frac1b\int_0^X\frac{t H(t,y)}{1-t}\,dt .
$$
Write $h=\lambda X g$, $J=1+h$, $H_\ast=m(y)/J$, $G=g(1-y)$, and set $n=1$ for $M\le3$, $n=2$ for $M>3$. The new contribution from differentiation in $y$, normalized by $H_\ast Q$, uses
$$
 T=\ell(1+h)\int_0^1\frac{v x}{(1-Xv)(1+hv)^n}\,dv .
$$
Indeed $-yH_y=\ell m(y)/(1+\lambda t g)^n$ on the smooth pieces. The function $V$ is locally Lipschitz and the two formulas agree in value at $M=3$. There $y'=0$ almost everywhere on that level set, so the derivative along the trajectory can use either side almost everywhere. At $x=1$ the added terms vanish to second order. As $x/(1-Xv)\le1$ and $(1+h)v\le1+hv$, we have $0\le T\le\ell$. Equation (8) of [SECANT](SECANT.md) becomes
$$
 \frac{D V'}{H_\ast}=-JR/m(y)+X(1-D)+\lambda X^2G
 -(1+\lambda)D Q+10\lambda (D-x) T Q . \tag{1}
$$

## 2. When $D\le x<1$

Put $\Delta=1-D\ge X$. For $y\ge1$ the bound $R\ge\gamma\Delta^2$ and $H_\ast\le\gamma$ from [SECANT](SECANT.md) suffice. For $y<1$ use $X\Delta+X(J-1)(1-y)\le JX\Delta+X(J-1)D$. Thus
$$
 \frac{D V'}{J H_\ast}\le X\Delta-R/m(y)-C DQ,\qquad
 C=(1+\lambda-\lambda x)/J=k/J\ge1.
$$
Only $y<z<1$ needs consideration by (4) of [SECANT](SECANT.md). For $Y\ge17/20$, put $u=-\log y$. Then
$$
 K(u)=u/(1-\exp(-u))
 \le K(20\log(20/17))\le(60/17)/(1-(17/20)^{20})<4 .
$$
Here $K$ increases and $\log(20/17)\le3/17$. Thus $K(u)(X+x/C)<4$ and [the logarithmic comparison](SECANT.md#5-the-logarithmic-case) gives strict decrease.

For $0\le Y\le17/20$, $0\le Z\le1$, `below` in the checker verifies
$$
 \frac{R}{m(y)}=
 \frac{Z^{19}(1-Y)(1-Y^{20})+(1+YZ^{19})(1-Z^{19})(1-Z^2)M/2}{1+Z^{19}}
 >\frac{25}{289}(1-YZ^{19})^2 .
$$
The expressions extend by continuity to the added edges. The checker splits each coordinate into 256 equal parts. It uses the lower endpoint for each increasing nonnegative factor of the numerator and the upper endpoint for each decreasing factor, reversing these choices for the denominator. The bound on the right uses the lower endpoints of $Y,Z$. Since $D\ge1/2$, the right side is at least $(1-\sqrt D)^2$. This suffices by
$$
 (1-\sqrt D)^2-X(1-D)+DQ=(x-\sqrt D)^2/x .
$$

## 3. When $D>x$ and $x<1$

Let $\mu_0=1-x/D\in(0,1)$. Dividing (1) by $DQ$ gives
$$
 S=\lambda(G-1)+\mu_0(10\lambda T-1/X-\lambda G)
   -\frac{R}{m(y)D}\frac{Jx}{X^2}. \tag{2}
$$
Since $G\le1$ and $T\le9/10$, $10\lambda X\le1$ immediately implies $S<0$. For the remaining cases `run` covers the parameter bands with endpoints
$$
 0,1,3,5,7,9,11,13,15,17,18,19,20 .
$$
The actual parameter is positive. In a band with lower and upper endpoints $l,L$, multiply (2) by $L/\lambda$. An upper bound follows by replacing $1/\lambda$ by $1/L$ in negative terms,
$$
 \frac L\lambda S\le L(G-1)+\mu_0(10 L T-1/X-L G)
 -\frac{R}{m(y)D}\frac{(1+L Xg)(1-X)}{X^2}. \tag{3}
$$
The right side still uses the true value of $T$.

Each band starts with $X\in[0,1]$, $Y,Z\in[0,5/4]$. Boxes are discarded only by an elementary case above, $y>63$, or the necessary condition
$$
 \max\{lX,(y+9z)/10-1\}\le\lambda X\le L X .
$$
For the rest the checker bounds (3) as follows.

* Bound $G$ from above at the lower $Y$. It decreases continuously, with expressions $1-Y^{20}$ for $M\le3$ and $3(1-Y^2)$ thereafter. Its total coefficient is $L(1-\mu_0)>0$. If rounding the lower $M$ down to $3$ switches the formula, the point is below $Y=1$, where using $1-Y^{20}$ gives an upper bound.
* Bound $-1/X$ using the upper $X$, enclose $\mu_0$ using $D$ and the interval for $X$, then choose its upper or lower endpoint according to the sign of its coefficient. In the last factor use the upper $X$ and the lower $g$. For the nonnegative remainder use
$$
 \frac{R}{m(y)D}=
 \frac{2Z^{19}|Y-1||Y^{20}-1|}{(1+YZ^{19})(1+Z^{19})}
 +\frac{|Z^{19}-1||Z^2-1| M}{1+Z^{19}}.
$$
Each absolute value is bounded below by distance from the interval to one.
* For $T$, use the upper $\ell$ and the lower $X$ since $(1-X)/(1-Xv)$ decreases in $X$. Enclose $h=(\lambda X)g$ by the necessary condition and the bounds on $g$. For $n=1$ use the upper $h$, since $(1+h)/(1+hv)$ increases in $h$. This also bounds the other branch on a box crossing $M=3$. For $n=2$ use the lower $h$. Indeed the substitution $u=(1+h)v/(1+hv)$ gives the integral including its prefactor $1+h$ as the integral of $xv/(1-Xv)$ in $u$, and $v=u/[1+h(1-u)]$ decreases with $h$.
* At these chosen endpoints set $F(v)=x(1+h)/[(1-Xv)(1+hv)^n]$. This is convex since $(\log F)''\ge0$. Its chords on a uniform mesh of $N$ parts give
$$
 \int_0^1 v F(v)\,dv\le
 \frac{F(0)+\sum_{i=1}^{N-1}6i F(i/N)+(3N-1)F(1)}{6N^2}.
$$
The endpoint uses the lower $X<1$. The checker takes the smaller of the resulting bound on $T$ and $\ell$.

## 4. Certificate and conclusion

Run `python3 -I -B capped.py`. The checker uses Python integers at scale $10^{10}$, with integer floors and ceilings directed outward. Its upper comparison uses meshes of 12, 40 or 160 parts, bisecting a box if the test remains inconclusive. Every split retains the common endpoint. A failure to certify, a subdivision limit, or a disabled assertion causes a failure of the run. [The output](capped.txt) records 65,536 rectangles below and 639,548 leaves above, including elementary exclusions. The latter count is the sum over all 12 bands.

Thus $V$ decreases strictly wherever $x\ne1$ along complete trajectories in the limit set, in the almost-everywhere sense. The minimum argument of [SECANT, Section 6](SECANT.md#6-conclusion-and-verification) gives convergence and Lyapunov stability. This is an interval-assisted mathematical proof. The checker is outside Lean.
