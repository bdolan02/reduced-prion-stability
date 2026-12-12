# A weighted energy for equal, slow filter rates

**Theorem.** Consider the positive autonomous equations in [the main note](NOTE.md). Write $a=\delta/\mu$, $b=Q_\ast/V_\ast$, $\alpha=(1+\omega M_p Q_\ast)^{-1}$ and $\beta=1-\alpha$. Define

$$
 \sigma=1+b/a,\quad \ell=b(1-a)/a,\quad
 T=\sigma/\alpha=R_0,\quad R=T\beta/\ell .
$$

The endemic equilibrium is Lyapunov stable and attracts every positive solution if

$$
 a=\gamma=1/100,\qquad p=0,\qquad b>0,\quad 0<\beta<1,
 \qquad 2\le T\le11/5,\qquad 0<R\le100/9.
$$

Equivalently, for each permitted $T$ choose $(T-1)/1200\le b<(T-1)/100$ and $\beta=1-(1+100b)/T$. At $T=11/5$ this includes the segment $.001\le b<.012$ with $\beta=1-(1+100b)/(11/5)$. Its left endpoint has $\beta=1/2$. There the left side of the [quadratic test](SQUARE.md) is $64.4$, well above $1$. The argument below uses a different energy. Its kinetic term has a weight depending on the ratio of the two filter outputs. We pay for the variation of that weight using part of the velocity dissipation.

This is a computer-assisted mathematical proof. The [integer checker](kinetic.py) and its [output](kinetic.txt) cover the compact rectangles in Section 5. The differential argument and tail estimates are written out here. This result has no Lean verification.

## 1. Bounds on complete trajectories

Work in the coordinates of [the two-filter argument](FILTERS.md), using $u$ for time and a dot for its derivative. Let $D=\alpha+\beta z$, $P=x/D$, $h=P-1$ and $j=(y/z)^a-1$. Here $h$ is a velocity. The equations are

$$
 \dot x=a+b-ax-byP,\qquad (\log y)^{\cdot}=h,\qquad
 (\log z)^{\cdot}=j.
$$

The positive orbit bounds in [FILTERS.md](FILTERS.md) give compact closure in the positive orthant and complete trajectories through every point of its omega-limit set. The Jacobian at $(1,1,1)$ has characteristic polynomial
$(s+a)(s^2+(a+b)s+b+a\beta)$, so the equilibrium is locally exponentially stable. It suffices to find the equilibrium in the omega-limit set of each positive orbit.

On such a set put $f=(\sigma-x-by)/\ell$. We have $\dot f=a(y-f)$ and $(z^a)^{\cdot}=a(y^a-z^a)$. On complete bounded trajectories these are averages of $y$ and $y^a$ against the same probability density $ae^{-as}$ on the past. Concavity gives $z\le f$. Since $T=1+\ell(R+100/99)$ we have $\ell\ge.0825$ and $1/12\le b/a\le1.2$. It follows that $0<z\le f<\sigma/\ell<14$ and $P<T\le2.2$. The history inequality $y(u-s)\ge y(u)e^{-1.2s}$ gives $f\ge y/121$.

On any interval with $y\le.1$, the identity
$(x+by)^{\cdot}=a+b-a(x+by)-b(1-a)y$ bounds the sum from below. While $z\ge1$ there, $j\le .1^{.01}-1<-.02$, so after 135 time units $z\le1$. After 280 units

$$
 x\ge(1+.9 b/a)(1-e^{-2.8})-.1 b>1.
$$

This would imply $h>0$. A minimum of $y$ on the limit set has $h=0$. If that minimum is below $.1$, the preceding 280 units must therefore contain a point with $y>.1$. Since $h>-1$, we obtain $y>e^{-283}$ throughout.

On $f\le.1$ we have $y\le12.1$, $z\le.1$, $x\ge\sigma-.22(\sigma-1)$ and

$$
 P\ge T\frac{.78+.22/\sigma}{.9+.1T/\sigma}
 \ge .78 T+.22\ge1.78 .
$$

The fraction increases with $1/\sigma\ge1/T$. A stay of 370 units would increase $\log y$ by at least $.78\cdot370>286$, impossible since $12.1<e^3$. Thus $\dot f\ge-.01f$ gives $f\ge.1e^{-3.7}>.0024$, and

$$
 \frac{T-P}{T-1}\ge\frac{\ell f}{\alpha(T-1)}
 =\frac{T f}{R+100T/99}>.00036 .
$$

## 2. Kinetic term

Use the independent coordinates $t=\log(f/y)$ and $q=\log(z/f)$ for the two ratios. Put
$Q=-q\ge0$, $U=e^{-t}=y/f\le121$, $A=a(U-1)$ and $\Delta=j-A$. Then $t\ge-\log121>-5$, $j=e^{a(Q-t)}-1$, $\dot t=A-h$ and $\dot q=\Delta$. Set

$$
 C=\sigma\beta z/y+\alpha(b+\ell f/y)=(\sigma-\alpha P)D/y,\qquad
 m=\ell f/(yC),\quad n=\beta z/(yC),\quad c=b/C-mA .
$$

Define
$$
 W(P)=-\frac{\log P}{\sigma}
       -\frac{\sigma-\alpha}{\alpha\sigma}\log\frac{\sigma-\alpha P}{\sigma-\alpha}.
$$

Here $W(1)=0$ and $W_P=h/[P(\sigma-\alpha P)]$, so $W\ge0$. Differentiating $DP+by+\ell f=\sigma$ gives $D\dot P=-byh-\ell f A-\beta zPj$. Thus

$$
 \dot W=-c h^2/P-h(mA+n j).
$$

For later use write
$$
 r=R e^{-Q},\quad r_*=(100/9)e^{-Q},\quad
 \lambda=1/(1+r),\quad \kappa=1/99,\quad
 M=\lambda/\alpha,\quad N=\lambda r/\sigma,\quad d=(1+\kappa\lambda U)^{-1}.
$$
Here $\lambda$ is local notation for a scalar weight. Direct substitution gives
$m=Md$, $n=Nd$, $M/N=T/r$ and $\alpha c=.01(1+\kappa U)/(1+r+\kappa U)>0$.

Set $\rho_*=.016$ for $3.5\le Q\le5.5$ and zero elsewhere. Use
$$
 B=\rho_*(1+1/r_*),\qquad \rho(q)=B\lambda r,\qquad
 \mu(q)=\exp\left(\int_0^q\rho(s)\,ds\right).
$$
We have $\rho\le\rho_*$, $B<.37$ and $Br<.022$. We claim
$$
 c h^2/P-\rho\Delta W\ge0,\qquad\text{strictly if }h\ne0. \tag{1}
$$

For $P<1$ integrate $W_P$ backwards to get $\alpha W\le h^2/(2P)$. For $P>1$ the quantity
$$
 \alpha WP/h^2=\int_0^1\frac{vP}{(1+v(P-1))(T-1-v(P-1))}\,dv
$$
increases with $P$. Evaluate at $P=T-.00036(T-1)$ using Section 1. Dropping the negative logarithmic term and using $T\ge2$ gives an upper bound $\log(1/.00036)/(1-.00036)^2<8$. On the support of $\rho$, maximizing $U^a e^{aQ}-.99-.01U$ over $U>0$ gives $\Delta\le.99(e^{Q/99}-1)<.057$. There
$$
 \alpha c\ge.01/(1+r)>.0074>8\cdot.016\cdot.057 .
$$
This proves (1).

## 3. Potential term and convergence

Set $\chi=.85$ for $2.6\le Q\le6.5$ and zero elsewhere. Write $j_0=e^{aQ}-1$ and $G_0(Q)=\chi N j_0$. Define $H$ by
$$
 H(0,q)=\int_0^q\mu(s)[-n(0,s)j(0,s)+G_0(-s)]\,ds,\qquad
 H_t=-\mu(mA+n j).
$$
Subscripts denote partial derivatives in $(t,q)$. We have $m_q=-\sigma mn$, $n_t-n_q=-\alpha mn$ and $j_t=j_q$. Differentiating the integral in $t$ with respect to $q$ gives
$$
 H_q=\mu(-n j+G),\qquad G(0,q)=G_0(Q),\qquad
 G_t=(\sigma n-\rho)m A-(\alpha m+\rho)n j . \tag{2}
$$
These identities hold off the switching levels. The potential and weight are locally Lipschitz. On each switching level $\dot q=0$ almost everywhere in its time preimage. There only the continuous partial derivative in $t$ contributes to the chain rule almost everywhere.

Combining these identities gives
$$
 -\frac1\mu\frac{d}{du}(\mu W+H)
 =c h^2/P-\rho\Delta W+S,\qquad
 S=mA^2+n j^2-\Delta G. \tag{3}
$$
We prove below that $S>0$ unless $t=Q=0$, where it vanishes. By (1) this energy is nonincreasing along complete trajectories in the limit set. Choose a point minimizing it on that compact set. Its forward orbit has constant energy. Thus $h=A=j=0$ almost everywhere and hence everywhere by continuity. It follows that $y=f=z$, $x=D$ and then $y=1$ by the affine identity. Local stability now gives convergence of the original orbit.

## 4. Sign of the filter term

**Negative $t$.** Put $v=-t$ with $0<v\le\log121<5$. Then $A,j>0$. If $\Delta\le0$, use $G_0\ge0$ and
$$
 (mA)_v=m(.01+dA)\ge\sigma mn A\ge-G_v
$$
since $\sigma n\le d$. Thus $G\ge-mA$, giving $S\ge mAj+n j^2>0$.

If $\Delta>0$, then $\sigma n=\lambda r d\ge\rho$ throughout $[0,v]$ because $d\ge.45>B$ there. Using (2), $\alpha m\le1$, $n\le N$ and monotonicity of $j$ gives
$G\le N[\chi j_0+(1+\rho_*)v j]$. Since $M/N=T/r\ge2/r_*$, it suffices that

$$
 \frac{(2/r_*)A^2+j^2}{1+\kappa e^v}>
 \Delta[\chi j_0+(1+\rho_*)v j]. \tag{4}
$$

For $v\le.1$ use $(1+\kappa e^v)^{-1}>.988$, $j_0\le j$, $\Delta\le j$, and $\chi+(1+\rho_*)v\le.9516$. For $Q\ge15$, $\chi=\rho_*=0$. When $v\le.3$, use $(1+\kappa e^v)^{-1}\ge.45$. Otherwise multiply (4) by $r_*/2$. The right side is at most $(50/9)e^{.1-.98Q}v<.000003v$, while the left side is at least $.45\cdot.0001v^2$. This leaves $Q\in[0,15]$, $v\in[.1,5]$ for the checker, which tests (4) even on the extra points with $e^v>121$ whenever its sign test requires it.

**Nonnegative $t$.** Put $X=-A=.01(1-e^{-t})$. We have $d\ge.99$ and $\Delta=j+X$ increases with $Q$ and decreases with $t$. Equation (2) becomes
$$
 \frac{1+r}{N}G_t=-T d(d-B)X-d(d+Br)j. \tag{5}
$$
If $\Delta\ge0$, then $j\ge-X$ on the entire initial segment from $0$ to $t$. Equation (5) gives
$$
 \frac{1+r}{N}G_t\le-d[T(d-B)-d-Br]X\le0.
$$
Indeed the bracket is at least $d-2B-Br>.228$. This proves $S>0$ when $\chi=0$ and $\Delta\ge0$, except at the origin.

If $\Delta<0$, $0\le t\le.25$ and $\chi=0$, we have $Q<t$ and $0<-\Delta\le.01t$. Throughout $[0,t]$ we have $X\le.01t$ and $j\le.011t$. In this case $B=0$ and (2) gives $G\ge-MN(.01\sigma+.011\alpha)t^2$. At the endpoint $X\ge.008t$. Since $\sigma N<1$ and $T\ge2$ we get $S/M\ge t^2(.99\cdot.008^2-.000155t)>0$.

For $Q\ge15$ and $\Delta<0$, again $t>Q$. Here $G_t\ge0$ after $Q+3$ since $-j\ge1-e^{-.03}>.029>TX$. Using $X\le.01$ and $j_+\le .01(Q-t)_+ e^{.01Q}$ in (2) gives
$$
 G/M\ge-N\sigma[.01(Q+3)+.005Q^2e^{.01Q}].
$$
Replacing $N\sigma$ by $(100/9)e^{-Q}$ gives a bound on the magnitude of the right side below $.00001$ at $15$, decreasing thereafter. Together with $X>.009$ and $-\Delta<1$ this gives $S>0$.

## 5. Reduction to rectangles in two variables

Suppose $0\le Q\le15$ and $t\ge0$. Write
$$
 I_X=.01(t+e^{-t}-1),\qquad I_j=100e^{.01Q}(1-e^{-.01t})-t,
$$
the integrals of $X,j$ from zero to $t$. Integrate (5), keeping the error $\eta$ from replacing $d$ by one. This yields
$$
 (1+r)G/N=(1+r)\chi j_0-T(1-B)I_X-(1+Br)I_j+\eta
$$
with
$$
 -\kappa[.005 BT+.01(2+\rho_*)e^{-Q}]
 \le\eta\le\kappa[.01T+(2+\rho_*)j_0].
$$
Indeed $1-d\le\kappa\lambda e^{-t}$, $1-d^2\le2\kappa\lambda e^{-t}$, and $\lambda(2+Br)\le2+\rho_*$. Use $\int_0^\infty e^{-t}X\,dt=.005$, $j_+\le j_0$ and $(-j)_+\le.01(t-Q)_+$. At $t=50$ we have $I_j\le100e^{.15}(1-e^{-.5})-50<-4$ and $I_X<.5$, so $G>0$. For larger $t$, $\Delta<0$ and $G_t\ge0$ since $j<-.029$ and $TX\le.022$. This settles the upper tail.

On the remaining rectangles put $A_0=.99T X^2$, $D_0=.99j^2-\Delta\chi j_0$. Using $d\ge.99$ gives

$$
 (1+r)S/N\ge A_0+D_0+\Delta[T(1-B)I_X+I_j-\eta]
     + A_0/r+(D_0+\Delta B I_j)r . \tag{6}
$$

For fixed $r$ the adverse choice of the error endpoint depends on the sign of $\Delta$ alone. The resulting lower bound is affine in $T$, so it suffices to test $2$ and $11/5$. For lower bounds $A_*,B_*$ on the coefficients of $1/r,r$ in (6), the infimum of $A_*/r+B_*r$ over $0<r\le r_*$ is $A_*/r_*+B_*r_*$ if $A_*\ge B_*r_*^2$ and $2\sqrt{A_*B_*}$ otherwise. The latter case implies $B_*>0$. Enlarge $r_*$ to its upper interval endpoint for this step. Thus only $Q,t$ require subdivision.

### Reproduction

Run `python3 -IB kinetic.py` with Python 3.9 or later. [The output](kinetic.txt) lists the two endpoints of each $Q$ interval in tenths, whether time coordinate $t$ is negative, and the number of accepted terminal rectangles. The [code](kinetic.py) covers $Q\in[0,15]$ and the two remaining ranges

* $v\in[.1,5]$ in (4), with the analytical shortcut for $\Delta\le0$.
* $t\in[.25,50]$ in (6), extended down to zero for $\chi>0$, with the analytical shortcut for $\chi=0$ and $\Delta\ge0$.

The checker first verifies scalar comparisons with rational Taylor bounds, using the degree 80 sum for $e^x$ at $0\le x\le16$ with the first omitted term divided by $1-x/82$ as the tail bound. In Section 1 the coarse endpoint $2\cdot.0024/(100/9+220/99)$ equals $.00036$. Strictness comes from $f>.0024$.

All interval endpoints use integer multiples of $10^{-18}$ with directed rounding. For the exponential, reduce the absolute argument by $64$, sum through degree 21, add one upper unit for the tail since $3/22!<10^{-18}$, square six times and use a reciprocal for negative arguments. The integral $I_j$ increases in $Q$ and is concave in $t$ with maximum at $t=Q$. For $\Delta$ use the monotonicities above. The partitions cover both adjacent choices of constants at each switch. A failure to certify a box by the depth limit raises an exception. All ten domains passed, with 18,919 terminal rectangles. A separate arithmetic replay used a different exponential enclosure and the endpoint and vertex test on a quadratic in $r$.

## 6. Persistence near each parameter point

The conclusion also holds in some relative neighborhood of each point of the stated family, allowing $a,\gamma,b,\beta,p$ to vary independently in the admissible domain. This argument gives no explicit neighborhood size.

To see this, fix one parameter point. The strict Hurwitz property gives a single positive definite quadratic form with strictly negative derivative in a common small punctured ball at nearby parameters. Take a small common open sublevel in that ball. Every orbit entering it converges to equilibrium. If there were counterexamples at parameters converging to the fixed point, their omega-limit sets would avoid this open sublevel.

These sets lie in a common compact subset of the positive orthant. On complete trajectories the sum $x+by$ satisfies a scalar linear upper inequality with uniform positive decay. The filter for $z^\gamma$ then gives a uniform upper bound. The lower comparison for $x$ and the small-$y$ excursion argument of [FILTERS.md](FILTERS.md) are uniform on a sufficiently small compact parameter neighborhood since $a,b,\gamma,\alpha$ stay bounded away from zero and $0\le p<1$. If the minimum of $y$ on any one of the limit sets lies below the common threshold $e$, take a complete trajectory through a minimizing point. It must exceed $e$ somewhere in the preceding interval of fixed length $L$ from that argument, since otherwise the derivative at the minimum would be positive. Hence the minimum is at least $e\,\exp(-L)$, independently of the initial state. The filter then bounds $z$ away from zero.

Choose a complete orbit on each of these sets. Uniform boundedness of the derivatives and compactness give a subsequential limit on compact time intervals, solving the limiting equations by their integral form. This positive trajectory avoids the common open sublevel for all time, contradicting the convergence just proved.

This argument concerns the autonomous reduction of [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789). Codex agents developed and checked the proof. No claim of priority or of a resolution for arbitrary parameters is intended.
