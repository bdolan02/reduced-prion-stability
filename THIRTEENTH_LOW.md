# The low side of the one-thirteenth proof

**Lemma.** In [the theorem's notation](THIRTEENTH.md), $\mathcal V'<0$ for $0<x<1$ and $0<y\le1$ on complete trajectories in the compact positive limit set. Both one-sided formulas at internal knots and the left formula at $y=1$ are included.

The [independent derivation](thirteenth_replay/low_review.md) gives detailed calculations for the comparisons below. This note specifies the primary certificate and its different bounds.

## 1. Data and history

In [low_thirteenth.py](low_thirteenth.py) the rows in `ROWS` give the endpoints of $1000\gamma$, endpoints of $\lambda$ (upper `None` denotes infinity) and 33 values of $10^4c(t)$ at $t=1/5+i/40$. Interpolate $c$ linearly and continue constantly to the left. Each row is positive and nondecreasing. For $0\le u\le13$ set
$$
 W_u(t)=\frac{1-t^u}{u(1-t^{13})},\qquad
 \Pi_u(t)=\frac{ut^u}{1-t^u}-\frac{13t^{13}}{1-t^{13}}.
$$
At zero exponent use the limits $-\log t$ for $(1-t^u)/u$ and $1/(-\log t)$ for the first term of $\Pi_u$. At $t=1$ the limits of $W_u,\Pi_u$ are $1/13,(13-u)/2$. Then $g=F W_{13\gamma}$ and $13\ell=\Pi_{13\gamma}$. As in [the derivative calculation](thirteenth_replay/low_review.md#derivative-and-profiles), both functions decrease weakly in $u$. In $t$, $W_u$ decreases and $\Pi_u$ increases weakly. The function $\eta=1+tc'/c$ is monotone on each open segment. Use both endpoints. Write $[\alpha,\Gamma]$ for the exponent interval.

For $k=1+\lambda X$, $N=1+\lambda$, set $L=\log(N/k)/a$ and $J_s=\int_0^s P_v\,dv$ in the backward notation of Section 4 of the theorem. The filter $f=(k-ay)/(1-a)$ has maximum less than $N$ on the compact limit set. At a maximum, $f'=0$ implies $f=y=k<N$. Splitting its integral at $L$, using $Ne^{-aL}=k$ and $y_s=ye^{s-J_s}$, gives
$$
 k\le y+(1-a)\int_0^L e^{-as}y_s\,ds
 \le ye^{(1-a)L}\le t^{13}(N/k)^{12}.
$$
In particular $X<k/N\le t^{13/12}\le t$, $1/\lambda\le t/(1-t)$ for $t<1$ and $X<12/13$ by strict concavity of $N^{12/13}$ at 1.

Use $\delta k^{13}\le t^{13}N^{12}$ and $N/k\ge c_0 t^{-13/12}$ with $(\delta,c_0)=(1,1)$ by default. For $D\le x$, $t\le13/20$ take $(2,1.055)$. Indeed $k_s\le ke^{as}$ gives $x_s\ge x(1-s/L)$ by convexity, and $D_s\le De^s$. Thus $J_{5/2}>.78$ since $L\ge-(169/12)\log t>50/9$. Splitting the integral at $5/2$ gives
$$
 \frac{k}{ye^{(1-a)L}}\le e^{-.78}+(1-e^{-.78})e^{-(1-a)(L-5/2)}
 <.46+.54\cdot .064<1/2 .
$$

There is a further improvement to $(4,1.12)$ when also $1/4\le t\le11/20$, $\gamma\le1/40$ and $y<z<1$. Now $L>8$. Until $J_s$ reaches $3/2$, $z_s\le ze^s$ gives $(y_s/z_s)^\gamma\ge (4^{-13}e^{-3/2})^{1/40}>3/5$. The backward filter implies $z_s\le ze^{2s/5}$. Hence $D_s\le De^{s-\min(J_s,3s/5)}$ and
$$
 J_s'\ge(1-s/8)e^{-s+\min(J_s,3s/5)}\quad (0\le s\le4).
$$
The routine `constants` proves $J_4\ge3/2$ in 400 steps. For $i/100\le s\le(i+1)/100$, use the right endpoint in $1-s/8$ and $-s$, and the left lower bound in the minimum. Bound $e^{-v}$ below by $(1-v/128)^{128}$ with seven downward squarings. The induction stops once the comparison reaches $3/2$. Now $(1-a)(L-4)>4$ and $e^{-3/2}+e^{-4}<1/4$. All numerical constants above are checked by rational inequalities including $c_0^{12}\le\delta$. The replay proves this improvement using [four integrals](thirteenth_replay/low_review.md#an-independent-comparison-for-the-factor-four).

## 2. The case $D\le x$

The program tests $g<1$ before using the strengthened exclusions. For $y=1$, $z\ge1$ or $z\le y$ the bound $R/m\ge(1-D)^2$ from [SECANT](SECANT.md) suffices in (1). In the remaining case $y<z<1$, put
$$
 A_0=1/W_{13\alpha},\qquad K_0=13(1+4\alpha^2)/4 .
$$
We use $R/m\ge\min(1,A_0/K_0)(1-\sqrt D)^2$. For completeness, $(1-z^\gamma)/(1-y^\gamma)$ increases with $\gamma$, and $1-z^\alpha\ge4\alpha v/(1+4\alpha^2)$ with $v=(1-\sqrt z)/(1+\sqrt z)$. The last inequality follows by differentiating $-4\alpha\operatorname{atanh}v\le\log(1-4\alpha v/(1+4\alpha^2))$, whose derivative comparison reduces to $(v-2\alpha)^2\ge0$. Thus $(1-z^\gamma)/m\ge A_0v/K_0$, including $\alpha=0$ by a limit. Use $D_1\ge z$, $D\ge y$ and $(1-\theta)(1-D)+\theta(1-\sqrt{D_1})^2\ge(1-\sqrt D)^2$.

Choose $1\ge B\ge(1-\lambda XT/(aJ))_+$ and $0<C\le\lambda(1-g)/J$. The first two terms in (1) are at most $H(1-\sqrt D)^2$ for
$$
 H=BX+B^2x/(B+C)<1,
$$
by completing the square with numerator $(Bx-(B+CX)\sqrt D)^2$. Test $K_0H<A_0$. With $B=1$ and the actual $C$, $1/H=g+(1-g)N/k$. A sufficient scalar condition is
$$
 A_0>F+(K_0-F)_+\,t^{13/12}/c_0 .
$$
Indeed $A_0/H\ge F+(A_0-F)N/k>K_0$. The code also requires $A_0>F$. It clears the rational power by raising positive sides to the twelfth power.

If the scalar condition is insufficient, set $n=\Pi_{13\Gamma}$. Use
$13T\ge\min(n,\eta)I_1+(\eta-n)_+(I_1-I_2)$.
Jensen with densities $2v,3v^2$ as in [TWELFTH_LOW `3](TWELFTH_LOW.md) and $1/(13a)\ge12/13$ gives, for $0\le u\le\lambda X$,
$$
 \frac{\lambda XT}{aJ}\ge
 \frac6{13}\min(n,\eta)\frac{x}{1-2X/3}\frac u{1+2ug/3}
 +\frac4{13}(\eta-n)_+\frac{x}{1-3X/4}
 g\left(\frac{u}{1+3ug/4}\right)^2 .
$$
Both factors in $u$ increase. The last factor in $g$ has its minimum at an endpoint. Use the positive part after subtracting the lower bound from one for $B$. To bound $1/\lambda$ above by $r_0$, intersect the row bound with $(Z-X_{\min})/(1-Z)$ when $k/N\le Z<1$. The code takes $Z$ from $t^{13/12}/c_0$ by the upper quadratic Taylor polynomial for $t^{1/12}$ at one. Use $u=X_{\min}/r_0$ and lower $C$ by bounding $(1-g)/(r_0+Xg)$. The function $H$ increases in $B,X$ and decreases in $C$.

For $s=t^{1/4}\le1/4$, $-\log(s^2)\le(1-s^2)/s$ gives $1/W_0\ge s/2$. Since $c(1/5)\le3$ we get $g\le6s^3<1/10$. With $B=1$ and actual $C$, the bounds $X<t$ and $1/\lambda\le256t/255$ give $H\le X+1/C<3t$, so $13H<39s^4<2s\le4/W_0$. Use the bound at $\alpha=0$ on this whole tail.

## 3. The case $D>x$

Here $D\le D_1$. For $t\le1/5$, $\eta=1$, $13\ell\le1/\log5<1$, $T/a\le I_1\le1$ and $g(1-y)\le-3t\log t\le(3/5)\log5<1$. This suffices because (1) divided by $D\lambda Q/J$ gives a convex combination of $T/a-1/(\lambda X)$ and $g(1-y)$, minus one and a nonnegative term.

For $t\ge1/5$ use upper bounds $A\ge T/a-1/(\lambda X)$ and $1>G\ge g(1-y)$ and $0<E\le F/(13wX)$. The upper bound for $13T$ uses upper $\eta,\Pi$ in the positive decomposition, then
$\eta I_1+(\Pi-\eta)I_2$ with the appropriate upper or lower endpoint of $I_2$. For $1/(\lambda X)$ take the larger lower bound from the row and $g(1-w)/w$. If $A>1$ a nonnegative derivative would require
$$
 v\ge\frac C D+\frac E\gamma\frac R D,\qquad C=A-G,\qquad v\ge(A-1)/x .
$$
For $D_1\le1$ the right side is at least $C$. Otherwise it is at least $Cr+E(1-r)(-\log r)$ at $r=1/D_1$. Test the two minima from [the low-side derivation](thirteenth_replay/low_review.md), using the first and then the first two terms of the atanh series for $-\log r$. For the second, bound the cubic improvement times $1-r$ below by $(6-10r)/81$. If $C/v\ge1$, then $D_1\ge D\ge Z=C/v$ and we may instead use $r=1/D$ and $E_*=E[1+\alpha(Z-1)/(Z+1)]$ because $(1-1/D)\log D$ is increasing and $z\ge D_1$. Three applications of the [quadratic test](THIRTEENTH_CHECKS.md) either exclude the box or improve $Z$.

The remaining history test uses $D\ge Z\ge1$ and $y\le1$. Here $z\ge D_1\ge1$. Use the variables of [Section 4](THIRTEENTH.md). As long as $B\le\nu$, $y_s\ge y$ and $y_s\le ye^s$ yield
$$
 D_s\ge Z e^s(1-\Gamma s)_+^{1/\Gamma}
$$
by integrating the filter for $z^\gamma$ and using $y^\gamma/z^\gamma\le1$. On a trial step of width $\Delta$, write $B_0,s_0$ for upper bounds at its start. With $e$ a lower bound for $e^{as}$, use
$$
 x_s\le e(1-X+cB)-(e-1)(1+1/\lambda),\qquad c=X+(1-ay)/\lambda .
$$
Because $B\le\nu\le1$, use the **same lower** $X$ in $1-X$ and $c$, and the appropriate upper and lower bounds on $1/\lambda$. Use $a\ge1/13$ in $c$. Let $x_0$ bound this expression above at $B_0$ and $E_s>0$ bound $D_s$ below up to the trial time. A nonpositive $x_0$ is impossible. Otherwise use
$$
 B_1=B_0+\frac{12x_0\Delta}{11E_s-6ec\Delta}
$$
with a positive denominator, by the [affine comparison](THIRTEENTH_CHECKS.md). The helper requires $B_1<\nu+\Delta$ and its reciprocal chord bound on elapsed lag at most the trial time increment $12\Delta(1+6/n)/(11h)$, where $h=H_{\min}+\nu-B_0$. Convexity of the comparison solution keeps $B\le\nu$ throughout. On the first step its chord from the origin has slope less than one. At any premature first contact with the trial time, the integral of the positive upper bound on the shorter interval is strictly less than its integral over the full step. Thus the two trial assumptions hold by continuation. Reaching unit mass in bounded lag is impossible.

## 4. Finite coverage

The [primary checker](low_thirteenth.py) uses $10^{14}$ as scale and $10^{33}$ for logarithms and powers. The [adaptive helper](low_mass.cpp) uses $10^8$. Its mass width is the rounded-down minimum of the remaining mass, $1/n$ and $2h/n$. For the upper sector, $h'=\lambda X$ satisfies $X^{12}(1+h')^{13}\le t^{13}(X+h')^{12}$. To test impossibility at the lower $X$ of a box, minimize $(1+h')^{13}/(X+h')^{12}$ at $12-13X$ projected onto the allowed interval. The equivalent expression $(1+\lambda X)^{13}/(1+\lambda)^{12}$ increases in $X$ at fixed $\lambda$. The lower sector uses the corresponding factor $\delta$ whenever applicable. See the [arithmetic audit](thirteenth_replay/low_review.md#arithmetic-audit) for the logarithm, power, integral and endpoint bounds and the independent comparison.

The [primary output](low_thirteenth.txt) covers 18,583 rectangles on $[1/256,1]\times[0,1]$ in $t,X$ and 840,719 boxes on $[1/5,1]\times[0,1]^2$ in $t,X,w$ with the indicated exponent interval in each row. Of the latter, 12,492 use the mass test. Each run checks the total area or volume and stops on unresolved boxes. The [separately written replay](thirteenth_replay/low_review.md) checks 19,365 lower rectangles and 1,363,547 upper boxes. Together with the two analytic tails this proves the lemma.
