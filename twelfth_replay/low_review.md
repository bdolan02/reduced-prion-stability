# Independent review of the one-twelfth lower side

A separate [integer checker](low_review.py) reproduces all 31 profiles of the [low-side lemma](../TWELFTH_LOW.md) with different bounds and subdivisions.

This checks the derivative for $0<x<1$ and $0<y\le1$ on complete trajectories in the compact positive limit set, under
$$
 1/12\le a\le1/11,\qquad b>0,\qquad 0<\beta<1,\qquad
 0<\gamma<1-p\le1.
$$
It includes the join value at $y=1$. The other state regions and the enclosing global stability theorem require their own proofs. This is a mathematical and directed-arithmetic review without Lean.

## Equations and endpoint choices

I used the equations of RATIO_TWENTY and the two original terms in SECANT §2. With $k=1+\lambda X$, $P=x/D$ and $X=1-x$, we have $X'=-b(k-yP)$, $y'=y(P-1)$ and $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$. Direct differentiation gives
$$
 DV_0'=(x-D)(y^\gamma-1)+D(1-1/D_1)(y^\gamma-z^\gamma)
       =X(1-y^\gamma)-R .
$$
For $J=1+\lambda Xg$, $U_X=Xm/(xJ)$. Differentiating the integrand with respect to $\log y$ gives $yU_y=-TQm/J$, since $yg'/g=\eta/12-\ell$ and $12T=\eta(I_1-I_2)+12\ell I_2$. Thus
$$
 D\mathcal V'/m=X(1-y)-R/m-DX(k-yP)/(xJ)-DTQ(P-1)/(bJ).
$$
Expansion gives (1). Dividing through by $D\lambda Q/J$ gives the stated second-sector identity, including $Fx/(12\gamma wX)$ multiplying $R/D$. The estimate $11/12\le 1/(12a)\le1$ justifies the different endpoint choices in the two sectors.

For $L=-\log t$ and exponent $u$, define $\varphi_u=(1-t^u)/u$ with $\varphi_0=L$. Then $W_u=\varphi_u/(1-t^{12})$ and
$$
 \Pi_u=1/\varphi_u-u-12t^{12}/(1-t^{12})=-tW_u'/W_u.
$$
The integral of $e^{-uv}$ over $[0,L]$ decreases in $u$ and in $t$. The function $u/(e^{uL}-1)$ decreases in $u$, so $\Pi_u\ge\Pi_{12}=0$ and $W_u$ decreases in $t$. The derivative in $\log t$ is the difference of squared quotients given in the manuscript and is nonnegative by monotonicity of $\sinh r/r$. At $t=1$ the limits are $W_u=1/12$, $\Pi_u=(12-u)/2$. These facts justify all endpoints of the $W,\Pi$ bounds including $u=0,12$. Within an affine segment $\eta'=c'(c-tc')/c^2$ has constant sign.

The 219 supplied knot entries were compared with both sources, including the absolute scale of the first six rows and the relative scale of the other five shapes. The $\lambda$ cuts are $4,8,15,30,80$ in band zero and $5,20,50,150$ otherwise. The $600\gamma$ cuts are $15,27,39,51,75$. The two last bands both give $F(1)=5.25$, matching the final unsplit band in the high-side draft inspected here. The five distinct join values $4,4.4,4.85,5.1,5.25$ match its starts at $\gamma=0,.025,.045,.065,.085$. The first endpoint is open. One fixes the same band on both sides of $y=1$, giving $g(1)=F(1)/12$ and the same $U$. Different bands need not agree with one another at shared parameter cuts. At knots the energy is locally Lipschitz and the derivative of $y$ vanishes almost everywhere on its level set. The parameter endpoint $a=1/11$ overlaps the prior theorem.

## History and signs

The filter $f=(k-ay)/(1-a)$ satisfies $f'=a(y-f)$. At its maximum on the compact invariant set, $f=y=k<N$. Splitting the bounded complete solution at $L=\log(N/k)/a$ gives
$$
 k\le ay+a(1-a)\int_0^L e^{-as} y_s\,ds+(1-a)k .
$$
After moving the last term to the left, division by $a$ gives the manuscript's estimate. In particular $k\le y(N/k)^{11}$. As $k\ge1$ we obtain $X<k/N\le t^{12/11}$. Also $k\le N^{11/12}$ yields $X<11/12$ by strict concavity. At $t\le13/20$ the independent check uses the first two positive terms of $2\operatorname{atanh}(7/33)$ for a lower bound on $-\log t$. This gives $L>50/9$ and $(1-a)(L-5/2)>11/4$. For $D\le x$, the bounds $k_s\le k e^{as}$, $x_s\ge x(1-s/L)$ and $D_s\le De^s$ follow from $k'=a(yP-k)$, convexity and the two logarithmic speeds bounded below by $-1$. Thus $\int_0^s P_v\,dv>.78$ on $[5/2,L]$. Rational Taylor sums verify the exponential comparisons, including $.46+.54\cdot.064<1/2$. This proves the improvement factor two and $c_0=1.06$ because $1.06^{11}<2$. The replay uses it only when the full interval is eligible.

For $D\le x$, the applicable remainder bounds from SECANT (4) for $y=1$ or $z\notin(y,1)$ require no separate restriction on $a$ or $\gamma$ beyond the displayed hypotheses. For $y<z<1$ the ratio $(1-z^\gamma)/(1-y^\gamma)$ increases in $\gamma$ by the same decreasing function $u/(e^{uL}-1)$. Taking $\sigma=u_-/12$ gives the stated $A_0/(12\sigma)$ factor. The derivative comparison for $c_*=4\sigma/(1+4\sigma^2)$ reduces exactly to $c_*(v-2\sigma)^2\ge0$, with equality of the two logarithms at $v=0$. Consequently $c_* /(12\sigma)=1/[3(1+u_-^2/36)]$, including the limit at zero. Since $D\ge y$ and $D_1\ge z$ in this case, the extraction of $\min(1,A_0/K)$ in (3) is valid. The remaining difference and the subsequent completed square are exact. It is important that $H<1$ independently of $KH<A_0$. This is automatic for $0\le B\le1$, $C>0$, $X<1$, including every rectangle certified by the lower test. This supplies the cap at one implicit in the comment about A/cost in the primary code.

The small-tail estimates use $s=t^{1/4}$, $g\le5.54s^3$, $H<3t$ and (3) with the admissible exponent zero. In the scalar rows, (4) implies $g<1$ and $A_0/H>K$, including when $F\ge K$. In the remaining rows, removing the densities $2v,3v^2$ from the relevant integrals leaves log-convex factors. The two Jensen coefficients are exactly $11/24$ and $11/36$. The second expression in $g$ is unimodal with an interior maximum at most, hence its minimum is at an endpoint. The code takes lower $n$ in $\min(n,\eta)$ and upper $n$ in $(\eta-n)_+$. The bound on $H$ increases with $B,X$ and decreases with $C$. Strict decrease survives $D=x$.

For $D>x$, the analytic tail uses $1/\log5<1$ and $2.77^2(16/125)<1$ since $t(1-t)^2$ increases through $1/5$. Both weights in the normalized derivative are positive, so $\bar G<1$ suffices with $\bar A\le1$. If $\bar A>1$, then $C=\bar A-\bar G>0$. The estimate for $v=1/D_1<1$ uses $z\ge D_1$ and $(z^\gamma-1)/\gamma\ge\log z$. For $v\ge1$, $C/D\ge C$. Differentiation gives the break at $6E$ in $\Phi$. The cubic improvement follows from
$$
 54(1-v)^4-(6-10v)(1+v)^3=16(2v-1)^2((1-v)^2+2).
$$
Both tests are sufficient, using the second only for $81C>10E$.

## Independent enclosures and results

This calculation adapts the [one-eleventh replay](../eleventh_replay/low_review.py). This standalone file uses the same mathematical profiles and inequalities as the manuscript, with independent arithmetic, partitions and integral evaluation. It imports no primary checker code.

* The scale is $S=15\cdot2^{56}$, with $V=S^3$ for elementary functions. For $r=t^{1/2^{46}}$ the replay encloses $r$ by directed integer square roots and applies $2(1-r)/(1+r)\le-\log r\le(1/r-r)/2$. For $v=-u\log t$ and $N=2^{90}$ it uses $(1-v/N)^N\le e^{-v}\le(1+v/N)^{-N}$ by 90 outward-rounded squarings. It bounds $\varphi_u$ first, then $W_u$ and $\Pi_u$ using the identities above. All removable endpoints are explicit. The primary code instead takes exact fiftieth powers for fractional exponents and uses an atanh series with a geometric tail for logarithms. Both have the correct scales and directed endpoints.
* The replay inserted exact midpoints into the coarse profiles to give every row a $1/40$ grid, then split each segment in thirds and prioritized $3\Delta t,\Delta X,\Delta w$ in bisection. The lower replay projects $11/X-12$ onto the ratio band, using the zero infimum for $X=0$ on an unbounded band. The upper replay also clips $X$ at $11/12$ and minimizes $X^{11}(1+u)^{12}/(X+u)^{11}$ on the enlarged ray $u\ge u_{\min}$ at $\max(u_{\min},11-12X)$. These are safe necessary-condition exclusions because the expression increases in $X$ at fixed $u$. Each row has checked total lower area $255/256$ and upper volume $4/5$, with analytic complements.
* The primary $I_1,I_2$ logarithm formulas agree with partial fractions and the substitution $v\mapsto v/(1-w+wv)$ for $I_2$. The replay integrates convex factors directly against $v\,dv$. They are $x/[(1-Xv)(1-w+wv)]$ and $A/[1-(1-A)v]$, respectively, with $A=x(1-w)$. Chord weights on $[l,r]$ are $(r-l)(2l+r)/6$ and $(r-l)(l+2r)/6$. A trapezoidal upper bound at $w=1$ also bounds $I_1$. For $I_2$ one may further use $I_2\le-A\log A/(1-A)\le\sqrt A$ by the logarithmic inequality and limits. When the expanded coefficient of $I_2$ is negative the lower panel bound uses Jensen at $2(l^2+lr+r^2)/(3(l+r))$ with mass $(r^2-l^2)/2$. Both codes increase $\eta$ and $12\ell$ before expanding. The replay floors the final radicals by integer square root. The primary checker squares a positive comparison.
* A first uniform quadrature with at most 320 panels reached the subdivision cutoff on row 10 near $t=.225$, $X=.107416$, $w=.997856$. At 1,280 uniform panels the same box passed. The final replay uses cubic spacing near zero for $I_1$ and near one for $I_2$, with 20, 80, 320 or 1,280 panels. This box passes at 80 graded panels. All rows were rerun after this change.

### Reproduction

Run `python3 -I -B low_review.py` with assertions enabled. The totals include exclusions. The [separate output](low_review.txt) and [primary output](../low_twelfth.txt) list the counts for every row.

| Band | Primary lower | Independent lower | Primary upper | Independent upper |
|---|---:|---:|---:|---:|
| 0 | 1,556 | 2,424 | 61,426 | 68,887 |
| 1 | 773 | 1,574 | 121,147 | 153,217 |
| 2 | 886 | 1,483 | 78,735 | 89,503 |
| 3 | 504 | 1,233 | 60,534 | 75,960 |
| 4 | 327 | 1,008 | 34,229 | 45,449 |
| 5 | 191 | 701 | 11,781 | 17,637 |
| Total | 4,237 | 8,423 | 367,852 | 450,653 |
