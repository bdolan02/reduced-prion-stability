# Independent check of the one-thirteenth estimate for $x<1$, $y\le1$

**Verdict, 13 December 2026 JST.** All 66 specified profiles give strict decrease on the stated sector. Both the primary comparison and the separate replay completed with no unresolved boxes. I found no mathematical or arithmetic defect in this estimate.

## Scope

This note checks a derivative estimate on complete trajectories in the compact positive limit set of Gabriel's normalized autonomous equations. The range is
$$
 1/13\le a\le1/12,\qquad \lambda=a/b>0,\qquad
 0<\beta<1,\qquad 0<\gamma<1-p=d\le1,\qquad 0<x<1,\quad 0<y\le1 .
$$
The analysis includes the one-sided formula at $y=1$. Other state regions and the global convergence argument require separate proofs. The proof uses directed arithmetic and ordinary mathematical arguments. No part of this review carries a Lean certificate.

I used the earlier independent one-twelfth replay as a starting point. The new [Python program](low_review.py) and [C++ helper](low_review_mass.cpp) are separate from the primary checker. They use the same profile data and test the required inequalities with their own enclosures. The history argument in the lower sector uses a comparison by integrals. The additional upper-sector argument uses a fixed mesh in the fraction of the past and a separate bound for the lag.

## Derivative and profiles

Let $t=y^{1/13}$, $X=1-x$, $P=x/D$, $k=1+\lambda X$, $N=1+\lambda$, and $Q=X^2/x$. The equations give $X'=-b(k-yP)$, $y'=y(P-1)$ and $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$. Put $D=1-\beta+\beta y^p z^d$, $D_1=1-\beta+\beta z^d$, $\theta=D/D_1$, $m=(1-y^\gamma)/(1-y)$ with $m(1)=\gamma$ and $\ell=-ym'/m$. The two unmodified energy terms are
$$
 V_0=\frac{y^\gamma-1-\log(y^\gamma)}{\gamma}
 +\frac\beta\gamma\int_1^{z^\gamma}
 \frac{v^{d/\gamma}-1}{1-\beta+\beta v^{d/\gamma}}\,dv.
$$
Direct differentiation gives
$$
 DV_0'=(x-D)(y^\gamma-1)+D(1-1/D_1)(y^\gamma-z^\gamma)
       =X(1-y^\gamma)-R,
$$
where $R=(1-\theta)(1-y^\gamma)+\theta(1-D_1)(1-z^\gamma)\ge0$.

Choose one row of `ROWS` in [the replay](low_review.py) for the fixed parameters. Its entries are the endpoints of $1000\gamma$, the endpoints of $\lambda$ with `None` for an infinite upper endpoint, and the 33 values of $10000c$ at $t=1/5+i/40$ for $0\le i\le32$. Interpolate $c$ linearly and keep $c$ constant below $1/5$. Each profile is positive and nondecreasing. Use the same row throughout a trajectory. A parameter on a common boundary can take either adjacent profile with its own matching continuation.

Set $F=t c(t)$, $g=Fm/(13\gamma)$, $\eta=tF'/F$, $J=1+\lambda X g$ and $w=1-1/J$. The added energy term is $U/b$, where $U_X=Xm/(xJ)$ and $U(0,y)=0$. Since $yg'/g=\eta/13-\ell$, differentiating inside the integral for $U$ gives
$$
 yU_y=-TQm/J,\qquad
 13T=\eta(I_1-I_2)+13\ell I_2,\qquad
 I_j=J\int_0^1\frac{xv\,dv}{(1-Xv)(1+\lambda X gv)^j}.
$$
Therefore
$$
 \frac{D\mathcal V'}m=X(1-y)-R/m-\frac{DX(k-yP)}{xJ}
                        -\frac{DTQ(P-1)}{bJ}.
$$
Expansion gives
$$
 \frac{D\mathcal V'}m=
 \left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}x
 -\frac{\lambda(1-g)}J DQ-\frac{\lambda X^2gy}J-\frac Rm.
 \tag{1}
$$

For $u\in[0,13]$, write $\varphi_u=(1-t^u)/u$, with $\varphi_0=-\log t$, $W_u=\varphi_u/(1-t^{13})$ and
$$
 \Pi_u=\frac1{\varphi_u}-u-\frac{13t^{13}}{1-t^{13}}=-tW_u'/W_u.
$$
Use $W_u(1)=1/13$ and $\Pi_u(1)=(13-u)/2$. Then $g=FW_{13\gamma}$ and $13\ell=\Pi_{13\gamma}$. The integral $\varphi_u=\int_0^{-\log t}e^{-uv}\,dv$ decreases in both $u$ and $t$. Since $r/(e^r-1)$ decreases for $r\ge0$, $\Pi_u$ decreases in $u$. Thus $\Pi_u\ge\Pi_{13}=0$ and $W_u$ decreases in $t$. Differentiation in $\log t$ gives
$$
 \frac{d\Pi_u}{d\log t}
 =\left(\frac{u}{2\sinh(-u\log t/2)}\right)^2-
  \left(\frac{13}{2\sinh(-13\log t/2)}\right)^2\ge0
$$
by the monotonicity of $\sinh r/r$, with its limit at zero. This verifies the endpoints used in both sectors. On each affine segment of $c$, $\eta'=c'(c-tc')/c^2$ has constant sign. Endpoint checks keep both one-sided values. At joins the energy is locally Lipschitz and $y'=0$ almost everywhere on the corresponding level set.

## History for $D\le x$

Write $v_s=v(\tau-s)$ for any state component at backward lag $s$. The filter $f=(k-ay)/(1-a)$ satisfies $f'=a(y-f)$. It is the exponential average of $y$ because it is bounded on the complete trajectory. At a maximum of $f$ in the invariant compact set, $f=y=k<N$. Splitting the average at $L=\log(N/k)/a$ gives $k\le ay+a(1-a)\int_0^L e^{-as}y_s\,ds+(1-a)k$, or
$$
 k\le y+(1-a)\int_0^L e^{-as}y_s\,ds\le y e^{(1-a)L}\le t^{13}(N/k)^{12}.
$$
Here $y_s=ye^{s-J_s}$ with $J_s=\int_0^s P_v\,dv$. The resulting $k^{13}\le t^{13}N^{12}$ holds regardless of $D$. It implies $X<k/N\le t^{13/12}\le t$, $1/\lambda\le t/(1-t)$ for $t<1$, and $X<12/13$ by strict concavity of $N^{12/13}$ at one.

The lower-sector checks use $\delta k^{13}\le t^{13}N^{12}$ and $N/k\ge c_0 t^{-13/12}$, where $c_0^{12}\le\delta$ and $k\ge1$. The default pair is $(1,1)$. For $D\le x$ and $t\le13/20$, one can take $(2,1.059)$. Indeed $k'=a(yP-k)$ gives $k_s\le ke^{as}$, so convexity implies $x_s\ge x(1-s/L)$ for $0\le s\le L$. Since $y_s\le ye^s$ and $z_s\le ze^s$, also $D_s\le De^s$. The first two terms of $2\operatorname{atanh}(7/33)$ bound $-\log(13/20)$ from below, giving
$$
 L\ge-\tfrac{169}{12}\log t>50/9,\quad
 (1-a)(L-5/2)\ge -13\log t-30/13>11/4.
$$
Consequently $J_{5/2}\ge\int_0^{5/2}(1-9s/50)e^{-s}\,ds>.78$. Splitting the history integral there gives $k/(ye^{(1-a)L})<.46+.54\cdot .064<1/2$.

### An independent comparison for the factor four

On $1/4\le t\le11/20$, $\gamma\le1/40$, $D\le x$ and $y<z<1$, one has $L>8$. Until $J_s$ reaches $3/2$,
$$
 \left(\frac{y_s}{z_s}\right)^\gamma\ge
 \left(4^{-13}e^{-3/2}\right)^{1/40}>3/5.
$$
Thus $z_s\le z e^{2s/5}$ by its backward equation, so $D_s\le D e^{s-\min(J_s,3s/5)}$. For $s\in[0,4]$ this yields
$$
 J_s'\ge (1-s/8)e^{-s+\min(J_s,3s/5)} .
$$
A scalar subsolution for $s\le2$ is $I(s)=\int_0^s(1-r/8)e^{-2r/5}\,dr$. It is concave, $I(0)=0$ and $I(2)>1.227$, so $I(s)\ge3s/5$ there. Comparison is valid because the right side is locally Lipschitz in $J_s$. On $[2,5/2]$, $[5/2,3]$, $[3,4]$ successively replace $\min(J_s,3s/5)$ by the constants $1.2$, $1.3$, $1.38$. At each left endpoint both arguments exceed or equal the stated bound. Adding the three integrals to $I(2)$ gives more than $3/2$, so $J_s$ must have reached $3/2$ by lag four. Since $(1-a)(L-4)>11/3$,
$$
 \frac{k}{ye^{(1-a)L}}\le
 e^{-3/2}+(1-e^{-3/2})e^{-11/3}<1/4.
$$
This proves the admissible pair $(4,1.12)$. The function `additional` checks the exponential comparisons by rational Taylor sums through degree 23 and bounds the tail by the term of degree 24 divided by $1-v/25$ for argument $0\le v\le5$. The replay applies each improvement only when the entire interval meets its hypotheses.

## Signs for $D\le x$

The replay checks $g<1$ independently of the improved history. For $y=1$, one has $z\le D<1$ and $R/m\ge(1-D)^2$. For $z\ge1$ and $y<1$, we have $y\le D$, $\theta\le D$ and the same estimate from the first term of $R$. For $z\le y<1$, the quotient $(1-z^\gamma)/(1-y^\gamma)$ decreases in $\gamma$ by logarithmic differentiation. Since $\gamma\le d$, put $h=1-y^d$, $l=1-\theta$ and $B_1=1-D_1$. With $B_1\le1-z^d$ and $\theta\ge y^p$, Cauchy's inequality gives the argument of SECANT (4),
$$
 R/m\ge(1-y)(l+\theta B_1^2/h)\ge(l+\theta h)(l+\theta B_1^2/h)\ge(1-D)^2.
$$
In all these cases (1) has strictly negative sign because its first term is at most $X(1-D)\le(1-D)^2$ and the third term is strictly negative.

For $y<z<1$, fix $\alpha\le\gamma\le\Gamma$ in the chosen row and put $A_0=1/W_{13\alpha}$, $K=13(1+4\alpha^2)/4$. The quotient above now increases with $\gamma$, so $(1-z^\gamma)/m\ge A_0(1-z^\alpha)/(13\alpha)$ with the continuous limit at zero. If $v=(1-\sqrt z)/(1+\sqrt z)$ and $c_*=4\alpha/(1+4\alpha^2)$, differentiation gives $-4\alpha\operatorname{atanh}v\le\log(1-c_*v)$ since $4\alpha(1-c_*v)-c_*(1-v^2)=c_*(v-2\alpha)^2$. Thus $(1-z^\gamma)/m\ge(A_0/K)v$. Now $D_1\ge z$, $D\ge y$, and
$$
 R/m\ge(1-\theta)(1-D)+\theta(A_0/K)(1-\sqrt{D_1})^2
     \ge\min(1,A_0/K)(1-\sqrt D)^2.
$$
After extracting the minimum, the excess for coefficients one is $\sqrt D(1-\sqrt\theta)(2-\sqrt D(1+\sqrt\theta))$.

Take $1\ge B\ge(1-\lambda XT/(aJ))_+$ and $0<C\le\lambda(1-g)/J$. Then
$$
 BX(x-D)/x-CDQ\le H(1-\sqrt D)^2,\qquad H=\frac{B(B+CX)}{B+C}<1,
$$
by the nonnegative difference $(Bx-(B+CX)\sqrt D)^2/[x(B+C)]$. Thus $KH<A_0$ suffices. For $B=1$ and the actual coefficient $C$, $H^{-1}=g+(1-g)N/k$. The scalar test
$$
 A_0>F+(K-F)_+\,t^{13/12}/c_0
$$
gives $g\le F/A_0<1$ and $A_0/H\ge F+(A_0-F)N/k>K$. Both programs try this scalar test in every row. It suffices by itself in the first ratio row for each exponent interval.

For boxes still unresolved take $n=\Pi_{13\Gamma}$. The replay bounds $13T$ below by $\min(n,\eta)I_1+(\eta-n)_+(I_1-I_2)$. Removing densities $2v,3v^2$ leaves log-convex integrands with Jensen points $2/3,3/4$. Since $1/(13a)\ge12/13$, for $0\le h\le\lambda X$ this gives
$$
 \frac{\lambda XT}{aJ}\ge
 \frac6{13}\min(n,\eta)\frac{x}{1-2X/3}\frac{h}{1+2hg/3}
 +\frac4{13}(\eta-n)_+\frac{x}{1-3X/4}\,
 g\left(\frac{h}{1+3hg/4}\right)^2.
$$
The factors in $h$ increase, the two quotients with numerator $x$ decrease with $X$, and the last factor including $g$ attains its minimum at an endpoint of the $g$ interval. Use the lower $n$ in the minimum and upper $n$ in the positive part. With $Z=t_{\max}/c_0$, we have $X<Z$, and $1/\lambda\le(Z-X)/(1-Z)$ when $Z<1$. Combining this with the row's lower ratio bound gives an upper bound $q_0$ for $1/\lambda$. The replay uses $h=X_{\min}/q_0$, lowers $C$ by bounding $(1-g)/(q_0+Xg)$ from below, and uses that $H$ increases in $B,X$ and decreases in $C$. At fixed $X$ the minimum of $k^{13}/N^{12}$ is at $\lambda=12/X-13$ projected onto the ratio interval, using an infimum at infinity if $X=0$. The ratio increases in $X$ for fixed $\lambda$, so this minimum safely excludes impossible boxes.

For $s=t^{1/4}\le1/4$ the inequality $-\log(s^2)\le(1-s^2)/s$ gives $1/W_0\ge s/2$. All profiles have $c(1/5)\le6$, giving $g\le12s^3\le12/64$. With $B=1$ and actual $C$, $X<t$, $1/\lambda\le(256/255)t$ give $H<3t$. Thus $13H<39s^4<2s\le4/W_0$. The comparison above applies at the lower exponent zero in every row.

## Signs for $D>x$

Dividing (1) by $D\lambda Q/J$ yields
$$
 \frac{\mathcal V'}{\lambda Qm/J}
 =\frac xD g(1-y)+(1-x/D)\left(\frac Ta-\frac1{\lambda X}\right)
 -1-\frac{xF}{13wX\gamma}\frac RD .
$$
On $t\le1/5$ we have $\eta=1$, $\Pi_{13\gamma}\le1/\log5<1$, so $T/a\le13T\le I_1\le1$. The function $t\varphi_u$ is increasing here since $-\log t\ge\log5>1$ and $e^{u(-\log t)}\ge1+u$, including the limit at $u=0$. Hence the endpoint check at $1/5$ gives $g(1-y)<1$ throughout the tail.

For $t\ge1/5$ let $G<1$ bound $g(1-y)$ above, let $A$ bound $T/a-1/(\lambda X)$ above and $0<E\le F/(13wX)$. The sign follows immediately if $A\le1$. Otherwise put $C=A-G>0$ and take $v$ at least $(A-1)/x$. A nonnegative derivative would imply
$$
 v\ge \frac CD+\frac E{\gamma}\frac RD . \tag{2}
$$
Since $D\le D_1$, the right side is at least $C$ if $D_1\le1$. Otherwise write $r=1/D_1\in(0,1)$. Since $z\ge D_1$, it is at least $Cr+E(1-r)(-\log r)$. The replay tries both bounds
$$
 \Phi(C,E)=\min_{0\le r\le1}\left(Cr+\frac{2E(1-r)^2}{1+r}\right),
 \quad \Psi(C,E)=\frac{\Phi(81C-10E,81E)+6E}{81}
$$
using the latter when $81C>10E$. For $\Phi$, differentiation gives the break at $C=6E$, with minimum $2E$ above the break and $\sqrt{32E(C+2E)}-C-8E$ below. The first term of $2\operatorname{atanh}((1-r)/(1+r))$ proves the basic bound. Keeping the cubic term gives the second because
$$
 54(1-r)^4-(6-10r)(1+r)^3=16(2r-1)^2((1-r)^2+2)\ge0 .
$$
Both bounds are at most $C$ by evaluation at one. The code uses the original comparison $A-1<x\Phi$ or $A-1<x\Psi$ before rounding $v$ upward.

### Recovering a lower bound on $D$

If these tests fail, (2) first gives $D\ge Z=C/v$. When $Z>1$, write $r=1/D$ for this quadratic calculation. The function $(1-1/D)\log D$ increases for $D\ge1$. Since $z\ge D_1\ge D$, the expansion of $(z^\gamma-1)/\gamma$ through the cubic term in $\log z$ gives
$$
 v\ge Cr+E_*(1-r)(-\log r),\qquad
 E_*=E(1+u/2+u^2/6),\qquad u=2\alpha(Z-1)/(Z+1)\le\gamma\log z.
$$
Replace $E_*$ by a positive lower bound if desired. Set $b=81C-10E_*$, $e=81E_*$, $V=81v-6E_*$. Applying the cubic correction to $-\log r$ and clearing $1+r$ gives
$$
 (b+2e)r^2-(V+4e-b)r+2e-V\le0.
$$
Since $b+2e>0$, negative discriminant or a nonpositive upper root contradicts (2). Otherwise the reciprocal of an upper bound on the larger root improves $Z$ whenever it exceeds the current value. The replay rounds $Z$ down, bounds the square root above by an integer square root plus one and tries this improvement three times.

### Independent evaluation of the two integrals

The first integrand is $x/[(1-Xv)(1-w+wv)]$ against $v\,dv$. For $I_2$ substitute $v/(1-w+wv)$ and reuse $v$ for the new variable. Its factor against $v\,dv$ becomes $L/[1-(1-L)v]$, with $L=x(1-w)$. Both integrals decrease with $X$. The first increases and the second decreases with $w$. The factors are convex. Chord weights on a panel $[l,r]$ are $(r-l)(2l+r)/6$ and $(r-l)(l+2r)/6$. At $w=1$, use the trapezoidal rule for $x/(1-Xv)$ as an upper bound, valid for all $w$. One may also use $I_2\le-L\log L/(1-L)\le\sqrt L$ with the limits at zero and one. For a lower bound on $I_2$, Jensen uses mass $(r^2-l^2)/2$ at $2(l^2+lr+r^2)/(3(l+r))$. The mesh grades cubically toward zero for $I_1$ and toward one for $I_2$.

Both programs first increase the coefficients in $\eta(I_1-I_2)+\Pi_{13\gamma} I_2$ because $I_1\ge I_2\ge0$. After expanding, take upper $I_1$ and whichever endpoint of $I_2$ increases the result. Since $1/(13a)\le1$, this bounds $T/a$. For the subtracted term use $1/(\lambda X)=g(1-w)/w$ and the row's upper ratio if finite. Both programs restrict $w$ using the endpoints of $\lambda Xg$. The replay further checks the history condition
$$
 X^{12}(1+h)^{13}/(X+h)^{12}\le t^{13},\qquad h=\lambda X.
$$
The left side increases with $X$ at fixed $h$. On the enlarged ray $h\ge h_{\min}$ the minimizing argument at $X_{\min}$ is $\max(h_{\min},12-13X_{\min})$.

## Independent exclusion using the past when $D\ge Z>1$

This argument uses the last sector only. Define the increasing fraction of the weighted past and three related variables by
$$
 \nu=1-e^{-as}f_s/f,\quad K=k/y,\quad
 H_0=\frac{a}{K-a}=\frac1u,\quad H=H_0e^{-as}y_s/y,\quad B=H_0+\nu-H.
$$
In particular $K\ge1$. At lag zero $\nu=B=0$. On any bounded positive complete trajectory $\nu$ tends to one as $s\to\infty$ and is strictly below one at each finite lag. Direct differentiation gives
$$
 \frac{ds}{d\nu}=\frac1{(1-a)H},\qquad \frac{dB}{d\nu}=\frac{P_s}{1-a},\qquad
 x_s=M-e^{as}(M-x-cB),
 \quad M=1+1/\lambda,\quad c=X+(1-ay)/\lambda.
$$
The last identity follows by integrating $(e^{-as}k_s)'=-ae^{-as}y_sP_s$ in $s$. The bracket $M-x-cB$ is positive because $k_s>0$. Since $B\ge0$, integrate $H\le H_0+\nu$ in the lag formula to obtain
$$
 e^{as}\ge(1+(K/a-1)\nu)^{a/(1-a)}
       \ge (1+(13K_{-}-1)\nu)^{1/12}.
$$
Here $K_-$ bounds $K$ below. For the second inequality set $r=1+(K/a-1)\nu$. Differentiating the log of the middle expression in $a$ and multiplying by $(1-a)^2$ gives
$$
 \log r-(1-a)K\nu/(ar)\ge\nu(K-1)/r\ge0.
$$
Only the power uses $13K_{-}-1$. To bound the actual $u$ above use $u_+=13K_+-1$, where $K_+$ bounds $K$ above.

Let $Y_s=y_s/y$. On a lag interval where $Y_s\ge1$, the first state factor in $D_s$ can only increase. Also $y_s\le ye^s$, so integrating $(z_s^\gamma)'=\gamma(z_s^\gamma-y_s^\gamma)$ gives
$$
 z_s^\gamma\ge e^{\gamma s}(z^\gamma-\gamma s y^\gamma).
$$
As $z\ge Z$, take $q$ at least $(y_{\max}/Z)^\alpha$ and at most one. Since $(1-\gamma qs)_+^{1/\gamma}$ decreases with $\gamma$, the preceding estimate implies
$$
 D_s\ge Z\,\mathcal P(s),\qquad
 \mathcal P(s)=\min(1,e^s(1-\Gamma qs)_+^{1/\Gamma}).
$$
Indeed $z_s/z\ge\mathcal P(s)$ and $\mathcal P(s)^d\ge\mathcal P(s)$. The logarithm of the second argument of the minimum is concave on the positive part and starts at zero. Hence $\mathcal P$ is nonincreasing.

### One step of the fixed mesh

Take a starting fraction $\nu_0$ with a certified upper bound $b$ on $B$ there and a certified lag upper bound $s_0$. Let $e$ bound $e^{as}-1$ below throughout this step by the power at $\nu_0$. Put $L=\lambda X$. The positive bracket in the formula for $x_s$ gives
$$
 x_s\le 1+X(T(B)-1),\quad
 T(B)=B_*+\frac{B_*-ay(1+e)B}{L},
 \qquad B_*=(1+e)B-e.
$$
For fixed parameters the right side is increasing affine in $B$. Bound its value at $b$ above by $M_0$ and its slope $X(1+e)(1+(1-ay)/L)$ above by $C$. Use the lower endpoint $a=1/13$ and lower $y$ to increase the bounds. Division by $L$ and multiplication by $X$ take the endpoint dictated by the sign of the numerator and of $T-1$. If $M_0\le0$ the starting bound contradicts positivity.

Take $n$ equal steps in $\nu$, each of width $1/n$. Until the lag reaches a trial bound $s_0+\Delta$ or $Y_s$ drops below one, take $E\le Z\mathcal P(s_0+\Delta)$ positive. Then
$$
 \frac{dB}{d\nu}\le\frac{12}{11E}\left(M_0+C(B-b)_+\right).
$$
The comparison solution starting at $b$ is convex. At the right endpoint its increment is at most
$$
 d_0=\frac{12 M_0}{11nE}\frac{6+v}{6-2v},\qquad
 v=\frac{12C}{11nE}<3.
$$
Indeed $(e^v-1)/v\le(6+v)/(6-2v)$ by the power series, since the coefficient of $v$ is $1/2$ and successive ratios are at most $1/3$. Thus the chord $B_{\rm ch}$ from $b$ to $b+d_0$ majorizes $B$ throughout the step. With $h=1/u_++\nu_0-b$, $h'=h+1/n-d_0$ both positive, the resulting affine lower bound on $H$ and convexity of the reciprocal give
$$
 \text{elapsed lag}\ \le \frac6{11n}(1/h+1/h') .
$$
The code requires its upper bound to be strictly below $\Delta$. A failed comparison may be retried at a larger trial lag.

To close the hypothesis on $Y_s$, use
$$
 Y_s=e^{as}(1+u(\nu-B))
 \ge (1+(13K_{-}-1)\nu)^{1/12}\min\{1,1+u_+(\nu-B_{\rm ch})\}.
$$
The right side is positive and log-concave on the step if both endpoints are positive. At an endpoint with $B_{\rm ch}>\nu$ the program requires a strict lower bound above one. At a positive endpoint with $B_{\rm ch}\le\nu$, $e^{as}>1$ itself suffices. Thus the lower bound exceeds one in the interior of each step, using its value one at $\nu=0$. At the origin $d\log Y_s/ds=1-x/D>0$, so a first contact cannot invalidate the comparisons. Certifying all steps would reach unit mass at finite lag, contradicting $f_s>0$. Each success therefore rules out the assumed nonnegative derivative.

## Arithmetic audit

### Primary argument and code

I inspected the primary lower and upper sector code and the adaptive lag helper. The primary lower test uses $c_0=1.055$ for the factor two. The proof of the factor four in that checker integrates the differential inequality by lower steps of length $1/100$. In step $i$, the right endpoint may be used for both $1-s/8$ and $-s$, and prior lower values at the left endpoint for $\min(J_s,3s/5)$. The lower bound on $e^{-v}$ is $(1-v/128)^{128}$ for $0\le v\le4$ with seven downward squarings. The two alternatives are reaching $3/2$ within the step, or retaining the lower enclosure for the next step. The final exponential comparison uses $(1-a)(L-4)>4$ from $-13\log(11/20)-48/13>4$. The code tests $g<1$ before relying on any exclusions where the improved history requires $y<z<1$. The upper estimate on $k/N$ in the lower sector also uses
$$
 T^{1/12}\le1-\frac{1-T}{12}-\frac{11(1-T)^2}{288}
$$
for $T=t_{\max}$, valid by the sign of the third-order Taylor remainder. In the upper sector, the special branch $h=\lambda_{\max}X_{\min}$ when $(13+\lambda_{\max})X_{\min}\le12$ uses the minimum over the ratio band at fixed $X_{\min}$, followed by monotonicity in $X$ at fixed ratio. The other branch uses the enlarged ray for $h$.

The primary Python program uses scale $10^{14}$ with $10^{33}$ for logarithms and powers. Forty terms of $2\operatorname{atanh}v$ are floored, adding forty units and the rounded geometric tail for the upper bound, with $0\le v\le1/3$ after reduction by powers of two. To bound $t^{13\gamma}$ it encloses the exponential at $13\gamma\log(t)/4096$ by the alternating Taylor sums through degrees 15 and 14, then squares outward twelve times. The intermediate interval stays positive and the magnitude of the Taylor argument is at most $1/50$. The integral formulas follow from partial fractions in $I_1$ and the substitution for $I_2$ above. With $u=1-w$, $\kappa=1-xu$ and $L(v)=-\log(v)/(1-v)$, they are
$$
 I_1=\frac{x}{\kappa}(L(x)-uL(u)),\qquad I_2=\frac{xu}{\kappa}(L(xu)-1).
$$
The endpoint conventions are $L(1)=1$, $0L(0)=0$, $I_2=0$ when $xu=0$, and $I_1=I_2=1/2$ when $\kappa=0$. The squared tests use positive sides, with the correct factor 81 in the second test.

The primary quadratic bound uses $E_*=E(1+u/2)$ and is valid also for $Z=1$. The adaptive helper uses the same $\nu,H,B$ identities with a different comparison. As long as $B\le\nu$, we have $Y_s\ge1$. It takes $q=1$ in $\mathcal P$ and uses a lower bound $e$ on $e^{as}$ at the start of the step. The relevant upper bound for $x_s$ is
$$
 e\left(1-X+\left(X+\frac{1-ay}{\lambda}\right)B\right)
 -(e-1)(1+1/\lambda).
$$
For $B\le\nu\le1$, the coefficient of $X$ is $-e(1-B)\le0$. This permits the lower $X$ in both places, the upper $1/\lambda$ in the first parenthesis and lower $1/\lambda$ in the second. With $c$ the resulting coefficient inside the first parenthesis and $M_0$ the value at the current upper bound for $B$, the comparison slope is $ec$. For step length $\Delta$, set $v=12ec\Delta/(11E)$. The condition $11E-6ec\Delta>0$ gives $v<2$. The bound $(e^v-1)/v\le1/(1-v/2)$, by comparison of series coefficients, gives the increment $12M_0\Delta/(11E-6ec\Delta)$. The chord from the old bound to the new one stays strictly below $\nu$ except at the initial origin. There its slope is strictly below one and bounds the initial derivative from above. The reciprocal chord for lag uses the two positive lower endpoints of $H$. Its full integral added to the starting bound is at most the trial lag. For every strict subinterval starting at the left endpoint the corresponding integral is smaller, ruling out a first contact with that lag before the endpoint. This proves the conditional comparisons without assuming a result at the end of a step. A nonpositive upper bound on $x_s$ or verified arrival at $\nu=1$ in bounded lag gives the contradiction.

For this helper the scale is $10^8$. The lower power uses a downward logarithm from the first three terms of the reduced atanh sum and the exponential through degree three. For $r=\Gamma s<1$,
$$
 -\log\mathcal P(s)=sr\sum_{j=2}^\infty r^{j-2}/j\qquad(q=1).
$$
After $j=6$, the series uses the upper bound $r^5/[7(1-r)]$ for the remaining terms. For an upper bound $v<12$ on the result, the cubic lower Taylor bound to $e^{-v/16}$ is positive. Four downward squarings suffice. At $r\ge1$ or an excessive upper bound the program returns zero for the decay lower bound, leaving the box for subdivision. The remaining cutoff tests likewise cannot by themselves certify a box.

### Independent replay

The Python scale is $S=15\cdot2^{56}$ and the working scale for the elementary functions is $V=S^3$. The logarithm of $t$ is bounded by enclosing $r=t^{1/2^{46}}$ with integer square roots, then applying
$$
 2(1-r)/(1+r)\le-\log r\le(1/r-r)/2 .
$$
For $v=-u\log t$ and $n=2^{90}$, the bounds $(1-v/n)^n\le e^{-v}\le(1+v/n)^{-n}$ use 90 directed squarings. Bounding $\varphi_u$ first yields $W_u,\Pi_u$ by the displayed identities. All removable endpoints are explicit. The program uses integer square roots to round $\Phi$ down and the quadratic's upper root up.

The C++ comparison uses scale $10^9$ with signed 128-bit intermediates and checks before narrowing. For positive logarithms, reduce by halving downward and sum the positive atanh series through degree 15, with $0.693147180$ for a lower bound on $\log2$ independently verified in Python. For nonnegative arguments use the exponential through degree five as a lower bound. To bound $e^v$ above when $0\le v<7$, keep terms through degree five and use the term of degree six divided by $1-v/7$ for the rest. For $r=\Gamma qs<1$ and $w=(r/(2-r))^2$, the upper bound
$$
 -\frac{\log(1-r)}\Gamma\le\frac{2qs}{2-r}
 \left(\sum_{j=0}^4 \frac{w^j}{2j+1} +\frac{w^5}{11(1-w)}\right)
$$
bounds $-\log\mathcal P(s)$ above after subtracting $s$ and taking the positive part. The code takes the reciprocal of the exponential upper bound at a quarter of the result and squares downward twice. If the interval is too wide or the constants exceed the helper's range, it declines to certify the box.

The replay begins by dividing each knot interval into thirds. It bisects lower boxes in $t,X$ and upper boxes in $t,X,w,\gamma$. Upper priorities are $3\Delta t,\Delta X,\Delta w$ with a possible split in $\gamma$ for $t>7/10$. It uses 20, 80, 320 or 1,280 integral panels, and 32, 64, 128 or 256 mass steps when needed. The one-dimensional check of $g<1$ is independent of the history bounds. Closed subintervals keep common endpoints. The programs check per-row lower area $255/256$ and upper volume $4/5$ times the width in the scaled exponent coordinate. The analytic tails supply the omitted intervals. Assertions or explicit exceptions terminate on unresolved boxes at the subdivision limits.

## Results and reproduction

The independent check of $g<1$ used 6,559 intervals in addition to the analytic tail. In the table the lower columns mean $D\le x$ and the upper columns mean $D>x$. Both columns concern $y\le1$.

| $1000\gamma$ | Rows | Primary lower | Replay lower | Primary upper | Replay upper |
|---:|---:|---:|---:|---:|---:|
| 0–25 | 10 | 2,752 | 3,924 | 119,912 | 179,881 |
| 25–45 | 10 | 3,077 | 3,821 | 125,201 | 212,066 |
| 45–65 | 10 | 2,678 | 2,831 | 126,765 | 221,230 |
| 65–85 | 9 | 3,166 | 2,769 | 122,224 | 218,549 |
| 85–110 | 9 | 2,756 | 2,134 | 118,452 | 207,618 |
| 110–160 | 9 | 3,828 | 2,970 | 117,871 | 219,107 |
| 160–1000 | 9 | 326 | 916 | 110,294 | 105,096 |
| Total | 66 | 18,583 | 19,365 | 840,719 | 1,363,547 |

The totals include all exclusions.
The adaptive mass test excluded 12,492 upper boxes in the primary run. The fixed mesh excluded 17,170 in the independent run.

The [join program](low_review_join.py) compared all 2,178 supplied integers for $c$ with the primary rows. It then formed the common refinement of the exponent and ratio intervals. The [check](low_review_join.txt) verified equal $F(1)$ on 70 closed parameter cells between the 66 low rows and 63 high rows. The grid retains the cut $\lambda=3$ in all seven exponent intervals. Counting only actual row intersections gives 66, as the primary join test reports. The added term above one has first knot zero. Thus $g(1)=F(1)/13$ and both energies coincide along $y=1$. At a common parameter boundary select the profiles from a single incident cell. The physical endpoints $\gamma=0$ and $\lambda=0$ are excluded.

To reproduce [the independent output](low_review.txt), use the directory containing the two source files. The test uses Python 3 and a C++17 compiler with signed 128-bit integers, overflow traps and assertions enabled. These commands were tested with Python 3.9.6 and Apple clang 21.0.0.

    clang++ -Wall -Wextra -O3 -std=c++17 -ftrapv -fsanitize=undefined -fsanitize-trap=undefined -fPIC -shared low_review_mass.cpp -o low_review_mass.so
    python3 -I -B low_review.py >low_review_repeat.txt
    cmp low_review.txt low_review_repeat.txt

The join program takes the replay file, the high-side table and the primary Python file containing literal `ROWS`, in that order. All tests completed. The primary check took 32.37 wall seconds with 75,988,992 bytes peak resident memory. The independent check took 50.34 seconds with 73,465,856 bytes peak. A freshly compiled repeat completed in 51.18 seconds with 73,400,320 bytes peak and produced byte-identical output.

### SHA-256 of the independent check

    e844c7d511abe882e9aab946ee2f795d11cf29be78992f7dd2651243db2ff863  low_review.py
    3fc616b0f857df5ce9301d1b8ddc29b3c00376b08be8829a7583a23a1ca1a662  low_review_mass.cpp
    8855e7c9a251b63e964a0caaaa288ae33d7d6d7ff9083c37c81d354593a87910  low_review.txt
    b50a9afeeff72b416b9576935cab8beea02ad76ac070aa59fc84d823f5b456e2  low_review_join.py
    c0f0a8723c3f013f0644838fc8ea9d8b022586a4801abfd090c897d057655c8a  low_review_join.txt
