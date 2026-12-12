# High-side certificate for the one-thirteenth theorem

This is the finite comparison for $x<1$, $y\ge1$, $D>x$ in [the main proof](THIRTEENTH.md). We describe [the primary program](thirteenth_high.cpp). The [independent derivation and replay](thirteenth_replay/replay_high.md) use a different mesh, integral bounds, polynomial test and mass steps. Throughout, an instantaneous comparison is used only when it proves impossibility. Unresolved cases require a different test or a subdivision.

## 1. Bounding the two drift coefficients

The boxes have coordinates $X,t,w,\gamma$ with $X=1-x$, $w=\lambda Xg/(1+\lambda Xg)$, $t=y^{1/13}$. For $\gamma\in[\alpha,\Gamma]$ and $s=\log y=13\log t\in[s_l,s_u]$, use
$$
 P_0(t)=\frac{13y}{y-1}-\frac1{\log t},\quad
 P_*=\max\left(1,P_0(t_{\max})-\frac{13\alpha}{2}
                  -\frac{65\alpha^2 s_l}{60+\alpha^2s_u^2}\right)\ge13\ell .
$$
Indeed $P_0(1)=13/2$ by continuity and $P_0$ increases since $y-1\ge\sqrt y\log y$. The function $13\ell=13y/(y-1)-13\gamma/(1-e^{-\gamma s})$ decreases in $\gamma$. Apply $v\coth v\ge1+5v^2/(15+v^2)$ at $v=\alpha s/2$ as proved in [TWELFTH `4](TWELFTH.md#4-finite-verification).

Write $J_0(v)=(e^v-1)/v$, extended by one at zero. Then
$$
 g=F\frac{\log t}{y-1}J_0(\gamma s),\qquad G_*=F\log t\,J_0(\gamma s).
$$
At $t=1$ use $g=F/13$. Both $G_*$ and $gy$ increase weakly in $t,\gamma$. Use endpoint bounds on these products. A second lower bound for $g$ uses lower $F,J_0$ and upper $t$ in the decreasing factor $\log t/(y-1)$. Take the larger of that and lower $gy$ divided by upper $y$. For $\Gamma>1/5$ the simpler upper $g\le F_{\max}/13$ suffices. Intersect the box with the row constraints using $w/(1-w)=\lambda Xg$. All intervals include the appropriate limiting faces.

Let $x\in[x_0,x_1]$ and $w\in[w_0,w_1]$. Denote by $J_i$ upper bounds on $I_1(x_1,w_i)$ for $i=0,1$ and by $J_2$ an upper bound on $I_2(x_1,w_0)$. For $u=1-w$, $k=1-xu$, $L(v)=-\log v/(1-v)$, partial fractions give
$$
 I_1=\frac xk[L(x)-uL(u)],\qquad
 I_2=\frac{xu}k[L(xu)-1].
$$
Use $L(1)=1$, $0L(0)=0$ and $I_1=I_2=1/2$ at $k=0$. Both integrals increase in $x$. In $w$, $I_1$ increases and is convex, while $I_2$ decreases. A first upper bound for the uncorrected part of (3) is
$$
 A_*=J_1+(P_*-1)J_2-g_{\min}(1-w_1)/w_1 .
$$
For the correction, intersect the bound on $i=1/\lambda$ from the row with $Xg(1-w)/w$. For $X\le M$ define
$$
 B_*=\frac{xF(X+i/g)}{13M^3},\qquad
 xE_*\chi=XB_*,\quad xE_*\chi'=3B_*.
$$
These identities remove small divisors as $X$ tends to zero. For $X>M$, $\chi'=0$ and $xE_*\chi\le MB_*$ using the same formula for $B_*$. Split at $M$. Bound $\psi$ by its endpoint values on the current segment. For $q\ge0$ use lower $x,E_*,\chi,q$ in the favorable product. For $q<0$ use an upper bound for $xE_*\chi$ from $\min(X,M)B_*$, also taking the direct product bound where $w_0,X_{\min}>0$. Bound the remaining favorable term in (3) from below with lower $B_*,\psi,X,i$, and the cost subtracted from $G_*$ from above with upper $B_*,\psi,y,i$ and lower $X$. This gives a constant correction for the box. Call the resulting first bound $A_c$, and keep the lower $G$ only if $G>-1$.

For a sharper affine comparison use the [Jensen slopes in TWELFTH `4](TWELFTH.md#the-affine-bound-in-x),
$$
 d_1=\frac4{3(1+x_1)^2(2-w_0)},\qquad
 d_2=\frac2{3(1+x_1(1-w_0))^2}.
$$
They bound the derivatives of $I_1$ in $x$ and of $I_2$ in $x(1-w)$ below, respectively, after extracting the density $6v(1-v)$ of mean $1/2$. Use the chord in $w$ for $I_1(x_1,w)$ and the upper tangent at $w_1$ for $-g_{\min}(1-w)/w$. Since $x_1(1-w_0)-x(1-w)\ge(1-w_0)(x_1-x)+x_0(w-w_0)$, maximizing over the $w$ endpoints gives, with $\Delta=w_1-w_0$,
$$
\begin{aligned}
 A_1 &= A_c-\min\{J_1-J_0+g_{\min}\Delta/w_1^2,\ (P_*-1)d_2x_0\Delta\},\\
 A_0 &= \max\{1,A_1-[d_1+(P_*-1)d_2(1-w_0)](x_1-x_0)\}.
\end{aligned}
$$
If $A_1\le1$ no further test is needed. Otherwise interpolation of $A_0,A_1$ gives an upper bound $A(x)$. When $x_0>0$, take $v=\max_i(A_i-1)/x_i$ in (4), which suffices by interpolation of $A_i-1\le vx_i$. Use $L=\max(A_0,1+x_0v)+G$, rounding $x_0v$ down. Each of these choices of $L$ separately gives (4).

## 2. Instantaneous exclusions and lower bounds

Use $E=F_{\min}/(13 w_1 X_{\max})$ rounded down. As in [TWELFTH (4)–(7)](TWELFTH.md), a necessary condition is
$$
 v\ge 4EL/(4E+L)+(7/2)E\min(\alpha,1/5)[L/(4E+L)]^3 .
$$
For $D\ge1$ complete the square in $L(1-s_0)^2+4Es_0^2$ and use the tangent to $s_0^3$ at $L/(4E+L)$. The extra loss is at most one eighth of the cubic gain since $EL/(4E+L)^2\le1/16$. For $D<1$ the comparison follows by evaluating the unminimized bound at zero. A preliminary test with constant $A_c$ uses only the first term and $A_c-1<x_0\,4E(A_c+G)/(4E+A_c+G)$.

Use $B_0=(G_*)_{\min}/(w_1 X_{\max})$ in Section 3 of the theorem. Use upper $y$ in $C_0$ if $L>B_0$. Given $Z=C_0/v>1$, we have $z\ge D_1\ge Z$, and with $r=1/D_1$,
$$
 v\ge C_0r+E'(1-r)(-\log r),\qquad E'=E[1+\alpha(Z-1)/(Z+1)] .
$$
This follows by retaining the quadratic term of $e^{\gamma\log z}$ and using $\log Z\ge2(Z-1)/(Z+1)$. In the atanh series keep the linear and cubic terms. The cubic contribution times $1-r$ is at least $(6-10r)/81$ since $54(1-r)^4-(6-10r)(1+r)^3=16(2r-1)^2((1-r)^2+2)$. Put $c=81C_0-10E'$, $e=81E'$, $V=81v-6E'$. We require
$$
 (c+2e)r^2-(V+4e-c)r+2e-V\le0.
$$
A negative discriminant or nonpositive upper root is impossible. Otherwise invert an upper bound on the larger root to improve $Z$. Iterate at most three times. The same quadratic applies to the low-side estimate with its own $C,Z,r$.

Start $D_0=\max(Z,L/v)$. If $v<L$, then $D>1$ and solving $v\ge Lu+4E(1-\sqrt u)^2$ gives the additional lower bound
$$
 D\ge\left(\frac{L+4E}{4E+\sqrt{v(L+4E)-4EL}}\right)^2,
$$
or exclusion for a negative radicand. If $v\ge L$ and $D_0<1$, use $vD\ge L+E(1-D)^2$ for $D\le1$. The resulting bound
$$
 D\ge\frac{2(E+L)}{2E+v+\sqrt{v^2+4E(v-L)}}
$$
is also valid above one. The implementation rounds these bounds down by enclosing square roots from above with integer bisection.

## 3. Enclosing the past

Recall the lag $s$, $K,H_0,H,B,\nu$ and $M_1,c_1$ of [Section 4](THIRTEENTH.md). We work with $\Gamma\le1/5$. Use $Y\ge y$ and put
$$
 L_s=\int_0^s e^{-\gamma v}(y_v/y)^\gamma\,dv,\qquad
 W_q(s)=\frac{1-e^{\gamma s}(1-\gamma qL_s)}{\gamma},\qquad q\ge1 .
$$
The $q$ here is a constant ratio bound, unrelated to the slope of $\psi$. We have $L_s\le s$ and
$z_s^\gamma=e^{\gamma s}(z^\gamma-\gamma y^\gamma L_s)$.
If $W_q(s)\le U_q$ with $U_q\ge0$, put $P_q=(1-\Gamma U_q)_+^{1/\Gamma}$. Monotonicity in the exponent gives $(1-\gamma W_q)_+^{1/\gamma}\ge P_q$.

### Denominator estimates up to trial lag $T$

For strong comparison assume $y_v\ge y$ throughout the step and earlier steps. For weak comparison only $y_v\ge1$ is needed. Use $q_Z\ge\max(1,(Y/Z)^\Gamma)$ and $q_D\ge\max(1,(Y/D_0)^\Gamma)$. The following bounds hold at every lag $s\le T$ in the comparison.

* If $Z\ge1$, then $z\ge Z$. The filter gives $z_s^d\ge z^d P_{q_Z}^d\ge z^d P_{q_Z}$. Use $D_s\ge D_0P_{q_Z}$ in the strong case and $D_s\ge ZP_{q_Z}$ in the weak case.
* If $Z<1$, in either case use
$$
 D_s\ge\min\{Z P_{q_Z},\ e^{\Gamma T}(Z-\Gamma T Y^\Gamma)_+\}.
$$
* In the strong case we can also use
$$
 D_s\ge\min\{D_0P_{q_D},\ e^{\Gamma T}(D_0-\Gamma T\max(Y,D_0))_+\}.
$$

To prove the last two estimates, consider $h=\gamma/d\le1$. For $A\ge0$ the function $v\mapsto(v^h-A)_+^{1/h}$ is convex, with derivative $(1-A/v^h)^{1/h-1}$ on the increasing part. Apply Jensen to the atoms $1,z^d$ with weights $1-\beta,\beta$. The unit atom is admissible since $\gamma y^\gamma L_s\ge1-e^{-\gamma s}$ by $y_v\ge1$. We get
$$
 D_s\ge D_{1,s}\ge e^{ds}(Z^{\gamma/d}-\gamma y^\gamma L_s)_+^{d/\gamma}.
$$
In the strong case freeze the current $y^p$ and use $1,y^p z^d$ instead. Multiplication by $y^{p\gamma/d}$ changes the subtracted power to $y^{\gamma/d}$, which also works at the unit atom. Thus
$$
 D_s\ge e^{ds}(D_0^{\gamma/d}-\gamma y^{\gamma/d}L_s)_+^{d/\gamma}.
$$
After dividing by $Z$ or $D_0$, the logarithm is a linear term plus the perspective of $\log(1-Ae^u)$, concave in $d$ where defined. More explicitly the logarithm has form $ds+(d/\gamma)\log(1-Ae^{c/d})$, whose second derivative is nonpositive. If either endpoint vanishes the minimum bound is trivial. Otherwise positivity holds throughout, so take the smaller endpoint at $d=\gamma,1$. At $d=1$ use the corresponding $W_q$. At $d=\gamma$ use $L_s\le s$ and the decreasing function $e^v(A-Bv)_+$ for $v\ge0$, $B\ge A\ge0$. This proves all bounds.

### One step of the calculation

Let $\nu_0$ be the starting mass and let $B_0,s_0$ now denote upper bounds for $B,s$ there. Put
$$
 H_l=\min\{100,1/(13K_{\max}-1)\}\le H_0,\qquad
 h=H_l+\nu_0-B_0>0.
$$
The branch $13K_{\max}\le1$ has already been excluded. For a mass step $\Delta$ choose a trial upper increment $c>0$ of $B$ with $h_2=h+\Delta-c>0$. Temporarily use the linear barrier $B_0+c(\nu-\nu_0)/\Delta$. While it holds, $H$ is above the chord from $h$ to $h_2$. With $h_*=\min(h,h_2)$ we therefore have $H\ge h_*$ and
$$
 s\le T=s_0+\frac{6\Delta}{11}\left(\frac1h+\frac1{h_2}\right)
$$
by convexity of the reciprocal.

For each needed $q$ take
$$
 A=q\exp\left(\Gamma[T/12+\log\max(1,h_*/H_l)]\right),
 \quad r=\frac{12\Delta}{11h_*}.
$$
Since $y_s/y=e^{as}H/H_0$, we have $q(y_s/y)^\gamma\le A(H/h_*)^\Gamma$. Differentiating $W_q$ and bounding $(H/h_*)^\Gamma$ by its tangent at one gives
$$
 \frac{dW_q}{d\nu}=\frac{\gamma W_q+q(y_s/y)^\gamma-1}{(1-a)H}
 \le\frac{12}{11h_*}\max(\Gamma(W_q)_++A-1,\Gamma A).
$$
The last maximum dominates a convex combination with weights $h_*/H,1-h_*/H$. If $U$ is the nonnegative upper bound on entry and $\Gamma r<1$, the whole step admits the upper bound
$$
 U'=U+\frac{r\,\max(\Gamma U+A-1,\Gamma A)}{1-\Gamma r}.
$$
Indeed integrate up to a maximum, using the $\Gamma$-Lipschitz property of the maximum function in its argument. Both deficit bounds start at zero. Use them in the preceding formulas to get $D_s\ge E_s>0$.

Let $e$ bound $e^{as}$ below throughout the step by the power at $\nu_0$. Equation (5) and its positive bracket give the upper envelope
$$
 x_s\le e[1-X+(X+(1-ay)/\lambda)B]-(e-1)(1+1/\lambda).
$$
Take an upper $r_0$ for $(1-ay)/\lambda$ and a lower $i$ for $1/\lambda$. At $B_0$ use $X_{\min}$ if $B_0\le1$, otherwise $X_{\max}$. Replacing $X+r_0$ by its positive part here can only enlarge the bound. Call the resulting value $x_0$. The slope for larger $B$ is bounded by $e c_+$ with $c_+=X_{\max}+r_0>0$. Since the true slope is positive, this gives $x_s\le x_0+ec_+(B-B_0)_+$. A nonpositive $x_0$ is impossible already on entry.

Comparison of $B'=P_s/(1-a)$ in mass coordinates with the affine equation starting at $B_0$ now gives at the end
$$
 B\le B_1=B_0+\frac{12x_0\Delta}{11E_s-6ec_+\Delta}.
$$
Require a positive denominator. This bound uses $(e^v-1)/v\le1/(1-v/2)$ for $0\le v<2$ by the power series. Convexity bounds the comparison solution above by its chord, hence by the chord ending at $B_1$. Require $B_1-B_0<c$ and update lag by the reciprocal chord using $h_1=h+\Delta-(B_1-B_0)$ in place of $h_2$.

It remains to justify the assumed condition on $y_s$. Where $B\le\nu$ it holds immediately. Otherwise use
$$
 \frac{y_s}y\ge(1+\rho\nu)^{1/12}
 \left[1-\frac{(B_{\rm chord}(\nu)-\nu)_+}{H_l}\right],
$$
where the chord goes from $B_0$ to $B_1$. On the positive part this lower bound is log-concave. At the right endpoint with $B_1\ge\nu_0+\Delta$ the program requires strict excess above 1 in strong mode or $1/y_{\min}$ in weak mode. With $B_1<\nu_0+\Delta$ the bracket is one there. In that case either the power exceeds one or the lower bound has a flat part at one, where $B<\nu$ gives $H>H_0$ directly. More generally, if both endpoint bounds equal one in strong mode, the entry bound either starts at the origin or has $B_0<\nu_0$, and the chord lies strictly below $\nu$ in the interior. The same reasoning applies in weak mode when $y_{\min}=1$.

These comparisons close by continuity. At lag zero $(d/ds)\log y_s=1-P>0$, and the comparison chord has strictly smaller slope than the trial barrier. Up to any first contact the improved chord and the bounds on $y_s$ hold, excluding an early contact. Equivalently one may repeat the argument on each initial subinterval, since the affine comparison is defined on the full step and its chord is strict below the trial increment. This justifies the whole step. A failed cap is retried from the original bounds or the box is subdivided. All expressions are finite for the finitely many accepted steps, so reaching the full mass contradicts the filter identity.

## 4. Arithmetic and coverage

The primary program uses signed integers with 128-bit products, scale $S=10^8$ and logarithm scale $10^{12}$. Products of two nonnegative integers below $2^{32}$ fit in an unsigned 64-bit word even after adding $S-1$ for ceiling. All divisions of bounds use explicit floor or ceiling on nonnegative magnitudes. Assertions, signed-overflow traps and undefined-behavior traps are enabled. Code variables `a,b` describing a box's exponents mean $\alpha,\Gamma$. The bounds $1/13\le a\le1/12$ for the ODE are built into the comparisons.

* The logarithm uses $2\operatorname{atanh}v$ through power 49 after reduction by powers of two. Here $|v|\le1/2$, so the tail is less than $2(1/2)^{51}/[51(1-1/4)]<10^{-12}$. For $J_0$ use the first four terms below. To bound $e^v$ above for $0\le v<6$, add to the degree-four Taylor sum $v^5/[120(1-v/6)]$. Subtract the constant and divide the series by $v$ for the corresponding upper bound on $J_0$. At $v=0$ use the limit.
* Enclose $\sigma X=w/[(1-w)gy]$ with $\sigma=\lambda/y$. Intersect with the row bounds, then use $K=1/y+\sigma X$. Divide by $X$ to bound $\sigma$, tightening again by the row. Thus $1/\lambda$ lies between $1/(Y\sigma_{\max})$ and $1/(y_{\min}\sigma_{\min})$. To bound $(1-ay)/\lambda$ above use $1-y_{\min}/13$ and the reciprocal endpoint according to sign.
* For the lower power in (5), reduce the base by halving with floors, take $0.69314718$ for the lower $\log 2$ and the first two terms of the atanh series for the reduced logarithm. Divide by twelve and use $1+v+v^2/2$. For the upper log in the deficit update use upward halving, $0.69314719$, and the terms through power five with remaining sum bounded by $2v^7/[7(1-v^2)]$. Both bounds on $\log2$ are checked.
* For $A=Z$ or $D_0$ with $A\ge1$ use $A^\Gamma\ge1+j+j^2/2$, $j=2\Gamma(A-1)/(A+1)$. If $A<1$ use $A^\Gamma\ge\max(A,1-\Gamma(1-A)/A)$ by $\log A\ge1-1/A$. This yields upper ratios $q_Z,q_D$. In $e^v(A-Bv)_+$, $B\ge A$, round $v=\Gamma T$ upward in both factors. The product decreases, so the lower quadratic Taylor sum for the exponential is sufficient.
* For $z=\Gamma U_q<1$ bound $-\log(1-z)/\Gamma$ above by
$$
 U_q\left(1+\sum_{i=1}^5 z^i/(i+1)+z^6/[7(1-z)]\right).
$$
  If this upper bound is $d<12$, round $h=d/16$ up and use $(1-h+h^2/2-h^3/6)^{16}$ rounded down, whose base is positive. Otherwise zero suffices. A zero bound also suffices if $z\ge1$ or $U_q>20$.
* The lag step takes $\Delta=\min(1-\nu_0,1/n,5h/n)$ rounded down, with $n$ from 12 through 192 according to box width. The cap is proposed using the preceding slope and enlarged on a failed comparison. Each accepted trial uses the inequalities in Section 3. Limits on steps, divisors, caps and lags never certify a box. The non-lag tests also cover $\Gamma>1/5$.

Every profile covers $[0,1]\times[1,4]\times[0,1]\times[\alpha,\Gamma]$ with coordinates $X,t,w,\gamma$. The program splits at $M$ and the knots of $\psi$, grouping adjacent zero intervals, and bisects unresolved boxes. It asserts the total integer volume in each row. Closed boxes retain common faces. The input and [join check](tilt_certificate.py) give $c(1)\ge3.9$, $\psi=0$ for $t\ge4$. For **all $t\ge4$**, $F\ge78/5$, $\log t\ge4(1/3+1/81)=112/81$ and $\eta=1$. Thus one may take $A=I_1+12I_2$, $G=21$ and $E=78/(65wX)$. The final two-dimensional check uses only $A\le1$ and the first test of Section 2 without its cubic gain. It asserts total area one.

The [output](thirteenth_high.txt) lists each row followed by counts for six tests and the total. Interior volumes are disjoint.

| Test | Finite boxes |
|---|---:|
| Direct sign | 34,543 |
| Full denominator | 159,079 |
| Quadratic for $D_1$ | 7,534 |
| $K\le1/13$ | 4,844 |
| Contradiction from the past | 2,274,915 |
| Incompatible parameter bounds | 157,135 |
| **Total** | **2,638,050** |

The tail adds 453 rectangles. A [second program](thirteenth_replay/replay_high.md) treats $1\le t\le5$ in 2,316,374 boxes and $t\ge5$ in 416 rectangles. See the [reproduction guide](thirteenth_replay/README.md).
