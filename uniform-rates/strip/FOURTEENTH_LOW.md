# The derivative for $0<x<1$ and $0<y\le1$

This is a computer-assisted lemma on complete trajectories in the compact positive limit set of the normalized autonomous system of [Pierre Gabriel (2015)](https://arxiv.org/abs/1406.1807). The parameters satisfy $1/14\le a\le1/13$, $0<\beta<1$, $\lambda=a/b>0$, $0<\gamma<d=1-p\le1$. The low-side checker covers this entire strip. Use the same row for an entire trajectory, including the one-sided derivative at $y=1$. The high side needs its own matching value at $y=1$.

**Lemma.** At every such point with $0<x<1$ and $0<y\le1$, each applicable one-sided derivative from the low formula for the energy is strictly negative. The statement uses the full past of a trajectory inside the compact limit set.

Two estimates here apply more generally on any strip $1/n\le a\le1/(n-1)$, $n\ge3$. They use a lower bound on the past incidence and a signed estimate of how far the delayed coordinate has moved. The finite checks and constants in this document are for $n=14$ only.

## 1. Energy and elementary bounds

Put $X=1-x$, $k=1+\lambda X$, $N=1+\lambda$, $t=y^{1/n}$, $P=x/D$, $D=1-\beta+\beta y^p z^d$, $D_1=1-\beta+\beta z^d$, $\theta=D/D_1$ and $m=(y^\gamma-1)/(y-1)$, with $m(1)=\gamma$. The rows in [low_fourteenth.py](low_fourteenth.py) list endpoints of $1000\gamma$, endpoints of $\lambda$ with **None** for infinity, and $10^4 c(t)$ at equally spaced knots from $1/5$ through 1. Interpolate linearly and keep $c$ constant below $1/5$. Every $c$ is positive. We allow decreasing segments provided $F(t)=t c(t)$ is nondecreasing. On a segment with negative slope it suffices to check $c+t c^\prime\ge0$ at the right endpoint. On every other piece the condition is automatic. Use $F=tc$, $g=Fm/(n\gamma)$, $\ell=-ym'/m$, $\eta=tF'/F$, $J=1+\lambda Xg$, $w=1-1/J$, $Q=X^2/x$.

The [normalized equations](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/THIRTEENTH.md) are
$$
 x'=b(k-yP),\qquad (\log y)'=P-1,\qquad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
$$
For $x<1$ and $y\le1$ the energy is
$$
 \mathcal V=\frac{y^\gamma-1-\log(y^\gamma)}{\gamma}
 +\frac{\beta}{\gamma}\int_1^{z^\gamma}\!
 \frac{v^{d/\gamma}-1}{1-\beta+\beta v^{d/\gamma}}\,dv
 +\frac1b\int_0^X\!\frac{sm\,ds}{(1-s)(1+\lambda s g)} .
$$
As in the [one-thirteenth derivation](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/thirteenth_replay/low_review.md), let
$$
\begin{aligned}
 R&=(1-\theta)(1-y^\gamma)+\theta(1-D_1)(1-z^\gamma)\ge0,\\
 I_j&=J\int_0^1\frac{xv\,dv}{(1-Xv)(1+\lambda X gv)^j},\quad
 nT=\eta(I_1-I_2)+n\ell I_2.
\end{aligned}
$$
Differentiation using $yg'/g=\eta/n-\ell$ gives
$$
 \frac{D\mathcal V'}m=
 \left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}x
 -\frac{\lambda(1-g)}J DQ-\frac{\lambda X^2gy}J-\frac Rm . \tag{1}
$$
For $0\le u\le n$ set
$$
 W_u=\frac{1-t^u}{u(1-t^n)},\qquad
 \Pi_u=\frac{ut^u}{1-t^u}-\frac{nt^n}{1-t^n}.
$$
Use continuous limits including $W_u(1)=1/n$, $\Pi_u(1)=(n-u)/2$, and $(1-t^u)/u=-\log t$ at $u=0$. Then $g=FW_{n\gamma}$ and $n\ell=\Pi_{n\gamma}$. Both functions decrease with $u$, by the integral for $(1-t^u)/u$ and monotonicity of $r/(e^r-1)$. In $t$, $W_u$ decreases and $\Pi_u$ increases weakly. Indeed $-tW_u'/W_u=\Pi_u\ge0$ and the derivative of $\Pi_u$ in $\log t$ is nonnegative by monotonicity of $\sinh r/r$ on $r\ge0$. The slope $\eta=1+tc'/c$ is monotone on each piece. Both endpoint formulas are checked. At $t=1/5$ the constant extension and the first interpolated piece give two separate tests.

## 2. A history constraint

For a state variable $q$, write $q_s=q(\tau-s)$ at current time $\tau$. The filter $f=(k-ay)/(1-a)$ satisfies $f'=a(y-f)$. Thus $f=\int_0^\infty ae^{-as}y_s\,ds$ and its maximum on the compact limit set has $f=y=k<N$. Define $L=\log(N/k)/a$ and $J_s=\int_0^s P_v\,dv$, where $J_s$ denotes accumulated incidence and is distinct from the coefficient $J$ in (1). Splitting the filter at $L$ and using $y_s=ye^{s-J_s}$ gives
$$
 k\le y+(1-a)\int_0^L e^{-as}y_s\,ds\le ye^{(1-a)L}
 \le t^n(N/k)^{n-1}.
$$
Consequently $X<k/N\le t^{n/(n-1)}\le t$, $1/\lambda\le t/(1-t)$ for $t<1$, $X<(n-1)/n$ by strict concavity of $N^{(n-1)/n}$ at 1, and $L\ge-n^2\log t/(n-1)$.

For $D\le x$, $k_s\le ke^{as}$ yields $x_s\ge x(1-s/L)$ on $[0,L]$, by convexity. Also $D_s\le De^s$. We use strengthened pairs $\delta k^n\le t^n N^{n-1}$, $N/k\ge c_0t^{-n/(n-1)}$ with $c_0^{n-1}\le\delta$. For $n=14$ the default is $(1,1)$.

* If $t\le13/20$, take $(2,1.054)$. Then $L>50/9$ and $(1-a)(L-5/2)>11/4$, so $J_{5/2}\ge\int_0^{5/2}(1-9s/50)e^{-s}ds>.78$. Splitting there bounds $k/(ye^{(1-a)L})$ by $.46+.54\cdot .064<1/2$.
* If $11/40\le t\le11/20$, $\gamma\le1/40$ and $y<z<1$, take $(4,1.112)$. Here $L>8$. Until $J_s$ reaches $3/2$, $z_s\le ze^s$ gives $(y_s/z_s)^\gamma\ge((11/40)^{14}e^{-3/2})^{1/40}>3/5$. The backward filter gives $z_s\le ze^{2s/5}$ and $D_s\le De^{s-\min(J_s,3s/5)}$. Therefore $J_s'\ge(1-s/8)e^{-s+\min(J_s,3s/5)}$ for $s\le4$ until this target is reached. The function **constants** verifies $J_4\ge3/2$ on 400 intervals using the right endpoint in $1-s/8,-s$ and the left lower bound in the minimum. It bounds $e^{-v}$ below by $(1-v/128)^{128}$ rounded down. Since $(1-a)(L-4)>4$, splitting at 4 gives $k/(ye^{(1-a)L})\le e^{-3/2}+e^{-4}<1/4$.

### A stronger test at smaller ratios

Keep $D\le x,\ y<z<1$ and write $[\alpha,\Gamma]$ for the exponent band. For $t\in[l,u]$ use $r\le (l^n e^{-4})^\Gamma$. Until $J_s$ reaches 4 we have $z_s\le ze^{(1-r)s}$. Thus $D_s\le De^{s-\min(J_s,rs)}$. Also for $s\le-n\log u$, $y_s\le1$ gives $D_s\le e^{(1-r)s}$. For any lower bound $L_0\le L$ and upper bound $X_0\ge X$, this proves
$$
 J_s'\ge(1-s/L_0)
 \max\big(e^{-s+\min(J_s,rs)},\
 \mathbf1_{s\le-n\log u}(1-X_0)e^{-(1-r)s}\big)
 \quad(0\le s\le L_0)
$$
until 4. One may take $X_0=u$. If the row has upper ratio $h$ with $(h+n)u\le n-1$, the function $(1+\lambda X)^n/(1+\lambda)^{n-1}$ decreases up to $h$. Therefore $X\le[u(1+h)^{(n-1)/n}-1]/h$. Bound the power above by $(1+h)/(1+\log(1+h)/n)$.

The function **support** rounds $l,u$ out to the $1/80$ grid and takes $L_0$ by rounding $\min(30,-n^2\log u/(n-1))$ down to $1/50$. If $L_0=0$ the upper bound on the expectation below is 1. Advance a lower bound on $J_s$ over this mesh by the minimum of the displayed factors on each interval, capping at 4. Let $Z$ be a unit exponential random variable and $B=1-a$. The integral inequality above reads
$$
 \frac{k}{ye^{BL}}\le \mathbb E[e^{-J_{(L-Z/B)_+}}].
$$
As $J_s$ increases, replacing $L$ by $L_0$ and $B$ by $12/13$ raises the right side. With $q_0=1$, each interval of length $1/50$ starting with lower estimate $J_i$ gives
$$
 q_{i+1}=e^{-J_i}+e^{-12/650}(q_i-e^{-J_i}).
$$
This recurrence with upward rounding bounds the expectation at each successive mesh endpoint. Its weights are positive, and the verifier checks the rounded first term is at most $q_i$ before using the upper exponential weight. Bounds on $e^{-v}$ come from $(1-v/1024)^{1024}$ and $(1+v/1024)^{-1024}$ by ten directed squarings. If $q$ denotes the final bound, this proves $k/N\le (q t^n)^{1/(n-1)}$.

## 3. Sign for $D\le x$

The checker requires $F<1/W_{n\alpha}$ before using any improved history in this branch. Thus $g<1$. For $y=1$, $z\ge1$ or $z\le y$, the standard [secant estimate](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/SECANT.md) gives $R/m\ge(1-D)^2$. This dominates the first term of (1), while the third is strictly negative.

For $y<z<1$ put
$$
 A_0=1/W_{n\alpha},\qquad K_0=n(1+4\alpha^2)/4.
$$
The quotient $(1-z^\gamma)/(1-y^\gamma)$ increases with $\gamma$. With $v=(1-\sqrt z)/(1+\sqrt z)$, we have $1-z^\alpha\ge4\alpha v/(1+4\alpha^2)$, by differentiation of the logarithmic inequality, which reduces to $(v-2\alpha)^2\ge0$. Therefore $(1-z^\gamma)/m\ge A_0 v/K_0$ including the limiting comparison at $\alpha=0$. Using $D_1\ge z$, $D\ge y$ gives
$$
 R/m\ge(1-\theta)(1-D)+\theta(A_0/K_0)(1-\sqrt{D_1})^2
 \ge\min(1,A_0/K_0)(1-\sqrt D)^2.
$$
For $1\ge B\ge(1-\lambda XT/(aJ))_+$ and $0<C\le\lambda(1-g)/J$, completing a square gives
$$
 BX(x-D)/x-CDQ\le H(1-\sqrt D)^2,\qquad
 H=BX+B^2x/(B+C)<1.
$$
The difference is $(Bx-(B+CX)\sqrt D)^2/[x(B+C)]$. Thus $K_0H<A_0$ suffices. Taking $B=1$ and actual $C$, $1/H=g+(1-g)N/k$. If $k/N\le Z$, the scalar test $A_0>F+(K_0-F)_+ Z$ suffices because $A_0/H\ge F+(A_0-F)N/k$. The code tests this with $Z=t^{n/(n-1)}/c_0$ or the stronger $Z=(q t^n)^{1/(n-1)}$, clearing powers exactly. Only scalar tests are needed for rows starting at ratio zero.

For remaining boxes write $u=\Pi_{n\Gamma}$. Then $nT\ge\min(u,\eta)I_1+(\eta-u)_+(I_1-I_2)$. Applying Jensen's inequality to the log-convex factors remaining after extracting the densities $2v,3v^2$ of means $2/3,3/4$ gives, for $0\le h\le\lambda X$,
$$
 \frac{\lambda XT}{aJ}
 \ge\frac{13}{28}\min(u,\eta)\frac{x}{1-2X/3}\frac h{1+2hg/3}
 +\frac{13}{42}(\eta-u)_+\frac{x}{1-3X/4}
  g\left(\frac h{1+3hg/4}\right)^2 .
$$
Both factors in $h$ increase, and the last product involving $g$ has its minimum at an endpoint of the enclosing interval. For $k/N\le Z<1$ intersect the row's upper bound on $1/\lambda$ with $(Z-X_{\min})/(1-Z)$, using the quadratic Taylor upper bound at one for $t^{1/13}$ in $Z=t^{14/13}/c_0$. Call the resulting upper bound $q_*$. Use $h=X_{\min}/q_*$, $C=(1-g_{\max})/(q_*+X_{\max}g_{\max})$ and the positive part of one minus the computed lower bound for $B$. The function $H$ increases with $B,X$ and decreases with $C$. Test $K_0 H<A_0$. To exclude incompatible boxes minimize $k^{14}/N^{13}$ at $\lambda=13/X-14$ projected to the ratio interval, with the limiting infimum at infinity when appropriate. The ratio is increasing in $X$ at fixed $\lambda$.

The analytic tail uses $s=t^{1/4}\le1/4$. Since $-\log(s^2)\le(1-s^2)/s$, we have $1/W_0\ge s/2$. From $c(1/5)\le3$, $g\le6s^3<1/10$. With $B=1$, actual $C$, $X<t$, $1/\lambda\le256t/255$, we get $H\le X+1/C<3t$, so $14H<42s^4<2s\le4/W_0$. Use $\alpha=0$ for this tail.

## 4. Sign for $D>x$

Since $D\le D_1$, dividing (1) gives
$$
 \frac{\mathcal V'}{\lambda Qm/J}=
 \frac xD g(1-y)+\left(1-\frac xD\right)
 \left(\frac Ta-\frac1{\lambda X}\right)-1-\frac{xF}{nwX}\frac R{\gamma D}.
$$
On the constant extension $t\le1/5$, $\eta=1$, $n\ell\le1/\log5<1$, $T/a\le nT\le I_1\le1$, $g(1-y)\le-3t\log t\le(3/5)\log5<1$. For the finite check on $t\ge1/5$ take $G<1$ bounding $g(1-y)$ above, $A$ bounding $T/a-1/(\lambda X)$ above and $0<E\le F/(nwX)$. First increase both $\eta,n\ell$ in the nonnegative decomposition of $nT$, then bound $\eta I_1+(n\ell-\eta)I_2$ with the appropriate side of the $I_2$ enclosure. The elementary formulas are
$$
 I_1=\frac{x}{1-xu}[L(x)-uL(u)],\quad
 I_2=\frac{xu}{1-xu}[L(xu)-1],\quad L(v)=-\log v/(1-v),\quad u=1-w.
$$
Use the continuous limits. Both integrals increase in $x$. In $w$, $I_1$ increases, $I_2$ decreases. For the lower bound on $1/(\lambda X)$ take the larger of the row estimate and the one from $g(1-w)/w$. Exclude incompatible boxes using $X^{13}(1+h)^{14}\le t^{14}(X+h)^{13}$, $h=\lambda X$. The ratio needed on the left increases in $X$ at fixed $h$, so first substitute the lower $X_0$. Minimize in $h$ at $13-14X_0$ or at any larger lower bound on $h$. When the ratio ceiling $\lambda_1$ satisfies $\lambda_1 X_0\le13-14X_0$, instead first decrease $X$ to $X_0$ at fixed $\lambda$ and then increase $\lambda$ to $\lambda_1$, minimizing the original expression on that ratio interval.

When upper bounds $P_0,\eta_0$ on $n\ell,\eta$ satisfy $P_0>\eta_0$, use a further joint upper bound on the two integrals. Write $x\in[x_0,x_1]$, $w\in[w_0,w_1]$ and let $L_0,L_1$ bound $I_1(x_1,w_0),I_1(x_1,w_1)$ above, with $L_0\le L_1$. The factor $J/(1+\lambda Xgv)=1/(1-w+wv)$ shows that $I_1$ is convex in $w$, hence bounded above by the chord through these bounds. With $q=x(1-w)$,
$$
 I_2=q\int_0^1 \frac{v\,dv}{1-(1-q)v},\qquad
 \partial_q I_2=\int_0^1\frac{v(1-v)\,dv}{(1-(1-q)v)^2}
 \ge\frac{2}{3(1+q)^2}
$$
by Jensen with density $6v(1-v)$. Use $d_2=2/[3(1+x_1(1-w_0))^2]$. The $I_2$ upper bound at $(x_1,w_0)$ can be decreased by $d_2 x_0(w-w_0)$. The chord improvement of the $I_1$ bound at $(x_1,w_1)$ is also affine in $w$. The total improvement in $A$ is at least the smaller endpoint gain
$$
 \min\{\eta_0(L_1-L_0),\ (P_0-\eta_0)d_2x_0(w_1-w_0)\}.
$$
For a singleton interval the latter gain is zero.

If $A\le1$, strict decrease follows. Otherwise set $C=A-G$ and $v\ge(A-1)/x$. Nonnegative drift requires
$$
 v\ge C/D+ E R/(\gamma D).
$$
For $D_1\le1$ the right side is at least $C$. Otherwise it is at least $Cr+E(1-r)(-\log r)$ with $r=1/D_1$, since $z\ge D_1$. Use both the linear and the linear-plus-cubic lower bounds in the atanh series. They give the [two elementary minima](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/thirteenth_replay/low_review.md) called **phi** and **psi** in the totals.
When $D\ge C/v=:Z\ge1$, repeat at $r=1/D$, $E'=E[1+\alpha(Z-1)/(Z+1)]$ by retaining the quadratic term of $e^{\gamma\log z}$. The cubic improvement times $1-r$ is at least $(6-10r)/81$. Put $c=81C-10E'$, $e=81E'$, $V=81v-6E'$. It follows that
$$
 (c+2e)r^2-(V+4e-c)r+2e-V\le0.
$$
A negative discriminant or nonpositive upper root is impossible. Otherwise the reciprocal of an upper bound on the larger root is a lower bound on $D$. Iterate up to three times.

## 5. A signed estimate in the fraction of past mass

Use
$$
 K=k/y\ge1,\quad \nu=1-e^{-as}f_s/f,\quad H_0=a/(K-a),\quad
 H=H_0 e^{-as}y_s/y,\quad B=H_0+\nu-H.
$$
Here $B$ is a trajectory variable independent of Section 3. Differentiation using the filter gives
$$
 \frac{ds}{d\nu}=\frac1{(1-a)H},\quad
 \frac{dB}{d\nu}=\frac{P_s}{1-a},\quad
 x_s=M-e^{as}(M-x-cB),
 \quad M=1+1/\lambda,\quad c=X+(1-ay)/\lambda.
$$
The last bracket equals $e^{-as}k_s/\lambda>0$. At finite $s$ we have $\nu<1$, increasing to 1 as $s\to\infty$. Since $B\ge0$,
$$
 e^{as}\ge[1+(K/a-1)\nu]^{a/(1-a)}
   \ge [1+(nK_{\min}-1)\nu]^{1/(n-1)}.
$$
For the first step integrate the lower bound on $ds/d\nu$ from $H\le H_0+\nu$. For the second put $q=1+(K/a-1)\nu$. Multiplying the derivative in $a$ of $a\log q/(1-a)$ by $(1-a)^2$ gives $\log q-(1-a)K\nu/(a q)$, nonnegative by $\log q\ge(q-1)/q$ and $K\ge1$.

The [integer helper](low_mass14.cpp) works on $D\ge Z\ge1$, so $z\ge D_1\ge D$. Put
$$
 W=\frac{1-(z_s/z)^\gamma}{\gamma^2},\qquad
 \frac{dW}{ds}=\gamma W+\frac{(y_s/z)^\gamma-1}{\gamma}.
$$
This signed variable starts at zero and may decrease. If its upper bound is $U$, then $z_s/z\ge(1-\Gamma^2 U_+)_{+}^{1/\Gamma}$, by monotonicity in the exponent. As long as $B\le\nu$ we have $y_s\ge y$, so
$D_s\ge Z(1-\Gamma^2 U_+)_{+}^{1/\Gamma}$.

For a mass step of width $\delta$ starting at $\nu_0$, denote upper bounds on $s,B,W$ by $s_0,B_0,W_0$. Enclose $H_0$ between $H_l=1/(14K_{\max}-1)$ and $H_u=1/(13K_{\min}-1)$. Temporarily assume both $B\le\nu$ and $B\le B_0+2(\nu-\nu_0)$. Then
$$
 h=H_l+\nu_0-B_0,\quad h_*=h-\delta>0,\quad
 h_*\le H\le R_*=H_u+\nu_0+\delta,\quad
 s\le T=s_0+r,\quad r=\frac{13\delta}{12h_*}.
$$
For $Y\ge y$, let
$$
 \tau=T/13+\log\max(1,h_*/H_l)-\log(Z/Y),\qquad A\ge e^{\Gamma\tau}.
$$
The identity $y_s/y=e^{as}H/H_0$ gives $y_s/z\le e^\tau H/h_*$. For $v=H/h_*\ge1$, monotonicity of $(e^{\gamma q}-1)/\gamma$ in $\gamma$, even for negative $q$, and the tangent $v^\Gamma\le1+\Gamma(v-1)$ give
$$
 \frac{(y_s/z)^\gamma-1}{\gamma}\le (A-1)/\Gamma+A(v-1).
$$
At $W\le W_0$ put
$$
 C=(A-1)/\Gamma+\max(\alpha W_0,\Gamma W_0),\qquad
 M_*=\max(C,A+(C-A)h_*/R_*).
$$
The second maximum bounds $[C+A(v-1)]/v$ by its endpoints. Thus $dW/d\nu\le M_*/((1-a)h_*)$ whenever $W\le W_0$. If $M_*<0$, comparison keeps $W\le W_0$ throughout and $W_1=W_0+14\delta M_*/(13h_*)$ bounds its endpoint above. Otherwise, applying the same estimate at the maximum of $W$ over the step, with the $\Gamma$-Lipschitz bound in $W_0$, gives $W_1=W_0+r M_*/(1-r\Gamma)$, requiring $r\Gamma<1$. In either case take $U=\max(0,W_0,W_1)$ in the denominator bound and call the result $E_s>0$.

Let $e$ bound $e^{as}$ below at step entry. The positive bracket in the formula for $x_s$ gives
$$
 x_s\le e(1-X+cB)-(e-1)M.
$$
Use the same lower $X$ in $1-X$ and $c$, since $B\le\nu\le1$, together with upper $1/\lambda$ and lower $a,y$ in $c$ and lower $1/\lambda$ in $M$. Write $x_0$ for the resulting upper bound at $B_0$. A nonpositive $x_0$ contradicts positivity already at entry. Otherwise compare $B'$ in mass with the affine equation starting at $B_0$ with right side $13[x_0+ec(B-B_0)]/(12E_s)$. The exponential series gives $(e^v-1)/v\le1/(1-v/2)$ on $0\le v<2$. This yields the end bound
$$
 B_1=B_0+\frac{26x_0\delta}{24E_s-13ec\delta}
$$
with positive denominator. The convex comparison solution lies below the chord joining $B_0$ to $B_1$. Require $B_1<\nu_0+\delta$ and $B_1<B_0+2\delta$. The same affine comparison thus excludes a first contact with either barrier after entry. The slope bound for the second barrier is strict at entry by convexity of the comparison solution. At the origin the chord has slope strictly below one, so the first barrier also holds immediately to the right. At later entries the first barrier has strict slack. Update the lag by the reciprocal chord of the lower bound on $H$, adding at most
$$
 \frac{13\delta}{24}\left(\frac1h+\frac1{H_l+\nu_0+\delta-B_1}\right).
$$
Reaching mass one in bounded lag is impossible. For a general strip use $1/(nK_{\max}-1)$ and $1/((n-1)K_{\min}-1)$ for the bounds on $H_0$, $a\le1/(n-1)$ in the lag exponent and $n/(n-1)\le 1/(1-a)\le(n-1)/(n-2)$ in the comparisons. A failed trial simply requests further subdivision or ends the check with an error.

## 6. Reproduction and arithmetic details

Build in a directory containing both files. Assertions and overflow checking are essential.

~~~sh
clang++ -std=c++17 -O3 -ftrapv -fsanitize=undefined -fsanitize-trap=undefined -shared -fPIC low_mass14.cpp -o low_mass14.so
python3 -I -B low_fourteenth.py
~~~

The Python code uses integers on scale $10^{14}$ and rational comparisons. Logs use a scale of $10^{33}$, powers of two for range reduction, 40 odd terms of $2\operatorname{atanh}$ for argument at most $1/3$, one unit per truncated term and a geometric tail. To enclose $t^{14\gamma}$, divide its negative log by 4096, use alternating Taylor sums through degree 15 below and 14 above, then square twelve times. The argument is at most $1/50$. The **curve** routine handles $\gamma=0$, $\gamma=1$ and $t=1$ explicitly. Each recursive cut splits one closed interval at a shared endpoint. The sums of areas or volumes use integer products and must match the original domain for each row. A parameter grid includes every ratio and exponent breakpoint, checking each elementary cell against the indicated sector. Its interior determines coverage, since each contributing row was checked on its closed boundary.

The C++ helper uses signed integers with scale $10^8$, 128-bit intermediate products, checked conversions, mathematical floor and ceiling for nonnegative divisions and mathematical ceiling for signed quotients. All step sizes are grid values. A trial width is the minimum of remaining mass, $1/m_0$ and $2h/m_0$, rounded down, for a chosen positive integer $m_0$. It may fail without an exclusion. The log functions use powers of two, with $0.69314718<\log2<0.69314719$ verified by the Python comparison. For the reduced atanh series the lower sum keeps terms through degree five and the upper sum adds a geometric tail from degree seven. Positive exponentials are bounded above by the first five Taylor terms with a remaining tail starting at degree five using ratio at most $v/6$. For a negative exponent the reciprocal of the cubic lower sum for the opposite argument gives an upper bound. The routine **pastExp** uses the cubic lower sum of the lower log divided by 13.

For **Wdecay**, write $z=\Gamma^2 U$ rounded up and stop inconclusively if $z\ge1$. The negative logarithm of $(1-\Gamma^2U)^{1/\Gamma}$ is bounded above by
$$
 \Gamma U\,\big(1+z/2+z^2/3+\cdots+z^5/6+z^6/[7(1-z)]\big).
$$
The helper rounds the argument up again after division by 16, uses the cubic lower sum for the negative exponential, then squares four times with downward rounding. The helper only proceeds for the undivided argument below 12, ensuring the truncated cubic is positive. Failure to obtain a positive lower denominator bound never establishes a sign.

The [recorded output](low_fourteenth.txt) covers 120 profiles over 150 elementary parameter cells. It reports 72,210 rectangles for $D\le x$ and 1,985,058 boxes for $D>x$.

This computation checks a derivative lemma for the reduced autonomous equations. It does not establish a result on the full PDE or by itself prove a global stability theorem. The proof and checks are AI-assisted and have no Lean certificate.
