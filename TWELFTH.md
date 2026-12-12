# Global stability for $\delta/\mu\ge 1/12$ at every positive coupling

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider the [autonomous limiting equations](NOTE.md#1-statement-and-normalization) of [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/abs/1406.1807). Suppose $R_0>1$. If
$$
 \boxed{a=\delta/\mu\ge 1/12},
$$
the positive endemic equilibrium is Lyapunov stable and every positive solution converges to it. The statement includes every $b=Q_\ast/V_\ast>0$, $p\ge0$, $\gamma>0$ and admissible saturation. In particular there is no nonconstant positive periodic orbit in this range.

The new interval relative to [the one-eleventh theorem](ELEVENTH.md) is $1/12\le a<1/11$. For example, $a=0.085$ is covered at every coupling. The [unrestricted question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open for part of $0<a<1/12$. This computer-assisted written proof concerns the autonomous ODE. It gives no common convergence rate, no assertion about the full growth-fragmentation equation and no Lean verification.

**Main idea.** A point on a compact limit set has a bounded past. For $y\le1$ we sharpen the estimate on its previous values and choose the energy using the fixed parameters. For $y\ge1$ a hypothetical increase of the energy forces lower bounds on two denominators. These bounds control the past. We measure how far back we have gone by the fraction of an exponential average that is already accounted for. That fraction must stay below one at every finite lag. In the difficult boxes the bounds would make it reach one in finite time.

## 1. Equations and energy

By [ELEVENTH](ELEVENTH.md) and [NOTE](NOTE.md), including its zero-saturation case, it suffices to treat
$$
 1/12\le a\le 1/11,\qquad \lambda=a/b>0,\qquad
 0<\gamma<d=1-p\le1,\qquad 0<\beta<1 .
$$

Here $\lambda$ denotes the ratio, distinct from the source rate in Gabriel's notation. Put $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$ and $\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)$. Scaling time by $\mu$ gives

$$
\begin{aligned}
 D&=1-\beta+\beta y^p z^d,\quad D_1=1-\beta+\beta z^d,\quad P=x/D,\\
 x'&=b[1+\lambda(1-x)-yP],\quad (\log y)'=P-1,\quad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
\end{aligned}
$$

Fix a positive solution. By [FILTERS](FILTERS.md#positive-orbit-bounds), its omega-limit set is compact in the positive octant and each point of the set lies on a complete trajectory there. Work on these trajectories. The equilibrium is [locally asymptotically stable](FILTERS.md#local-stability-and-checks).

Write $X=1-x$, $t=y^{1/12}$ and $m=(y^\gamma-1)/(y-1)$ with $m(1)=\gamma$. Choose one [low-side profile](TWELFTH_LOW.md#1-profiles-and-identities) for the **fixed** parameters $\lambda,\gamma$. Choose either adjoining row at a shared boundary. Continue $F$ above one by
$$
 F(t)=t\left[c_0+j\min(t-1,1/20)\right].
$$
Use the same $c_0=F(1)$ on both sides.

| $1000\gamma$ | $c_0$ | $j$ |
|---|---:|---:|
| $(0,25]$ | 4 | 0 |
| $[25,45]$ | 4.4 | 0 |
| $[45,65]$ | 4.85 | 1 |
| $[65,85]$ | 5.1 | 2 |
| $[85,1000]$ | 5.25 | 3 |

The final line covers both low-side bands 4 and 5. Let $g=Fm/(12\gamma)$ and $L(v)=v-1-\log v$. The single continuous energy is
$$
\begin{aligned}
 V_0&=\frac{L(y^\gamma)}\gamma+
 \frac{\beta}{\gamma}\int_1^{z^\gamma}
 \frac{v^{d/\gamma}-1}{1-\beta+\beta v^{d/\gamma}}\,dv,\\
 \mathcal V&=V_0+\frac1b
 \begin{cases}
 \displaystyle U=\int_0^X\frac{s\,m}{(1-s)(1+\lambda s g)}\,ds &x<1,\\
 \gamma L(x)&x\ge1 .
 \end{cases}
\end{aligned}
$$

It is locally Lipschitz. The added terms vanish to second order at $x=1$. Both one-sided formulas at each join are included in the estimates. Along any solution $y'=0$ almost everywhere on each of the finitely many level sets at the joins.

Set $q=D/D_1$ and
$$
 R=(1-q)(1-y^\gamma)+q(1-D_1)(1-z^\gamma)\ge0.
$$
Direct differentiation gives $DV_0'=X(1-y^\gamma)-R$. For $x\ge1$ apply the unchanged sign calculation of [DIVIDED, Section 4](DIVIDED.md). It gives $\mathcal V'\le0$ with strict sign for $x>1$.

For $x<1$ let
$$
 \ell=-ym'/m,\quad \eta=tF'/F,\quad Q=X^2/x,\quad h=\lambda Xg,\quad
 J=1+h,\quad w=h/J,\quad H_*=m/J .
$$
Differentiation using $yg'/g=\eta/12-\ell$ yields
$$
 I_j=J\int_0^1\frac{xv}{(1-Xv)(1+hv)^j}\,dv,\qquad
 12T=\frac{-12yU_y}{QH_*}=\eta(I_1-I_2)+12\ell I_2\ge0 .
$$
Here $I_1\ge I_2>0$ and $0\le\ell\le1$ by concavity of $y^\gamma$ and monotonicity of $ym(y)$. Substitution gives
$$
 \frac{D\mathcal V'}m=
 \left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}x
 -\frac{\lambda(1-g)}J DQ-\frac{\lambda X^2gy}J-\frac Rm. \tag{1}
$$

For $y\le1$, [the low-side lemma](TWELFTH_LOW.md) proves strict decrease for $x<1$ with (1). For $y\ge1$ and $D\le x<1$, discard the nonpositive contribution involving $T$ and regroup (1) to obtain
$$
 \frac{D\mathcal V'}{H_*}\le X(1-D)-(1+\lambda)DQ+Xh(1-y)-R/H_*<0 .
$$
Indeed $H_*\le\gamma$, $X\le1-D$, and [SECANT (4)](SECANT.md#2-bounds-for-the-two-unchanged-terms) gives $R\ge\gamma(1-D)^2$.

## 2. Two comparisons for $y\ge1$, $x<1$ and $D>x$

Set $u=1/D$, $r=1/D_1$. Thus $u\le r\le yu$ and $0<xu<1$. Equation (1) becomes
$$
 \frac{\mathcal V'}{\lambda H_*Q}
 =(1-xu)\left(T/a-\frac1{\lambda X}\right)
 -xu\,g(y-1)-1-x\,\frac F{12wX}\frac R{\gamma D}. \tag{2}
$$
Use upper and lower bounds with the following directions, denoted by $A,G,E$ respectively.
$$
 \begin{aligned}
 T/a-\frac1{\lambda X}
 &\le\eta(I_1-I_2)+12\ell I_2-g(1-w)/w\le A,\\
 g(y-1)&\ge G\ge0,\qquad F/(12wX)\ge E>0 .
 \end{aligned}
$$
This uses $12a\ge1$. When $A\le1$ the sign in (2) is strict. Otherwise substitute the bounds before regrouping. With $L_1=A+G$, a necessary condition for nonnegative derivative is
$$
 \frac{A-1}x\ge \mathcal B:=L_1u+\frac F{12wX}\frac R{\gamma D}. \tag{3}
$$

### A bound using the whole denominator

For $D\ge1$ we have
$$
 \frac R{\gamma D}
 =(r-u)\frac{y^\gamma-1}\gamma+(1-r)\frac{z^\gamma-1}\gamma
 \ \ge\ 4(1-\sqrt u)^2 . \tag{4}
$$
If $D_1\ge1$, then $z\ge1$, $u\le r\le1$, $D/D_1\le y^p$ and $D_1\le z^d$. The right side follows by first bounding the sum below by
$$
 \frac{(r-u)\log(r/u)}p+\frac{(1-r)\log(1/r)}d
 \ \ge\ \left(\int_u^1 v^{-1/2}\,dv\right)^2 .
$$
Use Cauchy–Schwarz on each subinterval and then with weights $p+d=1$. For $p=0$ omit the first term since $r=u$. If $D_1<1\le D$, the second product in (4) is nonnegative and the first is at least $(1-u)\log(1/u)$ since $y\ge D$.


Let $v$ be an upper bound for $(A-1)/x$ and $L_0>0$ a lower bound for $L_1$. We use both endpoints because $A$ can be affine in $x$. Write $s_0=1-\sqrt u$ for $D\ge1$. We may strengthen the last member of (4) to
$$
 4s_0^2+4\gamma s_0^3 .
$$
Indeed, in the proof of (4) the logarithms of $y,z$ with nonnegative weights have weighted sum at least $4s_0^2$. For $r\le1$ the weights sum to $1-u$. For $r>1$ reduce the first weight to $1-u$ and discard the nonnegative second product. Applying $e^\xi\ge1+\xi+\xi^2/2$ to the retained terms and using Cauchy–Schwarz gives an extra $8\gamma s_0^4/(1-u)\ge4\gamma s_0^3$ when $u<1$. The equality endpoint is immediate.

Let $\alpha\le\gamma$ be the lower band endpoint, $\alpha_0=\min(\alpha,1/5)$ and $q_0=L_0/(4E+L_0)$. Thus a necessary condition for (3) is
$$
 v\ge\frac{4EL_0}{4E+L_0}+\frac72 E\alpha_0 q_0^3 . \tag{5}
$$
In fact $L_0(1-s_0)^2+4Es_0^2$ is the first term plus $(4E+L_0)(s_0-q_0)^2$. Replace $s_0^3$ by its tangent at $q_0$ and complete the square again. The loss from $4E\alpha_0 q_0^3$ is at most $36E^2\alpha_0^2q_0^4/(4E+L_0)$, which is at most $\frac12E\alpha_0q_0^3$ since $Eq_0/(4E+L_0)\le1/16$. For $D<1$, the term $L_0u$ alone exceeds $L_0$, which dominates (5) by evaluating the unminimized bound at $s_0=0$. The program also uses (5) with $\alpha_0=0$ as a preliminary test.

For **all $t\ge13/4$** we have $\eta=1$, $12\ell\le12$, $F\ge13$ and $\log t\ge 2(9/17+(9/17)^3/3)>15/13$. Hence $A=I_1+11I_2$, $G=15$ and $E=13/(12wX)$ suffice. The last part of the high-side check uses only $A\le1$ and (5) without its cubic gain on this entire tail.

### Lower bounds on $D_1$ and $D$

In (3), the first two contributions $L_1u$ and $F(r-u)(y^\gamma-1)/(12wX\gamma)$ sum to at least
$$
 L_0u+B_0(r-u)\ge Cr,\qquad
 0\le B_0\le G/(wX),\quad
 C=\min\{L_0,B_0+(L_0-B_0)/y\}.
$$
This follows by minimizing over $r/y\le u\le r$. The remaining contribution is nonnegative, so $D_1\ge Z=C/v$ when $v>0$.

When $Z>1$, $z\ge D_1\ge Z$ and $(z^\gamma-1)/\gamma\ge(-\log r)[1+\alpha(Z-1)/(Z+1)]$ by the quadratic exponential bound. Set $e=E[1+\alpha(Z-1)/(Z+1)]$. Then $v\ge Cr+e(1-r)(-\log r)$. As in [the low-side lemma](TWELFTH_LOW.md), use
$$
 (1-r)(-\log r)\ge \frac{2(1-r)^2}{1+r}+\frac{6-10r}{81}.
$$
Indeed the next term in the atanh expansion is $2(1-r)^4/[3(1+r)^3]$, a convex function above its tangent at $1/2$. Put $c=81C-10e$, $e_1=81e$, $v_1=81v-6e$. It is necessary that
$$
 (c+2e_1)r^2+(c-4e_1-v_1)r+2e_1-v_1\le0. \tag{6}
$$
The leading coefficient is positive. A negative discriminant or nonpositive larger root is impossible. The reciprocal of an upper bound on that root can increase $Z$. The program uses up to three passes, always starting with an already proved lower bound.

We now have $D\ge D_0=\max(Z,L_0/v)$. **Only if $v<L_0$**, we know $D>1$ and may further increase $D_0$ by taking the maximum with
$$
 \left(\frac{L_0+4E}{4E+\sqrt{v(L_0+4E)-4EL_0}}\right)^2 . \tag{7}
$$
This is the inverse square of the larger root from (4) in $\sqrt u$. A negative radicand excludes the box.

## 3. Measuring the past by a fraction of its weighted integral

At time $\tau$ write $y_s=y(\tau-s)$ and likewise for the other variables. Put
$$
 k=1+\lambda X,\quad N=1+\lambda,\quad f=\frac{k-ay}{1-a},
 \qquad K=k/y,\quad \sigma=\lambda/y .
$$
The equations give $k'=a(yP-k)$ and $f'=a(y-f)$. Boundedness on a complete trajectory gives
$$
 f=\int_0^\infty a e^{-as}y_s\,ds,\qquad K>a .
$$
This immediately excludes a box with $K\le1/12$. For the other boxes define
$$
 \nu=1-e^{-as} f_s/f,\quad H=\frac{a e^{-as}(y_s/y)}{K-a},\quad
 H_0=\frac a{K-a},\qquad B=\nu+H_0-H .
$$
Here $\nu$ is the integral up to lag $s$, divided by $f$. It increases strictly from zero to one, with $\nu<1$ for every finite $s$. Start with $B(0)=s(0)=0$. Differentiating in the new variable gives
$$
 \frac{ds}{d\nu}=\frac1{(1-a)H},\qquad
 \frac{dB}{d\nu}=\frac{P_s}{1-a},\qquad
 H=H_0+\nu-B . \tag{8}
$$
Indeed $d\nu/ds=(1-a)H$ and $d\log H/ds=1-a-P_s$. Write $M=1+1/\lambda$ and $c=(K-a)/\sigma=X+(1-ay)/\lambda$. The identity $k_s=ay_s+(1-a)f_s$ gives the exact recovery formula
$$
 x_s=M-e^{as}(M-x-cB),\qquad M-x-cB=k_s e^{-as}/\lambda>0. \tag{9}
$$
In particular $H\le H_0+\nu$ and
$$
 e^{as}\ge(1+\nu/H_0)^{a/(1-a)}
 \ge[1+\nu\max(11K_{\min}-1,0)]^{1/11}.
$$
While $B\le\nu$ we also have $y_s/y=e^{as}H/H_0\ge1$. We next obtain lower bounds for $D_s$ under this condition.

### Two estimates on the past denominator

Let $y\le Y$, $\gamma\le\Gamma\le1/5$ and define
$$
 \phi_q(s)=e^s(1-\Gamma q s)_+^{1/\Gamma},\qquad q\ge1 .
$$
It is nonincreasing in $s,q,\Gamma$ by logarithmic differentiation or expansion of the logarithm. We can use any upper bound for the indicated $q$. Since $y_s\le y e^s$, the filter for $z^\gamma$ gives
$$
 z_s^\gamma\ge e^{\gamma s}(z^\gamma-\gamma s y^\gamma)_+.
$$

* If $Z\ge1$, then $z\ge Z$ and $y^\gamma/z^\gamma\le q=\max(1,(Y/Z)^\Gamma)$. Thus $z_s^d\ge z^d\phi_q(s)^d\ge z^d\phi_q(s)$, and $D_s\ge D_0\phi_q(s)$.
* If $0<Z<1$, then $D_s\ge Z\phi_q(s)$ with $q=Y^\Gamma/Z$. To prove this use $h=\gamma/d\le1$. For any $A\ge0$ the map $v\mapsto(v^h-A)_+^{1/h}$ is convex. Its derivative on the increasing part is $(1-A/v^h)^{1/h-1}$. The constant atom one obeys $1\ge e^{\gamma s}(1-\gamma s y^\gamma)_+$ because $y\ge1$. Jensen on $1,z^d$ with weights $1-\beta,\beta$ gives
$$
 D_s\ge D_{1,s}\ge e^{ds}(D_1^{\gamma/d}-\gamma s y^\gamma)_+^{d/\gamma}.
$$
  Here $y^\gamma/D_1^{\gamma/d}\le q$. Use $\phi_q\le1$ and $d\le1$ as above.

There is a second estimate when $D_0\ge1$. Hold the present $y^p$ fixed in the expression for $D_s$, which lowers it since $y_s\ge y$. Apply the same Jensen argument to $1,y^p z^d$. The term subtracted after multiplying the filter bound by $y^{p\gamma/d}$ is $\gamma s y^{\gamma/d}$, since $p+d=1$. We obtain, with $R_b=\max(1,Y/D_0)$,
$$
 D_s\ge D_0 e^{ds}(1-\gamma s R_b^{\gamma/d})_+^{d/\gamma}
 \ge D_0\min\{\phi_{R_b^\Gamma}(s),\, e^{\Gamma s}(1-\Gamma s R_b)_+\}. \tag{10}
$$
To prove the second step, the result is immediate if the right side vanishes. Otherwise $u\mapsto\log(1-\gamma s e^u)$ is concave over the required interval. Thus $d\mapsto ds+(d/\gamma)\log(1-\gamma s\exp(\gamma\log R_b/d))$ is concave, by taking its second derivative or by the perspective property of a concave function. Its minimum for $\gamma\le d\le1$ is at an endpoint. At $d=1$ increase $\gamma$ to $\Gamma$ in both the power bound and $R_b^\gamma$. At $d=\gamma$ the expression after exponentiation is $e^{\gamma s}(1-\gamma s R_b)$, decreasing in $\gamma$ and $s$. This also shows that both estimates may be evaluated at an upper trial lag. Take the larger of the two valid lower bounds.

### A rigorous step in $\nu$

Suppose $B\le B_u\le\nu$, $s\le s_u$ at the start, with both upper bounds initially zero. Choose a positive step $\Delta\le1-\nu$ and trial lag $s_{\rm tr}>s_u$. Let $E_s>0$ bound $D_s$ below up to that lag as long as $B\le\nu$ holds in the running coordinate. Let $e_\ast$ bound $e^{as}$ below from the start by (9) and the subsequent estimate. Use
$$
 H_l\le\frac1{12K_{\max}-1}\le H_0,\qquad
 M_l=1+i,\quad i\le1/\lambda\le I,\quad X_l\le X,\quad y_l\le y .
$$
Because $0\le B\le1$,
$$
 x+cB\le1-X_l+c_u B,\qquad
 c_u=\max\left(0,X_l+(1-y_l/12)
    \begin{cases}I& y_l\le12,\\ i& y_l>12.\end{cases}\right)
$$
Indeed the coefficient of $X$ in $x+cB$ is $B-1$. By (9) we may first decrease the exponential and then use these affine bounds. Put
$$
 U=e_\ast(1-X_l+c_u B_u)-(e_\ast-1)M_l,\quad
 h_l=H_l+\nu-B_u .
$$
If $U\le0$, positivity of $x_s$ is contradicted at the start. Otherwise the scalar differential inequality for the running $B$ is
$$
 B'\le \frac{11}{10 E_s}\big[ U+e_\ast c_u(B-B_u)\big].
$$
The bracket is positive on an actual solution. We can therefore use $1/(1-a)\le11/10$. Compare with the affine equation starting at $B_u$. For $0\le v<2$, $(e^v-1)/v\le1/(1-v/2)$ by the power series, with the value one at zero. If the denominator below is positive, the line from $B_u$ to
$$
 B_1=B_u+\frac{22 U\Delta}{20E_s-11e_\ast c_u\Delta}
$$
bounds $B$ above throughout the step. Rounding $B_1$ up preserves the estimate. Require $B_1<\nu+\Delta$. The lower line for $H$ now has positive endpoints $h_l$ and $h_1=H_l+\nu+\Delta-B_1$. Convexity of the reciprocal and (8) give the next upper time
$$
 s_1=s_u+\frac{11\Delta}{20}\left(\frac1{h_l}+\frac1{h_1}\right).
$$
Require $s_1\le s_{\rm tr}$.

These two endpoint tests justify the comparison by first contact. At the initial equality $B_u=\nu=0$ the strict endpoint test makes the comparison slope less than one. At positive interior increments its line lies strictly below the running mass. The integrated upper time to any interior increment is strictly below the trial lag. Neither constraint can be the first to fail. At a step ending in $\nu=1$ the comparison holds up to every interior increment, keeping $s$ bounded as $\nu\uparrow1$. This contradicts the strictly positive remaining tail of $f$ at finite lag. Thus every successful chain of steps excludes the hypothetical nonnegative derivative.

### Why the history test is needed

Take $a=1/12$, $\gamma=1/24$, $\lambda=10$, $p=0$, $\beta=99/100$ and
$$
 x=7/20,\qquad y=(11/10)^{24},\qquad z=(103/100)^{24}.
$$
The [point calculation](twelfth_point.py) bounds the expression in (2) strictly between $0.22679$ and $0.22680$ by rational arithmetic and two logarithm enclosures. The energy can increase at an initial point. This calculation makes no claim of recurrent behavior.

## 4. Finite verification

The [low-side lemma](TWELFTH_LOW.md#5-exact-finite-checks) gives the full $y\le1$ proof and its exact tests. The [high-side program](twelfth_high.cpp) bisects closed boxes in $(X,t,w,\gamma)$ for $1\le t\le13/4$. Both children include the shared face at each split. Start with $X,w\in[0,1]$ and the exponent ranges in Section 1, splitting the last range also at $1/5$. Zero endpoints for $\gamma$ and $X,w$ are only used in bounds. Actual states have $0<X,w<1$, $0<\gamma<d$. Each band has an integer volume check. The tail uses two-dimensional area. An unresolved box at a size or count limit fails the run.

### Bounds at the endpoints

Write $t\in[l,h_t]$, $\gamma\in[\alpha,\Gamma]$, $s=\log y=12\log t\in[s_l,s_u]$. As in [the one-eleventh calculation](ELEVENTH.md#4-finite-verification), the increasing function $P_0(t)=12y/(y-1)-1/\log t$ has limit 6 at one. The derivative sign follows from $(y-1)/\sqrt y\ge\log y$. An upper bound $P_\ast$ for $12\ell$ is
$$
 P_0(h_t)-6\alpha-\frac{60\alpha^2s_l}{60+\alpha^2s_u^2}.
$$
Indeed $12\ell=12y/(y-1)-12\gamma/(1-e^{-\gamma s})$ decreases with $\gamma$ since $e^v\ge1+v$. Apply $v\coth v\ge1+5v^2/(15+v^2)$ at $v=\alpha s/2$. After multiplication by $(15+v^2)\sinh v$ the difference has coefficients $8j(j-1)(j-2)/(2j+1)!$ at $v^{2j+1}$.

Use the larger endpoint of $\eta$ on each piece. The expression $1+jt/c(t)$ increases weakly on the first piece since $c_0\ge j$, and the second piece has $\eta=1$. Increase $P_\ast$ to at least this upper $\eta$. These substitutions are valid in the nonnegative decomposition of $12T$ before expanding.

Put $J_0(v)=(e^v-1)/v$ with $J_0(0)=1$, and $g_0=F\log t/(y-1)$ with $g_0(1)=F(1)/12$. Then
$$
 g=g_0 J_0(\gamma s),\qquad g(y-1)=F\log t\,J_0(\gamma s).
$$
Take the left endpoints in the second expression for $G$. The product $gy$ increases in $t,\gamma$ since $y\log y/(y-1)$ increases. Bound $g$ below by both the lower $gy$ divided by upper $y$ and $g_0(h_t) F(l)J_0(\alpha s_l)/F(h_t)$ since $\log y/(y-1)$ decreases. Denote the larger lower bound by $g_l$.

### The affine bound in $x$

Set $x\in[x_0,x_1]$, $w\in[w_0,w_1]$ and $\Delta_w=w_1-w_0$. Use the [closed integral formulas](TWELFTH_LOW.md#5-exact-finite-checks) for upper bounds $J_i$ on $I_1(x_1,w_i)$ for $i=0,1$ and $J_2$ on $I_2(x_1,w_0)$. Here $J_i$ are local symbols. A first constant bound for $A$ is
$$
 A_\ast=\eta J_1+(P_\ast-\eta)J_2-g_l(1-w_1)/w_1 .
$$
The program first tests $A_\ast\le1$ or $A_\ast-1<x_0\,4E(A_\ast+G)/(4E+A_\ast+G)$.

For a sharper test, $I_1$ is convex increasing in $w$. Its derivative in $x$ has integrand $v(1-v)/[(1-Xv)^2(1-w+wv)]$. For $I_2$ use $r=x(1-w)$ in $\int_0^1 rv/[1-(1-r)v]\,dv$. The derivative in $r$ has integrand $v(1-v)/[1-(1-r)v]^2$. Both derivatives are bounded below at $x_1,w_0$. Jensen with weight $6v(1-v)$ of mean $1/2$ gives the respective lower bounds
$$
 d_1=\frac4{3(1+x_1)^2(2-w_0)},\qquad
 d_2=\frac2{3[1+x_1(1-w_0)]^2}.
$$
The remaining factors after removing the weight are log-convex. Boundary formulas follow by limits. Use the chord between $J_0,J_1$ for $I_1(x_1,w)$, the tangent at $w_1$ for $-g_l(1-w)/w$, and
$$
 x_1(1-w_0)-x(1-w)\ge(1-w_0)(x_1-x)+x_0(w-w_0).
$$
Maximizing this affine estimate over the two $w$ endpoints gives
$$
\begin{aligned}
 A_1&=A_\ast-\min\{\eta(J_1-J_0)+g_l\Delta_w/w_1^2,\ (P_\ast-\eta)d_2 x_0\Delta_w\},\\
 A_0&=\max\{1,A_1-[\eta d_1+(P_\ast-\eta)d_2(1-w_0)]\,(x_1-x_0)\}.
\end{aligned}
$$
If $A_1\le1$ the comparison is finished. Otherwise interpolation of $A_0,A_1$ is an upper bound and $A_0\le A_1$. Thus take $L_0=A_0+G$ and $v=\max_i(A_i-1)/x_i$ for $x_0>0$. This last bound follows by interpolating $A_i-1\le vx_i$.

Take lower $F$ and upper $w,X$ in $E$, upper $w,X$ in the denominator of $B_0$, and upper $y$ in $C$ whenever $B_0<L_0$. In (6) use $C,e$ rounded down and $v$ rounded up before forming the polynomial, whose discriminant is then evaluated exactly. Square roots in (6) and (7) are rounded up by integer bisection.

### Arithmetic for the history calculation

All divisions with nonnegative operands use explicit floor or ceiling. The high-side program uses scale $10^8$, signed 128-bit products, and $10^{12}$ for the logarithms. It requires enabled assertions, overflow traps and compilation as shown below. The functions `mul` and `hi` round scaled products down and up respectively.

* For $\log t$ use $2\operatorname{atanh}((t-1)/(t+1))$ through power 49 with outward rounding. When $t>3$ use $t/2$ and add $\log 2$. For the integral formulas reduce by powers of two into $[1/2,1]$. In each case the absolute argument is at most $1/2$ and the remaining tail is bounded by $2(1/2)^{51}/[51(1-1/4)]<10^{-12}$.
* For $v\ge0$ use $1+v/2+v^2/6+v^3/24$ below $J_0(v)=(e^v-1)/v$. For the history branch $\Gamma\le1/5$, in upper bounds on $Y^\Gamma$ and $gy$, the exponent $v=\Gamma s_u$ is below six. Take the exponential through degree four with tail at most $v^5/[120(1-v/6)]$. Subtract the constant term and divide the bound by $v$ for the corresponding bound on $J_0$, by continuity at zero.
* Enclose $\sigma X=w/[(1-w)gy]$ and $K=1/y+\sigma X$ using endpoints. Divide by $X$ to enclose $\sigma$. Use $i=1/(Y\sigma_{\max})$ and $I=1/(y_l\sigma_{\min})$ with outward rounding. The history routine needs $w_0>0$, $w_1<1$, $X_l>0$ and $\Gamma\le1/5$. Use $H_l=\min(100,1/(12K_{\max}-1))$ rounded down. For $e_\ast$ evaluate the lower power bound following (9) by reducing its base into $[1,2)$ by halving with floors. Bound its logarithm below using $0.69314718$ for $\log2$ and the first two terms of the atanh expansion on the reduced base. Divide by eleven and apply $1+v+v^2/2$.
* In any ratio $\max(1,(Y/Z)^\Gamma)$ for $Z\ge1$ bound the denominator $Z^\Gamma$ below by $1+j+j^2/2$ with $j=2\Gamma(Z-1)/(Z+1)$. The same applies to $D_0$ in (10). The second term in the minimum in (10) uses an upper $R_b$ in the linear factor and a lower quadratic Taylor sum for $e^{\Gamma s}$. Here $v=\Gamma s$ is rounded **up** in both factors. The product $(1-R_bv)(1+v+v^2/2)$ decreases weakly in $v\ge0$ for $R_b\ge1$, and the program uses this product only for $1-R_bv>0$.
* For $\phi_q(s)$ at the trial time set $z_0=\Gamma qs$, rounded up. If $z_0\ge1$ use zero. Otherwise
$$
 -\log\phi_q(s)\le(q-1)s+qs\left(\sum_{i=1}^5\frac{z_0^i}{i+1}
                +\frac{z_0^6}{7(1-z_0)}\right).
$$
  Compute an upper bound $d_0$ by rounding up. Use zero for $\phi_q$ if $d_0\ge12$. Otherwise round $h=d_0/16$ up and use $(1-h+h^2/2-h^3/6)^{16}$ rounded down. The base is positive over this range, and the cubic Taylor polynomial is below $e^{-h}$.
* Choose $n\in\{8,16,32,64,128,256\}$ from the box width. Take $\Delta=\min(1-\nu,1/n,2h_l/n)$ rounded down and trial lag $s_u+11\Delta(1+6/n)/(10 h_l)$ rounded up. In Section 3 round $U,B_1,s_1$ up, $h_l,h_1,E_s$ down. Restrictions on divisors, step size, number of steps and maximum trial time only cause a return to subdivision. Each accepted history calculation contradicts positivity by (9) or reaches unit mass.

### Results and reproduction

Start in the repository root with Python 3, Clang C++17 and assertions enabled. No input data are needed.

```sh
python3 -I -B low_twelfth.py
python3 -I -B twelfth_point.py
clang++ -std=c++17 -O3 -ftrapv -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all twelfth_high.cpp -o /tmp/twelfth_high
/tmp/twelfth_high
```

The [low-side output](low_twelfth.txt) gives 4,237 lower rectangles and 367,852 upper boxes over 31 profiles. See also the [point output](twelfth_point.txt). For the [high-side output](twelfth_high.txt) the columns count disjoint leaf interiors by the test that closed each box. The final line of that output adds 790 rectangles for $t\ge13/4$.

| $1000\gamma$ | $A\le1$ | (5) or (7) | (6) | $K\le1/12$ | History | Total |
|---|---:|---:|---:|---:|---:|---:|
| 0 to 25 | 589 | 992 | 1 | 142 | 27,250 | 28,974 |
| 25 to 45 | 575 | 1,792 | 15 | 118 | 87,147 | 89,647 |
| 45 to 65 | 555 | 2,996 | 129 | 103 | 127,841 | 131,624 |
| 65 to 85 | 539 | 3,910 | 560 | 86 | 98,345 | 103,440 |
| 85 to 1000 | 1,236 | 15,756 | 3,796 | 91 | 71,558 | 92,437 |
| **Total** | **3,494** | **25,446** | **4,501** | **540** | **412,141** | **446,122** |

The [independently written checks](twelfth_replay/README.md) use other integral enclosures and partitions. The low-side replay resolves 8,423 lower rectangles and 450,653 upper boxes. The high-side replay resolves 389,520 finite boxes and 802 tail rectangles. The implementations share the mathematical argument. They check the interval computations under that argument.

## 5. Conclusion

On the compact omega-limit set the locally Lipschitz energy is absolutely continuous along solutions on each compact time interval. It is nonincreasing, with strict decrease on any interval containing an interior point with $x\ne1$. At a minimum on the set the forward trajectory must keep this minimum. Thus $x=1$ throughout that trajectory. Then $x'=0$ gives $y=D$, hence $y'=1-y$ and $y\to1$. The filter for $z^\gamma$ implies $z\to1$. By closedness the equilibrium is in the original omega-limit set. The local asymptotic stability result in [FILTERS](FILTERS.md#local-stability-and-checks) gives convergence of the original solution and Lyapunov stability. The positive change of coordinates is invertible. Combining the stated parameter cases proves the theorem.
