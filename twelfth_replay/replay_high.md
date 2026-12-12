# Independent upper-sector calculation for the one-twelfth bound

This calculation treats the autonomous ODE on a complete trajectory in a compact subset of the positive octant. It proves strict decrease at
$$
 1/12\le a\le1/11,\quad \lambda>0,\quad 0<\beta<1,\quad
 0<\gamma<d=1-p\le1,\qquad 0<x<1,\quad D>x,\quad y\ge1.
$$
It uses the mathematical reduction of [TWELFTH](../TWELFTH.md), with a separate implementation of the bounds and subdivision. Differences include weighted chords for the integrals, eight Jensen panels for the derivatives, a Bernstein polynomial comparison, an alternative lag enclosure at fixed increments of mass, and two conditions on the past values of $y$.

Write $t=y^{1/12}$, $X=1-x$, $m=(y^\gamma-1)/(y-1)$ with $m(1)=\gamma$, $F=t[c_0+j\min(t-1,1/20)]$, $g=Fm/(12\gamma)$, $w=\lambda Xg/(1+\lambda Xg)$, $\eta=tF'/F$, $\ell=-ym'/m$. The pairs $(c_0,j)$ in increasing order of $\gamma$ are $(4,0),(4.4,0),(4.85,1),(5.1,2),(5.25,3)$, at cuts $0,.025,.045,.065,.085,1$. The final interval is subdivided once more at $1/5$. Shared faces belong to both boxes. The two one-sided values of $\eta$ at $21/20$ are both covered.

## Drift comparisons

Use $u=1/D$, $r=1/D_1$, so $u\le r\le yu$ and $xu<1$. With $Q=X^2/x$, $H_*=m(1-w)$, the energy calculation gives
$$
 \frac{\mathcal V'}{\lambda H_* Q}
 \le (1-xu)A-xuG-1-\frac{x F}{12wX}\frac R{\gamma D},
$$
where
$$
 A\ge \eta(I_1-I_2)+12\ell I_2-g(1-w)/w,\qquad
 0\le G\le g(y-1).
$$
Here $I_1\ge I_2\ge0$, and $12a\ge1$ allows the displayed upper bound. If $A\le1$, the inequality is strict in sign. Otherwise put $L=A+G$. Nonnegative drift requires
$$
 (A-1)/x\ge Lu+\frac F{12wX}\frac R{\gamma D},
 \qquad
 \frac R{\gamma D}=(r-u)\frac{y^\gamma-1}{\gamma}
                       +(1-r)\frac{z^\gamma-1}{\gamma}.
 \tag{1}
$$
In particular, substituting an upper bound on $A$ is justified before moving its $xu$ term to the right.

For $D\ge1$ put $q=1-\sqrt u$. If $r\le1$, then $y^p\ge r/u$, $z^d\ge1/r$. The sum of the logarithms of $y,z$ with respective weights $r-u,1-r$ is at least
$$
 4\left[(\sqrt r-\sqrt u)^2/p+(1-\sqrt r)^2/d\right]\ge4q^2
$$
by two applications of Cauchy–Schwarz, first on the integrals of $v^{-1/2}$, then with weights $p,d$. Omit the first term if $p=0$ since $r=u$. If $r>1$, the second product in (1) is nonnegative and $y\ge D$. Retain just $(1-u)\log y$ to reach the same bound. The retained weights always sum to $1-u$. Applying the quadratic lower bound for the exponential on nonnegative arguments and Cauchy–Schwarz on their squares gives
$$
 R/(\gamma D)\ge4q^2+8\gamma q^4/(1-u)\ge4q^2+4\gamma q^3
$$
for $u<1$, with the final inequality immediate at $u=1$.

Choose $E\le F/(12wX)$ positive, $\mu=\min(1/5,\gamma_{\min})$, $\tau=L/(4E+L)$. Complete the square in $L(1-q)^2+4Eq^2$, take the tangent of $4E\mu q^3$ at $\tau$ and complete the square again. The extra contribution is at least
$$
 4E\mu\tau^3[1-(9\mu/4)\tau(1-\tau)]\ge(7/2)E\mu\tau^3 .
$$
Consequently (1) requires
$$
 (A-1)/x\ge 4EL/(4E+L)+(7/2)E\mu\tau^3 . \tag{2}
$$
For $D<1$, $Lu>L$ suffices, as the minimum over $q$ is at most the value at zero.

Let $v$ bound $(A-1)/x$ above and $L_0$ bound $L$ below. Use $v>0$. Then $D\ge D_*=L_0/v$. **Only if $v<L_0$** can we also use
$$
 D_*\ \gets\ \max\left\{D_*,\left(\frac{4E+L_0}
 {4E+\sqrt{v(4E+L_0)-4EL_0}}\right)^2\right\}.
$$
This follows by solving the quadratic in $\sqrt u$. A negative discriminant excludes the box.

For $0\le B\le G/(wX)$, the first two terms on the right of (1) give $L_0u+B(r-u)\ge Cr$, where $C=\min(L_0,B+(L_0-B)/y)$. Thus $D_1\ge Z=C/v$. If $C>v$, then $r<1$, $z\ge Z>1$, and $v\ge Cr+e(1-r)(-\log r)$ with $e=E$. Two extra applications use
$$
 e=E\sum_{j=0}^4\frac{[2\gamma_{\min}(Z-1)/(Z+1)]^j}{(j+1)!}
$$
with the latest proved $Z$, since $\log z\ge2(Z-1)/(Z+1)$. The atanh series and the tangent of $2(1-r)^4/[3(1+r)^3]$ at $1/2$ give
$$
 (1-r)(-\log r)\ge2(1-r)^2/(1+r)+(6-10r)/81.
$$
In particular for $c=81C-10e,\ f=81e,\ v_1=81v-6e$,
$$
 (c+2f)r^2+(c-4f-v_1)r+2f-v_1\le0.
$$
The leading coefficient is positive. A negative discriminant or nonpositive larger root excludes the box. Otherwise invert an upper bound on this root to improve $Z$. When $B>L_0$ and $D_*>1$, we can also use $C=B$ and $v'=v+(B-L_0)/D_*$ because $L_0u+B(r-u)\ge Br-(B-L_0)/D_*$. Finally increase $D_*$ to at least $Z$.

## Bounds on the coefficient functions

Let $J(v)=(e^v-1)/v$ with $J(0)=1$. Use degrees zero through four of the Taylor series for a lower bound. For $0\le v<7$, add $v^5/[720(1-v/7)]$ for an upper bound. Then
$$
 g=F\frac{\log t}{y-1}J(\gamma\log y).
$$
The factor $m/\gamma$ decreases in $y$ by concavity of $y^\gamma$ and increases in $\gamma$ by the formula for $J$. For a lower bound $g_0$ use $F$ at the left, $m/\gamma$ at the right in $t$, and the lower $\gamma$. Both $gy$ and $g(y-1)$ increase in $y,\gamma$. For the former use that $y\log y/(y-1)$ increases. All endpoint limits at $t=1$ are taken directly.

The function $P_0(t)=12y/(y-1)-1/\log t$ increases from 6 to 12 by $\log y\le (y-1)/\sqrt y$. On $[t_l,t_h]$ with $\alpha=\gamma_{\min}$,
$$
 12\ell\le P_0(t_h)-6\alpha-\frac{60\alpha^2\log y_l}{60+\alpha^2\log^2 y_h}.
$$
Indeed $q\coth q\ge1+5q^2/(15+q^2)$ for $q\ge0$, since the coefficient of $q^{2k+1}$ in $(15+q^2)(q\cosh q-\sinh q)-5q^2\sinh q$ is $8k(k-1)(k-2)/(2k+1)!$. Apply this at $q=\gamma\log y/2$ and use monotonicity in $\gamma$ of the subtracted gain. Raise $\eta$ to its maximum endpoint value on the given side of the join. Raise the bound for $12\ell$, denoted by $P_*$, to be at least this $\eta$.

## Integral and affine bounds

For $j=1,2$,
$$
 I_j=\int_0^1\frac{xv(1-w)^{j-1}}{(1-Xv)(1-w+wv)^j}\,dv.
$$
Extract $v\,dv$ and integrate chords of the remaining log-convex factor. With $n$ equal panels the weights at indices $0,i,n$ are $1,6i,3n-1$ divided by $6n^2$. At $w=1$, use ordinary trapezoids on $x/(1-Xv)$ for $I_1$, and zero for $I_2$. Also $I_1\le -x\log x/(1-x)\le\sqrt x$. Setting $v/(1-w+wv)$ as the new variable gives $I_2=\int_0^1 av/[1-(1-a)v]\,dv$ with $a=x(1-w)$ only in this formula. Hence $I_2\le\min(\sqrt x,\sqrt{1-w})$.

Let $x\in[x_0,x_1]$, $w\in[w_0,w_1]$. The derivative of $I_1$ in $x$ and that of $I_2$ in $x(1-w)$ have integrands
$$
 \frac{v(1-v)}{(1-Xv)^2(1-w+wv)},\qquad
 \frac{v(1-v)}{[1-(1-x(1-w))v]^2}.
$$
Both are smallest at $x_1,w_0$. Obtain lower bounds $d_1,d_2$ by Jensen after extracting $v(1-v)\,dv$. The remaining factors are log-convex. For panel $i$ of $n=8$ equal panels the mass is $m_i/(6n^3)$, $m_i=3n(2i+1)-2(3i^2+3i+1)$, and the mean is
$$
 \frac{4n(3i^2+3i+1)-3(4i^3+6i^2+4i+1)}{2nm_i}.
$$

With $J_0,J_1$ upper bounds for $I_1(x_1,w_0),I_1(x_1,w_1)$, $J_2$ an upper bound for $I_2(x_1,w_0)$, and $\Delta=w_1-w_0$, first try
$$
 A_*=\eta J_1+(P_*-\eta)J_2-g_0(1-w_1)/w_1 .
$$
This is valid because $I_1$ increases with $w$ while $I_2$ decreases. Next use
$$
\begin{aligned}
 A_1&=A_*-\min\{\eta(J_1-J_0)+g_0\Delta/w_1^2,\ (P_*-\eta)d_2 x_0\Delta\},\\
 A_0&=\max\{1,A_1-[\eta d_1+(P_*-\eta)d_2(1-w_0)]\,(x_1-x_0)\}.
\end{aligned}
$$
Indeed $I_1(x_1,w)$ is convex in $w$. Interpolate its upper bounds, use the tangent at $w_1$ of $-g_0(1-w)/w$, and use $x_1(1-w_0)-x(1-w)\ge(1-w_0)(x_1-x)+x_0(w-w_0)$. The resulting affine bound in $w$ is maximized at an endpoint. If $A_1\le1$, stop. Otherwise interpolation of the two $A_i$ gives an upper bound $A(x)$. Put $L_i=A_i+G$.

To use (2) with this affine $A$, let $E(x)=F_l/[12(1-x)w_1]$, and take $Q\le F_l/(3w_1)$. The additional gain in (2) is bounded below by
$$
 G_*=(7/2)\mu\min_{e\in\{e_l,e_h\}}e[L_0/(4e+L_0)]^3,
$$
where the two endpoints enclose $E(x)$. This follows by monotonicity in $L$ and because the function of $e$ has a single maximum. Use zero if $x_1=1$. For $p_i=A_i-1-x_iG_*$, test that the four sums of
$$
 p_i[Q+(1-x_j)L_k]-x_j Q L_k
$$
over $i,j,k\in\{0,1\}$ with prescribed $i+j+k$ are negative. These are the four Bernstein coefficients up to positive factors. This proves $(A(x)-1-xG_*)[Q+(1-x)L(x)]<x Q L(x)$, contradicting (2). If the test fails, $v=\max_i((A_i-1)/x_i)$ suffices for the other comparisons provided $x_0>0$.

## The independent history enclosure

Let $y_s=y(\tau-s)$ at the current time $\tau$, similarly for the other variables. Use
$$
 k=1+\lambda X,\quad K=k/y,\quad \sigma=\lambda X/y=w/[(1-w)gy],\quad
 f=(k-ay)/(1-a).
$$
Here $\sigma$ includes $X$. From $f'=a(y-f)$ and boundedness,
$f=\int_0^\infty ae^{-as}y_s\,ds>0$, so $K>a$. This rules out $K\le1/12$. Otherwise define
$$
 \nu=1-e^{-as}f_s/f,\quad H_0=\frac a{K-a}=\frac1u,\quad
 H=H_0e^{-as}y_s/y,\quad J=H_0+\nu-H .
$$
In this section $u=K/a-1$ and $J$ denotes the variable in the mass comparison. The parameter $\nu$ increases strictly to 1, staying below 1 at every finite lag. Differentiation gives
$$
 \frac{ds}{d\nu}=\frac1{(1-a)H},\qquad
 \frac{dJ}{d\nu}=\frac{P_s}{1-a},\qquad
 x_s=1+\frac1\lambda-e^{as}\frac X\sigma[K-(K-a)J].
 \tag{3}
$$
The bracket is $(K-a)(1-\nu+H)>0$. Since $J\ge0$, integrating $ds/d\nu$ gives $e^{as}\ge(1+u\nu)^{a/(1-a)}$. With $K_-\le K\le K_+$, take
$$
 u_+=12K_+-1,\qquad
 u_-=\begin{cases}
 12K_- -1 & K_-\ge1,\\
 \max(0,11K_--1)& K_-<1 .
 \end{cases}
$$
Then $H_0\ge1/u_+$ and $e^{as}\ge (1+u_-\nu)^{1/11}$. In the first case $u_-$ is used only in the power estimate. Indeed for $K\ge1$, writing $f_1=1+(K/a-1)\nu$, the derivative of $a\log f_1/(1-a)$ times $(1-a)^2$ is
$\log f_1-(1-a)K\nu/(af_1)\ge\nu(K-1)/f_1$.
Thus we may take $a=1/12$ in the entire power in this case.

### Two conditional bounds for the denominator

Let $Y\ge y$, $\Gamma\ge\gamma$ and $\phi_q(s)=e^s(1-\Gamma q s)_+^{1/\Gamma}$ for $q\ge1$. It is nonincreasing in $s,q,\Gamma$ and at most one. We use the filter and $y_s\le ye^s$ to obtain
$z_s^\gamma\ge e^{\gamma s}(z^\gamma-\gamma s y^\gamma)_+$.
With $h=\gamma/d\le1$, the function $v\mapsto(v^h-A)_+^{1/h}$ is convex for $A\ge0$ by its increasing derivative. The atom 1 obeys the same inequality as $z^\gamma$ since $y\ge1$. Jensen applied to $1,z^d$ gives
$$
 D_{1,s}\ge e^{ds}(D_1^{\gamma/d}-\gamma s y^\gamma)_+^{d/\gamma}.
$$
Choose $q=\max(1,(Y/Z)^\Gamma)$ for $Z\ge1$ and $q=Y^\Gamma/Z$ otherwise. Then $q\ge y^\gamma/D_1^{\gamma/d}$.

* In the weak calculation, $y_s\ge1$ gives $D_s\ge D_{1,s}\ge Z\phi_q(s)$, using $\phi_q^d\ge\phi_q$.
* In the strong calculation, require $y_s\ge y$. Then if $Z\ge1$ we have $z\ge Z$, hence $z_s^d\ge z^d\phi_q(s)$ by the filter. This strengthens the estimate to $D_s\ge D_*\phi_q(s)$.

In the strong calculation with $Z<1\le D_*$, retain the weak estimate and take its maximum with a second bound. Replace $y_s^p$ by $y^p$ and apply Jensen to $1,y^p z^d$. The negative term in the filter estimate becomes $\gamma s y^{\gamma/d}$, since $p+d=1$. Put $R_b=\max(1,Y/D_*)$. Then
$$
 D_s\ge D_*e^{ds}(1-\gamma sR_b^{\gamma/d})_+^{d/\gamma}
 \ge D_* \min\{\phi_{R_b^\Gamma}(s),\,e^{\Gamma s}(1-\Gamma s R_b)_+\}.
$$
Indeed the second inequality is immediate when the minimum is zero. Otherwise the logarithm on the left after dividing out $D_*$ is concave in $d$ as a linear term plus the perspective of $v\mapsto\log(1-\gamma s e^v)$. Evaluate its minimum at $d=\gamma$ or $d=1$. The resulting expressions decrease in $\gamma$ for $R_b\ge1$ and also in $s$. We may therefore use $\Gamma$ and an upper trial lag.

### Fixed steps in mass

The code uses steps $1/N$ with $N$ one of $8,16,32,64,128,256$. Suppose $s\le s_0$, $J\le J_0$ at mass $\nu$, initially zero. Choose a trial increment $r_0>0$ and bound $D_s\ge D_l>0$ conditionally at lag $s_0+r_0$. Let $\delta$ be a lower bound on $(1+u_-\nu)^{1/11}-1$. By (3), replacing the exponential by $1+\delta$ before enlarging $J$ gives
$$
 x_s\le 1+X[T(J)-1],\qquad
 T(J)=B+[B/y-a(1+\delta)J]/\sigma,\quad B=(1+\delta)J-\delta.
$$
This affine function of $J$ has positive slope $X(1+\delta)[1+(1/y-a)/\sigma]$. Let $M$ be its upper bound at $J_0$ and $b_1$ an upper bound on the slope. Use $a\ge1/12$, upper numerator bounds, the lower or upper denominator according to the numerator sign, and the endpoint of $X$ selected by the sign of the upper $T-1$. If $M\le0$, positivity is contradicted at the start. Otherwise
$$
 J'\le\frac{11}{10D_l}[M+b_1(J-J_0)_+].
$$
The comparison solution from $J_0$ increases convexly. For $z_1=11b_1/(10ND_l)<3$, its increment over the step is bounded by
$$
 d_1=\frac{11M}{10ND_l}\frac{6+z_1}{6-2z_1}
$$
by $(e^v-1)/v\le1+v/[2(1-v/3)]$ from the exponential series. Thus the affine line $J_l$ from $J_0$ to $J_0+d_1$ bounds $J$ above throughout the step. The lower line for $H$ has endpoints $h_0=1/u_++\nu-J_0$, $h_1=h_0+1/N-d_1$. Require both to be positive. By convexity of the reciprocal the elapsed lag is at most
$$
 r_1=\frac{11}{20N}\left(\frac1{h_0}+\frac1{h_1}\right).
$$
Require $r_1<r_0$. Trial increments may be changed and retried. An unsuccessful test only requests subdivision.

At running mass $v$ in the step we have
$$
 \frac{y_s}{y}=e^{as}[1+u(v-J)]\ge
 (1+u_- v)^{1/11}\min\{1,1+u_+(v-J_l(v))\}.
$$
The right side is log-concave since the minimum of the two affine functions is concave and positive. Test its endpoints against 1 in the strong calculation, or multiply by $y_l$ before testing against 1 in the weak calculation. At any endpoint with $v<J_l(v)$, insist on strict inequality. At any point with $v\ge J_l(v)$, the actual ratio exceeds 1 for $s>0$ by the exact exponential. If an interior point has $v<J_l(v)$, at least one endpoint has strict inequality, so log-concavity gives it at that interior point. At lag zero the ratio starts at 1 with positive derivative $1-P$. These tests, together with $r_1<r_0$, close the conditional estimates by first contact. For the last step use the estimates on every interior increment. A successful chain would keep the lag bounded as $\nu\uparrow1$, contradicting the positive remaining weighted integral at every finite lag.

## Arithmetic and coverage

The C++ calculation uses a scale of $10^8$, signed 128-bit intermediates, explicit signed floors and ceilings, and an integer upper square root. The endpoint logarithm uses scale $10^{13}$ and the atanh expansion through power 51. The omitted tail is at most $2(9/17)^{53}/[53(1-(9/17)^2)]<10^{-13}$. For the auxiliary lower logarithms, halve the argument with downward rounding until it lies in $[1,2)$, add the lower estimate for the corresponding multiple of $\log 2$, and use the odd series through power 13. For the lag factor put $u=\Gamma q s,\ z=u/(2-u)$. At $u\ge1$ return zero. Otherwise
$$
 \frac{-\log(1-u)}u\le
 \frac{2}{2-u}\left(1+z^2/3+z^4/5+z^6/7+\frac{z^8}{9(1-z^2)}\right).
$$
Multiply an upper estimate by $qs$ and subtract $s$ to bound $-\log\phi_q(s)$ above by $L$. Use zero for $L\ge16$. Otherwise evaluate an upper exponential at $L/4$, take a lower reciprocal and square twice, rounding down.

The finite calculation bisects closed boxes in $(X,w,t,\gamma)$. It starts with ten $t$ intervals per exponent band and includes the full unit square in $(X,w)$. Limits with $w=0,1$ or $X=0,1$ need only bound the interior domain. Bisection retains both copies of every shared face. Assertions verify exact integer volume per starting box. The separate Python calculation handles $t\ge13/4$ using $\eta=1,\ F\ge13,\ \log t\ge2[9/17+(9/17)^3/3]>15/13$. Thus $A=I_1+11I_2,\ G=15,\ E=13/(12wX)$ suffice in the direct test and in (2) without the cubic gain. The tail calculation uses grid $10^{-14}$, integer arithmetic and exact fractions, and verifies total area.

For the build and execution commands see [Reproduction](README.md#reproduction).

The six count columns in [the finite output](replay_high.txt) give the direct test, the whole-denominator comparison, the quadratic exclusion for $D_1$, $K\le1/12$, and the strong and weak mass calculations. The final column gives their sum.

| $1000\gamma$ | Direct | Whole | Quadratic | $K$ | Strong | Weak | Total |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 to 25 | 468 | 4,699 | 6 | 3,043 | 27,167 | 94 | 35,477 |
| 25 to 45 | 420 | 3,757 | 25 | 447 | 94,005 | 67 | 98,721 |
| 45 to 65 | 401 | 5,298 | 119 | 130 | 99,849 | 355 | 106,152 |
| 65 to 85 | 388 | 4,689 | 295 | 60 | 74,901 | 2,574 | 82,907 |
| 85 to 200 | 1,140 | 14,705 | 803 | 53 | 47,588 | 1,040 | 65,329 |
| 200 to 1000 | 296 | 634 | 4 | 0 | 0 | 0 | 934 |
| Total | 3,113 | 33,782 | 1,252 | 3,733 | 343,510 | 4,130 | 389,520 |

The [tail output](replay_tail.txt) records another 802 rectangles.
