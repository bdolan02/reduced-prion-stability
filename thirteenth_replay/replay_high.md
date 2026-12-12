# Independent high-side check for the one-thirteenth bound

This calculation concerns the normalized autonomous equations of [Pierre Gabriel](https://arxiv.org/abs/1406.1807), with the parameters and energy of the one-thirteenth proof. It treats the sector
$$
 1/13\le a\le1/12,\qquad \lambda>0,\qquad 0<\beta<1,\qquad
 0<\gamma<d=1-p\le1,\qquad 0<x<1,\quad D>x,\quad y\ge1
$$
on a complete trajectory in a compact subset of the positive octant. It proves strict decrease for the profiles specified below. It uses the same mathematical reduction as the main argument and a separate implementation of the estimates and subdivision. In particular it uses weighted chords, eight Jensen panels for integral derivatives, Bernstein coefficients for a polynomial comparison, and a comparison by successive affine bounds on a fraction of the weighted past. The other sectors and the deduction of convergence are in the main proof.

Write $t=y^{1/13}$, $X=1-x$, $m=(y^\gamma-1)/(y-1)$ with $m(1)=\gamma$, $F=ct$, $g=Fm/(13\gamma)$, $w=\lambda Xg/(1+\lambda Xg)$, $\eta=tF'/F=1$ and $\ell=-ym'/m$. Use $\chi(X)=\min\{(X/m_0)^3,1\}$ and a continuous, nonnegative piecewise affine $\psi(t)$ with $q_\psi=t\psi'(t)/13=y\,d\psi/dy$. The code includes the high-side derivative at $t=1$ and both one-sided derivatives at every interior join.

In [replay_high.cpp](replay_high.cpp) each row gives the lower and upper bounds for $1000\gamma$, the lower and upper bounds for $\lambda$ (zero as an **upper** bound means infinity), $10^4c$, $10^4m_0$, and the values of $10^4\psi(1+i/100)$ in order from $i=0$. The first and last values are zero. Extend $\psi$ by zero to the right. The row is fixed along a trajectory. A shared boundary can use either adjacent profile with its own matching low-side energy.

## Drift comparisons

Let $D=1-\beta+\beta y^pz^d$, $D_1=1-\beta+\beta z^d$, $u=1/D$, $r=1/D_1$ and $P=xu$. We have $u\le r\le yu$ and $P<1$. Put $Q=X^2/x$, $H_*=m(1-w)$, $E_*=F/(13wX)$ and $k=1+\lambda X$. The main identity before the addition of $\gamma\chi\psi$ gives
$$
 \frac{\mathcal V_{\rm base}'}{\lambda H_*Q}
 \le (1-P)\{\eta(I_1-I_2)+13\ell I_2-g(1-w)/w\}
 -P\,g(y-1)-1-x E_*\frac R{\gamma D}.
$$
This uses $I_1\ge I_2\ge0$, $\ell\ge0$, $13a\ge1$. For the new term, $\gamma/(\lambda H_*Q)=xE_*$, $X'=(a/\lambda)(yP-k)$ and $y'/y=P-1$. Write $yP-k=(y-k)P-k(1-P)$. The corrected drift satisfies
$$
 \frac{\mathcal V'}{\lambda H_*Q}
 \le (1-P)A-PG-1-x E_*\frac R{\gamma D}
$$
whenever
$$
\begin{aligned}
 A&\ge\eta(I_1-I_2)+13\ell I_2-g(1-w)/w-x\,T,\\
 T&=E_*[\chi q_\psi+\chi'\psi(1/\lambda+X)/13],\\
 G&\le g(y-1)-x\,C,\qquad C=E_*\chi'\psi\,[(y-1)/\lambda-X]_+/12 .
\end{aligned}
$$
Here $T$ can be negative. Require $G>-1$. Then $A\le1$ forces strict decrease. Otherwise $L=A+G>0$. Nonnegative drift requires
$$
 (A-1)/x\ge Lu+E_*\frac R{\gamma D},
 \qquad
 \frac R{\gamma D}=(r-u)\frac{y^\gamma-1}{\gamma}
                       +(1-r)\frac{z^\gamma-1}{\gamma}.
 \tag{1}
$$
The substitution of an upper bound on $A$ takes place before its $P$ term is moved to the right. Both products in the expression for $R/(\gamma D)$ are nonnegative.

In the next comparison only, for $D\ge1$ put $q=1-\sqrt u$. If $r\le1$, then $y^p\ge r/u$, $z^d\ge1/r$. The sum of the logarithms of $y,z$ with respective weights $r-u,1-r$ is at least
$$
 4\left[(\sqrt r-\sqrt u)^2/p+(1-\sqrt r)^2/d\right]\ge4q^2
$$
by two applications of Cauchy–Schwarz, first on the integrals of $v^{-1/2}$, then with weights $p,d$. Omit the first term if $p=0$ since $r=u$. If $r>1$, the second product in (1) is nonnegative and $y\ge D$. Retain just $(1-u)\log y$ to reach the same bound. The retained weights always sum to $1-u$. Applying the quadratic lower bound for the exponential on nonnegative arguments and Cauchy–Schwarz on their squares gives
$$
 R/(\gamma D)\ge4q^2+8\gamma q^4/(1-u)\ge4q^2+4\gamma q^3
$$
for $u<1$, with the final inequality immediate at $u=1$.

Choose $E\le F/(13wX)$ positive, $\mu=\min(1/5,\gamma_{\min})$, $\tau=L/(4E+L)$. Complete the square in $L(1-q)^2+4Eq^2$, take the tangent of $4E\mu q^3$ at $\tau$ and complete the square again. The extra contribution is at least
$$
 4E\mu\tau^3[1-(9\mu/4)\tau(1-\tau)]\ge(7/2)E\mu\tau^3 .
$$
Consequently (1) requires
$$
 (A-1)/x\ge 4EL/(4E+L)+(7/2)E\mu\tau^3 . \tag{2}
$$
For $D<1$, $Lu>L$ suffices, as the minimum over $q$ is at most the value at zero.

Let $v$ bound $(A-1)/x$ above. Use $v>0$. Write $x_0\le x$, and first choose $L_0\le\inf L$ on the box. For the following tests increase $L_0$ to $\max(L_0,1+G+x_0v)$ because (1) also gives
$$
 v(1-xu)\ge (1+G)u+E_*\frac R{\gamma D}.
$$
Thus $v\ge L_0 u+E_*R/(\gamma D)$ remains necessary. In particular $D\ge D_*=L_0/v$. **Only if $v<L_0$** can we also use
$$
 D_*\ \gets\ \max\left\{D_*,\left(\frac{4E+L_0}
 {4E+\sqrt{v(4E+L_0)-4EL_0}}\right)^2\right\}.
$$
This follows by solving the quadratic in $\sqrt u$. A negative discriminant excludes the box.

To bound $D_1$, take $0\le B\le g(y-1)/(wX)$ from the **original** coefficient before the correction. Since $r/u\le y^p$, an upper bound $Y_p$ on $y^p$ gives
$$
 L_0u+B(r-u)\ge C_1 r,\qquad C_1=\min\{L_0,B+(L_0-B)/Y_p\}.
$$
For $y\in[y_l,Y]$ and $\alpha\le\gamma$, use $Y_p=Y/\exp(\alpha\log y_l)$ with a lower estimate for the exponential. We conclude $D_1\ge Z=C_1/v$. If $C_1>v$, then $r<1$, $z\ge Z>1$, and $v\ge C_1r+e(1-r)(-\log r)$ with $e=E$. Two extra applications use
$$
 e=E\sum_{j=0}^4\frac{[2\gamma_{\min}(Z-1)/(Z+1)]^j}{(j+1)!}
$$
with the latest proved $Z$, since $\log z\ge2(Z-1)/(Z+1)$. The atanh series and the tangent of $2(1-r)^4/[3(1+r)^3]$ at $1/2$ give
$$
 (1-r)(-\log r)\ge2(1-r)^2/(1+r)+(6-10r)/81.
$$
In particular for $c=81C_1-10e,\ f=81e,\ v_1=81v-6e$,
$$
 (c+2f)r^2+(c-4f-v_1)r+2f-v_1\le0.
$$
The leading coefficient is positive. A negative discriminant or nonpositive larger root excludes the box. Otherwise invert an upper bound on this root to improve $Z$. When $B>L_0$ and $D_*>1$, we can also use $C_1=B$ and $v'=v+(B-L_0)/D_*$ because $L_0u+B(r-u)\ge Br-(B-L_0)/D_*$. Increase $D_*$ to at least $Z$, using any improvement below as well.

On some narrow boxes with $B<L_0$ the calculation also restricts $d$ to each of eight equal closed subintervals of $[0,1]$, intersected with $(\alpha,1]$. For lower and upper endpoints $d_l,d_h$, use $Y_p=Y/\exp(d_l\log y_l)$. If $C_1>v$, then $\log z\ge(-\log r)/d_h$. Hence replace $E$ by $E/d_h$ and $\gamma_{\min}$ by $\alpha/d_h$ in the logarithmic refinement. Retain the smallest bound for $Z$ over the surviving intervals, or exclude the box if none survive. The preceding lower bounds remain available.

## Bounds on the coefficient functions

Let $\Phi(v)=(e^v-1)/v$ with $\Phi(0)=1$. Use degrees zero through four of the Taylor series for a lower bound. For $2\le v<7$, add $v^5/[720(1-v/7)]$ for an upper bound. On $[0,2)$ use the rational bound given below. Then
$$
 g=F\frac{\log t}{y-1}\Phi(\gamma\log y).
$$
The factor $m/\gamma$ decreases in $y$ by concavity of $y^\gamma$ and increases in $\gamma$ by the formula for $\Phi$. For a lower bound $g_0$ use $F$ at the left, $m/\gamma$ at the right in $t$, and the lower $\gamma$. Both $gy$ and $g(y-1)$ increase in $y,\gamma$. For the former use that $y\log y/(y-1)$ increases. All endpoint limits at $t=1$ are taken directly.

If $\gamma\le1/4$, the sharper bound for $g$ takes $F$ at the right endpoint for the lower bound and at the left for the upper bound. In fact $\ell\ge(1-\gamma)/2$. For $h=\log y>0$ the derivative of $\ell$ in $h$ equals
$$
 \frac{\gamma^2}{4\sinh^2(\gamma h/2)}-\frac{1}{4\sinh^2(h/2)}\ge0,
$$
using convexity of $\sinh$ for nonnegative arguments. Thus $d\log g/d\log y=1/13-\ell<0$ in this case. The calculation may also use $g\le F/13$ or divide an upper bound on $gy$ by the lower $y$.

The function $P_0(t)=13y/(y-1)-1/\log t$ increases from $13/2$ to $13$ by $\log y\le (y-1)/\sqrt y$. On $[t_l,t_h]$ with $\alpha=\gamma_{\min}$,
$$
 13\ell\le P_0(t_h)-\frac{13}{2}\alpha-\frac{65\alpha^2\log y_l}{60+\alpha^2\log^2 y_h}.
$$
Indeed $q\coth q\ge1+5q^2/(15+q^2)$ for $q\ge0$, since the coefficient of $q^{2k+1}$ in $(15+q^2)(q\cosh q-\sinh q)-5q^2\sinh q$ is $8k(k-1)(k-2)/(2k+1)!$. Apply this at $q=\gamma\log y/2$ and use monotonicity in $\gamma$ of the subtracted gain. Raise the bound for $13\ell$, denoted by $P_*$, to be at least $\eta=1$.

### Enclosing the parameters and correction

Restrict a box to the specified $\lambda$ interval. The identity $w/(1-w)=\lambda Xg$ bounds $w$ from both endpoints, taking the upper endpoint as one if $\lambda$ is unbounded. Also $1+\lambda X>y/13$ from the weighted integral below. Exclude impossible bounds. Use the same identities to intersect the bounds for $\rho=1/\lambda$ with those from
$$
 \rho=Xg(1-w)/w,\qquad \rho<13X/(y-13)\quad\text{when }y>13 .
$$
The nonzero segments for $\psi$ have $\lambda_{\min}>0$. In a segment where $\psi$ is affine the lower bound for $q_\psi=t\psi'(t)/13$ uses the appropriate endpoint according to the slope sign. Both extrema of $\psi$ occur at endpoints.

When $X\ge m_0$ the estimates use $T=E_*q_\psi$ and $C=0$. When $X\le m_0$, eliminate the possibly small denominator $w$ from the ratio $X/w$ by $X/w=X+\rho/g$ and intersect the two enclosures when available. Then
$$
 T=\frac{F(X/w)}{13m_0^3}
      [Xq_\psi+3\psi(X+\rho)/13],\qquad
 C=\frac{F(X/w)}{13m_0^3}
      \frac{\psi}{4}[(y-1)\rho-X]_+ .
$$
Use a lower bound $T_l$ for $T$, selecting the upper positive factor when the bracket has a negative lower bound. Subtract $x_1$ times the upper bound for $C$ from the lower bound for $g(y-1)$, with $x_1$ the upper endpoint of $x$, to obtain $G$.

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

With $J_0,J_1$ upper bounds for $I_1(x_1,w_0),I_1(x_1,w_1)$, $J_2$ an upper bound for $I_2(x_1,w_0)$, and $\Delta=w_1-w_0$, first form the upper bound before the correction
$$
 A_*=\eta J_1+(P_*-\eta)J_2-g_0(1-w_1)/w_1 .
$$
This is valid because $I_1$ increases with $w$ while $I_2$ decreases. Next use
$$
\begin{aligned}
 A_1&=A_*-\min\{\eta(J_1-J_0)+g_0\Delta/w_1^2,\ (P_*-\eta)d_2 x_0\Delta\},\\
 A_0&=A_1-[\eta d_1+(P_*-\eta)d_2(1-w_0)](x_1-x_0).
\end{aligned}
$$
Indeed $I_1(x_1,w)$ is convex in $w$. Interpolate its upper bounds, use the tangent at $w_1$ of $-g_0(1-w)/w$, and use $x_1(1-w_0)-x(1-w)\ge(1-w_0)(x_1-x)+x_0(w-w_0)$. The resulting affine bound in $w$ is maximized at an endpoint. Now replace each $A_i$ by $\max(1,A_i-x_iT_l)$. If both equal 1, stop. Otherwise interpolation of the two adjusted values gives an upper bound $A(x)$ for the corrected coefficient. Write $\mathcal L_i=A_i+G$ and use the smaller as the lower bound $L_{\min}$ for $L$ in the next test.

To use (2) with this affine $A$, let $E(x)=F_l/[13(1-x)w_1]$, and take $0<Q_0\le 4F_l/(13w_1)$. The additional gain in (2) is bounded below by
$$
 G_*=(7/2)\mu\min_{e\in\{e_l,e_h\}}e[L_{\min}/(4e+L_{\min})]^3,
$$
where the two endpoints enclose $E(x)$. This follows by monotonicity in $L$ and because the function of $e$ has a single maximum. Use zero if $x_1=1$. For $p_i=A_i-1-x_iG_*$, test that the four sums of
$$
 p_i[Q_0+(1-x_j)\mathcal L_k]-x_j Q_0\mathcal L_k
$$
over $i,j,k\in\{0,1\}$ with prescribed $i+j+k$ are negative. These are the four Bernstein coefficients up to positive factors. This proves $(A(x)-1-xG_*)[Q_0+(1-x)L(x)]<x Q_0 L(x)$, contradicting (2). If the test fails, $v=\max_i((A_i-1)/x_i)$ suffices for the other comparisons provided $x_0>0$.

## The independent history enclosure

Let $y_s=y(\tau-s)$ at the current time $\tau$, similarly for the other variables. Use
$$
 k=1+\lambda X,\quad K=k/y,\quad \sigma=\lambda X/y=w/[(1-w)gy],\quad
 f=(k-ay)/(1-a).
$$
Here $\sigma$ includes $X$. From $f'=a(y-f)$ and boundedness,
$f=\int_0^\infty ae^{-as}y_s\,ds>0$, so $K>a$. This rules out $K\le1/13$. Otherwise define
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
The bracket in (3) is $(K-a)(1-\nu+H)>0$. Since $J\ge0$, integrating $ds/d\nu$ gives $e^{as}\ge(1+u\nu)^{a/(1-a)}$. With $K_-\le K\le K_+$, take
$$
 u_+=13K_+-1,\qquad
 u_-=\begin{cases}
 13K_- -1 & K_-\ge1,\\
 \max(0,12K_--1)& K_-<1 .
 \end{cases}
$$
Then $H_0\ge1/u_+$ and $e^{as}\ge (1+u_-\nu)^{1/12}$. In the first case $u_-$ is used only in the power estimate. Indeed for $K\ge1$, writing $f_1=1+(K/a-1)\nu$, the derivative of $a\log f_1/(1-a)$ times $(1-a)^2$ is
$\log f_1-(1-a)K\nu/(af_1)\ge\nu(K-1)/f_1$.
Thus we may take $a=1/13$ in the entire power in this case. To enclose $\sigma$, intersect the bounds from $w/[(1-w)gy]$ with those from $\lambda X/y$, excluding empty intersections.

### Two conditional bounds for the denominator

For the following estimates $q$ is an auxiliary constant. The strong calculation requires $y_s\ge y$. The weak calculation only requires $y_s\ge1$. Let $Y\ge y$, $\Gamma\ge\gamma$ and
$$
 L(s)=\int_0^s e^{-\gamma v}(y_v/y)^\gamma\,dv,\qquad
 W_q(s)=\frac{1-e^{\gamma s}(1-\gamma qL(s))}{\gamma},\qquad q\ge1 .
$$
Since $y_v\le ye^v$, we have $L(s)\le s$. The filter identity is
$z_s^\gamma=e^{\gamma s}(z^\gamma-\gamma y^\gamma L(s))$.
For $s\le T$ and $W_q(s)\le U$ with $U\ge0$, define
$$
 B_q(T,U)=\max\{e^T(1-\Gamma q T)_+^{1/\Gamma},\ (1-\Gamma U)_+^{1/\Gamma}\}.
$$
Then $(1-\gamma W_q(s))_+^{1/\gamma}\ge B_q(T,U)$. The first term uses $L(s)\le s$ and monotonicity of $e^s(1-\gamma q s)_+^{1/\gamma}$ in $s$, $q$ and $\gamma$. The second uses the upper bound on $W_q$ and monotonicity of $(1-\gamma U)_+^{1/\gamma}$ in $\gamma$. Both terms are at most one.

**Strong calculation when $Z\ge1$.** Here $z\ge Z$. Choose $q\ge\max\{1,(Y/Z)^\Gamma\}$. Then $z_s^d\ge z^d B_q(T,U)^d\ge z^d B_q(T,U)$ and $D_s\ge D_* B_q(T,U)$.

**Weak calculation.** In both modes we also have
$$
 D_s\ge D_{1,s}\ge e^{ds}(D_1^{\gamma/d}-\gamma y^\gamma L(s))_+^{d/\gamma}. \tag{4}
$$
Indeed $h=\gamma/d\in(0,1]$ makes $v\mapsto(v^h-A)_+^{1/h}$ convex for $A\ge0$ by its increasing derivative. The atom 1 obeys $1\ge e^{\gamma s}(1-\gamma y^\gamma L(s))$ by $y_v\ge1$ for $0\le v\le s$. Apply Jensen's inequality with atoms $1,z^d$. If $Z\ge1$, the preceding choice of $q$ gives $D_s\ge Z B_q(T,U)$. For $Z<1$, take $q\ge\max\{1,(Y/Z)^\Gamma\}$. Then
$$
 D_s\ge \min\{Z B_q(T,U),\ e^{\Gamma T}(Z-\Gamma T\max\{Z,Y^\Gamma\})_+\}. \tag{5}
$$
To see this, replace $D_1$ by $Z$ in (4). For fixed $\gamma$ and $s$, after division by $Z$ the logarithm of the resulting bound is
$$
 ds+\frac d\gamma\log(1-\gamma y^\gamma L(s)e^{-(\gamma/d)\log Z}).
$$
On its finite domain this expression is concave in $d$ as a linear term plus the perspective of a concave function. At $d=1$ use $y^\gamma/Z^\gamma\le q$. At $d=\gamma$ use $L(s)\le s$, $y^\gamma\le Y^\Gamma$, and that $e^v(1-vc)_+$ decreases for $v\ge0$, $c\ge1$. If the estimated minimum is positive, so are the arguments at both endpoints and hence throughout the interval. Otherwise the inequality is immediate.

**Additional strong bound for every $Z$.** Write $q'\ge\max\{1,(Y/D_*)^\Gamma\}$ and $W_{q'}(s)\le U'$. Replace $y_s^p$ by $y^p$ and apply Jensen to the atoms $1,y^pz^d$. The subtracted term in (4) becomes $\gamma y^{\gamma/d}L(s)$ because $p+d=1$. The atom 1 obeys the required inequality since $y\ge1$. The same endpoint argument gives
$$
 D_s\ge \min\{D_* B_{q'}(T,U'),\ e^{\Gamma T}(D_*-\Gamma T\max\{D_*,Y\})_+\}.
$$
The strong calculation can use the larger of this estimate and the preceding one. No condition $D_*\ge1$ is needed.

### Propagating the filter estimate

Suppose $W_q\le U_0$ at the start of a step of length $\Delta$, with $U_0\ge0$. Assume temporarily that $H\ge h>0$ and $s\le T$ on it. Let
$$
 A=q\exp\left(\Gamma[T/12+\log\max\{1,u_+h\}]\right),
 \quad c=\frac{12}{11h},\quad r=c\Delta.
$$
Since $y_s/y=e^{as}uH$, we have $q(y_s/y)^\gamma\le A(H/h)^\Gamma$. Differentiate $W_q$ and take the tangent to $v^\Gamma$ at $v=1$. Using $v=H/h\ge1$ yields
$$
 \frac{dW_q}{d\nu}
 =\frac{\gamma W_q+q(y_s/y)^\gamma-1}{(1-a)H}
 \le c\max\{\Gamma(W_q)_++A-1,\Gamma A\}.
$$
Indeed after applying the tangent and dividing by $v$, the upper numerator is a convex combination of the two entries with respective weights $1/v,1-1/v$. This bound is nonnegative. The maximum is nondecreasing and $\Gamma$-Lipschitz as a function of $W_q$. Thus a comparison starting at $U_0$ and increasing by $B$ needs only $B'=c[M+\Gamma B]$ where $M=\max\{\Gamma U_0+A-1,\Gamma A\}$. Throughout the step we can take
$$
 U=U_0+r\,\Phi(\Gamma r)\,M,\qquad \Phi(v)=\frac{\exp(v)-1}v,\quad \Phi(0)=1. \tag{6}
$$
Start the first step with zero. If two values of $q$ are needed, propagate their two upper bounds separately. This argument applies to both modes.

### Fixed steps in mass

Use $\Delta=1/N$ with $N$ one of $8,16,32,64,128,256$. Suppose $s\le s_0$ and $J\le J_0$ at mass $\nu$, initially both zero. Propose a strictly positive increment $d_0$ in $J$ and assume temporarily that $J$ stays below the affine trial line from $J_0$ to $J_0+d_0$. Then $H$ is bounded below by the line with endpoints
$$
 h_0=1/u_++\nu-J_0,\qquad h_t=h_0+\Delta-d_0.
$$
Require both to be positive. For (6), take $h=\min(h_0,h_t)$ and $T=s_0+r_0$, where
$$
 r_0>\frac{12}{22N}(1/h_0+1/h_t).
$$
The trial line forces the elapsed lag below $r_0$ by convexity of the reciprocal. Propagate both filter bounds as applicable and obtain $D_s\ge D_l>0$ conditionally throughout the step.

Let $\delta$ be a lower bound on $(1+u_-\nu)^{1/12}-1$. By (3), replacing the exponential by $1+\delta$ before enlarging $J$ gives
$$
 x_s\le 1+X[T(J)-1],\qquad
 T(J)=B+[B/y-a(1+\delta)J]/\sigma,\quad B=(1+\delta)J-\delta.
$$
This affine function of $J$ has positive slope $X(1+\delta)[1+(1/y-a)/\sigma]$. Let $M$ be its upper bound at $J_0$ and $b_1$ an upper bound on the slope. Use $a\ge1/13$, upper numerator bounds, the lower or upper denominator according to the numerator sign, and the endpoint of $X$ selected by the sign of the upper $T-1$. If $M\le0$, positivity is contradicted at the start. Otherwise
$$
 J'\le\frac{12}{11D_l}[M+b_1(J-J_0)_+].
$$
The comparison solution from $J_0$ increases convexly. For $z_1=12b_1/(11ND_l)<3$, its increment over the step is bounded by
$$
 d_1=\frac{12M}{11ND_l}\frac{6+z_1}{6-2z_1}
$$
by $(e^v-1)/v\le1+v/[2(1-v/3)]$ from the exponential series. Thus the affine line $J_l$ from $J_0$ to $J_0+d_1$ bounds $J$ above throughout the step. The lower line for $H$ has endpoints $h_0=1/u_++\nu-J_0$, $h_1=h_0+1/N-d_1$. Require both to be positive. By convexity of the reciprocal the elapsed lag is at most
$$
 r_1=\frac{12}{22N}\left(\frac1{h_0}+\frac1{h_1}\right).
$$
Require $d_1<d_0$ and $r_1<r_0$. The chord of the comparison solution has slope at most $Nd_1<Nd_0$. If the trial line starts in contact, $D_l$ is already valid at that initial point, so the initial derivative of $J$ is strictly smaller than the trial slope. An unsuccessful test can retry or subdivide.

At running mass $v$ in the step we have
$$
 \frac{y_s}{y}=e^{as}[1+u(v-J)]\ge
 (1+u_- v)^{1/12}\min\{1,1+u_+(v-J_l(v))\}.
$$
The right side is log-concave since the minimum of the two affine functions is concave and positive. Test its endpoints against 1 in the strong calculation, or multiply by $y_l$ before testing against 1 in the weak calculation. At any endpoint with $v<J_l(v)$, insist on strict inequality. At any point with $v\ge J_l(v)$, the actual ratio exceeds 1 for $s>0$ by the exact exponential. If an interior point has $v<J_l(v)$, at least one endpoint has strict inequality, so log-concavity gives it at that interior point. At lag zero the ratio starts at 1 with positive derivative $1-P$. These tests, together with $d_1<d_0$ and $r_1<r_0$, close the conditional estimates by first contact. For the last step use the estimates on every interior increment. A successful chain would keep the lag bounded as $\nu\uparrow1$, contradicting the positive remaining weighted integral at every finite lag.

## Arithmetic and coverage

The C++ calculation uses integer arithmetic on a grid of $10^{-8}$ with signed 128-bit intermediates, explicit signed floors and ceilings and an integer upper square root. The endpoint logarithm uses scale $10^{13}$ and the atanh expansion through power 81. Its omitted tail is at most $2(2/3)^{83}/[83(1-(2/3)^2)]<10^{-13}$. For the auxiliary logarithms, halve the argument with outward rounding until it lies in $[1,2)$ and add the corresponding multiple of $\log2$. For $z=(t-1)/(t+1)$ use the odd series for $2\operatorname{atanh}z$ through power 13 from below and
$$
 2z(1+z^2/3+z^4/5+z^6/[7(1-z^2)])
$$
from above. For $q$ and $q'$ use these logarithms and upper exponentials. A bound $Z\in[1/4,1)$ instead uses the endpoint upper logarithm of $1/Z$. When $Z<1/4$, $Y^\Gamma/Z$ suffices. The same rules apply to $D_*$.

Put $P_\pm(v)=120+12v^2\pm(60v+v^3)$. For $v\ge0$,
$$
 P_+(v)-e^v P_-(v)
 =\sum_{k=7}^\infty \frac{(k-4)(k-5)(k-6)}{k!}v^k\ge0.
$$
Hence $e^{-v}\ge\max(0,P_-(v)/P_+(v))$. For $0\le v<2$, $P_-(v)>0$ and $\Phi(v)\le(120+2v^2)/P_-(v)$. This includes the value at zero. Outside this range the code uses the Taylor upper bound stated earlier whenever it needs $\Phi$.

For $b\ge s\ge0$, the calculation needs lower bounds on $e^s(1-\Gamma b)_+^{1/\Gamma}$. Let $u=\Gamma b$. If $u\ge1$ return zero. Otherwise the odd series at $u/(2-u)$ gives
$$
 \frac{-\log(1-u)}u\le\frac{2}{2-u}\left(1+\frac{u^2}{12(1-u)}\right).
$$
Multiply an upper estimate by $b$ and subtract $s$ to get $v\ge0$. Use the lower bound on $e^{-v}$ above or take zero for $v\ge5$.

The program checks adjacent parameter bands for complete coverage. Within each profile it checks all affine intervals of $\psi$ and their zero extensions up to $t=5$. A nonzero segment starts with the two intervals $[0,m_0]$ and $[m_0,1]$ in $X$. When the correction vanishes either derivative of $\chi$ gives the same result. Every starting box covers $0\le w\le1$ before the necessary parameter restrictions. Bisection keeps both copies of every shared face, including the two derivatives at a join. Degenerate limits at $X,w=0,1$ need only bound the interior domain. Assertions verify the exact four-dimensional volume of each initial segment. Any failure to prove a comparison requests subdivision, and any unresolved segment makes the program return failure.

For $t\ge5$, $\psi=0$, $13\ell\le13$, $F\ge16$ since $c\ge3.2$, and $\log t\ge2(2/3)>21/16$. Thus $A=I_1+12I_2$, $G=21$ and $E=16/(13wX)$ suffice for the direct test and (2) without its cubic gain. The separate tail calculation uses grid $10^{-14}$, integer arithmetic and exact fractions. It verifies total area.

Run with assertions and overflow traps from the directory containing the sources.

~~~sh
clang++ -std=c++17 -O3 -ftrapv -fsanitize=undefined -fsanitize-trap=undefined -Wall -Wextra replay_high.cpp -o replay_high
/usr/bin/time -l ./replay_high > replay_high.txt 2> replay_high.time
/usr/bin/time -l /usr/bin/python3 -I -B replay_tail.py > replay_tail.txt 2> replay_tail.time
~~~

Each line of the [finite output](replay_high.txt) gives the zero-based row index and the endpoints of $1000t$. The seven counts give the direct test, whole-denominator comparison, quadratic exclusion for $D_1$, $K\le1/13$, strong and weak mass comparisons and impossible parameter bounds. The last column is their sum.

| $1000\gamma$ | Direct | Whole | Quadratic | $K$ | Strong | Weak | Empty | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 to 25 | 862 | 8,849 | 26 | 227 | 261,715 | 16,511 | 22,568 | 310,758 |
| 25 to 45 | 921 | 12,173 | 123 | 199 | 609,744 | 49,073 | 40,426 | 712,659 |
| 45 to 65 | 994 | 18,374 | 452 | 180 | 429,167 | 28,981 | 35,032 | 513,180 |
| 65 to 85 | 933 | 18,208 | 828 | 182 | 293,976 | 22,579 | 28,101 | 364,807 |
| 85 to 110 | 838 | 17,005 | 330 | 177 | 181,217 | 16,413 | 19,585 | 235,565 |
| 110 to 160 | 684 | 22,965 | 864 | 145 | 111,824 | 6,660 | 12,661 | 155,803 |
| 160 to 1000 | 1,062 | 13,160 | 294 | 212 | 6,246 | 24 | 2,604 | 23,602 |
| Total | 6,294 | 110,734 | 2,917 | 1,322 | 1,893,889 | 140,241 | 160,977 | 2,316,374 |

The separate [tail output](replay_tail.txt) adds 416 rectangles. On 13 December 2026 JST, with Apple Clang 21.0.0 and Python 3.9.6, elapsed time and maximum resident memory were 114.67 seconds and 25,378,816 bytes for the finite calculation and 0.06 seconds and 16,465,920 bytes for the tail. These are reproducible integer checks of a written argument. There is no Lean verification.
