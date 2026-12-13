# The sign for $0<x<1$, $y\ge1$, $D>x$

**Scope.** This is a conditional comparison for Gabriel's normalized autonomous equations on a compact positive omega-limit set. Its numerical application uses only the rows accepted by [high14.cpp](high14.cpp). The formulas extend the published [one-thirteenth argument](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/THIRTEENTH.md) and [high-side calculation](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/THIRTEENTH_CHECKS.md). Write $n>2$ with $1/n\le a\le1/(n-1)$, $0<\gamma<d=1-p\le1$, $0<\beta<1$, $b>0$ and $\lambda=a/b$. Take $n=14$ for the finite calculation. No sign claim for untested parameters follows from this conditional comparison alone.

## 1. Reduction to a scalar inequality

Use the notation of the main proof. On $y\ge1$, $t=y^{1/n}$, $F=ct$, $g=Fm/(n\gamma)$, $\chi=\min((X/M)^3,1)$ for $X=1-x>0$, $q=t\psi'(t)/n$ and $w=\lambda Xg/(1+\lambda Xg)$. Each row gives endpoints of $1000\gamma$, endpoints of $\lambda$ (right zero means infinity), $10^4c$, $10^4M$, and $10^4\psi(1+i/100)$ for consecutive $i$ starting at zero. Use linear interpolation between knots, zero beyond them, and both one-sided derivatives. Put $k=1+\lambda X$, $D_1=1-\beta+\beta z^d$, $D=1-\beta+\beta y^p z^d$, $P=x/D$, $G_*=g(y-1)$, $E_*=F/(nwX)$, $H_*=m/(1+\lambda Xg)$, $Q=X^2/x$, and $\ell=-ym'/m$.

The $y$ derivative in the resource part of the energy gives $nT=I_1+(n\ell-1)I_2\ge0$, since $I_1\ge I_2>0$ and $\ell\ge0$. In the normalization $\mathcal V'/(\lambda H_*Q)$ the cubic correction contributes $xE_*[\chi q(P-1)+b\chi'\psi(yP-k)]$. Split $yP-k=(y-k)P-k(1-P)$. Bound $T/a$ above by $nT$ and use the two endpoints of $a$ for the favorable and unfavorable terms separately. Thus
$$
 \frac{\mathcal V'}{\lambda H_*Q}
 \le (1-P)A-PG-1-xE_*\frac{R}{\gamma D}
$$
whenever
$$
\begin{aligned}
 A &\ge I_1+(n\ell-1)I_2-\frac{g(1-w)}w
 -xE_*\left(\chi q+\frac{\chi'\psi}{n}(X+1/\lambda)\right),\\
 G &\le G_*-xE_*\frac{\chi'\psi}{n-1}\big((y-1)/\lambda-X\big)_+ .
\end{aligned}
$$

Here $A$ may be an affine upper bound in $x\in[x_0,x_1]$. If $G>-1$ and $A\le1$, the sign is strict. In all other cases the program may choose any $v\ge\max(0,(A-1)/x)$. Put $u=1/D$ and $r=1/D_1$, so $u\le r\le yu$. Replacing $A$ by $1+xv$ is favorable to nonnegative drift because $1-P>0$. Such drift would require
$$
 v\ge L u+E_*\left((r-u)A_y+(1-r)(z^\gamma-1)/\gamma\right),
 \qquad A_y=(y^\gamma-1)/\gamma ,
 \qquad L\le 1+G+x_0v . \tag{1}
$$
This uses the exact decomposition of $R/(\gamma D)$ and both summands are nonnegative. Crucially **$G$ may be at most $-1$**. This removes a restriction of the previous finite test.

## 2. Bounds on a box

Each box has $X\in[X_0,X_1]$, $t\in[l,h]$, $w\in[w_0,w_1]$, $\gamma\in[\alpha,\Gamma]$. The end values $x_0=1-X_1$, $x_1=1-X_0$ are used. Let $s=\log y\in[s_l,s_u]$, $J_0(v)=(e^v-1)/v$ extended at zero. The endpoint rules of the published calculation apply with
$$
\begin{aligned}
 P_0(t)&=ny/(y-1)-1/\log t,\quad P_0(1)=n/2,\\
 P_*&=\max\{1,P_0(h)-n\alpha/2-5n\alpha^2s_l/(60+\alpha^2s_u^2)\}\ge n\ell,\\
 g&=F\frac{\log t}{y-1}J_0(\gamma s),\qquad G_*=F\log t\,J_0(\gamma s).
\end{aligned}
$$
Indeed $P_0$ is increasing by $y-1\ge\sqrt y\log y$, and $n\ell$ decreases in $\gamma$. Use the same hyperbolic cotangent inequality as in the published calculation. The products $gy,G_*$ are increasing, and $\log t/(y-1)$ decreases to the right of its limiting value $1/n$ at one. For $\Gamma>1/4$, $g\le F/n$ suffices. Intersect $w$ with the row using $w/(1-w)=\lambda Xg$. Also $k/y>a$, hence $ny^{-1}(1+\lambda X)>1$ and when $y>n$ use $1/\lambda<nX/(y-n)$.

The $I_j$ integral formulas, affine Jensen slopes and chord comparisons are exactly those in Section 1 of the published high-side calculation. In detail, take $J_i\ge I_1(x_1,w_i)$ for $i=0,1$, and $J_2\ge I_2(x_1,w_0)$. The smaller of the two upper estimates for $I_1$ is also valid at $w_0$ by monotonicity. Let $A_c$ start at $J_1+(P_*-1)J_2-g_{\min}(1-w_1)/w_1$ and incorporate the constant correction bound below. Write $d_1=4/[3(1+x_1)^2(2-w_0)]$, $d_2=2/[3(1+x_1(1-w_0))^2]$, $\Delta=w_1-w_0$. The chord for $I_1$, upper tangent for $-g_{\min}(1-w)/w$, and lower derivative bounds $d_1,d_2$ in $x,x(1-w)$ respectively give the interpolated upper bound with endpoints
$$
\begin{aligned}
 A_1&=A_c-\min\{J_1-J_0+g_{\min}\Delta/w_1^2,\ (P_*-1)d_2x_0\Delta\},\\
 A_0&=\max\{1,A_1-[d_1+(P_*-1)d_2(1-w_0)](x_1-x_0)\}.
\end{aligned}
$$
For $x_0>0$, take $v=\max(0,(A_0-1)/x_0,(A_1-1)/x_1)$ and $L=\max(A_0,1+x_0v)+G$ with downward rounding of the product. The $A_0$ option is valid because $A_0\le1+x_0v$.

For $i=1/\lambda$ and $X\le M$, the identity $B_*=xF(X+i/g)/(nM^3)$ gives $xE_*\chi=XB_*$ and $xE_*\chi'=3B_*$. For $X\ge M$, $\chi'=0$ on the right and $xE_*\chi\le MB_*$. Split at $M$. The program uses lower bounds on the positive terms subtracted from $A$, upper bounds on the adverse terms, and upper bounds on the charge subtracted from $G_*$. These use endpoint estimates on $i$ obtained by intersecting the row with $i=Xg(1-w)/w$ and the preceding bound from $k/y$. The lower bound on $E_*$ is $E=F_{\min}/(n w_1 X_1)$.

## 3. Bounds for both denominators

When $G>-1$ and $A_1>1$ use the positive-$L$ tests from Section 2 of the published calculation. In particular
$$
 v\ge \frac{4EL}{4E+L}+\frac72E\min(\alpha,1/5)\left(\frac L{4E+L}\right)^3 .
$$
This follows by completing the square in $L(1-s)^2+4Es^2$ and using a tangent on the cubic gain at $s=L/(4E+L)$, as before. The gain cap stays at $1/5$ even when the lag calculation is used up to exponent $1/4$. The constant-$A_c$ preliminary test uses only the first term. When $G\le-1$ skip both tests.

For either sign of $L$, take $B_0\le E_*A_y=G_* /(wX)$ using the lower bound on the **original** $G_*$. Put
$$
 C=\min\{L,B_0+(L-B_0)/Y\},\qquad Y\ge y .
$$
Then $Lu+B_0(r-u)\ge Cr$ by $1/Y\le u/r\le1$. From (1),
$$
 v\ge Cr+E(1-r)(z^\gamma-1)/\gamma .
$$
For $C>v$ use $D_1\ge C/v>1$ and the three refinements of the published quadratic test. These apply only when $v>0$. If $G\le-1$, $C\le L\le v$ so this case cannot occur. For $-E<C\le v$, if $D_1\le1$, then $z\le D_1$ and $(1-z^\gamma)/\gamma\ge1-z$. Thus $vD_1\ge C+E(1-D_1)^2$. Rationalizing the smaller root gives
$$
 D_1\ge Z=\frac{2(E+C)}{2E+v+\sqrt{v^2+4E(v-C)}} . \tag{2}
$$
The right side is at most one, so this remains valid for $D_1>1$ and includes $v=0$. If $C\le-E$ the routine returns undecided. Start the bound $D_0$ on $D$ from $Z$, $x_0$ and $L/v$ when both numerator and denominator are positive. Apply (2) also to $D$ with $L$ in place of $C$ if $-E<L\le v$, using $R/\gamma\ge(1-D)^2$ for $D\le1$. For $v<L$ use the stronger bound from $v\ge Lu+4E(1-\sqrt u)^2$ exactly as before.

## 4. Changes to the lag comparison

The mass fraction $\nu$, current $K=k/y$, deficit variables $H_0,H,B$ and lag $s$ are as in the main proof. The exact equations and continuation argument in Section 3 of the published high-side calculation apply for arbitrary $0<a<1$. The replacements for this strip are
$$
\begin{aligned}
 H_l&=\min(100,1/(n K_{\max}-1)),\qquad
 \rho=\big((n-1)K_{\min}-1\big)_+ \quad\text{or}\quad nK_{\min}-1\text{ if }K_{\min}\ge1,\\
 e^{as}&\ge(1+\rho\nu)^{1/(n-1)},\qquad
 m_0=(n-1)/(n-2)\ge1/(1-a).
\end{aligned}
$$
The improved choice follows by differentiating $[a/(1-a)]\log(1+(K/a-1)\nu)$ as in the published proof. The upper bound on $(1-ay)/\lambda$ uses $1-y_{\min}/n$ and the reciprocal endpoint selected by sign. Write $h,h_2$ for the positive lower bounds on $H$ at the ends of the trial chord, $h_*=\min(h,h_2)$, and $\Delta$ for the mass increment. Use the trial lag cap $T=s_0+m_0\Delta(1/h+1/h_2)/2$ and $r_*=m_0\Delta/h_*$. The affine step with denominator bound $E_s$ and upper bound $x_s\le x_0'+ec_+(B-B_0')_+$ is
$$
 B_1=B_0'+\frac{2m_0x_0'\Delta}{2E_s-m_0ec_+\Delta}.
$$
Here $B_0'$ is the upper bound on entry, $e$ the lower bound on $e^{as}$, and $c_+$ the upper slope factor. A nonpositive denominator never certifies a step. The improved chord must stay strictly below the proposed barrier off the initial point. Strong comparison requires $y_s\ge y$, weak comparison $y_s\ge1$. Reaching full mass in finite lag or showing $x_s\le0$ contradicts a complete positive trajectory.

For clarity, the two deficit integrals in the published calculation are
$$
 L_s=\int_0^s e^{-\gamma v}(y_v/y)^\gamma\,dv,\qquad
 W_q(s)=\frac{1-e^{\gamma s}(1-\gamma q L_s)}{\gamma}.
$$
Here $q$ denotes a fixed ratio bound, unrelated to the correction slope. The endpoint comparisons in $d$ and the two bounds on $D_s$ are unchanged. In the comparison based on $Z$ when $Z>Y$, we may use $q=(Y/Z)^\gamma<1$: $z\ge Z$ there, hence $q\ge(y/z)^\gamma$. The formula $z_s^\gamma=e^{\gamma s}(z^\gamma-\gamma y^\gamma L_s)$ still gives $z_s^d\ge z^d(1-\Gamma U)_+^{1/\Gamma}$ when $U\ge\max(0,W_q)$. Negative $W_q$ only improves the inequality. All other branches use $q\ge1$ as in the published calculation.

Let $u_*=H/h_*\ge1$ and take $C_*$ so that $q(y_s/y)^\gamma\le C_*u_*^\Gamma$. Normally use $C_*=q\exp(\Gamma[T/(n-1)+\log\max(1,h_*/H_l)])$ with the prescribed upper $q$. For $Z>Y$ in the first comparison instead take
$$
 C_*=\exp\!\left(\Gamma\left[T/(n-1)+\log\max(1,h_*/H_l)-2(Z-Y)/(Z+Y)\right]_+\right).
$$
This combines $y_s/y=e^{as}H/H_0$ with $\log(Z/Y)\ge2(Z-Y)/(Z+Y)$ before bounding $\gamma$ above. Differentiate $W_q$ in the mass variable. At each $\kappa=1,2,3$, the tangent to $u^\Gamma$ at $\kappa$ gives
$$
 \frac{dW_q}{d\nu}\le \frac{m_0}{h_*}
 \max\left\{\Gamma C_*\kappa^{\Gamma-1},\
 \Gamma(W_q)_+-1+C_*\kappa^\Gamma(1-\Gamma+\Gamma/\kappa)\right\}.
$$
Indeed divide the tangent by $u_*$ and use the convex combination with weights $1/u_*,1-1/u_*$. The maximum is positive, nondecreasing and $\Gamma$-Lipschitz in $W_q$, so the minimum over any nonempty subset has the same properties. If $U$ is the nonnegative upper bound on $W_q$ on entry and $V$ is the chosen minimum of the maxima evaluated at $U$, the whole step satisfies $W_q\le U+r_*V/(1-\Gamma r_*)$ for $\Gamma r_*<1$. The code uses $\kappa=1$ alone unless the first alternative there is larger. For the other tangents the upper bound $H_\kappa$ for $C_*\kappa^\Gamma$ occurs twice in the expression $H_\kappa-\Gamma(\kappa-1)H_\kappa/\kappa$, increasing in $H_\kappa$. The subtracted term is rounded down.

## 5. Arithmetic and tail

The program uses the previous nonnegative fixed-point floor and ceiling rules at $10^8$ and scale $10^{12}$ for logarithms. Signed products use 128-bit intermediates where needed. The 64-bit unsigned shortcut is used only with factors below $2^{32}$, for which the product still fits after adding $10^8-1$. The logarithm power series through degree 49 at $|v|\le1/2$ uses a tail below $10^{-12}$. For $t>3$, splitting off $\log2$ keeps this bound through $t=5$. Upper logarithms of two and three used for the new tangents are checked by the same series. The Taylor and reciprocal estimates for $e^u$, $J_0(u)$, $W_q$ and the lower power in the lag comparison are those in Section 4 of the published calculation. The growth routine enforces $0\le u<6$ and the argument for $\Gamma\log y$ at $\Gamma\le1/4$ stays below six since $(14/4)\log5<6$. Trial steps use at most 384 as the mesh parameter. Subdivision limits, failed caps, and arithmetic guards do not certify undecided boxes.

Each successful input row asserts the full volume of $[0,1]\times[1,5]\times[0,1]\times[\alpha,\Gamma]$ in $X,t,w,\gamma$, with the row restrictions on $\lambda$. The complete row partition and low-side joins are checked separately. For all $t\ge5$ we have $\psi=0$, $F\ge35/2$ and $\log t\ge112/81+2/9$ by the first two terms for $\log 4$ and the first term for $\log(5/4)$. Therefore it suffices to use $A=I_1+13I_2$, $G=27$ and $E=35/(28wX)$. The two-dimensional tail tests only $A\le1$ and the constant-$A$ comparison, and asserts total area one.
