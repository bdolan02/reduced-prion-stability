# Correction on the rising side

We use the notation of [the main proof](FOURTEENTH.md) for $0<x<1$, $y\ge1$, $D\le x$, $1/14\le a\le1/13$. This part of the argument addresses the cost of the same cubic correction used [above $D=x$](HIGH.md). The main new ingredient is a short lower estimate of the past, conditional on the remaining dissipation. All subdivisions in [the exact script](cost.py) are rational.

Write $\delta=x-D$, $\Delta=1-D=X+\delta$, $A=(y^\gamma-1)/\gamma$, $m_0=m/\gamma$, $C=m_0/J$, $J=1+\lambda Xg$. We have $D_1\le D$, $z\le D_1$, $0<C\le1$ and $g=c(1)t m_0/14$. By the low-side derivative formula before adding the correction, dropping the nonpositive term involving $T$,
$$
 \frac{D\mathcal V'}{\gamma}
 \le C X\Delta-(1+\lambda)CD X^2/x-\lambda X^2 g A/J-R/\gamma
 +\chi q\delta + b\chi'\psi [x(y-1)+\delta-\lambda X D]. \tag{1}
$$
Here $q=t\psi'(t)/14$. For a row with $\gamma\le\Gamma$,
$$
 R/\gamma\ge (D/D_1-1)A+\Delta^2\left(1+\sum_{i=1}^8 r_i\Delta^i\right),
 \quad r_0=1,\quad r_i=r_{i-1}(i-\Gamma)/(i+1).
$$
Indeed $\theta=D/D_1\ge1$ and $(1-D_1)(1-z^\gamma)/\gamma\ge\Delta(1-D^\gamma)/\gamma$. Expand the last expression by the binomial series, whose remaining coefficients are nonnegative. Without any active correction, $\Delta^2\ge C X\Delta$ and $(1+\lambda)CD X^2/x>0$ suffice.

## 1. Polynomial comparison

For $X\ge M$ on the constant branch $\chi=1$, $\chi'=0$. Check $q_+< M[2-\bar m+3(1-\Gamma)M/2]$ with $\bar m$ bounding $m_0$ above on the whole segment. This pays for the linear term in $\delta$ by (1), using $r_1=(1-\Gamma)/2$. At $X=M$ test the other branch as well.

For $0<X\le M$, $\chi=(X/M)^3$. Put $v=\delta/X$ and
$$
 B_\ast=\lambda C+3\psi x X/(14 M^3).
$$
Negating (1) and dividing by $X^2$ yields the lower bound
$$
 v^2+H v+P+(D/D_1-1)A/X^2
$$
for $-D\mathcal V'/(\gamma X^2)$, using
$$
\begin{aligned}
 P&=1+\lambda g A/J+B_\ast-3\psi(y-1)x/(13\lambda M^3)+\sum_{i=1}^8 r_i X^i,\\
 H&=2-C-q X^2/M^3-3\psi X/(13\lambda M^3)
 -(B_\ast+C)X/x+\sum_{i=1}^8(i+2)r_i X^i.
\end{aligned}
$$
This retains the nonnegative constant and linear contributions from the higher powers of $\Delta$. In particular the same **lower** value may replace $B_\ast$ in both lines, since it occurs as $B_\ast(1-vX/x)=B_\ast D/x$.

In a rectangle $X\in[X_0,U]$, $t\in[t_0,t_1]$, let $y_0=t_0^{14}$, $Y=t_1^{14}$. Take $\lambda\in[L,L_1]$, allowing $L_1=\infty$. The identity $k=1+\lambda X>ay$ from [the low proof](FOURTEENTH_LOW.md) gives $L\ge(y_0/14-1)/U$ whenever that right side is positive, in the sense that the current lower bound may be increased to it. Active rows have $L>0$, $\Gamma\le1/4$.

Use the lower row endpoint of $\gamma$ to bound $A$ below at $t_0$, and likewise $m_0$ below at $t_1$ by concavity and monotonicity in $\gamma$. Above, use $m_0\le\bar m=4/(1+t_0^3+t_0^6+t_0^9)$ by replacing $\gamma$ by $1/4$ and using $t^{14/4}\ge t_0^3$. Use $g\ge c(1)t_0 \underline m/14$ with $\underline m$ the lower bound. The fractions $\lambda g/J$ and $\lambda C$ increase in $\lambda$ and respectively in $g,m_0$. Use $X=U$ in their denominators, with $t=t_1$ in that of $\lambda C$. Bound $C$ above using $\bar m$, $L$, $X_0,t_0$ in $\bar m/(1+L X_0 c(1)t_0\bar m/14)$. Take the appropriate endpoints in the remaining products, including the upper bound on the signed $qX^2$. The script rounds $P,H$ down after these substitutions.

Set $e=\min(H,0)^2/4-P$. A negative $e$ proves strict decrease. Otherwise any nonnegative drift requires
$$
 0\le v\le v_+=\frac{\sqrt{H^2-4P}-H}{2},\qquad
 D_1\ge\frac{1-U(1+v_+)}{1+U^2 e/A_{\min}}. \tag{2}
$$
The second test uses $A_{\min}>0$ and a positive numerator. If either fails, subdivide. The implication follows by completing the square and using the lower bound on $D=1-X(1+v)$.

## 2. Short backward estimate

Use past subscripts $s$ and write $f=\int_0^\infty a e^{-as}y_s\,ds$, so $k=ay+(1-a)f$. Assume temporarily $y_s\ge1$ over the trial step. Then $z_s\le1$ by the backward equation starting from $z<1$. While $s\le s_i=i/16$, $y_s^\gamma\le E_i=\exp(\Gamma(\log Y+s_i))$. Concavity gives $z_s^{d-\gamma}\le\gamma/d+(1-\gamma/d)z_s^d$. Therefore
$$
 -\frac{dD_{1,s}}{ds}=d\beta (z_s^{d-\gamma}y_s^\gamma-z_s^d)
 \le (E_i-1)D_{1,s}+\Gamma E_i(1-D_{1,s}).
$$
Use $1-D_{1,s}\ge0$ before collecting terms. The same bound holds if $E_i$ is increased. Given a lower bound $D_{\rm old}$ on entry, the whole step of length $h=1/16$ thus has
$$
 D_s\ge D_{1,s}\ge D_{\rm new}:=
 D_{\rm old}\exp[-h\max(0,E_i-1-\Gamma E_i)]-h\Gamma E_i .
$$
Start at (2). Stop using the past if this bound ceases to be positive.

Since $1+\lambda(1-x_s)>y_s/14$, a lower bound $u$ on $y_s$ gives $x_s\le1+(1-u/14)/\lambda$. Use the smaller ratio endpoint $L$ for a nonnegative numerator, the larger endpoint $L_1$ otherwise, with $1/\infty=0$. Call this upper bound $x_+$. Starting with $u=1$, and an entry lower bound $h_0$ on $y_s/y$, use $(\log y_s)'=1-P_s$ in backward time to get the whole-step lower bound
$$
 h_1=h_0\exp[-h\max(0,x_+/D_{\rm new}-1)] .
$$
Only if $h_1 y_0>1$ does the script retain the step. This strict inequality verifies the trial assumption by first contact. Reapply twice with $u=h_1y_0$ from the preceding pass, then keep the final $h_1$ as the next entry value. Initially $h_0=1$. With $h_i$ denoting the retained bounds on the successive steps, the finite portion of the average gives
$$
 14 k/y\ge F_0:=1+\frac{12}{13}\sum_i h\,h_i(1-s_i/13).
$$
This uses $14a\ge1$, $1-a\ge12/13$ and $e^{-as_i}\ge1-s_i/13$. Increase $L$ if possible to $(F_0y_0/14-1)/U$. If it exceeds $L_1$ the rectangle is impossible. Otherwise recompute the polynomial test with this stronger bound, up to seven tests in all.

## 3. Arithmetic

Use exact fractions with directed rounding to $10^{-12}$ where indicated in the program. The bounds on $\log t$ use $2\sum v^i/i$ through odd degree 17 at $v=(t-1)/(t+1)$ with tail at most $2v^{19}/(19(1-v^2))$. Use the first five terms of $(e^x-1)/x$ at $x=\gamma_{\min}\log y$ for the lower bound. The upper exponential uses terms through degree 13 with the next term divided by $1-x/15$, requiring $0\le x<15$. For $e^{-x}$ use $\max(0,1-x/64)^{64}$ below. For an upper square root take the integer square root of the floored scaled argument and add one unit. Failed comparisons cause subdivision or an exception. The checker verifies the exact total rectangle area on all active segments of each row. Floating conversions are confined to an error message.
