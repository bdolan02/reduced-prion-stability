# Stability for $a\ge1/10$ and $a/b\le10$

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** Consider the autonomous reduced equations of [Gabriel (2015), equations (13)–(18)](https://arxiv.org/pdf/1406.1807#page=7) under the [hypotheses of the main note](NOTE.md#1-statement-and-normalization). Assume $R_0>1$. The endemic equilibrium is Lyapunov stable and attracts every positive solution if

$$
 a=\delta/\mu\ge1/10,\qquad b=Q_\ast/V_\ast\ge a/10 .
$$

Both endpoints are included. This holds for every $p\ge0$, $\gamma>0$ and admissible saturation. In particular $a=1/10$ and $b=1/100$ allow arbitrarily small positive $\gamma$. This is a computer-assisted written proof. The unrestricted [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open.

The [one-tenth theorem](TENTH.md) assumes $\gamma\ge1/10$. We remove that exponent restriction in the indicated range of coupling. The changes are a different continuous weight, a bound on the past when $x/D\ge1$, and a two-sided enclosure of one integral. A single energy is used on the whole trajectory.

## 1. Normalization and coefficient

The [previous cases](FilterGlobal.lean) and [one-tenth theorem](TENTH.md) leave

$$
 1/10\le a<1,\qquad 0<\lambda=a/b\le10,\qquad
 0<\beta<1,\qquad 0<\gamma<1/10,\qquad \gamma<d=1-p\le1.
$$

Here $\lambda$ is a normalized ratio, distinct from the original input rate. In [normalized coordinates](NOTE.md#1-statement-and-normalization) put $\alpha=1-\beta$, $D=\alpha+\beta y^p z^d$, $D_1=\alpha+\beta z^d$ and $P=x/D$. The equations are

$$
 x'=b[1+\lambda(1-x)-yP],\qquad
 (\log y)'=P-1,\qquad (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
$$

Use the [positive orbit bounds and local stability](FILTERS.md). Work on a compact positive omega-limit set, with bounded complete trajectories through its points.

Put $t=y^{1/10}$, $m(y)=(y^\gamma-1)/(y-1)$, $m(1)=\gamma$, $M(t)=\sum_{i=0}^9 t^i$. Write

$$
 \begin{aligned}
 U_4(t)&=4-\tfrac{44}5(1-t)+\tfrac{71}{20}(1-t)^2
             +\tfrac3{10}(1-t)^3+\tfrac85(1-t)^4,\\
 F(t)&=\begin{cases}
 \frac{3377}{12500}(5t/2)^4 &0\le t\le2/5,\\
 U_4(t)&2/5\le t\le1,\\
 6t-2&1\le t\le5/4,\\
 22t/5&t\ge5/4,
 \end{cases}\\
 g(y)&=\frac{F(t)m(y)}{10\gamma},\qquad \eta(t)=t F'(t)/F(t).
 \end{aligned}
$$

Thus $F(t)$ replaces $c(t)t$ in [EIGHTH](EIGHTH.md). The pieces agree at their common endpoints. The polynomial $U_4$ has positive first and second derivatives on its interval. Its logarithmic derivative $\eta$ decreases there since $t(F')^2>F(F'+tF'')$, verified below. The other pieces have $\eta=4$, $6t/(6t-2)$ and $1$, respectively. In particular $F$ and $F/\sqrt t$ increase. The value of $\eta$ jumps up at $2/5$. Each piece uses its own one-sided bounds.

With $L(x)=x-1-\log x$, $X=1-x$ and $Q=X^2/x$, define

$$
 \begin{aligned}
 V_0&=\frac{L(y^\gamma)}{\gamma}+\frac{\beta}{\gamma}
  \int_1^{z^\gamma}\frac{v^{d/\gamma}-1}{\alpha+\beta v^{d/\gamma}}\,dv,\\
 U(X,y)&=\int_0^X\frac{s\,m(y)}{(1-s)(1+\lambda s g(y))}\,ds,\\
 V&=V_0+\frac1b\begin{cases}U(X,y)&x<1,\\ \gamma L(x)&x\ge1.\end{cases}
 \end{aligned}
$$

The energy is locally Lipschitz. Along a trajectory its derivative inequalities hold almost everywhere. At joins of $F$ use the smooth pieces and the fact that $y'=0$ almost everywhere on each level set of $y$. The added terms vanish to second order at $x=1$.

For $q=D/D_1$, write $R=(1-q)(1-y^\gamma)+q(1-D_1)(1-z^\gamma)\ge0$. Then $DV_0'=X(1-y^\gamma)-R$. For $x\ge1$ the [unchanged estimate in Section 4](DIVIDED.md) gives $V'\le0$, strictly for $x>1$. Below one write $k=1+\lambda X$, $h=\lambda Xg$, $w=h/(1+h)$ and $H_\ast=m/(1+h)$. Since $1/m+\lambda s F(t)/(10\gamma)$ increases with $y$, we have $U_y\le0$ wherever defined.

## 2. A bound from the past

Set $N=1+\lambda$ and write $y_s=y(\tau-s)$ at an arbitrary current time $\tau$. On a bounded complete trajectory

$$
 k=ay+(1-a)f,\qquad f=\int_0^\infty a e^{-as}y_s\,ds,\qquad f'=a(y-f).
$$

This follows from the equation for $x+by$, using $k=N-\lambda x$ on both sides of $x=1$. At a maximum of $f$ we have $f=y=k<N$. Hence $f\le N$ and $y\le N/a\le110$, so $t<2$.

Assume $D\le x<1$ and $y<1$. Put $r=N/k>1$ and $L_0=(\log r)/a$. Thus $N e^{-a L_0}=k$. Bound the tail of the integral defining $f$ by $N e^{-a L_0}$. Rearranging gives

$$
 k\le y+(1-a)\int_0^{L_0}e^{-as}y_s\,ds\le y e^{(1-a)L_0}, \tag{1}
$$

where $y_s\le y e^s$ by the equation for $\log y$. Consequently $r\ge t^{-10/9}$ since $k\ge1$ and $a/(1-a)\ge1/9$.

**Improvement for $t\le3/5$.** In this case $(1-a)L_0\ge-\log y\ge5$ and $L_0\ge50/9$. From $k'=a(yP-k)$ we have $k_s\le k e^{as}$, whence

$$
 x_s\ge (N-k e^{as})/\lambda\ge x(1-s/L_0)\quad(0\le s\le L_0)
$$

by convexity of the exponential. Also $z_s\le z e^s$ and $D_s\le De^s$. Thus, using $P\ge1$ at the initial point,

$$
 J(s)=s-\log(y_s/y)=\int_0^s P_v\,dv
 \ge\int_0^s(1-v/L_0)e^{-v}\,dv .
$$

For $s\ge5/2$ up to $L_0$, the right side exceeds $0.78$ by using $L_0=50/9$ and $e^{5/2}>12$. Split (1) at $5/2$ and use $y_s\le y e^{s-.78}$ in the second part. This gives

$$
 \frac{k}{y e^{(1-a)L_0}}
 \le e^{-.78}+(1-e^{-.78})e^{-(1-a)(L_0-5/2)}
 <.46+.54\cdot.064<1/2 .
$$

Here $(1-a)(L_0-5/2)\ge 11/4$. Since $1.078^9<2$, we obtain

$$
 r\ge c_0(t)t^{-10/9},\qquad
 c_0(t)=\begin{cases}1.078&t\le3/5,\\1&t>3/5.\end{cases} \tag{2}
$$

## 3. The sector $D\le x<1$

For $0<t<1$ put $M_0=(1-t^{10})/(-\log t)$. The first scalar certificate proves

$$
 M_0>F(t)+(5/2-F(t))_+\,t^{10/9}/c_0(t). \tag{3}
$$

This implies $g\le F/M_0<1$ since $1-y^\gamma\le-\gamma\log y$. At $y=1$, $g=2/5$.

For $y\ge1$ the derivative, after dropping the nonpositive transport term, satisfies

$$
 DV'/H_\ast\le X(1-D)-(1+\lambda)DQ+Xh(1-y)-R/H_\ast<0
$$

since $H_\ast\le\gamma$ and $R\ge\gamma(1-D)^2$ by [SECANT, Section 2](SECANT.md#2-bounds-for-the-two-unchanged-terms). For $y<1$ the first inequality still holds. Divide its right side by $1+h$ and regroup, dropping the nonpositive term $-\lambda X^2gy/(1+h)$. Thus

$$
 DV'/m\le X(1-D)-C_0 DQ-R/m,\qquad
 C_0=\frac{1+\lambda-\lambda xg}{1+\lambda Xg}\ge1 .
$$

For $z\ge1$ or $z\le y$ use $R/m\ge(1-D)^2$ from the same reference. For $y<z<1$, write

$$
 H=X+x/C_0=\frac1{g+(1-g)r}\le1 .
$$

Completing the square gives $X(1-D)-C_0 DQ\le H(1-\sqrt D)^2$. By (2) and (3),

$$
 M_0/H\ge F(t)+(M_0-F(t))r>5/2 .
$$

Write $u=z^{1/10}$. By concavity of $1-e^{-\gamma s}$ in $s$,

$$
 \frac{1-z^\gamma}{m(y)}\ge M_0(-\log u),\qquad
 \frac{1-\sqrt{D_1}}{1+\sqrt{D_1}}\le\frac{1-u^5}{1+u^5}\le-\frac52\log u .
$$

Hence $(1-D_1)(1-z^\gamma)/m>H(1-\sqrt{D_1})^2$. Using $y\le D$, $D_1\ge z$ and $q\le1$ now gives

$$
 R/m>H[(1-q)(1-D)+q(1-\sqrt{D_1})^2]\ge H(1-\sqrt D)^2 .
$$

For the final comparison substitute $D=qD_1$ and use $\sqrt q(1+\sqrt q)\sqrt{D_1}\le2$. This proves strict decrease throughout this sector.

## 4. The sector $D>x$, $x<1$

Let $\ell=-ym'(y)/m(y)$ and

$$
 I_n=(1+h)\int_0^1\frac{x v}{(1-Xv)(1+hv)^n}\,dv,\qquad
 10T=\frac{-10yU_y}{QH_\ast}=\eta I_1+(10\ell-\eta)I_2 .
$$

Differentiating the integral gives the [upper-sector identity in TENTH, Section 3](TENTH.md). For $\rho=1-x/D\in(0,1)$ it is

$$
 \frac{V'}{\lambda H_\ast Q}
 =(1-\rho)g(1-y)+\rho\left(T/a-1/(\lambda X)\right)-1
 -\frac RD\frac{F(t)}{10\gamma}\frac{x}{wX}. \tag{4}
$$

Use the [elasticity estimate](EIGHTH.md#1-a-weight-uniform-in-the-exponent)

$$
 10\ell\le P_0(t)=\min\left(10,\frac{t M'(t)}{M(t)}
                   +\max\left(\frac12,\frac{\sqrt t}{1+\sqrt t}\right)\right).
$$

The bound is nondecreasing since $t M'/M$ is a weighted mean of the indices with nonnegative derivative in $\log t$. The following bounds hold for $g_-\le g\le g_+$ and $g(1-y)\le G$.

$$
\begin{array}{c|ccc}
 &g_-&g_+&G\\ \hline
 t\le1 & F/M & F/(\sqrt t M)& F\cdot(1-t)/\sqrt t\\
 t\ge1 & 2F/[(1+t)M]&F/M&-2F\cdot(t-1)/(1+t)
\end{array}
$$

Here $F$ without an argument denotes $F(t)$. Use monotonicity of $(y^\gamma-1)/\gamma$ in $\gamma$, the values at $0$ by limit and $1/10$, and the bounds $-\log t\le(1-t)/\sqrt t$ below one and $\log t\ge2(t-1)/(1+t)$ above it.

By the hypothesis on $\lambda$,

$$
 w\le\frac{10Xg_+}{1+10Xg_+},\qquad
 T/a-\frac1{\lambda X}\le A=
 \eta I_1+(P_0-\eta) I_2-\max\left(\frac{g_-(1-w)}{w},\frac1{10X}\right).
$$

Here $T\ge0$ and $10a\ge1$. If $A\le1$, use $g(1-y)<1$ to conclude directly from (4). Otherwise first substitute the upper bound for $A$ into (4), then set

$$
 L_1=A-G,\qquad E=F/(10wX),\quad
 C=\begin{cases}
 L_1&t\le1,\\
 L_1-(L_1-B)_+(1-t^{-10}),\quad B=-G/(wX)&t\ge1 .
 \end{cases}
$$

Use $G<1$ whenever this second test is applied. With $s=1/D_1$ we have

$$
 R/D=(s-1/D)(y^\gamma-1)+(1-s)(z^\gamma-1).
$$

For $y\le1$, $L_1/D\ge L_1 s$. For $y\ge1$, use $D_1\le D\le yD_1$ and $(y^\gamma-1)F/(10\gamma)\ge-G$, so the first product and $L_1/D$ together supply at least $L_1/D+B(s-1/D)\ge Cs$. When $s<1$, $z\ge D_1$ gives $(z^\gamma-1)/\gamma\ge2(1-s)/(1+s)$. For $s\ge1$ drop the second product. Thus (4) is bounded above by

$$
 A-1-x\,\mathcal F(C,E),\qquad
 \mathcal F(C,E)=\min_{0\le s\le1}\left(Cs+\frac{2E(1-s)^2}{1+s}\right).
$$

The minimum is nondecreasing in both arguments. It is $2E$ when $C\ge6E$ and $\sqrt{32E(C+2E)}-C-8E$ otherwise, by minimizing in $1+s$. The box certificate below proves strict negativity for the remaining cases.

## 5. Verification and conclusion

Run `python3 -I -B ten_ratio.py`. The [integer verifier](ten_ratio.py) uses directed floors and ceilings at scale $10\cdot2^{52}$ and exact fractions for the auxiliary estimates. [Its output](ten_ratio.txt) covers the following comparisons.

* It checks the exponential bounds of Section 2 by Taylor sums through degree 18, bounding the tail for $e^{1/2}$ by twice its first term. On 600 intervals of width $.001$ in $[.4,1]$ it checks $t(F')^2>F(F'+tF'')$, using the left endpoint for the lower bound and upper estimates for each factor on the right. The second derivative decreases, so its upper bound is taken at the left.
* For (3), put $s=t^{1/18}$. Since $-\log(s^2)\le(1-s^2)/s$, we have $M_0\ge(s/9)\sum_{i=0}^{89}s^{2i}$. Divide (3) by $s$. On each of 65,536 closed equal subintervals $[l,u]$ of $[0,1]$, take the lower sum at $l$, upper $F(u^{18})/l$ and upper $(5/2-F(l^{18}))_+u^{19}/c_0(u^{18})$. For $l=0$ bound $F(s^{18})/s$ by its power formula at $u$. Use $c_0=1$ whenever the improved bound is uncertain.
* For (4), bisect closed boxes in $(X,t,w)$ on $[0,1]\times[0,2]\times[0,1]$ after separating the four pieces in $t$. Clip the upper $w$ by the rate constraint with the upper $X,g_+$. For $g_-$ and $g_+$ use separate endpoint bounds on increasing $F,F/\sqrt t,M,1+t$. Above $5/4$, use that $t/M$ decreases. For the upper $G$ use upper $F/\sqrt t$ and upper $1-t$ below one, and lower $2F$ and lower $(t-1)/(1+t)$ above it. Use upper $P_0$ and upper $\eta$ within the piece since $I_1\ge I_2$. Bound the subtracted maximum from below using upper $w,X$.
* Both $I_n$ decrease in $X$. The integral $I_1$ increases in $w$, and $I_2$ decreases by the substitution $u=(1+h)v/(1+hv)$. Use [the chord upper bounds](CURVED.md#4-the-remaining-scalar-inequality) at the indicated endpoints, with 16 or 64 panels. If the substituted coefficient of $I_2$ is negative, use a lower bound at upper $X,w$. The integrand is $v f(v)$ with convex $f(v)=x(1-w)/[(1-Xv)(1-w+wv)^2]$. On panel $[i/n,(i+1)/n]$, Jensen's inequality gives a lower bound equal to $(2i+1)/(2n^2)$ times $f$ at $2(3i^2+3i+1)/(3n(2i+1))$. Use 8 or 32 panels for that bound.
* Apply the direct test first. Otherwise take lower bounds for $C,E$ after inserting the upper bound for $A$ and the upper bound for $G$, using lower $F$, upper $w,X,t$ in the remaining products as appropriate. The lower $x$ is $1-X_{\max}$. Use the integer square root for the lower bound on the interior minimum. Every unresolved box triggers further bisection or failure. The four bands finish with 85, 8,449, 9,010 and 22,777 leaves, totaling 40,321.

Run `python3 -I -B ten_ratio_replay.py` for an [independent implementation](ten_ratio_replay.py) of the same mathematical estimates. It uses rational endpoints, outward rounding on integral samples, separate chord sums, Jensen bounds from the exact panel means and a squared comparison at the interior minimum. It uses 24 or 80 panels and a different bisection rule. Since $18\eta>1$, the ratio $F(s^{18})/s$ increases, so its upper bound can be taken at the right endpoint. The [second output](ten_ratio_replay.txt) records 98 intervals for (3), 35,777 leaves for (4), and exact coverage volumes in all four bands.

Consequently $V$ is nonincreasing on every such complete trajectory, with strict decrease on any interval containing a point where $x\ne1$. At a minimum of $V$ on the omega-limit set the entire forward trajectory must therefore have $x=1$. Then $y=D$ and $y'=1-y$, so $y\to1$ and $z^\gamma\to1$ by its filter. The equilibrium belongs to the limit set. Local asymptotic stability implies convergence of the original trajectory and supplies Lyapunov stability. This completes the written proof. The new theorem has no Lean verification.
