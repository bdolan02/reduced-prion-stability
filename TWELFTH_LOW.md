# The side $x<1$, $0<y\le1$ at rate one twelfth

**Lemma.** Use the normalized autonomous ODE and compact positive omega-limit set of [the ratio-twenty theorem](RATIO_TWENTY.md). Suppose
$$
 1/12\le a\le1/11,\qquad \lambda=a/b>0,\qquad
 0<\beta<1,\quad 0<\gamma<d=1-p\le1.
$$
On complete trajectories in this set the energy below has strictly negative derivative on the smooth pieces when $0<x<1$, $0<y\le1$. This includes the left-hand formula at $y=1$. The matching value $F(1)$ depends on the exponent band.

## 1. Profiles and identities

Write $t=y^{1/12}$. Choose a band once for the given parameters. Either band applies at a common endpoint, provided the continuation above $y=1$ uses the same $F(1)$. The exponent hypothesis $0<\gamma<d$ remains in force.

| Band | $600\gamma$ | $F(1)$ | Checker rows |
|---:|:---|---:|---:|
| 0 | $(0,15]$ | 4 | 0–5 |
| 1 | $[15,27]$ | 4.4 | 6–10 |
| 2 | $[27,39]$ | 4.85 | 11–15 |
| 3 | $[39,51]$ | 5.1 | 16–20 |
| 4 | $[51,75]$ | 5.25 | 21–25 |
| 5 | $[75,600]$ | 5.25 | 26–30 |

Set $F(t)=t c(t)$. Interpolate **$c$** linearly at equally spaced knots from $1/5$ through $1$ and continue it constantly below $1/5$. The step is $1/20$ on rows with 17 entries and $1/40$ on rows with 33 entries. Use either applicable row at a shared ratio boundary.

For band 0 the six rows use ratios $\lambda\in(0,4],[4,8],[8,15],[15,30],[30,80],[80,\infty)$ in that order. The entries are $1000c(t)$.
```
125 125 125 125 125 190 350 585 1000 1510 2020 2510 2965 3365 3690 3910 4000
125 125 245 445 725 1020 1370 1745 2120 2485 2825 3140 3425 3670 3860 3975 4000
530 615 850 1150 1450 1765 2085 2375 2645 2890 3120 3335 3535 3715 3865 3975 4000
870 1120 1400 1700 1990 2250 2470 2665 2845 3017 3186 3355 3521 3682 3832 3944 4000
1650 1850 2050 2245 2425 2570 2700 2820 2938 3060 3186 3320 3461 3612 3762 3895 4000
2100 2315 2465 2560 2630 2692 2755 2825 2905 2998 3105 3226 3360 3510 3670 3833 4000
```

For each of bands 1 through 5 the rows use ratios $\lambda\in(0,5],[5,20],[20,50],[50,150],[150,\infty)$ in that order. The entries are $10000c(t)/F(1)$.
```
1000 1000 1100 1250 1470 1720 2020 2430 3150 4030 5030 6130 7162 8121 8954 9604 10000
1300 1800 2400 3030 3760 4550 5340 5980 6560 7090 7580 8050 8513 8968 9396 9766 10000
2400 3190 4070 4820 5450 5970 6393 6782 7131 7468 7806 8153 8520 8911 9324 9698 10000
3890 4300 4640 4970 5260 5550 5790 6010 6200 6380 6536 6683 6812 6930 7042 7153 7264 7378 7497 7624 7759 7902 8053 8214 8385 8565 8756 8956 9162 9370 9581 9790 10000
4812 5174 5499 5787 6034 6244 6420 6564 6683 6782 6860 6925 6985 7046 7108 7179 7259 7350 7451 7563 7684 7816 7958 8112 8278 8455 8645 8848 9062 9284 9514 9752 10000
```

Use $m=(y^\gamma-1)/(y-1)$, $m(1)=\gamma$, $\ell=-ym'/m$, $\eta=tF'/F$. Each one-sided $\eta=1+tc'/c$ is at least one and monotone within each segment. Use $g=Fm/(12\gamma)$. Recall
$$
 D=1-\beta+\beta y^p z^d,\quad D_1=1-\beta+\beta z^d,\quad
 q=D/D_1,\quad P=x/D,\quad X=1-x,\quad Q=X^2/x,
$$
$$
 R=(1-q)(1-y^\gamma)+q(1-D_1)(1-z^\gamma)\ge0 .
$$
Take the same $V_0$ as [RATIO_TWENTY §2](RATIO_TWENTY.md#2-a-single-energy), so $DV_0'=X(1-y^\gamma)-R$. For $x<1$ add
$$
 \mathcal V=V_0+U/b,\qquad
 U=\int_0^X \frac{s m(y)}{(1-s)(1+\lambda s g(y))}\,ds.
$$
Put $h=\lambda Xg$, $J=1+h$, $w=h/J$, $H_*=m/J$. As there, $yg'/g=\eta/12-\ell$ gives
$$
 I_j=J\int_0^1\frac{xv}{(1-Xv)(1+hv)^j}\,dv,\qquad
 12T=\frac{-12yU_y}{QH_*}=\eta(I_1-I_2)+12\ell I_2\ge0.
$$
The exact derivative is
$$
 \frac{D\mathcal V'}m=
 \left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}x
 -\frac{\lambda(1-g)}J DQ-\frac{\lambda X^2gy}J-\frac Rm. \tag{1}
$$
The formulas agree in energy at the joins. Both one-sided sign estimates apply at internal knots, and $y'=0$ almost everywhere on a level set of $y$. This suffices for integration along trajectories of the locally Lipschitz energy.

For $0\le u\le12$ define
$$
 W_u(t)=\frac{1-t^u}{u(1-t^{12})},\quad M_u=1/W_u,\quad
 \Pi_u(t)=\frac{u t^u}{1-t^u}-\frac{12t^{12}}{1-t^{12}} .
$$
Use $W_0=(-\log t)/(1-t^{12})$ and first summand $1/(-\log t)$ in $\Pi_0$. At $t=1$ use $W_u=1/12$ and $\Pi_u=(12-u)/2$. For $\xi=12\gamma$ one has
$$
 g=F W_\xi,\qquad 12\ell=\Pi_\xi .
$$
Both $W_u$ and $\Pi_u$ decrease weakly with $u$ by the integral formula $(1-t^u)/u=(-\log t)\int_0^1t^{uv}\,dv$ and the decrease of $r/(e^r-1)$ on $r\ge0$, respectively. In $t$, $W_u$ decreases weakly by concavity of $y^{u/12}$ and the limit for $u=0$. The function $\Pi_u$ increases weakly in $t$. Indeed its derivative in $\log t$ is
$$
 \left(\frac{u}{2\sinh(uL/2)}\right)^2-
 \left(\frac{12}{2\sinh(12L/2)}\right)^2\ge0,\quad L=-\log t>0,
$$
by monotonicity of $\sinh r/r$, with the first quotient continued to $1/L$ when $u=0$. Also $W_u(t)(1-t^{12})$ decreases weakly in both variables. In what follows $u_-,u_+$ denote the lower and upper endpoints of the band for $\xi$, obtained by dividing the second column of the table by 50.

## 2. History

Put $N=1+\lambda$, $k=1+\lambda X$, $r=N/k$ and $L=(\log r)/a$. Write $y_s=y(\tau-s)$ at current time $\tau$ and likewise for other variables. On the compact limit set $k=ay+(1-a)f$ with $f$ the exponential average of $y$ at rate $a$. At a maximum of $f$ we have $f=y=k<N$. Splitting this average at $L$ and bounding its tail by $Ne^{-aL}=k$, as in [TEN_RATIO §2](TEN_RATIO.md#2-a-bound-from-the-past), gives
$$
 k\le y+(1-a)\int_0^L e^{-as}y_s\,ds\le ye^{(1-a)L}\le y r^{11}
$$
by $y_s\le ye^s$. Hence $k^{12}\le t^{12}N^{11}$, $X<k/N\le t^{12/11}\le t$, $1/\lambda\le t/(1-t)$ for $t<1$ and $X<11/12$ by strict concavity of $N^{11/12}$ at $N=1$.

**Improvement if $D\le x$ and $t\le13/20$.** Here $(1-a)L\ge-12\log t$. By $1-a\le11/12$, $L\ge-(144/11)\log t>50/9$ and $(1-a)(L-5/2)\ge-12\log t-55/24>11/4$. Since $k'=a(yP-k)$, $k_s\le k e^{as}$. Convexity of $e^{as}$ and $k e^{aL}=N$ give $x_s\ge x(1-s/L)$ for $0\le s\le L$. Also $D_s\le De^s$ since $z_s\le z e^s$. Thus
$$
 s-\log(y_s/y)=\int_0^s P_v\,dv\ge\int_0^s(1-v/L)e^{-v}\,dv>0.78
 \quad(5/2\le s\le L).
$$
The last step uses $1/L<9/50$ and $e^{5/2}>12$. Splitting the integral in the bound on $k$ at $5/2$ yields
$$
 \frac{k}{ye^{(1-a)L}}\le
 e^{-.78}+(1-e^{-.78})e^{-(1-a)(L-5/2)}
 <.46+.54\cdot.064<1/2 .
$$
Consequently in the lower sector
$$
 \delta k^{12}\le t^{12}N^{11},\qquad
 r\ge c_0 t^{-12/11},\qquad
 (\delta,c_0)=
 \begin{cases}(2,106/100),&t\le13/20,\\(1,1),&t>13/20,\end{cases} \tag{2}
$$
since $k\ge1$ and $(106/100)^{11}<2$. Here $\delta$ denotes only this numerical factor.

## 3. The sector $D\le x<1$

If $y=1$, then $D<1$ and $z<1$. The first term in (1) is at most $X(1-D)\le(1-D)^2$, $R/m\ge(1-D)^2$ by [SECANT (4)](SECANT.md#2-bounds-for-the-two-unchanged-terms), and $g=F(1)/12<1$. For $y<1$ we verify $g<1$ below, so this same argument handles $z\ge1$ and $z\le y$.
Suppose $y<z<1$. Write $A_0=M_{u_-}$, $K=3(1+u_-^2/36)$. We claim
$$
 R/m\ge\min(1,A_0/K)(1-\sqrt D)^2. \tag{3}
$$
By logarithmic differentiation $(1-z^\gamma)/(1-y^\gamma)$ increases with $\gamma$. For $\sigma=u_-/12>0$ we therefore have
$$
 (1-z^\gamma)/m(y)\ge A_0(1-z^\sigma)/(12\sigma).
$$
With $v=(1-\sqrt z)/(1+\sqrt z)$ and $c_*=4\sigma/(1+4\sigma^2)$ we have $1-z^\sigma\ge c_*v$. Indeed $-4\sigma\operatorname{atanh}v\le\log(1-c_*v)$ by differentiation since
$4\sigma(1-c_*v)-c_*(1-v^2)=c_*(v-2\sigma)^2$.
This yields $(1-z^\gamma)/m(y)\ge A_0v/K$, including $u_-=0$ by a limit as $\sigma\downarrow0$. Since $D\ge y$ and $D_1\ge z$,
$$
 R/m\ge(1-q)(1-D)+q(A_0/K)(1-\sqrt{D_1})^2.
$$
After extracting $\min(1,A_0/K)$ the difference for coefficients one is $\sqrt D(1-\sqrt q)(2-\sqrt D(1+\sqrt q))\ge0$. This proves (3).

Use $B\ge(1-\lambda XT/(aJ))_+$, $0<C\le\lambda(1-g)/J$ and
$$
 H=B X+\frac{B^2 x}{B+C}.
$$
Then $BX(x-D)/x-CDQ\le H(1-\sqrt D)^2$ since the difference is $(Bx-(B+CX)\sqrt D)^2/[x(B+C)]$. We choose $0\le B\le1$, giving $H<1$. With $B=1$ and the actual $C=\lambda(1-g)/J$, we have $H=1/[g+(1-g)r]<1$.

**Small tail in every row.** All rows have $c(1/5)\le2.77$. If $s=t^{1/4}\le1/4$, the inequality $-\log(s^2)\le(1-s^2)/s$ gives $M_0\ge s(1+s^2)(\sum_{i=0}^{11}t^i)/2$. Thus $g\le F/M_0\le5.54s^3<.09$. Use $B=1$ and the actual $C$. Since $X<t$ and $1/\lambda\le(256/255)t$, $H\le X+1/C<3t$, whence $12H<36s^4<2s\le4M_0$. Apply (3) with the admissible lower exponent zero in every band, giving $K=3$.

**First ratio row of each band.** For $1/256\le t\le1$ the scalar certificate gives
$$
 A_0> F+(K-F)_+\,t^{12/11}/c_0. \tag{4}
$$
Thus $g\le F/A_0<1$ and, with $B=1$ and the actual $C$, (2) yields
$$
 A_0/H\ge F+(A_0-F)r>K.
$$
The sign follows by (3).

**Remaining ratio rows.** Put $n=\Pi_{u_+}(t)$. Keep both favorable terms in the derivative of the weight, refining the first estimate of [RATIO_TWENTY §3](RATIO_TWENTY.md). We have $12T\ge \min(n,\eta)I_1+(\eta-n)_+(I_1-I_2)$. Jensen with densities $2v$ and $3v^2$, whose means are $2/3$ and $3/4$, gives
$$
 I_1\ge\frac{xJ}{2(1-2X/3)(1+2h/3)},\qquad
 I_1-I_2\ge\frac{xJh}{3(1-3X/4)(1+3h/4)^2}.
$$
Indeed the respective integrands after removing the densities and positive constants are log-convex. For $u\le\lambda X$ nonnegative, using $1/(12a)\ge11/12$ gives
$$
 \frac{\lambda XT}{aJ}\ge
 \frac{11}{24}\min(n,\eta)\frac{x}{1-2X/3}\frac{u}{1+2ug/3}
 +\frac{11}{36}(\eta-n)_+\frac{x}{1-3X/4}
 \,g\left(\frac{u}{1+3ug/4}\right)^2 .
$$
The factors in $u$ increase. The last factor including $g$ has its minimum in $g$ at an endpoint by differentiation. The checker takes $B$ as the positive part of one minus a lower bound on the displayed sum and $C$ as a positive lower bound on $(1-g)/(1/\lambda+Xg)$. For $1/256\le t\le1$ it verifies $g<1$ and $KH<A_0$. Together with $H<1$, this gives the strict sign by (1) and (3).

## 4. The sector $D>x$ and $x<1$

With $\rho=1-x/D\in(0,1)$, (1) gives
$$
 \frac{\mathcal V'}{\lambda H_* Q}
 =(1-\rho)g(1-y)+\rho\left(T/a-\frac1{\lambda X}\right)-1
 -\frac RD\frac{F}{12\gamma}\frac{x}{wX} .
$$
For $t\le1/5$ on the constant piece, $\eta=1$, $12\ell\le\Pi_0\le1/\log5<1$, so $T/a\le12T\le I_1\le1$. Also $g(1-y)\le-c(t)t\log t\le2.77\sqrt t(1-t)<1$. The last inequality uses that $\sqrt t(1-t)$ increases up to $1/5$ and $2.77^2\cdot16<125$. This proves the strict sign.

For $t\ge1/5$, insert upper bounds $\bar G<1$ for $G=FW_{u_-}(t)(1-t^{12})$ and $\bar A$ for
$$
 T/a-1/(\lambda X)\le \eta(I_1-I_2)+12\ell I_2-
 \max\left(g_-\,\frac{1-w}{w},\frac{1}{\lambda_{\max}X}\right)
$$
where $g_-$ is $FW_{u_+}$ and the second argument is zero on unbounded bands. This uses $12a\ge1$ and $g(1-w)/w=1/(\lambda X)$. If $\bar A\le1$, the sign is strict. Otherwise set $C=\bar A-\bar G>0$ and take $0<E\le F/(12wX)$. Since $D\le D_1$ and $R/D$ is the sum of two nonnegative terms,
$$
 \frac C D + \frac{F}{12wX\gamma}\frac RD
 \ge C v+E(1-v)(-\log v)\quad\text{if }v=1/D_1<1 .
$$
Here $z\ge D_1$ if $v<1$, and $(z^\gamma-1)/\gamma\ge\log z$. For $v\ge1$ the left side is at least $C$.

Exactly as in [RATIO_TWENTY §4](RATIO_TWENTY.md), define
$$
 \Phi(C,E)=\min_{0\le v\le1}\left(Cv+\frac{2E(1-v)^2}{1+v}\right)
 =\begin{cases}
 2E&C\ge6E,\\
 \sqrt{32E(C+2E)}-C-8E&C<6E ,
 \end{cases}
$$
$$
 \Psi(C,E)=[\Phi(81C-10E,81E)+6E]/81\quad(81C>10E).
$$
The first uses $-\log v\ge2(1-v)/(1+v)$. The second retains the cubic term with $(2/3)(1-v)^4/(1+v)^3\ge(6-10v)/81$. Both are at most $C$ by evaluating their minimands at one. The checker verifies $\bar A-1<x\Phi(C,E)$ or $\bar A-1<x\Psi(C,E)$, sufficient for strict decrease.

## 5. Exact finite checks

Run `python3 -I -B low_twelfth.py` to reproduce [the output](low_twelfth.txt). The [program](low_twelfth.py) uses exact fractions and directed integer arithmetic with scale $10^{14}$. It starts with closed boxes including the adjacent endpoints of every affine piece. Each bisection covers both faces at the shared endpoint. It checks the total area or volume and fails on unresolved boxes at the limits.

* For logarithms the program uses a separate grid of scale $10^{33}$. Reduce $-\log r$ to $j\log 2+2\operatorname{atanh}v$ with $m=2^jr\in[1/2,1]$, $v=(1-m)/(1+m)$. Floor the first 40 terms and add 40 units plus the rounded-up tail $2v^{81}/[81(1-v^2)]$ for an upper bound. Use $v=1/3$ for $\log2$. Positive exponential lower bounds in Section 2 come from degree-19 Taylor sums.
* For the band endpoints $u=k/50$ with $k=15,27,39,51,75$ and $t=T/S<1$, $S=10^{14}$, enclose $t^u$ between successive multiples of $1/S^3$. Indeed $(S^3t^u)^{50}=T^k S^{150-k}$, checked by integer bisection and exact powers. Apply the formulas for $W_u,\Pi_u,W_u(t)(1-t^{12})$ rounding outward. The cases $k=0$, $k=600$ and $t=1$ use logarithms or the explicit endpoint formulas.
* In the lower check use $1/256\le t\le1$, $0\le X\le1$. Bound $A_0,n$ by their respective endpoints in $t$. In (4) take upper $F,t$ because $F+(K-F)_+s$ increases in both $F$ and $s$ for $0\le s\le1$. Take $c_0=1$ if the interval extends above $13/20$. Clear the fractional power by taking eleventh powers after testing $A_0>F$.
* In the lower checks outside the first ratio row of each band, at lower $X$ and upper $t=t_u$, test (2) with $\delta=1$ if the interval extends above $13/20$. For $0<X<11/12$ the minimum of $(1+\lambda X)^{12}/(1+\lambda)^{11}$ over all positive ratios is $12^{12}(1-X)X^{11}/11^{11}$ at $\lambda=11/X-12$. If the stationary point lies outside the band the nearer endpoint supplies the minimum there. This expression at fixed ratio increases in $X$. Also $k/N\le t_u/c_0=Z$, so $X<Z$ and $1/\lambda\le(Z-X)/(1-Z)$ when $Z<1$. Combine with the lower band endpoint to bound $1/\lambda$ above by $q_0$. Use $X_{\min}/q_0$ for $u$ and clip the upper $X$ by $Z$. Both ratios $x/(1-\alpha X)$ decrease with $X$ here. Use lower $\eta$ and the appropriate endpoints of $n$, and bound $g$ by separate endpoints in $FW_{u_+},FW_{u_-}$. Then $H=B(B+CX)/(B+C)$ increases in $B,X$ and decreases in $C$.
* For the upper check use $1/5\le t\le1$, $0\le X,w\le1$. Clip $w$ by the endpoints of $h=\lambda Xg$ through $w=h/(1+h)$ and use $X<t$. With $u=\lambda X$, the restriction from Section 2 becomes
$$
 X^{11}(1+u)^{12}/(X+u)^{11}\le t^{12}.
$$
  The left side increases in $X$ and is nondecreasing in $u$ when $12X+u\ge11$. In this last range, checked at the lower endpoints, one may test the restriction using lower $X$, lower $u$ from $w/[(1-w)g]$ and upper $t$. All exclusions use necessary conditions.
* Bound $G$ by upper $F$ times upper $W_{u_-}(t)(1-t^{12})$, the latter at lower $t$. Use upper $\eta$ and upper $12\ell$ from $\Pi_{u_-}$ at upper $t$ before expanding the nonnegative terms in $I_1-I_2$ and $I_2$. Use upper $I_1$, then upper or lower $I_2$ according to the resulting coefficient. With $u=1-w$, $k_*=1-xu$, $L_*(v)=-\log v/(1-v)$, partial fractions and the substitution $v\mapsto Jv/(1+hv)$ for $I_2$ give
$$
 I_1=\frac{x}{k_*}(L_*(x)-uL_*(u)),\qquad
 I_2=\frac{xu}{k_*}(L_*(xu)-1).
$$
  Both decrease with $X$. In $w$ the first increases and the second decreases, the latter by $I_2=\int_0^1 xu v/(1-k_*v)\,dv$. Use $L_*(1)=1$, $0L_*(0)=0$, $I_1=I_2=1/2$ when $k_*=0$ and $I_2=0$ if $xu=0$. The $I_1$ upper endpoint always has $x>0$. Both integrals lie in $[0,1]$.
* For the subtracted maximum in $\bar A$ use lower $g_-$, upper $w,X$. For $E$ use lower $F$ and upper $w,X$ before applying either test. Use lower $x$ and square the positive interior radical comparison after moving the other terms to the opposite side.

| Band | Lower leaves | Upper leaves |
|---:|---:|---:|
| 0 | 1,556 | 61,426 |
| 1 | 773 | 121,147 |
| 2 | 886 | 78,735 |
| 3 | 504 | 60,534 |
| 4 | 327 | 34,229 |
| 5 | 191 | 11,781 |
| Total | 4,237 | 367,852 |

The check covers $t=1$ from below. A continuous extension of $F$ above one may have its own right derivative there. The present lemma supplies only the $x<1$, $y\le1$ part of the stability argument.
