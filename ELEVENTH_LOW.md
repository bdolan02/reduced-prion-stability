# The side $x<1$, $0<y\le1$ at rate one eleventh

**Lemma.** Use the normalized autonomous ODE and compact positive omega-limit set of [the ratio-twenty theorem](RATIO_TWENTY.md). Suppose
$$
 1/11\le a\le1/10,\qquad \lambda=a/b>0,\qquad
 0<\beta<1,\quad 0<\gamma<d=1-p\le1.
$$
On complete trajectories in this set the energy below has strictly negative derivative on the smooth pieces when $0<x<1$, $0<y\le1$. This includes the left-hand formula at $y=1$. Every coefficient has $F(1)=4$.

## 1. Profiles and identities

Write $t=y^{1/11}$. Choose a row once for the given parameters, using either applicable row on a boundary.

| Row | Exponent | Ratio $\lambda$ |
|---:|:---|:---|
| 0 | $0<\gamma\le1/11$ | $(0,6]$ |
| 1 | $0<\gamma\le1/11$ | $[6,16]$ |
| 2 | $0<\gamma\le1/11$ | $[16,40]$ |
| 3 | $0<\gamma\le1/11$ | $[40,\infty)$ |
| 4 | $\gamma\ge1/11$ | $(0,\infty)$ |

Set $F(t)=t c(t)$. The rows of the following array give $1000c(t)$ at $t=4/20,5/20,\ldots,20/20$. Interpolate **$c$** linearly and continue it constantly below $1/5$.

```
0   400 400 400 400 400 400 720 1140 1560 1960 2330 2670 3000 3300 3575 3812 4000
1   650 650 700 990 1290 1610 1910 2190 2460 2703 2930 3142 3340 3530 3705 3865 4000
2   1000 1250 1490 1750 1990 2200 2390 2570 2740 2900 3060 3215 3370 3530 3690 3850 4000
3   2160 2320 2460 2540 2600 2656 2716 2784 2866 2963 3073 3194 3330 3482 3650 3825 4000
4   1740 1850 1980 2110 2245 2380 2512 2645 2777 2910 3042 3176 3320 3475 3640 3815 4000
```

Use $m=(y^\gamma-1)/(y-1)$, $m(1)=\gamma$, $M=\sum_{i=0}^{10}t^i$, $M_0=(1-y)/(-\log t)=\int_0^{11}t^u\,du$, $M_0(1)=11$, $n=tM'/M$, $\ell=-ym'/m$, $\eta=tF'/F$. Each one-sided $\eta=1+tc'/c$ is at least one and monotone within each segment. Use $g=Fm/(11\gamma)$. Recall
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
Put $h=\lambda Xg$, $J=1+h$, $w=h/J$, $H_*=m/J$. As there, $yg'/g=\eta/11-\ell$ gives
$$
 I_j=J\int_0^1\frac{xv}{(1-Xv)(1+hv)^j}\,dv,\qquad
 11T=\frac{-11yU_y}{QH_*}=\eta(I_1-I_2)+11\ell I_2\ge0.
$$
The exact derivative is
$$
 \frac{D\mathcal V'}m=
 \left(1-\frac{\lambda XT}{aJ}\right)\frac{X(x-D)}x
 -\frac{\lambda(1-g)}J DQ-\frac{\lambda X^2gy}J-\frac Rm. \tag{1}
$$
The formulas agree in energy at the joins. Both one-sided sign estimates apply there, and $y'=0$ almost everywhere on a level set of $y$. This suffices for integration along trajectories of the locally Lipschitz energy.

The following bounds include the limits at $t=1$.

| Rows | Range of $11\ell$ | Range of $g$ | Upper $G$ for $g(1-y)$ |
|---|---|---|---|
| 0–3 | $[n,n+1/2]$ | $[F/M,F/M_0]$ | $-F\log t$ |
| 4 | $[0,n]$ | $[F/11,F/M]$ | $F(1-t)$ |

Indeed $m/\gamma$ and $\ell$ decrease with $\gamma$ by the secant comparison and $e^u\ge1+u$, respectively. At $\gamma=1/11$, $m=1/M$ and $11\ell=n$. At zero by a limit, $11\ell=n+t/(t-1)-1/\log t\le n+1/2$ since $-\log t\ge2(1-t)/(1+t)$. At $\gamma=1$ the two values $m/\gamma,\ell$ are $1,0$. The mean index $n$ increases with $t$ by the variance identity.

## 2. History

Put $N=1+\lambda$, $k=1+\lambda X$, $r=N/k$ and $L=(\log r)/a$. Write $y_s=y(\tau-s)$ at current time $\tau$ and likewise for other variables. On the compact limit set $k=ay+(1-a)f$ with $f$ the exponential average of $y$ at rate $a$. At a maximum of $f$ we have $f=y=k<N$. Splitting this average at $L$ and bounding its tail by $Ne^{-aL}=k$, as in [TEN_RATIO §2](TEN_RATIO.md#2-a-bound-from-the-past), gives
$$
 k\le y+(1-a)\int_0^L e^{-as}y_s\,ds\le ye^{(1-a)L}\le y r^{10}
$$
by $y_s\le ye^s$. Hence $k^{11}\le t^{11}N^{10}$, $X<k/N\le t^{11/10}\le t$, $1/\lambda\le t/(1-t)$ for $t<1$ and $X<10/11$ by strict concavity of $N^{10/11}$ at $N=1$.

**Improvement if $D\le x$ and $t\le31/50$.** Here $(1-a)L\ge-11\log t$, hence $L>50/9$ and $(1-a)(L-5/2)>11/4$. Since $k'=a(yP-k)$, $k_s\le k e^{as}$. Convexity of $e^{as}$ and $k e^{aL}=N$ give $x_s\ge x(1-s/L)$ for $0\le s\le L$. Also $D_s\le De^s$ since $z_s\le z e^s$. Thus
$$
 s-\log(y_s/y)=\int_0^s P_v\,dv\ge\int_0^s(1-v/L)e^{-v}\,dv>0.78
 \quad(5/2\le s\le L).
$$
The last step uses $e^{5/2}>12$. Splitting the integral in the bound on $k$ at $5/2$ yields
$$
 \frac{k}{ye^{(1-a)L}}\le
 e^{-.78}+(1-e^{-.78})e^{-(1-a)(L-5/2)}
 <.46+.54\cdot.064<1/2 .
$$
Consequently in the lower sector
$$
 \delta k^{11}\le t^{11}N^{10},\qquad
 r\ge c_0 t^{-11/10},\qquad
 (\delta,c_0)=
 \begin{cases}(2,107/100),&t\le31/50,\\(1,1),&t>31/50,\end{cases} \tag{2}
$$
since $(107/100)^{10}<2$. Here $\delta$ denotes only this numerical factor.

## 3. The sector $D\le x<1$

If $y=1$, then $D<1$ and $z<1$. The first term in (1) is at most $X(1-D)\le(1-D)^2$, $R/m\ge(1-D)^2$ by [SECANT (4)](SECANT.md#2-bounds-for-the-two-unchanged-terms), and $g=4/11<1$. For $y<1$ we verify $g<1$ below, so this same argument handles $z\ge1$ and $z\le y$. For $y<z<1$, SECANT (4) gives
$$
 R/m\ge(1-D)(-\log D) M_0/11\ge(4M_0/11)(1-\sqrt D)^2 . \tag{3}
$$
Use $B\ge(1-\lambda XT/(aJ))_+$, $0<C\le\lambda(1-g)/J$ and
$$
 H=B X+\frac{B^2 x}{B+C}.
$$
Then $BX(x-D)/x-CDQ\le H(1-\sqrt D)^2$ since the difference is $(Bx-(B+CX)\sqrt D)^2/[x(B+C)]$. With $B=1$ and the actual $C=\lambda(1-g)/J$, we have $H=1/[g+(1-g)r]<1$.

**Small tail in every row.** If $s=t^{1/4}\le1/4$, $M_0\ge s(1+s^2)M/2$ by $-\log(s^2)\le(1-s^2)/s$, so $g\le F/M_0\le4.4s^3<.07$. Use $B=1$ and the actual $C$. Since $X<t$ and $1/\lambda\le(256/255)t$, $H\le X+1/C<3t$, whence $11H<33s^4<2s\le4M_0$.

**Rows 0 and 4.** For $1/256\le t\le1$ the scalar certificate gives
$$
 A_0> F+(K-F)_+\,t^{11/10}/c_0,\qquad
 (A_0,K)=
 \begin{cases}
 (M_0,11/4)&\text{row 0},\\
 (M,125/44)&\text{row 4}.
 \end{cases} \tag{4}
$$
Thus $g\le F/A_0<1$ and, with $B=1$ and the actual $C$,
$$
 A_0/H\ge F+(A_0-F)r>K.
$$
For row 0 this proves the sign by (3). For row 4 use that $(1-z^\gamma)/(1-y^\gamma)$ increases with $\gamma$ when $y<z<1$ by logarithmic differentiation. Thus $(1-z^\gamma)/m(y)\ge M(1-z^{1/11})$. With $u=(1-\sqrt z)/(1+\sqrt z)$ and $c_*=44/125$,
$$
 1-z^{1/11}\ge c_*u .
$$
Indeed $-(4/11)\operatorname{atanh}u\le\log(1-c_*u)$ by differentiation, as $4(1-c_*u)/11-c_*(1-u^2)=c_*(u-2/11)^2$. Since $D_1\ge z$, this proves
$$
 R/m\ge(1-q)(1-D)+q c_*M(1-\sqrt{D_1})^2
 \ge\min(1,c_*M)(1-\sqrt D)^2 .
$$
For the last inequality use $0<q\le1$ and $D=qD_1$. With coefficient one the difference is $\sqrt D(1-\sqrt q)(2-\sqrt D(1+\sqrt q))\ge0$. Since $H<\min(1,c_*M)$, the decrease is strict.

**Rows 1–3.** Keep both favorable terms as in [UNIFORM_TENTH §4](UNIFORM_TENTH.md). We have $11T\ge \min(n,\eta)I_1+(\eta-n)_+(I_1-I_2)$. Jensen with densities $2v$ and $3v^2$, whose means are $2/3$ and $3/4$, gives
$$
 I_1\ge\frac{xJ}{2(1-2X/3)(1+2h/3)},\qquad
 I_1-I_2\ge\frac{xJh}{3(1-3X/4)(1+3h/4)^2}.
$$
Indeed the respective integrands after removing the densities and positive constants are log-convex. For $u\le\lambda X$ nonnegative, using $1/(11a)\ge10/11$ gives
$$
 \frac{\lambda XT}{aJ}\ge
 \frac5{11}\min(n,\eta)\frac{x}{1-2X/3}\frac{u}{1+2ug/3}
 +\frac{10}{33}(\eta-n)_+\frac{x}{1-3X/4}
 \,g\left(\frac{u}{1+3ug/4}\right)^2 .
$$
The factors in $u$ increase. The last factor including $g$ has its minimum in $g$ at an endpoint by differentiation. The checker takes $B$ as the positive part of one minus a lower bound on the displayed sum and $C$ as a positive lower bound on $(1-g)/(1/\lambda+Xg)$. It verifies $g<1$ and $11H<4M_0$.

## 4. The sector $D>x$ and $x<1$

With $\rho=1-x/D\in(0,1)$, (1) gives
$$
 \frac{\mathcal V'}{\lambda H_* Q}
 =(1-\rho)g(1-y)+\rho\left(T/a-\frac1{\lambda X}\right)-1
 -\frac RD\frac{F}{11\gamma}\frac{x}{wX} .
$$
For $t\le1/5$ on the constant piece, $\eta=1$, $11\ell\le t/(1-t)+1/2<1$, so $T/a\le11T\le I_1\le1$. Also $g(1-y)\le-c(t)t\log t\le2.2\sqrt t(1-t)<1$. This proves the strict sign.

For $t\ge1/5$, insert upper bounds $\bar G<1$ for $G$ in the table and $\bar A$ for
$$
 T/a-1/(\lambda X)\le \eta(I_1-I_2)+11\ell I_2-
 \max\left(g_-\,\frac{1-w}{w},\frac{1}{\lambda_{\max}X}\right)
$$
where $g_-$ is the lower endpoint for $g$ in the table and the second argument is zero on unbounded bands. This uses $11a\ge1$ and $g(1-w)/w=1/(\lambda X)$. If $\bar A\le1$, the sign is strict. Otherwise set $C=\bar A-\bar G>0$ and take $0<E\le F/(11wX)$. Since $D\le D_1$ and $R/D$ is the sum of two nonnegative terms,
$$
 \frac C D + \frac{F}{11wX\gamma}\frac RD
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
The first uses $-\log v\ge2(1-v)/(1+v)$, the second retains the cubic term with $(2/3)(1-v)^4/(1+v)^3\ge(6-10v)/81$. Both are at most $C$ by evaluating their minimands at one. The checker verifies $\bar A-1<x\Phi(C,E)$ or $\bar A-1<x\Psi(C,E)$, sufficient for strict decrease.

## 5. Exact finite checks

Run `python3 -I -B eleventh_low.py` to reproduce [the output](eleventh_low.txt). The [program](eleventh_low.py) uses exact fractions and directed integer arithmetic with scale $10^{14}$. It starts with closed boxes including the adjacent endpoints of every affine piece. Each bisection covers both faces at the shared endpoint. It checks the total area or volume and fails on unresolved boxes at the limits.

* For logarithms the program uses the method of the [UNIFORM_TENTH replay](UNIFORM_TENTH.md) with logarithm scale $10^{33}$. Reduce $-\log r$ to $j\log 2+2\operatorname{atanh}v$ with $m=2^jr\in[1/2,1]$, $v=(1-m)/(1+m)$. Floor the first 40 terms and add 40 units plus the rounded-up tail $2v^{81}/[81(1-v^2)]$ for an upper bound. Use $v=1/3$ for $\log2$. Positive exponential lower bounds in Section 2 come from degree-19 Taylor sums.
* In the lower check use $1/256\le t\le1$, $0\le X\le1$. Use lower $t$ for $M_0,M,n$ when bounding them below and upper $t$ for upper bounds, since all three increase. In (4) take upper $F,t$ because $F+(K-F)_+s$ increases in both $F$ and $s$ for $0\le s\le1$. Take $c_0=1$ if the interval extends above $31/50$. Clear the fractional power by raising to the tenth power after testing $A_0>F$.
* In lower rows 1–3, at lower $X$ and upper $t=t_u$, test (2) with $\delta=1$ if the interval extends above $31/50$. For $0<X<10/11$ the minimum of $(1+\lambda X)^{11}/(1+\lambda)^{10}$ over all positive ratios is $11^{11}(1-X)X^{10}/10^{10}$ at $\lambda=10/X-11$. If the stationary point lies outside the band the nearer endpoint supplies the minimum there. This expression at fixed ratio increases in $X$. Also $k/N\le t_u/c_0=Z$, so $X<Z$ and $1/\lambda\le(Z-X)/(1-Z)$ when $Z<1$. Combine with the lower band endpoint to bound $1/\lambda$ above by $q_0$. Use $X_{\min}/q_0$ for $u$ and clip the upper $X$ by $Z$. Both ratios $x/(1-\alpha X)$ decrease with $X$ here. Use lower $\eta$ and the appropriate endpoints of $n$, and bound $g$ by separate endpoints in $F/M,F/M_0$. Then $H=B(B+CX)/(B+C)$ increases in $B,X$ and decreases in $C$.
* For the upper check use $1/5\le t\le1$, $0\le X,w\le1$. Clip $w$ by the endpoints of $h=\lambda Xg$ through $w=h/(1+h)$ and use $X<t$. With $u=\lambda X$, the restriction from Section 2 becomes
$$
 X^{10}(1+u)^{11}/(X+u)^{10}\le t^{11}.
$$
  The left side increases in $X$ and is nondecreasing in $u$ when $11X+u\ge10$. In this last range, checked at the lower endpoints, one may test the restriction using lower $X$, lower $u$ from $w/[(1-w)g]$ and upper $t$. All exclusions use necessary conditions.
* Upper rows 0–3 bound $G$ by the upper $c$ times a tangent upper bound for $-t\log t$ at the right endpoint. In row 4 take upper $F$ and upper $1-t$. Use upper $\eta$ and upper $11\ell$ before expanding the nonnegative terms in $I_1-I_2$ and $I_2$. Use upper $I_1$, then upper or lower $I_2$ according to the resulting coefficient. With $u=1-w$, $k_*=1-xu$, $L_*(v)=-\log v/(1-v)$, the integral identities of [UNIFORM_TENTH](UNIFORM_TENTH.md) give
$$
 I_1=\frac{x}{k_*}(L_*(x)-uL_*(u)),\qquad
 I_2=\frac{xu}{k_*}(L_*(xu)-1).
$$
  Both decrease with $X$. In $w$ the first increases and the second decreases, the latter by $I_2=\int_0^1 xu v/(1-k_*v)\,dv$. Use $L_*(1)=1$, $0L_*(0)=0$, $I_1=I_2=1/2$ when $k_*=0$ and $I_2=0$ if $xu=0$. The $I_1$ upper endpoint always has $x>0$. Both integrals lie in $[0,1]$.
* For the subtracted maximum in $\bar A$ use lower $g_-$, upper $w,X$. For $E$ use lower $F$ and upper $w,X$ before applying either test. Use lower $x$ and square the positive interior radical comparison after moving the other terms to the opposite side.

| Row | Lower leaves | Upper leaves |
|---:|---:|---:|
| 0 | 73 | 2,704 |
| 1 | 265 | 5,121 |
| 2 | 121 | 8,723 |
| 3 | 1,503 | 30,974 |
| 4 | 27 | 7,751 |
| Total | 1,989 | 55,273 |

The check covers $t=1$ from below. A continuous extension of $F$ above one may have its own right derivative there. The additional line of output for $t\ge3$ is used in the [main proof](ELEVENTH.md).
