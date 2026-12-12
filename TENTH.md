# Global stability when both rates are at least one tenth

**Theorem.** In the [autonomous moment equations](NOTE.md) with $R_0>1$, assume just the following two bounds in addition to the model's usual parameter hypotheses.
$$
 \frac{\delta}{\mu}\ge\frac1{10},\qquad \gamma\ge\frac1{10}.
$$
The endemic equilibrium is Lyapunov stable and attracts every positive forward solution. This includes every $p\ge0$, every $b=Q_\ast/V_\ast>0$ and every admissible saturation $0\le\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)<1$. In particular neither $b$ nor $\beta$ needs to stay away from its endpoints.

This removes the saturation restriction in the first row of [the previous result](REGIONS.md). Together with [the subsequent one-eighth theorem](EIGHTH.md), the remaining cases must have $a=\delta/\mu<1/8$ and $\min(a,\gamma)<1/10$. The results give sufficient conditions. The unrestricted problem remains open.

## 1. Two changes to the weight argument

We use the normalization, positive compactness and local stability in [SECANT, Section 1](SECANT.md#1-normalization-and-the-history-bound). By the earlier cases we may assume
$$
 1/10\le a<1,\qquad 1/10\le\gamma<1-p,\qquad p\ge0,\quad 0<\beta<1 .
$$
The rate bound $a\ge2/7$ in SECANT and its extra bound on $\gamma$ are not needed in this proof. Recall $D=1-\beta+\beta y^p z^{1-p}$, $D_1=1-\beta+\beta z^{1-p}$ and
$$
 m(y)=(y^\gamma-1)/(y-1),\quad m(1)=\gamma,\quad
 \frac RD=\left(\frac1{D_1}-\frac1D\right)(y^\gamma-1)
 +\left(1-\frac1{D_1}\right)(z^\gamma-1).
$$
Write $\lambda=a/b$, $t=y^{1/10}$, $M(t)=\sum_{i=0}^9t^i$. When $x<1$ put $X=1-x$, $Q=X^2/x$ and use the energy of [CURVED, Section 1](CURVED.md) with
$$
 c(t)=\begin{cases}
 14/5,& t\le1/2,\\
 9/5+2t,&1/2\le t\le1,\\
 19/5,& t\ge1,
 \end{cases}
 \qquad g(y)=\frac{c(t)t m(y)}{10\gamma}.
$$
The added term is $U/b$ with $U=\int_0^X s m(y)/[(1-s)(1+\lambda s g)]\,ds$. Above $x=1$ the energy and strict decrease are unchanged from SECANT. The function is locally Lipschitz. At $t=1/2,1$ the values agree, and $y'=0$ almost everywhere on each of these level sets.

Set $h=\lambda Xg$, $w=h/(1+h)$, $H_\ast=m(y)/(1+h)$ and $\ell=-ym'(y)/m(y)$. On a smooth piece let $\eta=1+t c'(t)/c(t)$. As in [CURVED (1)–(2)](CURVED.md),
$$
\begin{aligned}
 g&\le c(t)t/M(t)\quad(t\le1),\qquad
 g\ge g_0(t)=\begin{cases} c(t)t/10,&t\le1,\\ c(t)t/M(t),&t\ge1,\end{cases}\\
 T&=\frac{-y U_y}{QH_\ast},\qquad
 10T=\eta I_1+(10\ell-\eta)I_2,\qquad
 I_n=(1+h)\int_0^1\frac{xv}{(1-Xv)(1+hv)^n}\,dv .
\end{aligned} \tag{1}
$$
Indeed $yg'/g=\eta/10-\ell$. The two integral coefficients can also be written as $\eta(I_1-I_2)+10\ell I_2\ge0$. We have $10\ell\le t M'(t)/M(t)$ by CURVED. The first change is using this variable $c$ so $g$ is smaller at low $t$. The second is retaining the dependence on $1/D_1$ in the logarithm in Section 3.

## 2. The lower sector $D\le x<1$

The [scalar checker](tenth.py) proves the following two inequalities for $0<t\le1$, $0\le u\le1$, with $K=259/100$.
$$
 \frac{M(u)}{(1+u^5)^2}<K<
 c(t)t+(M(t)-c(t)t)t^{-10/9},\qquad M(t)>c(t)t. \tag{2}
$$
For each of 4,096 closed subintervals $[l,v]$ of equal length, use $M(v)$ and $(1+l^5)^2$ for the left comparison. For the right put $d=M(l)-c(v)v$. The tests are $d>0$ and
$$
 d^9>(K-c(l)l)^9 v^{10}.
$$
The ninth power preserves order also for a negative right side. This covers the first interval down to every positive $t$. In particular $g<1$ when $y\le1$.

As in [REGIONS, Section 1](REGIONS.md), $T\ge0$ and $g\le1$ for $y\le1$ leave only $y<z<1$ to consider in this sector. In that case
$$
 \frac{DV'}{m(y)}\le X(1-D)-R/m(y)-C_0 DQ,\qquad
 C_0=\frac{1+\lambda-\lambda xg}{1+\lambda Xg}.
$$
Completing the square bounds $X(1-D)-C_0 DQ$ by $H(1-\sqrt D)^2$ with
$$
 H=X+x/C_0=\frac{k}{1+\lambda-\lambda xg}\le1,\qquad k=1+\lambda X .
$$

**A sharper history bound.** On complete trajectories in the compact positive omega-limit set, $k=ay+(1-a)f$, where $f$ is the exponential average of $y$ with rate $a$. At a maximum of $f$ one has $f=y=k\le1+\lambda$ by $f'=a(y-f)$. Hence $f\le1+\lambda$ throughout this set. For $L=\log((1+\lambda)/y)>0$, split the average at lag $L$. The past value at lag $s$ is at most $y\exp s$ since $(\log y)'>-1$. Bound the tail using $f$ itself at lag $L$. This gives
$$
 f\le ay\frac{\exp((1-a)L)-1}{1-a}+(1+\lambda)\exp(-aL),\qquad
 k\le y^a(1+\lambda)^{1-a}.
$$
Thus $r_0=(1+\lambda)/k\ge((1+\lambda)/y)^a\ge(r_0/y)^a$ since $k\ge1$. In particular $r_0\ge y^{-a/(1-a)}\ge t^{-10/9}$. Equations (1) and (2) imply
$$
 \frac{M(t)}{H}= M(t)[g+(1-g)r_0]
 \ge c(t)t+(M(t)-c(t)t)t^{-10/9}>K .
$$

Set $u=z^{1/10}$. As in [CURVED, Section 2](CURVED.md), $(1-z^\gamma)/m(y)\ge(1-u)M(t)$. Since $D_1\ge z$,
$$
 \frac{1-\sqrt{D_1}}{1+\sqrt{D_1}}\le
 \frac{1-u^{10}}{(1+u^5)^2}<K(1-u).
$$
Consequently $(1-D_1)(1-z^\gamma)/m(y)>H(1-\sqrt{D_1})^2$. With $q=D/D_1\in(0,1]$, the exact expression for $R$ now gives
$$
 R/m(y)=(1-q)(1-y)+q(1-D_1)(1-z^\gamma)/m(y)
 >H[(1-q)(1-D)+q(1-\sqrt{D_1})^2]\ge H(1-\sqrt D)^2 .
$$
Here $y\le D$, and the final square comparison is [REGIONS, Section 3](REGIONS.md). This proves strict decrease.

## 3. The upper sector $D>x$, $x<1$

For $\rho=1-x/D\in(0,1)$ the exact derivative [CURVED (5)](CURVED.md) is
$$
 \frac{DV'}{\lambda H_\ast D Q}
 =(1-\rho)g(1-y)+\rho(T/a-g/h)-1
 -\frac RD\frac{g}{m(y)}\frac{x}{wX}.
$$
For $t<1/2$ use $T\le1/10$ from (1) since $\eta=1$, $10\ell\le1$ and $I_1\le1$. For $t\ge1/2$ set
$$
 A=\eta I_1+(tM'(t)/M(t)-\eta)_+ I_2-g_0(t)/h,\qquad
 G=c(t)t(1-t) .
$$
Then $T/a-g/h\le A$, $g(1-y)\le G$ and $G\le19/20<1$. This proves the sign for $A\le1$. When $A>1$ set
$$
 L=A-G,\quad B=\frac{c(t)t(t-1)}{wX},\quad
 C=L-(L-B)_+(1-t^{-10})_+,\quad E=\frac{c(t)t}{10wX}.
$$
Let $r=1/D_1$. Exactly as in the derivation of [CURVED (6)](CURVED.md), $L/D$ and the first term of $R/D$ give at least $Cr$ in the bracket subtracted from $A-1$ with factor $x$. For $r<1$, $z^{1-p}\ge D_1=1/r$. Therefore
$$
 \frac{z^\gamma-1}{\gamma}\ge\log z\ge-\log r\ge\frac{2(1-r)}{1+r}.
$$
The last comparison follows by differentiation. Using the second term of $R/D$ gives the upper bound
$$
 A-1-x F(C,E),\qquad
 F(C,E)=\min_{0\le r\le1}\left\{Cr+\frac{2E(1-r)^2}{1+r}\right\}.
$$
When $r\ge1$ we may drop the second term since $Cr\ge C\ge F$. The minimum increases in both arguments. With $v=1+r$ the objective becomes $(C+2E)v+8E/v-C-8E$, so
$$
 F(C,E)=\begin{cases}
 2E,&C\ge6E,\\
 \sqrt{32E(C+2E)}-C-8E,&C<6E .
 \end{cases}
$$
For $t\ge40$ and $A>1$, $A\le9\sqrt x$, $C\ge c(t)t(t-1)$ and $E\ge E_0=c(t)t/10$. Hence $F(C,E)\ge F(6E_0,E_0)=2E_0>81/4$, proving strict decrease.

For $1/2\le t\le40$ the [fraction checker](tenth.py) verifies $A\le1$ or $A-1<x F(C,E)$. It uses the monotonicities and integrated chords of [CURVED, Section 4](CURVED.md). In a box $[X,U]\times[t,T_1]\times[w,W]$ use the following endpoint choices.

* Bound $I_1$ above at $X,W$ and $I_2$ at $X,w$. For $T_1\le1$ use the upper endpoint of $\eta=1+2t/c(t)$ in the first term, its lower endpoint in the second, and the upper endpoint for $t M'/M$. Bound $g_0$ below at $t$ and $G$ above by $c(T_1)t(1-t)$. For $t\ge1$ use $\eta=1$, $g_0(T_1)$ and $G(t)$. The two boxes adjoining one use their own smooth extensions.
* As $\rho>0$, substitute the upper bound for $A$ in the derivative before applying the reduction. Bound $L$ below with the upper $G$. Bound $E$ below at $t,W,U$. For $t\ge1$ use those endpoints for $B$ as well, and use $T_1$ for the subtracted factor $(1-t^{-10})_+$. These substitutions give lower bounds on $C,E$. Use $1-U$ for $x$. In the interior-minimum case the positive square-root comparison can be squared exactly.
* The program uses fractions and checked dyadic upper bounds for square roots in the integrals. Unresolved boxes and disabled assertions stop the run. The [output](tenth.txt) of `python3 -I -B tenth.py` records 8,751 leaves with shared boundaries, in addition to the one-dimensional checks in Section 2.

A [separate integer implementation](tenth_integer.py) uses a fixed scale of $2^{52}$, rounds the radical down in the lower bound on $F$ and merges the chord weights at shared endpoints. The [integer output](tenth_integer.txt) of `python3 -I -B tenth_integer.py` matches all six band counts, with 1,111 direct, 1,527 endpoint and 6,113 interior comparisons. It uses the same mathematical reductions.

This completes the almost-everywhere sign proof for $x\ne1$. The minimum argument of [SECANT, Section 6](SECANT.md#6-conclusion-and-verification) yields convergence and Lyapunov stability. This is a computer-assisted mathematical proof for the autonomous equations. It has no Lean formalization.
