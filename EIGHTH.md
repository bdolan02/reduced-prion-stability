# A uniform rate bound of one eighth

**Theorem.** Consider [the autonomous moment equations](NOTE.md) with $R_0>1$. If
$$
 a=\delta/\mu\ge1/8 ,
$$
then the endemic equilibrium is Lyapunov stable and attracts every positive forward solution. This includes equality, **all** $\gamma>0$, $p\ge0$, $b=Q_\ast/V_\ast>0$ and $0\le\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)<1$.

This improves the uniform threshold in [SECANT](SECANT.md). Along with the [one-tenth theorem](TENTH.md), it confines any counterexample to $a<1/8$ with $\min(a,\gamma)<1/10$. These are necessary conditions for a counterexample. They do not establish one.

We use the proof of [TENTH](TENTH.md) with different estimates, given below. The main change is taking the limit of the power comparisons as the exponent tends to zero. The actual differential equation always has $\gamma>0$. The argument uses exact interval arithmetic for two scalar inequalities.

## 1. A weight uniform in the exponent

The earlier cases in [SECANT, Section 1](SECANT.md#1-normalization-and-the-history-bound) leave $1/8\le a<1$, $0<\gamma<1-p$, $p\ge0$ and $0<\beta<1$. Use the same normalized system and compact positive omega-limit set. Recall
$$
 t=y^{1/10},\quad M(t)=\sum_{i=0}^9t^i,\quad
 m(y)=\frac{y^\gamma-1}{y-1},\quad m(1)=\gamma,\quad \ell=-ym'(y)/m(y).
$$
Keep the energy of TENTH with the following continuous coefficient and its logarithmic derivative on each smooth piece.
$$
 c(t)=\begin{cases}
 5/4,& t\le2/5,\\
 37/100+(11/5)t,&2/5\le t\le1,\\
 257/100,&t\ge1,
 \end{cases}
 \qquad g(y)=\frac{c(t)t m(y)}{10\gamma},\qquad
 \eta=1+t c'(t)/c(t).
$$
For $x<1$ write $X=1-x$, $\lambda=a/b$, $h=\lambda Xg$ and $w=h/(1+h)$. As in [TENTH (1)](TENTH.md), the contribution from differentiating the weight satisfies
$$
 10T=\eta I_1+(10\ell-\eta)I_2\ge0,\qquad
 I_n=(1+h)\int_0^1\frac{x v}{(1-Xv)(1+hv)^n}\,dv.
$$
The same local Lipschitz and level-set argument applies to the two new joins.

Write $N(t)=t M'(t)/M(t)$. The following bound holds at every $t>0$.
$$
 10\ell\le P(t)=\min\left(10,N(t)+\max\left(\frac12,\frac{\sqrt t}{1+\sqrt t}\right)\right). \tag{1}
$$
Indeed $\ell\le1-\gamma$ by the integral formula for $m$. Also $\ell$ is decreasing in $\gamma$ by [CURVED, Section 1](CURVED.md). Its limit at zero, multiplied by ten, is
$$
 10\,\frac{t^{10}}{t^{10}-1}-\frac1{\log t}
 =N(t)+\frac t{t-1}-\frac1{\log t}.
$$
Below one use $-\log t\ge2(1-t)/(1+t)$, which bounds the last two terms together by $1/2$. Above one use $\log t\le(t-1)/\sqrt t$, which bounds them by $\sqrt t/(1+\sqrt t)$. The formula extends to one by continuity. Both logarithmic comparisons follow by differentiation.

## 2. The sector $D\le x<1$

For $y<1$ put $M_0=(1-y)/(-\log t)$. Since $-\log t\le(1-t)/\sqrt t$ and $1-y^\gamma\le-\gamma\log y$, we have
$$
 M_0\ge\sqrt t M(t),\qquad g\le c(t)t/M_0 .
$$
The [fraction checker](eighth.py) verifies
$$
 M(t)>c(t)\sqrt t+\left(5/2-c(t)t\right)_+ t^{13/14}\qquad(0\le t\le1), \tag{2}
$$
where $v_+=\max(0,v)$. On each of 8,192 equal closed intervals $[l,u]$, take $d=M(l)-c(u)\sqrt u$ using an upper bound on the square root, and set $e=(5/2-c(l)l)_+$. The tests $d>0$ and $d^{14}>e^{14}u^{13}$ give (2). In particular $g<1$ when $y<1$.

The derivative comparison in [TENTH, Section 2](TENTH.md) leaves only $y<z<1$. With $k=1+\lambda X$, the history argument there gives $k\le y^a(1+\lambda)^{1-a}$. Hence
$$
 r_0=(1+\lambda)/k\ge y^{-a/(1-a)}\ge t^{-10/7},\qquad
 H=\frac{k}{1+\lambda-\lambda xg}=\frac1{g+(1-g)r_0}\le1.
$$
It follows that
$$
 M_0/H\ge c(t)t+(M_0-c(t)t)t^{-10/7}
 \ge c(t)t+(M(t)-c(t)\sqrt t)t^{-13/14}>5/2.
$$
Here $g\le c(t)t/M_0$ is used with the nonpositive coefficient $1-r_0$.

Put $u=z^{1/10}$. Taking the limit as the exponent tends to zero in the increasing ratio $(1-z^\gamma)/(1-y^\gamma)$ gives
$$
 \frac{1-z^\gamma}{m(y)}\ge M_0(-\log u),\qquad
 \frac{1-\sqrt{D_1}}{1+\sqrt{D_1}}\le
 \frac{1-u^5}{1+u^5}\le -\frac52\log u,
$$
where $D_1=1-\beta+\beta z^{1-p}\ge z$. This proves $(1-D_1)(1-z^\gamma)/m(y)>H(1-\sqrt{D_1})^2$. The square comparison with $q=D/D_1$ at the end of TENTH, Section 2, proves strict decrease.

## 3. The sector $D>x$, $x<1$

The derivative in [TENTH, Section 3](TENTH.md) contains $T/a-g/h$ and $g(1-y)$. For $t\le2/5$ on the low piece one has $\eta=1$ and $N(t)\le t/(1-t)\le2/3$ by the geometric series. Thus $10T\le7/6$ by (1) and $0\le I_2\le I_1\le1$. This gives $T<a$. Since $g<1$, the derivative is strictly negative.

For the rest let
$$
 g_0(t)=\begin{cases}c(t)t/10,&t\le1,\\
 2c(t)t/[(1+t)M(t)],&t\ge1,\end{cases}\qquad
 G(t)=\begin{cases}c(t)\sqrt t(1-t),&t\le1,\\
 -2c(t)t(t-1)/(1+t),&t\ge1.\end{cases}
$$
Then $g\ge g_0$ and $g(1-y)\le G$. Below one use $m(y)\ge\gamma$ and $-\log t\le(1-t)/\sqrt t$. Above one use $(y^\gamma-1)/(10\gamma)\ge\log t\ge2(t-1)/(1+t)$. In particular $G\le(257/100)\,2/\sqrt{27}<1$.

Now put
$$
 A=\frac45\left[\eta I_1+(P(t)-\eta)_+ I_2\right]-g_0(t)/h .
$$
Since $1/(10a)\le4/5$, (1) implies $T/a-g/h\le A$. The comparison for $A\le1$ is unchanged. For $A>1$ set
$$
 L=A-G,\qquad B=\frac{-G}{wX}\quad(t\ge1),\qquad E=\frac{c(t)t}{10wX},
$$
$$
 C=\begin{cases}L,&t\le1,\\L-(L-B)_+(1-t^{-10}),&t\ge1.\end{cases}
$$
For $y>1$ the coefficient $B$ is valid because $c(t)t(y^\gamma-1)/(10\gamma)\ge-G$. The estimate from $\log z$ in TENTH is valid for every $\gamma>0$. Thus the final condition is again
$$
 A-1<x F(C,E),\qquad
 F(C,E)=\min_{0\le r\le1}\left(Cr+\frac{2E(1-r)^2}{1+r}\right). \tag{3}
$$

For $t\ge40$ and $A>1$, $A\le8\sqrt x$ by $P\le10$ and $\eta=1$. Also $C\ge-G\ge6E_0$, where $E_0=c(t)t/10\le E$. Thus $F(C,E)\ge2E_0>16$, which proves (3).

For $2/5\le t\le40$ the [checker](eighth.py) uses the same chord integrals, closed bisection and minimum formula as TENTH. The changes in endpoint selection for a box with $t\in[l,u]$ are as follows.

* The bound $P$ increases with $t$. Use the upper endpoint, rounding the square root up. On the middle piece $\eta=1+(11/5)t/c(t)$ increases, so use $\eta(u)$ in the first term and $\eta(l)$ in the second. The pieces adjoining a join use their own one-sided extensions.
* For $u\le1$, bound $G$ above by $c(u)\sqrt l(1-l)$ since $\sqrt t(1-t)$ decreases for $t\ge2/5$. Use $g_0(l)$ below. For $l\ge1$, use $G(l)$ above and $g_0(u)$ below since $M(t)/t$ increases there. Bound $-G$ below at $l$ in $B$.
* Use the upper bound on $A$ in the derivative before computing a lower bound on $L$. The lower bounds on $B,E$ use the upper $w,X$. As before, $C$ increases in $L,B$, and $F$ increases in $C,E$. All squares and powers are compared by rational arithmetic.

Run `python3 -I -B eighth.py`. The [recorded output](eighth.txt) covers 15,914 leaves for the upper comparison in addition to the 8,192 lower intervals. The proof of the continuous inequalities uses the endpoint estimates above, including the monotonicities in [CURVED, Section 4](CURVED.md).

An [integer implementation](eighth_integer.py) rounds outward at scale $10\cdot2^{52}$ and bounds the radical in $F$ from below. Run `python3 -I -B eighth_integer.py`. The [counts](eighth_integer.txt) agree in every band and branch, with 656 direct, 421 endpoint and 14,837 interior comparisons. The mathematical estimates are common to both programs.

This proves the required strict decrease for $x<1$. For $x>1$ the argument of SECANT is unchanged. The [minimum argument](SECANT.md#6-conclusion-and-verification) on the compact positive omega-limit set proves the theorem. This is a computer-assisted written result. The new stability theorem has no Lean verification.
