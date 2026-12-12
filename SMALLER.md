# A stronger entrance estimate for small coupling

**Theorem.** Under the hypotheses and normalization of the
[autonomous problem](NOTE.md) with $R_0>1$, put
$a=\delta/\mu$, $b=Q_*/V_*$ and $\beta=\omega M_pQ_*/(1+\omega M_pQ_*)$.
The endemic equilibrium is Lyapunov stable and attracts every positive
forward solution for all $a>0$, $p\ge0$, $\gamma>0$ whenever
$$
 b\ge\max\{1/20,\beta\}.
$$

The [earlier bound](LARGE.md) handles $b\ge1/10$. Its preliminary
reductions and Sections 2 and 3 also apply for every $b\ge\beta$ when
$\gamma\ge1/10$, since those cases need no lower bound on $y$.
Using the same reductions and notation, it remains to consider
$$
 .05\le b\le.1,\quad 0<\beta\le b,\quad 0<a<1/3,\quad
 0<\gamma<\min(.1,1-p).
$$
All terminating decimals denote exact rationals. We work on the compact
positive omega-limit set $K$ with the bounded complete trajectories of
[the filter argument](FILTERS.md). We improve the bound on $x$ when $y$
enters a low excursion. This gives two lower bounds on $y$, each suited
to its range of $\gamma$.

## 1. The entrance value

At a time $t$ with $y(t)\le.1$, we have $y(t-s)\le.1 e^s$ for $s\ge0$
by $(\log y)'=P-1\ge-1$. Also $D\ge\alpha\ge.9$. Variation of constants
in $x'=a+b-(a+by/D)x$, retaining the positive forcing from the entire
past, gives
$$
 x(t)\ge I(a,b)=(a+b)\int_0^\infty
 \exp\left(-as-\frac b9(e^s-1)\right)ds.
$$
To compare with $a=0$, integrate the negative derivative of the
exponential to get
$$
 I(a,b)-1=b\int_0^\infty (1-e^s/9)
 \exp\left(-as-\frac b9(e^s-1)\right)ds .
$$
Replacing $e^{-as}$ by $9^{-a}$ gives a lower bound, since the other
factor changes sign at $s=\log 9$. Thus $I(a,b)\ge\min(1,I(0,b))$.
With $u=bs$ in $I(0,b)$, the quantity $b(e^{u/b}-1)$ decreases with $b$
because $e^s-1-se^s\le0$ for $s\ge0$. Hence $I(0,b)\ge I(0,.05)$.

On $0\le s\le\log180$ put $q=e^s/180\le1$. Taylor's formula gives
$e^{-q}\ge1-q+q^2/3$. Consequently
$$
 \begin{aligned}
 I(0,.05)&\ge\frac1{20}\int_0^{\log180} e^{-q}\,ds\\
 &\ge\frac1{20}\left(\log180-1+\frac1{180}
              +\frac{1-180^{-2}}6\right)>.215 .
 \end{aligned}
$$
Here $\log180>5.15$ follows from $e<2.72$ and
$e^{.15}\le1/(1-.15)$, since $2.72^5/.85<180$.
We have proved the entrance bound $x\ge c=.215$.

## 2. Bounds on the excursions

Retain $X=\max_K x$, $Z=\max(1,\max_K z)$, $D_0=1+\beta(Z-1)$,
$N=x+by$, $V=N-b/10$ and $l=.9b-a(D_0-1)$.
Equation (1) of [the earlier bound](LARGE.md) gives
$$
 D_0-1\le\frac{\beta}{b}
 \begin{cases}
 a\beta+\gamma(1-\beta),&a\ge\gamma,\\
 a+(\gamma-a)X,&a<\gamma .
 \end{cases} \tag{1}
$$
For $a\ge\gamma$ it follows that $D_0\le1+.1+.1/3<1.16$ and
$a(D_0-1)/b\le a(a+\gamma/b)\le7/9$. For $a<\gamma$ use
$X\le1+b/a$ to obtain
$$
 a(D_0-1)/b\le\gamma+a(\gamma/b-1)\le.2 .
$$
In particular $l>0$ in both cases.

During $y\le.1$ we have $x\ge V$ and $V'\ge l+a(D_0-V)$.
As in Section 1 of [the earlier bound](LARGE.md), every such excursion
has a finite entrance, and after reaching $D_0$ the quantity $V$ cannot
fall below $D_0$ during the excursion. At entrance $V=x\ge c$.
Since $D\le D_0$ on the excursion, the total decrease of $\log y$ is at
most
$$
 R=\frac1{D_0}\int_0^{D_0-c}\frac{v}{l+av}\,dv
 \le\frac{(D_0-c)^2}{D_0[2l+a(D_0-c)]}
 =\frac{(D_0-c)^2}{D_0[1.8b+a(2-D_0-c)]}. \tag{2}
$$
Indeed change variables to $v=D_0-V$ while $V<D_0$, then apply Jensen's
inequality to the concave integrand. Hence $y\ge.1e^{-R}$ everywhere
on $K$. Equation (3) of [the earlier bound](LARGE.md) uses only this
lower bound and the equations at and before a maximum of $x$, so
$$
 X\le2D_0+(a+b)(\log5+R). \tag{3}
$$

For $a<\gamma$, take constants $g,h,j$ in the following table.
They satisfy $\gamma\le g$, $l\ge hb$ and $(\gamma-a)(a+b)\le jb$.

| Range | $g$ | $h$ | $j$ |
| --- | ---: | ---: | ---: |
| $0<\gamma\le.05$ | $.05$ | $.85$ | $.05$ |
| $.05<\gamma<.1$ | $.1$ | $.7$ | $.1125$ |

In the first row $\gamma\le b$, so $a(D_0-1)/b\le\gamma$ and
$(\gamma-a)(a+b)\le\gamma b$. In the second row,
$$
 (\gamma-a)(a+b)=\gamma b+a(\gamma-b)-a^2
 \le.1b+.05^2/4\le.1125b.
$$
First use $R\le D_0/(2hb)$ from (2). Inserting (3) in (1) and using
$a+2(\gamma-a)D_0\le2\gamma D_0$ gives
$$
 D_0\le1+j\beta\log5+(2g+j/(2h))D_0.
$$
Since $\beta\le.1$ and $\log5<5/3$,
$$
 D_0\le\frac{1+j/6}{1-2g-j/(2h)}
 <\begin{cases}
 1.16,&0<\gamma\le.05,\\
 1.42,&.05<\gamma<.1 .
 \end{cases}
$$
These bounds also hold for $a\ge\gamma$ by (1). In particular
$D_0+c<2$, so (2) yields $R\le(D_0-c)^2/(.09D_0)$. The right side is
increasing for $D_0\ge1$. As $\log10<2.32$, we conclude
$$
 -\log y\le\log10+R<
 \begin{cases}
 2.32+(1.16-c)^2/(.09\cdot1.16)<10.9,&0<\gamma\le.05,\\
 2.32+(1.42-c)^2/(.09\cdot1.42)<13.7,&.05<\gamma<.1 .
 \end{cases} \tag{4}
$$
The bounds $\log5<5/3$ and $\log10<2.32$ follow by truncating the
positive exponential series after degree seven. The same series at
one with a geometric bound on the tail gives $e<2.72$.

## 3. The energy estimate

Use exactly the energy $U$ of Section 2 of [the earlier bound](LARGE.md).
In the identity $U'=-bY^2-\lambda F^2-\beta E$, we need $E\ge-Y^2$
with strict inequality when $Y=y-1\ne0$. Only the case $y<z<1$ uses
a lower bound on $y$. Put $u=1-z$, $v=1-y$, so $0<u<v$.
Equation (5) there gives
$$
 E\ge uv+\frac{u}{5\gamma}((y/z)^\gamma-1)
 \ge uv+\frac u5\log(y/z).
$$
For $0<\gamma\le.05$, take $m=e^{-10.9}$ by (4).
Then $Q=-\log m/(1-m)<11$ since $e^{10.9}>110$.
The same logarithmic chord estimate as before gives
$$
 E\ge uv+u(u-Qv)/5>(u^2-6uv)/5\ge-v^2 .
$$

For $.05<\gamma<.1$, take $m=e^{-13.7}$ instead and retain the power.
Since $z<1$, we have
$$
 \frac{1-(y/z)^\gamma}{\gamma}
 \le\int_y^1 q^{\gamma-1}\,dq
 \le\frac{1-y^{.05}}{.05}
 \le\frac{1-m^{.05}}{.05(1-m)}v<10v .
$$
The third inequality follows from concavity of $y^{.05}$ on $[m,1]$.
For the last, $m<.001$ and $m^{.05}=e^{-.685}>.5025$, since
$\log2>.69$ implies $e^{-.685}>e^{.005}/2$.
The logarithm bound follows by integrating $2/(1-s^2)\ge2(1+s^2)$
from $0$ to $1/3$. Thus $E>-uv>-v^2$.

This proves the required sign in all cases. Since $b\ge\beta$ and
$\lambda>0$, a forward orbit through a minimum of $U$ on $K$ must have
$Y=F=0$. The equations give $x=y=z=1$ there. Local exponential stability
then implies convergence of the original solution and Lyapunov stability.

This is a written proof for the autonomous equations. Codex agents
developed the estimates. No external review, formal verification of this
extension or mathematical priority is claimed.
