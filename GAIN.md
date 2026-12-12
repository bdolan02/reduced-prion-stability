# A lower rate threshold independent of coupling and saturation

Use the normalized equations and parameter definitions of the [uniform threshold](UNIFORM.md), including $R_0>1$. This is a written argument. Fix $0<\gamma<1$. Put

$$
 L_0=\log(1/\gamma),\qquad
 \theta=\gamma(1-\gamma)/5,\qquad
 \rho=1-\theta(1+L_0).
$$

For all $b>0$, $0<\beta<1$ and $p\ge0$,
the positive equilibrium is globally asymptotically stable when

$$
 a\ge\frac{\rho}{\rho+\gamma}.
$$

This lowers the sufficient bound on $\gamma\kappa$ from 1 to $\rho$,
where $\kappa=a/(1-a)$ for $a<1$. The improvement is asymptotic to
$\gamma\log(1/\gamma)/5$ as $\gamma\downarrow0$.
For instance, $\gamma=1/4$ gives stability at $a\ge73/93$ for every
coupling and saturation. Indeed $\log 2>2/3$ by strict Jensen's inequality
for $1/t$ on $[1,2]$, so $\log 4>4/3$ and $\rho<73/80$.
At $a=73/93$ one has $\gamma\kappa=73/80$.

The proof uses the filter primitive of the [uniform threshold](UNIFORM.md)
and the scalar optimization and conjugate estimates of the
[variable weight argument](ADAPTIVE_JOINT.md). A new comparison
uses the first-coordinate constraint to control the effect of changing
the denominator power, including at arbitrarily large denominators.

## Energy and identity

The [uniform threshold](UNIFORM.md) and its preceding results cover $p+\gamma\ge1$ and $a\ge 1/(1+\gamma)$.
It suffices to assume $0\le p\le1-\gamma$ and
$\rho\le\gamma\kappa\le1$. Since $\gamma(1+L_0)\le1$,
$\rho>\gamma$, so $a>1/2$. Also
$\gamma(1-\gamma)(1+L_0)\le1/4+1/e<5/8$, hence $\rho>7/8$.
Use

$$
 \alpha=1-\beta,\quad D=\alpha+\beta y^p z^{1-p},\quad
 D_1=\alpha+\beta z^{1-p},\quad P=x/D,\quad
 q=y^\gamma,\quad u=z^\gamma,\quad d=D^\theta.
$$

Then $x'=a(1-x)+b(1-yP)$, $(\log y)'=P-1$ and $u'=\gamma(q-u)$.
Write $Y=y-1$, $\eta=q-1$, $A=Y\eta$, $\ell=b/\kappa$ and
$F=-(x-1+bY)/\ell$. Thus $F'=a(Y-F)$,
$x=1-\ell(\kappa Y+F)$ and $D(\log y)'=-bY-\ell F-(D-1)$.
Set $L(t)=t-1-\log t$, $G(t)=t^\gamma-1$, $H(f)=\int_1^f G(t)\,dt$.
Use

$$
 U=\frac{L(q)}\gamma+
 \beta\int_1^z\frac{v^{1-p}-1}{\alpha+\beta v^{1-p}}v^{\gamma-1}\,dv+
 \frac{\ell}{aD}
 \begin{cases}
 \gamma F^2/2,&F\le0,\\
 \rho d H(1+F)/\gamma,& F>0.
 \end{cases}
$$

The energy is continuously differentiable since the branches have equal
values and first derivatives at $F=0$. It is nonnegative and vanishes
precisely at equilibrium. For $x\ge0$, $y,z>0$ put

$$
 C=-D'/D=\frac{D-\alpha}{D}(1-pP-(1-p)q/u)<1,\qquad
 c=1+\gamma-(1-\theta)C/a,
$$

$$
 \beta R=(D/D_1-1)\eta+(D/D_1)(D_1-1)(u-1)\ge0.
$$

Both terms of $\beta R$ are nonnegative by monotonicity. The second
is strictly positive for $z\ne1$. For the sum $U_0$ of the first
two terms of $U$, use $z^{\gamma-1}z'=q-u$ to obtain

$$
 -D U_0'=\ell(\kappa Y+F)\eta+(D-1)\eta-
 (D/D_1)(D_1-1)(q-u)=\ell(\kappa Y+F)\eta+\beta R.
$$

For $F\le0$ adding the quadratic term gives

$$
 -DU'/\ell=\kappa A + F(\eta-\gamma Y)+
 \gamma F^2(1-C/(2a))+\beta R/\ell ,
$$

positive off equilibrium by concavity and $2a>1$.
For $F>0$ write $f=1+F$. The factor $d/D$ has logarithmic derivative
$(1-\theta)C$. Since $(1+\gamma)H(f)=fG(f)-\gamma F$, these give

$$
 E=-\gamma D U'/\ell=
 \gamma(\kappa Y+F)\eta+\gamma\beta R/\ell+
 \rho d\{\gamma F-yG(f)+c H(f)\}. \tag{1}
$$

Two bounds on $c$ hold simultaneously. Since $(1-\theta)/a\ge
(1-\theta)(1+\gamma)\ge1$, and $\gamma L_0\le1/e<3/8$,

$$
 \rho\left(1+\gamma-\frac{1-\theta}a\right)
 \ge\rho\theta+\gamma(\rho-1+\theta)
 =\theta(\rho-\gamma L_0)\ge\theta/2.
$$

Thus $c\ge1-C+\theta/(2\rho)$.
When $\kappa Y+F>0$, use $x\ge0$ to get $\kappa Y+F\le1/\ell$.
Then the first two terms of (1) together are at least
$\gamma(\kappa Y+F)V$, with

$$
 V=\eta+\beta R=\frac{D}{D_1}\{\eta+(D_1-1)(u-1)\}.
$$

## Below one

Let $y\le1$, $g=1-q\in[0,1]$. Since $G(f)\le\gamma F$,
$\gamma F-yG(f)\ge\gamma F(1-y)\ge\gamma Fg$.
If $\kappa Y+F\le0$, (1) already gives $E>0$.
For the other case put $d_0=\min(d,1)$ and $\xi=5\theta^2/(8\gamma)$.
We claim

$$
 V\ge-d_0(1+\xi)g . \tag{2}
$$

For $D\ge1$ use $V\ge\eta$. If $D<1$ then $D\le D_1$.
For $D_1\ge1$ the formula for $V$ gives $V\ge-Dg$.
For $D_1<1$ we have $u\le D_1^\gamma$ because $z\le z^{1-p}\le D_1$.
The identity $V=D\eta+D(1/D_1-1)(q-u)$ and $q-u\ge-ug$ give

$$
 V\ge-[D+D(1/D_1-1)u]g
 \ge-[D+(1-D)D^\gamma]g.
$$

For $D\le1/2$ the last bracket is at most $D^{\gamma/4}\le d$.
Indeed if $D^\gamma\le1/4$ use $2D^\gamma\le D^{\gamma/4}$.
Otherwise $s=D^{\gamma/4}\ge1/\sqrt2$ gives $1+s+s^2+s^3\ge2$,
so $1-s\le (1-D^\gamma)/2\le(1-D)(1-D^\gamma)$.
For $1/2\le D\le1$ use $1-d\le-\theta\log D\le2\theta\log(2)(1-D)
\le(7/5)\theta(1-D)$ by convexity of $-\log D$ and
$1-D^\gamma\ge\gamma(1-D)$. Since $d\ge2^{-1/5}>4/5$,

$$
 D+(1-D)D^\gamma-d\le(7/5)\theta(1-D)-\gamma(1-D)^2
 \le(49/100)\theta^2/\gamma\le d\xi.
$$

This proves (2). Using $1-y\ge g$ and $d\ge d_0$ in (1) yields

$$
 E/d_0\ge\gamma\kappa g^2-\gamma(1+\xi-\rho)Fg+(\theta/2)H(f).
$$

For $s\ge0$ the supremum of $sF-H(1+F)$ over $F\ge0$ is
$\Psi(s)=\int_0^s[(1+t)^{1/\gamma}-1]dt$ by differentiation.
Convexity of the integrand and its zero value at zero give
$\Psi(gs)\le g^2\Psi(s)$. Also $\Psi(s)\le\gamma e^{s/\gamma}$
by $\log(1+t)\le t$. Now take
$s=2\gamma(1+\xi-\rho)/\theta$.
Then $s/\gamma=2+2L_0+5\theta/(4\gamma)\le9/4+2L_0$, and

$$
 (\theta/2)\Psi(s)\le(1-\gamma)e^{9/4}/10
 <(19/20)(1-\gamma)<\rho\le\gamma\kappa.
$$

Indeed $\rho-(19/20)(1-\gamma)\ge1/20-\gamma(L_0-3)/5$
and $\gamma(L_0-3)\le e^{-4}$ by differentiation.
The bounds $\exp(7/10)>2$ and $e>8/3$ follow by keeping terms
through degrees three and four, respectively. The upper bound
$\exp(9/4)<19/2$ follows from the degree-ten Taylor sum plus the
first omitted term divided by $1-(9/4)/12$.
Thus $E>0$ if $g>0$. If $g=0$, the positive $H(f)$ term suffices.

## Above one

Let $y>1$. For $m\ge1$ use the [variable weight argument](ADAPTIVE_JOINT.md)

$$
 yG(f)-\gamma F(1+\eta/m)
 \le(1-\gamma)m^{\gamma/(1-\gamma)}A. \tag{3}
$$

Indeed the maximum of $yG(1+F)-\gamma F(1+v\eta)$ over $F\ge0$,
$0<v\le1$, occurs at $F_v=(y/(1+v\eta))^{1/(1-\gamma)}-1$.
Set $w=1/y$ and $t=v^{-1/(1-\gamma)}$. Convexity gives

$$
 (w+(1-w)t)^{\gamma-1}\le w+(1-w)v
 \le v+(1-v)w^\gamma=(1+v\eta)/q .
$$

Hence $F_v\le tY$. The maximum has derivative $-\gamma F_v\eta$
in $v$ and value $(1-\gamma)A+\eta-\gamma Y\le(1-\gamma)A$ at
$v=1$. Integrating from $1/m$ to 1 gives (3).

Put $B=32^{4/3}$. If $D\le B$, apply (3) with $m=\max(1,d)$.
We have $\rho d\le m$, and

$$
 (1-\gamma)m^{1/(1-\gamma)}\le
 (1-\gamma)B^{\gamma/5}<1
$$

since $\log B<5$. Consequently
$\rho d\{yG(f)-\gamma F\}-\gamma F\eta\le\rho A$.
This proves positivity by (1) and $\gamma\kappa\ge\rho$.

For $D\ge B$, if $V\ge d\eta$, use the improved lower bound in (1),
divide by $d$ and apply (3) with $m=1$. This works because
$\rho\le1$ and $\gamma\kappa\ge\rho$.

Otherwise $D_1>D/d=D^{1-\theta}\ge32$ follows from $V<d\eta$.
We have $y>z$, since $y\le z$ would give
$V\ge D(1-1/D_1)\eta>d\eta$. Thus $y\ge D$ and
$D\ge(D_1-1)y^p\ge D_1 y^p/2$ gives
$D^p\le y^p<2d\le D^{1/2}$. In particular $p<1/2$.
Also $D\ge D_1$, $z\ge z^{1-p}\ge D_1$ and
$u\ge D^{(1-\theta)\gamma}\ge d$. Hence

$$
 (d-1)\eta>D(1-1/D_1)(u-1)\ge D(u-1)/2,
 \qquad q/u>D/(2d).
$$

Indeed $(1-1/u)/(d-1)\ge1/d$.
Therefore $c\ge1-C\ge(1-\alpha/D)(1-p)q/u\ge D/(8d)\ge4$.
By concavity $H(f)\ge FG(f)/2$ and $\gamma F\ge G(f)$, so

$$
 yG(f)-\gamma F-cH(f)\le(Y-cF/2)G(f).
$$

If $F\ge2Y/c$ the right side is nonpositive.
Otherwise $s=2/c\le1$ gives $G(f)\le G(1+sY)\le s^\gamma\eta$,
by integrating $s\gamma(1+st)^{\gamma-1}\le
s^\gamma\gamma(1+t)^{\gamma-1}$ over $[0,Y]$. Thus

$$
 d\{yG(f)-\gamma F-cH(f)\}
 \le d(2/c)^\gamma A\le16^\gamma D^{-3\gamma/4}A\le2^{-\gamma}A.
$$

Here $\theta(1+\gamma)-\gamma\le-3\gamma/4$.
Since $\gamma\kappa\ge\rho$, (1) gives $E>0$.

## Conclusion

As in the [uniform threshold](UNIFORM.md) proof, the unchanged $L(q)/\gamma$ term traps $y$ away from zero
and infinity. The linear equation for $u$ bounds $z$ the same way.
The sum $x+by$ satisfies $(x+by)'\le a+b-a(x+by)$, giving an upper
bound on $x$. The derivative is strictly negative even on the face $x=0$.
The positive minimum of $U$ on each sufficiently small sphere prevents
escape from that sphere for initial values close enough to equilibrium.
This proves Lyapunov stability. A trajectory that never entered a fixed
neighborhood of equilibrium would have $-U'$ bounded below by a positive
constant on the compact part of the trap outside that neighborhood,
contradicting nonnegativity of $U$. Entry into every such neighborhood
and Lyapunov stability imply convergence. This is a written proof.

[Exact rational checks](gain.py) reproduce the [Taylor and endpoint comparisons](gain.txt). A [separate argument](TRANSPORT_LIMIT.md) limits the reach of this family of energies.
