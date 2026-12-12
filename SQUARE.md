# Keeping the quadratic correction removes a second inequality

**Theorem.** In the [autonomous system](NOTE.md) with $R_0>1$, put
$a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)$.
Suppose $0<a<1$. For **every** $p\ge0$ and $\gamma>0$ the endemic
equilibrium is Lyapunov stable and attracts every positive forward solution if
$$
 \frac{(1-a)(b+a\beta)}{a^2}+\frac{a\beta}{b}\le1. \tag{1}
$$

For example the whole family
$$
 0<a<1,\qquad b=a^2,\qquad 0\le\beta\le\frac{a^2}{2-a}
$$
satisfies (1), including $a=1/10$, $b=1/100$ and $\beta=1/190$.
The upper endpoint improves the [previous comparison](FORWARD_BOUNDS.md).
The key change is to retain the *size* of a quadratic correction to the
linear filter at the upper extreme. The same correction makes the stability
argument work at equality.

Write
$$
 d=b/a,\quad q=\beta/d,\quad L=(1-a)(d+\beta)/a,\quad
 R=d+L,\quad c=L+q,\quad e=qR .
$$
Condition (1) is $c\le1$. The older test also required $L+e\le1$.
When $b=a^2$ and $\beta=a^2/(2-a)$, one has $d=a$, $q=a/(2-a)$,
$L=1-q$ and $R=1+a-q$. Thus $c=1$, but
$$
 L+e=1+\frac{a^2(1-a)}{(2-a)^2}>1 .
$$
Decreasing $\beta$ preserves (1). At $a=1/10$ the old left side is
$1+9/3610$. The improvement concerns this sufficient test only.

## Formal range

[SquareGlobal.lean](SquareGlobal.lean) proves (1) sufficient for $0<a\le3/7$ under the forward-solution convention. The rest of the written argument invokes [THIRD.md](THIRD.md). The [proof guide](FORMAL.md) gives the precise statement.

The sharper bound used by Lean replaces the estimate of $K$ in Section 1. For $0<a\le3/7$, $L+q\le1$ gives $4d(1+q)\le3(1-q)$, so $d\le1$ and $\beta=qd\le q$. Hence $L\le1-\beta$ and
$$
 K=\frac{(1-a)d}{1+2L/((1-a)(1-\beta))}\ge \frac{8d}{63}\ge\frac d8.
$$
For $q\le1/8$ we have $q(d-q)\le d/8$. For $q\ge1/8$, multiply the bound on $4d(1+q)$ by $q-1/8$. The remaining inequality is
$$
 4q^2(1+q)-3(1-q)(q-1/8)
 =4(q-1/5)^2(q+2/5)+7(q-579/2800)^2+\frac{13079}{1120000}>0.
$$
Thus $e-q\le q(d-q)\le d/8\le K$. The rest of the comparison uses only this estimate, $c\le1$ and the signs.

## 1. A scalar comparison

If $a\ge1/3$, then $q\le1$ gives $b\ge a\beta\ge\beta/3$, covered by the
[one-third theorem](THIRD.md). For $p>1$ use the [earlier result](FilterGlobal.lean).
Below assume $a\le1/3$ and $0\le p\le1$. Define
$$
 K=\frac{(1-a)b}{a+2(d+\beta)/(1-\beta)}>0.
$$
Then $K\ge e-q$. Indeed $L\le1$ implies $d+\beta\le1/2$ and $q\le1$
implies $\beta\le d$, hence $\beta\le1/4$. Therefore
$$
 K=\frac{(1-a)d}{1+2L/((1-a)(1-\beta))}
 \ge\frac{2d}{15}>\frac d8\ge\frac{d^2}4\ge q(d-q)\ge q(R-1).
$$
The last inequality uses $L+q\le1$.

For $U>0$ and $0<V\le1$ set
$$
 \begin{aligned}
 A(U,V)&=U(1+dV)-V(c+eV)+K(U+V)^2,\\
 T(U,V)&=V(1-dU)-U(c-eU).
 \end{aligned}
$$
We claim that $A\le0$ implies **both** $RU<1$ and $T>0$.
The identities used below are
$$
 \begin{aligned}
 A+T&=(U+V)[1-c+(K-e)V+(e+K)U],\\
 T&=(1-RU)(V-cU)+LU(V-RU).
 \end{aligned} \tag{2}
$$

At $U_0=1/R$, the bracket in the first line is at least
$q(1-V)+K/R>0$ since $K-e\ge-q$. The second line gives
$T(U_0,V)=L(V-1)/R\le0$. Thus $A(U_0,V)>0$.
As $A$ increases in $U\ge0$, the premise forces $RU<1$.
Now suppose $T\le0$. The first line gives
$$
 (e+K)U\le(e-K)V-(1-c)\le qV.
$$
It follows that $q>0$, $RU<V$ and $U<V$.
For the last inequality use $e-K<e+K$ in the first comparison.
Both terms in the second line of (2) are now positive, a contradiction.

## 2. Comparison of the filters

Use the variables from [the forward proof](FORWARD_BOUNDS.md).
$$
 \begin{gathered}
 r=y^pz^{1-p},\quad D=1+\beta(r-1),\quad h=(\log y)'=x/D-1,\\
 x=1-b(y-1)-(1-a)d(f-1),\qquad f'=a(y-f),\qquad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma),\\
 Dh=-dS,\qquad S=a(y-1)+(1-a)(f-1)+q(r-1).
 \end{gathered} \tag{3}
$$
The affine definition of $f$ is valid on the original forward solution.
Suppose $y,z\ge m=1-V$ and $f\ge m-\varepsilon$, with $\varepsilon\ge0$.
Then $r\ge m$. Since $x>0$ and $D\ge1-\beta V$,
$$
 \begin{gathered}
 h\le H-k(y-m),\qquad
 H=\frac{(d+\beta)V+(1-a)d\varepsilon}{1-\beta V},\qquad
 k=\frac{b}{1-\beta V},\\
 C=\frac a{a+H},\qquad \eta=\frac{Ck}{a+2H}.
 \end{gathered}
$$
For $g=f-Cy-\eta(y-m)^2$ one gets
$$
 g'+ag=C y[H-k(y-m)-h]+2\eta(y-m)y(H-h)+\eta a m(y-m)\ge0 . \tag{4}
$$
In particular the lower comparison is strict at all finite times if
strict initially, and $\liminf g\ge0$ whenever the hypotheses hold on a tail.

For $\varepsilon=0$ one has
$$
 C=\frac{1-\beta V}{1+RV},\qquad
 (1-a)\eta(1+RV)=\frac{(1-a)b}{a+2H}\ge K.
$$
Consequently the upper face $y=1+U$ with $r\ge1-V$ and
$f\ge C(1+U)+\eta(U+V)^2$ gives
$$
 S\ge\frac{U(1+dV)-V(c+eV)}{1+RV}+(1-a)\eta(U+V)^2
 \ge\frac{A(U,V)}{1+RV}. \tag{5}
$$
The first inequality is strict when the filter bound is strict.

For $RU<1$ the lower comparison is unchanged. With
$$
 J=\frac{(d+\beta)U}{1+\beta U}<a,\qquad
 B=\frac a{a-J}=\frac{1+\beta U}{1-RU},
$$
the bounds $y,z,f\le1+U$ give $h\ge-J$. Hence
$(f-By)'+a(f-By)=-By(h+J)\le0$.
At $y=1-V$ with $r\le1+U$ and $f\le B(1-V)$,
$$
 -S\ge\frac{T(U,V)}{1-RU}. \tag{6}
$$
These two face identities also follow by substituting $C,B$ into (3).

## 3. Attraction without assuming a positive lower limit

As in the [forward proof](FORWARD_BOUNDS.md), $y$ is bounded above by the
sum equation. Its lower and upper limits also bound the lower and upper
limits of $f,z,r$ by (3) and the linear filter comparisons.
The same proof excludes $\liminf y\ge1$ with $\limsup y>1$ and
$\limsup y\le1$ with $\liminf y<1$. Indeed a uniformly negative
logarithmic derivative near a positive upper limit, or a uniformly
positive one near a lower limit, contradicts that limit by integration
and the impossibility of reentry. This argument includes lower limit zero.

Suppose therefore $\liminf y=1-V<1<1+U=\limsup y$.
For $\varepsilon>0$ replace $V$ in (4) by $V_\varepsilon=\min(1,V+\varepsilon)$.
On a sufficiently late tail $y,z\ge1-V_\varepsilon$ and
$f\ge1-V_\varepsilon-\varepsilon$.
Along any sequence going to infinity with $y\to1+U$, take the lower
limit in (4)'s comparison $g(t)\ge g(t_0)e^{-a(t-t_0)}$ and then let
$\varepsilon$ tend to zero. The coefficients are continuous at zero.
This gives $\liminf f\ge C(1+U)+\eta(U+V)^2$ along that sequence,
with the zero-slack coefficients. Equation (5) thus gives
$\liminf S\ge A(U,V)/(1+RV)$ on every such sequence.
If $A>0$, this would force $h$ uniformly negative near the upper limit
on a tail, since $D$ is bounded above. Hence $A\le0$.

By Section 1, $RU<1$ and $T>0$. For every sufficiently small
$\varepsilon>0$, replace $U$ by $U+\varepsilon$ in the lower comparison.
The bounds on $y,z,f$ then hold eventually, giving
$\limsup(f-B_\varepsilon y)\le0$. Along any sequence tending to
infinity with $y\to1-V$, let $\varepsilon$ tend to zero to obtain
$\limsup f\le B(1-V)$ there. Equation (6) gives a strictly positive
lower bound for $h$ near the lower end on a tail. This too is impossible.

Thus $y\to1$, the two linear filters give $f,z\to1$ and (3) gives $x\to1$.

## 4. Lyapunov stability by first exit

Take $V>0$ small enough that $V<1$ and $c+(e-K)V>0$.
Then $A(0,V)<0$ and there is a unique positive root $U$ of $A(U,V)=0$.
It satisfies $U\le V(c+eV)$ and tends to zero with $V$.
Section 1 gives $RU<1$ and $T>0$.
With the zero-slack coefficients, start close enough to equilibrium that
$$
 1-V<y,z,f<1+U,\qquad Cy+\eta(y-1+V)^2<f<By .
$$
These inequalities are strict at equilibrium. In fact $B>1$ and
$$
 (1+RV)(1-C-\eta V^2)
 =(R+\beta)V-\frac{bV^2}{a+2H}>0
$$
because $R>d=b/a$ and $V<1$.

Until any first exit of $y$, the linear equations keep $z,f$ strictly
inside the interval. The two differential comparisons preserve the
strict inequalities for $f$ as well. At a first upper contact (5) would
give $S>0$ and $y'<0$. At a first lower contact (6) would give $S<0$
and $y'>0$. Both are impossible. The interval shrinks to equilibrium as
$V$ decreases to zero. The affine formula for $x$ and inverse normalization
give Lyapunov stability in the original variables.

The [exact checks](square_checks.py) verify the polynomial identities
and the example. The proof uses the autonomous reduction of
[Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789).
Codex agents developed and checked the argument. The formal and written ranges are distinguished above. No priority claim is made.
