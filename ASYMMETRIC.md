# An all-exponent criterion at small coupling

Consider the positive autonomous model in [the main note](NOTE.md) with
$R_0>1$, $p\ge0$ and $\gamma>0$. Use $a=\delta/\mu$,
$b=Q_\ast/V_\ast$ and $\beta=\omega M_pQ_\ast/(1+\omega M_pQ_\ast)$.
For $0<a<1$ put

$$
 d=b/a,\qquad q=\beta/d,\qquad L=(1-a)(d+\beta)/a,\qquad R=L+d .
$$

**Theorem.** The endemic equilibrium is Lyapunov stable and attracts every
positive forward solution if
$$
 L+q\max\{1,R\}\le 1 . \tag{1}
$$

This criterion is independent of both exponents. For example, any
$0<a<1$ admits the family
$$
 0<b\le a^2/3,\qquad 0\le\beta\le b/(2a).
$$
Indeed $d\le a/3$, $q\le1/2$, $L\le(1-a)/2$ and $R\le1/2$.
At $a=1/10$ this includes $b=1/300$ and $\beta=1/60$.
It reaches arbitrarily small positive rate ratios when coupling and
saturation shrink accordingly. The criterion also allows $R>1$.
For example, $a=1/10$, $b=1/100$ and $\beta=1/200$ give $R=209/200$
and $L+qR=3989/4000$. The [root comparison](CLIP.md) covers a
different region with $b\ge1/10$.

The proof uses the two extrema of $y$ on the omega-limit set of a
positive forward solution separately. Adding the resulting inequalities
cancels their mixed term. This is a written proof with a separate
[check of its polynomial identities](asymmetric.py). A [second proof](FORWARD_BOUNDS.md)
uses forward differential inequalities and handles a possible zero
lower limit directly.

## Two extrema

The [earlier theorem](FilterGlobal.lean) handles $\beta=0$ or $p\ge1$,
and also every case with $p+\gamma\ge1$.
It suffices to consider $0<\beta<1$, $0\le p<1$ and $0<\gamma\le1$.
Use the [positive compactness and local stability estimates](FILTERS.md).
Through every point of the compact positive omega-limit set $K$ of
a solution there is a bounded complete trajectory in $K$.

In the normalized coordinates let $r=y^p z^{1-p}$,
$D=1+\beta(r-1)$ and $h=(\log y)'$. The two exponential averages are
$$
 f(t)=\int_0^\infty ae^{-as}y(t-s)\,ds,\qquad
 z(t)^\gamma=\int_0^\infty\gamma e^{-\gamma s}y(t-s)^\gamma\,ds.
$$
The first average satisfies $f'=a(y-f)$.
Solving the linear equation for $x+by$ on the complete trajectory gives
$x-1=-b(y-1)-(1-a)d(f-1)$. Consequently
$$
 Dh=-d\big[a(y-1)+(1-a)(f-1)+q(r-1)\big]. \tag{2}
$$

Put $1+U=\max_K y$ and $1-V=\min_K y$.
The averages put $f,z$ and hence $r$ between these extrema.
If $y$ stays on just one side of one, at the farthest extremum the
terms on the right of (2) have compatible signs and $h=0$. Thus
$y\equiv1$ in this case. Otherwise $U>0$ and $0<V<1$.

Take complete trajectories through the maximum and minimum, respectively.
At the maximum $r>1-V$ because the exponential average for $z^\gamma$
has positive weight on a recent interval where $y>1-V$. Similarly
$r<1+U$ at the minimum. These strict comparisons include $p=0$.
Writing $f_+$ and $f_-$ for the corresponding first averages, (2) gives
$$
 aU+(1-a)(f_+-1)<qV,\qquad
 aV+(1-a)(1-f_-)<qU. \tag{3}
$$

## The two bounds

From (2), $h\le (d+\beta)V/(1-\beta V)=a A V$
where $A=(d+\beta)/[a(1-\beta V)]$.
At the maximum this gives $y(-s)\ge(1+U)e^{-aAVs}$ after translating
the maximum to time zero. Hence $f_+\ge (1+U)/(1+AV)$.
Substituting this lower bound into (3) and using $(d+\beta)/a-\beta=L+d$ yields
$$
 U(1+dV)<(q+L)V+q(d+L)V^2 . \tag{4}
$$

For the other direction first assume $(L+d)U<1$. Then $dU<1$
and the fraction on the right of the first inequality below is increasing
in $r$.
$$
 -h\le \frac{dU+\beta(r-1)}{1+\beta(r-1)}
 \le\frac{(d+\beta)U}{1+\beta U}=a B U,
 \qquad B=\frac{d+\beta}{a(1+\beta U)}.
$$
Equivalently, the assumption says $BU<1$. Thus at the minimum
$y(-s)\le(1-V)e^{aBUs}$, so $f_-\le(1-V)/(1-BU)$.
Applying (3) gives the implication
$$
 (L+d)U<1\quad\Longrightarrow\quad
 V(1-dU)<(q+L)U-q(d+L)U^2 . \tag{5}
$$

## Contradiction

Write $c=L+q$ and $e=qR$. Condition (1) says $c\le1$ and $L+e\le1$.
First observe that
$$
 1+dV-RV(c+eV)
 =(1-V)(1+ReV)+V(1+R)(1-L-e)>0 .
$$
Therefore (4) implies $RU<1$, so (5) applies. Adding (4) and (5)
cancels $dUV$. Divide by $U+V>0$ to obtain
$$
 1<c+e(V-U). \tag{6}
$$
In particular $U<V$.

Since $dU<1$, (5) implies
$$
 \frac VU<\frac{c-eU}{1-dU}
 =\frac{c(1-RU)+R\,LU}{(1-RU)+LU}.
$$
This is a weighted average of $c$ and $R$. Since $c\le1$ and $V/U>1$,
we must have $R>1$ and $V<RU$. Consequently
$$
 c+e(V-U)<c+q(R-1)V=(1-V)c+V(L+e)\le1,
$$
contradicting (6). Thus $y\equiv1$ on $K$. The two averages and the
sum identity force $x=z=1$ there as well. Compactness gives convergence.
Local asymptotic stability gives Lyapunov stability.

## Exact arithmetic check

Run `python3 -IB asymmetric.py` with the Python standard library.
The script clears the denominators in both extremum estimates, then checks
the cap on $RU$, the sum, the weighted average and the final comparison.
For these six identities it substitutes $H=(d+\beta)/a$ and treats
$a,H,\beta,q,U,V$ as independent, so $d=aH-\beta$ and $L=(1-a)H$.
Each side has degree at most four in each variable. Agreement at all
$5^6$ points of $\{0,1,2,3,4\}^6$ proves equality of the polynomials by
repeated univariate interpolation. This checks the algebra only.
The script separately checks the two examples above and two boundary
cases at equality in (1), with $R=1$ and $R=3/2$.

## Scope and attribution

This argument develops the exponential averages of [FILTERS.md](FILTERS.md)
for the reduction in [Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789).
It concerns the autonomous equations. Separate Codex agents developed and
checked the argument. No priority or external review is claimed.
