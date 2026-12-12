# All positive exponents at $a=b=1/10$

Use the normalized autonomous system of [the main note](NOTE.md) with $R_0>1$.
Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=hQ_\ast/(1+hQ_\ast)$
with $h=\omega M_p$.
The endemic equilibrium is Lyapunov stable and attracts every positive forward
solution for

$$
 a=b=1/10,\qquad 0\le\beta\le1/2,\qquad
 p\ge0,\qquad \gamma>0.
$$

This is a written proof with [exact scalar checks](roots.py).
The [fourth-root energy](QUARTER.md) covers $\gamma\ge1/4$.
The [earlier results](FilterGlobal.lean) cover $\beta=0$ and
$p+\gamma\ge1$. It suffices to treat $0<\beta\le1/2$, $0\le p<1$
and the three ranges in the table below. All decimals denote exact rationals.

We use the [positive orbit bounds and local stability](FILTERS.md).
A positive forward trajectory has compact closure in the positive orthant,
and its omega-limit set $\mathcal K$ is compact. Through each point of
$\mathcal K$ there is a complete trajectory in $\mathcal K$.
All estimates below are on such complete trajectories.

## Coordinates and bounds

Use
$$
 D=1-\beta+\beta y^p z^{1-p},\quad P=x/D,\quad
 Y=y-1,\quad N=x+y/10,\quad S=1-x-Y/10,\quad \ell=9/10 .
$$
The equations give
$$
 x'=0.2-(0.1+0.1y/D)x,\quad (\log y)'=P-1,\quad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma),
$$
$$
 N'=0.2-0.1N-0.09y,\qquad S'=0.1(\ell Y-S).
$$

**An entrance bound.** At every time with $y\le0.2$ we have $x>0.47$.
Indeed at lag $s\ge0$ the earlier value of $y$ is at most $0.2e^s$
because $(\log y)'\ge-1$. As in the [mixed excursion estimate](MIXED.md),
variation of constants using $D\ge1/2$ and the previous five time units gives

$$
 x\ge0.2\int_0^5\exp[-0.1s-0.04(e^s-1)]\,ds
 \ge0.2\sum_{j=0}^4\exp[-0.1(j+1/2)-0.04(e^{j+1}-e^j-1)]>0.47.
$$

The second inequality is Jensen's inequality on each unit interval.
The last uses the rational bounds in the checker.

**The filter bound.** Whenever $y\le0.2$,

$$
 S\le-0.9+1.83 y^{1/10}. \tag{1}
$$

To see this, set $L=\log(0.2/y)$. At lag $L$ we have $y_{-L}\le0.2$
and hence $S_{-L}+0.9=2-N_{-L}\le1.53$ by the entrance bound.
The equation for $S+0.9$ and $y_{-s}\le ye^s$ give

$$
 S+0.9\le1.53e^{-L/10}
 +0.09y\int_0^L e^{0.9s}\,ds
 =1.55(5y)^{1/10}-0.1y\le1.83y^{1/10}.
$$

**A floor for $0<\gamma\le1/10$.** We claim $z\le2$ and
$y,z\ge0.57^{10}$ on $\mathcal K$. At a maximum of $z$ we have
$y=z$. Write $\langle f\rangle$ for the exponential average of past
values with density $\gamma e^{-\gamma s}$. The bounded complete
orbit satisfies $z^\gamma=\langle y^\gamma\rangle$.
Jensen gives $\langle y\rangle\ge z$.
Integration by parts in the sum equation yields

$$
 0.2=\gamma N+(0.1-\gamma)\langle x\rangle+
 0.1(1-\gamma)\langle y\rangle\ge0.1z.
$$

This is the maximum comparison from [the filter estimate](HOLDER.md)
with only the nonnegativity of $\langle x\rangle$ needed.

During an excursion with $y\le0.2$ we now have $D\le1.5$.
Put $V=N-0.02$, so $V\le x$ and $V'\ge0.1(1.8-V)$.
No such interval extends indefinitely into the past. Otherwise boundedness
on $\mathcal K$ would give $V\ge1.8$ throughout that interval, making
$(\log y)'\ge0.2$ there, contrary to the positive minimum on $\mathcal K$.
At entrance $V=x>0.47$. Thus after elapsed time $s$ in the excursion
we have $x\ge1.8-1.33e^{-s/10}$. The cumulative decrease of $\log y$
is at most

$$
 \int_0^\infty \left(1-\frac{1.8-1.33e^{-s/10}}{1.5}\right)_+\,ds
 =10\left(1-\frac{47}{150}-\frac15\log(133/30)\right)<4 .
$$

The checker verifies $\log(133/30)>1.48$ and $0.2e^{-4}>0.57^{10}$.
This proves the floor for $y$, hence also for $z$ by the exponential average.

## Three choices of the energy

Use the following three sets of constants. Here $k=n\gamma$.

| Range | $n$ | $h_-$ | $h_+$ | $K_-(w)$ | $K_+$ |
| --- | --- | --- | --- | --- | --- |
| $1/5\le\gamma\le2/5$ | 5 | .45 | .45 | $1+0.5w^5$ | 1.6 |
| $1/10\le\gamma\le1/5$ | 10 | .8 | .46 | $1.1+1.8w^4$ | 3.6 |
| $0<\gamma\le1/10$ | 10 | 1.1 | .45 | $2+w^8$ | 5.4 |

Write $t=y^{1/n}$, $v=z^{1/n}$ and put
$$
 w=[1+2\beta(z^{1-p}-1)]^{1/n},\qquad
 e=1-\beta+\beta z^{1-p}=(1+w^n)/2.
$$
Thus $w$ lies between 1 and $v$, and $w=1$ implies $v=1$.
In particular in the last row $t,w\ge0.57$.
In this formula only, use $h=h_-$ below $t=1$ and $h=h_+$ above it, and define

$$
 g(t)=h(t^n-1)+(1-h)(t-1).
$$

The function has the sign of $t-1$, even when $h=1.1$, because
$g(t)=(t-1)(1+h\sum_{j=1}^{n-1}t^j)$.

Let $m=0.8$. Define a function $A(z)$ by this table, using $v,w$ as
functions of $z$.

| Case | $v\le1$ | $v>1$ |
| --- | --- | --- |
| First two rows | $K_-(w)/k$ | $K_+$ |
| Last row | $K_-(w)w/(vk)$ | $K_+/k$ |

With $e(s)=1-\beta+\beta s^{1-p}$ use

$$
 U=\int_1^y g(s^{1/n})\frac{ds}{s}+\frac{m S^2}{2a\ell}
 +\int_1^z (1-1/e(s))A(s)s^{1/n-1}\,ds .
$$

The integrands are continuous at 1 since their vanishing factors eliminate
any branch jump. Differentiation gives

$$
 -U'=g(t)(1-x/D)+m(S^2/\ell-SY)
 -(1-1/e) A(z)v[(t/v)^k-1]. \tag{2}
$$

## Comparison of the drifts

Replace $D$ by $e$ in the first term of (2).
This lowers or preserves the loss, since the difference is
$xg(t)(1/e-1/D)\ge0$ by $x\ge0$ and
$D-e=\beta z^{1-p}(y^p-1)$.

For the last term of (2) take $K=K_-(w)$ at $w\le1$ and $K=K_+$
at $w>1$. We can replace $A(z)v[(t/v)^k-1]$ by $KJ$
in a lower bound on the loss, as follows.

* In the first two rows $1\le k\le2$. Use $J=t-w$ except when
  $t\ge w\ge1$, where $J=t^2/w-w$. If $v<1$, convexity gives
  $v[(t/v)^k-1]/k\ge t-v\ge t-w$, and $1-1/e<0$.
  For $v>1$ and $t\le v$, we have $v[(t/v)^k-1]\le t-v\le t-w$.
  For $t\ge v>1$ it is at most $t^2/v-v\le t^2/w-w$.
  The latter comparison also permits enlarging $t-w$ when $t\ge w$.
* In the last row $0<k\le1$. At $v>1$ use $J=t-w$ since concavity gives
  $v[(t/v)^k-1]/k\le t-v\le t-w$. At $v<1$,
  $w[(t/v)^k-1]/k\ge w\log(t/v)\ge w\log(t/w)$.
  A rational lower bound on this last expression is
  $$
  J=\frac{2w(t-w)}{t+w}
  +\begin{cases}
     (t-w)^3/[6t(t+w)],& t\le w,\\
     0,&t>w .
   \end{cases}
  $$
  Indeed set $s=(t-w)/(t+w)$, so $\log(t/w)=2\operatorname{arctanh}(s)$.
  For $s\ge0$ retain just $2s$. For $s<0$ bound the remaining odd
  powers below by $2s^3/[3(1-s^2)]$ using their convergent series.

For $w=1$ the last term vanishes, so either adjacent formula is valid.
Thus

$$
 -U'\ge Q=g(t)\left(1-\frac{1-0.1Y-S}{e}\right)
 +m(S^2/\ell-SY)-K(1-1/e)J. \tag{3}
$$

## Exact certificate

Set $F=S/\ell$, $G=100g(t)$, $H=w^n-1$ and write $J=J_0/d$
with the positive denominators above. Define

$$
 A_0=720(H+2),\quad B_0=18G-A_0Y,\quad
 C_0=2dG(Y+5H)-10(100K)H J_0.
$$

Then $2000eQ=A_0 F^2+B_0 F+C_0/d$.
The checker first tests $4A_0 C_0-dB_0^2>0$.
Alternatively if $F\le M/q$ for $q>0$, it suffices that

$$
 -(2A_0M+q B_0)>0,\qquad
 d(A_0 M^2+q B_0 M)+q^2 C_0>0 .
$$

The quadratic is then decreasing to a positive value at its allowed
right endpoint. When $t\ge1$, use $(M,q)=(10-Y,9)$ from $x\ge0$.
In the two tenth-root rows, when $t,w\le1$, the checker may instead use
$(M,q)=(-90+183t,90)$ by (1), only if $1-5t^{10}>0$ is also certified.

The following substitutions cover the domain. Take $r>0$, $s\ge0$.
A bounded $r$ has upper endpoint 1 in the first two ranges and
$43/100$ in the last. A bounded $s$ has upper endpoint 1.
All finite upper endpoints are included.

| Chart | $t$ | $w$ | $r$ bounded | $s$ bounded |
| --- | --- | --- | --- | --- |
| low-low-1 | $1-r$ | $1-rs$ | yes | yes |
| low-low-2 | $1-rs$ | $1-r$ | yes | yes |
| low-high | $1-r$ | $1+rs$ | yes | no |
| high-low | $1+rs$ | $1-r$ | yes | no |
| high-high-1 | $1+r$ | $1+r+s$ | no | no |
| high-high-2 | $1+r$ | $1+rs$ | no | yes |

The only uncovered cases have $t=1$, $w\ge1$. At $t=1$ the first
two linear factors $g,Y$ vanish. The squared term is positive unless
$S=0$ and the drift term is positive for $w>1$. Thus equality requires
$t=w=1$ and $S=0$.

Run `python3 -IB roots.py` to reproduce [the output](roots.txt).
The checker uses only integers for polynomial signs and rational arithmetic
for the scalar comparisons. It bounds $\exp(x)$ for $0\le x<8$ by
the degree-36 Taylor sum and that sum plus the first omitted term
divided by $1-x/38$.

For each polynomial it uses the unnormalized Bernstein basis
$u^i(1-u)^{m-i}$ in each coordinate on $[0,1]$, where $m$ is the
degree in that coordinate. For a bounded interval scale first to
$[0,1]$, clearing denominators by a positive factor. The power $u^i$
contributes $\binom{m-i}{j-i}$ at each $j\ge i$.
For an unbounded coordinate use $u/(1-u)$ with $0\le u<1$ and
multiply by $(1-u)^m$. The power coefficients then already give
the basis coefficients. Nonnegative coefficients, with at least one
positive, give strict positivity in the interior. Each included edge
needs one positive coefficient on that edge and each included corner
needs its positive corner coefficient.

When needed the checker bisects coordinates alternately. Under $u\mapsto u/2$
and multiplication by $2^m$, the coefficient at $j$ is
$2^{m-j}\sum_{i\le j}\binom{m-i}{j-i}c_i$.
Reversing before and after that operation handles the right half.
Both children include the midpoint. The three certificates use
34, 85 and 78 terminal rectangles, respectively.

## Conclusion

The strict loss on $\mathcal K$ forces the equilibrium to belong to
$\mathcal K$. Indeed, take a point minimizing $U$ there. Its forward
trajectory cannot decrease $U$, so the point must have $t=w=1$ and
$S=0$, hence $x=y=z=1$. Local asymptotic stability then forces convergence
of the original trajectory. This also supplies Lyapunov stability.
The argument is for the autonomous equations. It has no Lean verification
here. The theorem includes the [example](QUARTER.md) with $R_0=4$
at every positive $\gamma$. It makes no assertion about the full
growth-fragmentation equation or observed disease trajectories.

The model and the original cooperative case are due to
[Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789).
The proof combines the [filter bound](HOLDER.md), the
[excursion argument](MIXED.md) and the [fourth-root comparison](QUARTER.md).
The three new scalar tests are computer-assisted. Separate Codex agents
developed and checked the calculations. There is no claim of priority or
external review.
