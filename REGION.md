# A region of rates for all positive exponents

Use the autonomous hypotheses of [the main note](NOTE.md) with $R_0>1$.
Set $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=hQ_\ast/(1+hQ_\ast)$,
where $h=\omega M_p$. The positive
equilibrium is Lyapunov stable and attracts every positive forward solution
whenever

$$
 b\ge\frac1{10},\qquad \frac b{b+9/10}\le a\le\frac32 b,
 \qquad 0\le\beta\le\frac12,\qquad p\ge0,\qquad \gamma>0.
$$

In particular, $b=1/10$ allows every $1/10\le a\le3/20$, while $b=1/2$
allows $5/14\le a\le3/4$. This is a written extension of the
[root energies at $a=b=1/10$](ROOTS.md). It uses the same three energies
and [polynomial sign certificates](roots.py).
New estimates on complete trajectories make the comparison with the
reference filter possible. The [additional rational checks](region.py)
give the [recorded bounds](region.txt).

By [the earlier results](FilterGlobal.lean) and the
[fourth-root theorem](QUARTER.md), it suffices to consider $a<1$,
$0<\beta\le1/2$ and $0\le p<1$ in the three ranges of [ROOTS.md](ROOTS.md).
We have $a\ge1/10$. Use a complete trajectory in the compact positive
omega-limit set, as there. Write
$$
 D=1-\beta+\beta y^p z^{1-p},\quad P=x/D,\quad Y=y-1,\quad
 N=x+by,\quad S=1-x-bY,\quad \ell=b(1-a)/a\in(0,0.9].
$$
The equations give
$$
 x'=a+b-(a+by/D)x,\quad (\log y)'=P-1,\quad
 (z^\gamma)'=\gamma(y^\gamma-z^\gamma),
$$
$$
 N'=a+b-aN-(1-a)by,\qquad S'=a(\ell Y-S).
$$

## A uniform lower bound for $x$

For a present value $y\le0.2$, the past value at lag $s$ is at most
$ye^s$ since $(\log y)'\ge-1$. Using $D\ge1/2$, variation of constants
gives

$$
 x\ge X(a,b):=(a+b)\int_0^\infty
 \exp[-as-2by(e^s-1)]\,ds.
$$

We claim $X(a,b)\ge\min(1,X(0.1,0.1))$. First assume $a\le b$.
Use $u=(a+b)s$ as integration variable. At fixed $a,u$ the derivative
of the cost $as+2by(e^s-1)$ with respect to $b$ is

$$
 \frac a{a+b}\left[-s+2y\left(e^s-1+
 \frac ba(e^s-1-se^s)\right)\right].
$$

Here $e^s-1-se^s\le0$ and $2(e^s-1)-se^s\le s$.
For the latter inequality $(s-2)e^s+s+2$ and its first derivative
vanish at zero and its second derivative is nonnegative.
Thus the cost decreases with $b$ at fixed $a$.
On $b=a$ the cost is $u/2+2ay(e^{u/(2a)}-1)$, decreasing with $a$
by the same sign of $e^s-1-se^s$.
This proves $X(a,b)\ge X(0.1,0.1)$ in this case.

For $a>b$, integration of the derivative of the kernel gives

$$
 X(a,b)-1=b\int_0^\infty e^{-(a-b)s}
 e^{-bs-2by(e^s-1)}(1-2ye^s)\,ds .
$$

The signed integrand after the first factor is positive up to
$s_0=\log(1/(2y))$ and negative afterwards. Replacing that first
factor by $e^{-(a-b)s_0}$ therefore lowers the integral, giving
$X(a,b)-1\ge e^{-(a-b)s_0}(X(b,b)-1)$ and proving the claim.

It follows from the five-interval estimate in [the root proof](ROOTS.md)
that $x>0.47$. We also have

$$
 x\ge\min(1,2-1.83y^{1/10})\qquad (y\le0.2). \tag{1}
$$

For this last comparison denote $X(0.1,0.1)$ at a given $y$ by $X_0(y)$.
Split its integral at $L=\log(0.2/y)$ and put $h=e^{-L/10}=(5y)^{1/10}$.
On $[0,L]$, $\exp[-(y/5)(e^s-1)]\ge1-(y/5)e^s$. That part of the
integral including the prefactor therefore contributes at least
$$
 2(1-h)-\frac{2y}{45}(e^{0.9L}-1)\ge2(1-h)-(2/225)h.
$$
The tail is exactly $h\exp[-(0.2-y)/5]X_0(0.2)$, at least
$h(24/25)(0.47)$ by the same five-interval estimate.
Hence $X_0(y)\ge2-(8762/5625)h$.
The rational inequality $5(8762/5625)^{10}<1.83^{10}$ proves (1).

## A floor in the two tenth-root ranges

We prove $y,z\ge0.57^{10}$ for $0<\gamma\le0.2$.
At a maximum of $z$ use the exponential average $\langle\cdot\rangle$
of past values with density $\gamma e^{-\gamma s}$. Then $y=z$,
$z^\gamma=\langle y^\gamma\rangle$, and Jensen gives
$\langle y\rangle\ge z$ and $\langle\log y\rangle\le\log z$.
Integration by parts gives

$$
 \langle P-1\rangle=\gamma(\log y-\langle\log y\rangle)\ge0.
$$

Consequently $\langle x\rangle=\langle DP\rangle\ge1-\beta$,
as in [the filter comparison](HOLDER.md). Another integration by parts
gives
$$
 a+b=\gamma N+(a-\gamma)\langle x\rangle+
 b(1-\gamma)\langle y\rangle\ge bz+(a-\gamma)\langle x\rangle.
$$

For $\gamma\le a$ it follows that
$z\le1+[a\beta+\gamma(1-\beta)]/b\le1+(1.5+10\gamma)/2$.
For $\gamma>a$, use $x\le 1+b/a$ from the first equation on the
limit set to obtain $z\le\gamma(1/b+1/a)\le4$.

On an excursion with $y\le0.2$, whenever $z\ge1$ we have
$(\log z)'\le5^{-\gamma}-1<0$. Thus at elapsed time $s$,

$$
 D\le D_*(s)=\max\{1,(1+Z e^{-ds})/2\}.
$$

The following table gives valid choices, since $5(0.97)^{50}>1$
and $5(0.86)^{10}>1$.

| $\gamma$ | $Z$ | $d$ |
| --- | --- | --- |
| $(0,0.02]$ | $37/20$ | $0$ |
| $[0.02,0.1]$ | $9/4$ | $0.03$ |
| $[0.1,0.2]$ | $4$ | $0.14$ |

Take $V=N-0.2b\le x$. Since $a<1$,
$V'\ge a(1-V)+0.8b$. When $V\le1$ this is at least
$0.1(1.8-V)$. For $1\le V\le23/15$ it is at least
$0.15(23/15-V)$ by $a\le1.5b$ and $b\ge0.1$.

An excursion cannot extend indefinitely into the past. Otherwise
$z\le0.2$ there by the filter identity, and the inequality for $V'$
gives $x\ge V\ge1+0.8b/a>1$ there by boundedness. This forces uniform
positive growth of $\log y$, contradicting compactness.
At entrance $V=x>0.47$. Scalar comparison therefore gives

$$
 x\ge X_*(s)=
 \begin{cases}
 \min(1,1.8-1.33e^{-s/10}),&0\le s\le5.2,\\
 1+(8/15)(1-e^{-0.15(s-5.2)}),&s\ge5.2.
 \end{cases}
$$

Indeed the first curve reaches 1 by time 5.2, and the vector field
points strictly upwards at $V=1$.

The possible decrease rate of $\log y$ is bounded by the nonincreasing
function $(1-X_*(s)/D_*(s))_+$. For each row of the table
[the checker](region.py) verifies $X_*(20)>D_*(20)$ and
$$
 \sum_{j=0}^{19}(1-X_*(j)/D_*(j))_+<4
$$
by replacing every $e^{-u}$ with the upper bound
$1/(1+u+u^2/2+u^3/6)$. This sum bounds the entire decrease of $\log y$.
Consequently $y\ge0.2e^{-4}>0.57^{10}$ by [the previous check](roots.py),
and the linear filter gives the same floor for $z$.

## Reusing the reference certificates

Take the energies of [the root argument](ROOTS.md) with the actual $a,\ell,S$.
All derivative and drift comparisons there still give

$$
 -U'\ge g(t)(1-x/e)+m(S^2/\ell-SY)-K(1-1/e)J .
$$

We compare this with the original scalar test at $\ell_0=0.9$.
Use $S_0=S$ except in the tenth-root ranges with $y\le0.2$,
where we take $S_0=\min(S,-0.9+1.83t)$.
If there is no change, $x_0=1-0.1Y-S_0$ satisfies
$x_0-x=(b-0.1)Y$ and $g(t)(x_0-x)\ge0$.
When the cap changes $S$, we have $t\ge0.57$ and hence
$2-1.83t\le1$. Thus by (1)
$$
 x_0=2-0.1y-1.83t\le x,
$$
giving the same product sign since $g(t)<0$.
Furthermore, $-0.9+1.83t>0$ here, so decreasing $S$ to the cap
decreases $S^2/\ell_0-SY$ because $Y<0$.
Since $\ell\le\ell_0$, in all cases

$$
 -U'\ge g(t)(1-x_0/e)+m(S_0^2/\ell_0-S_0Y)-K(1-1/e)J.
$$

For $t\ge1$, $x_0\ge x>0$ gives the high-branch cap.
The extra cap used at small $y$ is exactly the other constraint in
[the original certificates](ROOTS.md), and the tenth-root floors ensure
the required domain. Hence the loss is strictly positive unless
$t=w=1$ and $S_0=0$. Then $S=S_0$ and $x=y=z=1$.
Minimizing the energy on the limit set and using local asymptotic
stability gives the result.

## Scope

This sufficient condition concerns the autonomous equations from
[Gabriel (2015)](https://doi.org/10.3934/mbe.2015.12.789).
The proof uses the [complete trajectory estimates](FILTERS.md),
the [bound at a maximum](HOLDER.md) and the [earlier scalar tests](ROOTS.md).
It gives no claim of a common convergence rate. The unrestricted question
remains open. Separate Codex agents developed and checked this written
argument. No Lean verification of the all-exponent region or claim of
priority is made.

Run `python3 -I -B region.py`, `python3 -I -B roots.py` and
`python3 -I -B quarter.py` from the repository root to replay the finite checks.
