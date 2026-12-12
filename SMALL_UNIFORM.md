# Small coupling uniformly in saturation and both exponents

**Theorem.** For each $0<A\le2/7$, set
$$
 \eta=A^2/2,\qquad
 \Lambda(A)=\left(\frac{18}{A^{3-A}\eta^4}\right)^{2/A}.
$$
Assume the [autonomous problem](NOTE.md) with $R_0>1$. If
$$
 a=\delta/\mu\ge A,\qquad 0<b=Q_\ast/V_\ast\le A/\Lambda(A),
$$
then the endemic equilibrium is Lyapunov stable and attracts every positive solution, simultaneously for every $\gamma>0$, $p\ge0$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)\in[0,1)$. A less restrictive test is (1) below.

In particular the small-coupling threshold can be chosen uniformly as $\gamma$ tends to zero and $\beta$ tends to one, with no condition linking their speeds. The [earlier compactness proof](COUPLING.md) fixed saturation and required $\gamma$ bounded below. The [slow-coordinate proof](SLOW.md) fixed $b$ and saturation. The explicit cutoff here is conservative. For example $A=1/10$ permits $b=10^{-280}$ by [exact arithmetic](small_uniform.py). The gain is uniformity across parameters. The theorem gives no uniform time to convergence.

## 1. History and a choice of weight

Use [the two-sevenths proof](SECANT.md) for $a\ge2/7$ and its preliminary cases for $\beta=0$ or $p+\gamma\ge1$. We need only $A\le a<2/7$, $0<\beta<1$, $0\le p<1$ and $0<\gamma<1-p$. We may further assume $\gamma<1-A$ by [Section 4 of the main note](NOTE.md), since otherwise $1-p-\gamma\le A\le a+b$ and $(1-2p-\gamma)/\gamma\le A/(1-A)<1$.

Retain the normalization, complete trajectories on the positive omega-limit set, and notation of [Sections 1 and 2](SECANT.md). In particular $D=1-\beta+\beta y^p z^{1-p}$, $\lambda=a/b$, $X=1-x$, $k=1+\lambda X$, $m(y)=(y^\gamma-1)/(y-1)$ with $m(1)=\gamma$, and $Q(x)=X^2/x$. Put
$$
 s=1-A/2,\qquad M_0=(1+\lambda)/A,\qquad
 F=\frac{M_0^{1-A}(1+\lambda)^{1-s}}{A\lambda}.
$$
We prove the result under the sufficient condition
$$
 F\le A\eta^4/9 . \tag{1}
$$
Indeed, when $\lambda\ge\Lambda(A)>1$,
$$
 F=\frac{(1+\lambda)^{1-A/2}}{A^{2-A}\lambda}
 \le\frac{2}{A^{2-A}\lambda^{A/2}}\le A\eta^4/9 .
$$

The history bound of [SECANT, equation (1)](SECANT.md) gives
$$
 y\le M\le M_0,\qquad k\le y^a M^{1-a}\le y^A M_0^{1-A}.
$$
We need two consequences. For every $y>0$,
$$
 \frac{m(y)}{\gamma}\le\frac{y^{-A}}{A}\le\frac{M_0^{1-A}}{A k} .
 \tag{2}
$$
For $y<1$, $m(y)/\gamma\le K(u)=u/(1-\exp(-u))$ with $u=-\log y$. In fact $K(u)\le y^{-A}/A$ since $Au\le\exp(Au)-1$ and $1-\exp(-u)\ge1-\exp(-Au)$. For $y>1$, integrate $t^{\gamma-1}\le t^{-A}$ from one to $y$ to get $m(y)/\gamma\le y^{-A}/(1-A)$, which suffices. Equality of the input with one is immediate.

Use the same $V_0$, $R$ and branch $x\ge1$ as in [SECANT](SECANT.md). For $x<1$ replace the added term by $m(y)U_0(X)/b$, where
$$
 U_0(X)=\int_0^X\frac{t\,dt}{(1-t)(1+\lambda t)^s},\qquad
 J=k^s,\qquad H_\ast=m(y)/J .
$$
This function joins the upper branch with continuous first derivatives. With $\ell=-ym'(y)/m(y)\in[0,1]$ by the integral expression for $m$, write $T=\ell J U_0(X)/Q(x)$. We have
$$
 0\le T\le\frac{x(-\log x)}{1-x}\le\sqrt x .
 \tag{3}
$$
Indeed $(k/(1+\lambda t))^s\le X/t$ for $0<t\le X$. The final bound follows from $v\le\sinh v$ for $v=-(\log x)/2$.

## 2. Two signs of the derivative

For $x<1$ the exact derivative [SECANT, equation (8)](SECANT.md) becomes
$$
 \frac{D V'}{H_\ast}=-\frac R{H_\ast}+X(1-D)+X(J-1)(1-y)
 -(1+\lambda)D Q(x)+\frac{\lambda}a (D-x) T Q(x). \tag{4}
$$
The last term has the sign of $D-x$ or is zero.

**When $D\le x$**, we have $H_\ast\le m(y)$ and $J-1\le s\lambda X$. For $y\ge1$ use $R\ge\gamma(1-D)^2$ and $H_\ast\le\gamma$. For $y<1$, [SECANT, equation (9)](SECANT.md) holds with
$$
 C=\frac{1+\lambda-s\lambda x}{J}\ge(1-s)\lambda/k^s .
$$
The only remaining case is $y<z<1$. By the bound on $K(u)$ in (2),
$$
 X K(u)\le F,\qquad K(u)/C\le F/(1-s)
$$
since $X\le k/\lambda$ and $k\ge1$. Thus $K(u)(X+x/C)\le F(1+2/A)<4$ by (1). The [logarithmic comparison](SECANT.md#5-the-logarithmic-case) proves strict decrease.

**When $D>x$**, use $X(1-D)<D Q(x)$ and $X(J-1)(1-y)\le s\lambda x Q(x)$. If $\min\{\sqrt x,1-x/D\}\le\eta$, (3) gives $(1-x/D)T/a\le\eta/A=1-s$. The right side of (4) is strictly negative. We may therefore assume $x>\eta^2$ and $x<(1-\eta)D$.

* If $D\ge1+\eta/2$, then $R\ge\gamma D(\eta/(2+\eta))^2>\gamma D\eta^2/9$ by [SECANT, Section 2](SECANT.md). But (2) and $\lambda X\le k\le1+\lambda$ give
$$
 \frac{\lambda Q(x)H_\ast}{\gamma}
 \le \frac{M_0^{1-A} k^{1-s}}{A\lambda x}
 \le F/x\le A\eta^2/9 .
$$
Thus $R/H_\ast$ absorbs the entire last term of (4). The other three terms together are strictly negative.

* If $D<1+\eta/2$, then $X>\eta/2$. The same history bound now works in the other direction,
$$
 y^A\ge\frac{k}{M_0^{1-A}}\ge\frac{X(1+\lambda)^{1-s}}{A F}
 >\frac{9 k^{1-s}}{2 A^2\eta^3}.
$$
In particular $y>1$ and $y-1\ge2 k^{1-s}/(A\eta^2)$ since $A\le2/7$, $\eta\le2/49$ and $k\ge1$. The tangent to the power at $k$ gives $J-1\ge s\lambda X/k^{1-s}$. Consequently
$$
 X(J-1)(y-1)\ge\frac{2s\lambda X^2}{A\eta^2}
 >\frac{\lambda}{a}D Q(x)
$$
because $D<1+\eta/2<2s$ and $x>\eta^2$. Here the third term of (4) absorbs the last one, again giving strict decrease.

The [same minimum argument](SECANT.md#6-conclusion-and-verification) now concludes. The proof is analytical. The [arithmetic output](small_uniform.txt) checks a sample cutoff and scalar estimates. No Lean verification of this theorem or unrestricted conclusion is claimed.
