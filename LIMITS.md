# Two further sufficient conditions below the line

This supplement uses the [main note](NOTE.md) and the [positive orbit bounds](FILTERS.md#positive-orbit-bounds). Both results are analytical. Neither changes the formal scope of the two Lean files.

Assume $0\le p<1$, $0<\gamma<1-p$, $a,b>0$, $\alpha,\beta>0$, $\alpha+\beta=1$. Write $s=(1-p)/\gamma>1$, $t=p/\gamma$ and

$$
X=1+b/a,\qquad W=X/\alpha=R_0.
$$

Use the normalized $x,y,z,w,r,D,P$ of the main note. Here capital $W$ denotes a constant bound on the normalized variable $w$. For a positive trajectory let $K$ be its compact omega-limit set. On $K$, maxima of $x$ and $w$ along complete trajectories have zero derivative. Since $x'\le a+b-ax$ and $w'/w=\gamma(x/D-w)$, we have $x\le X$, $w\le W$ on $K$.

In each argument below the energy is nonnegative, vanishing only at the equilibrium. Its derivative is strictly negative off equilibrium on $K$ and in a neighborhood of equilibrium. This suffices. At a point maximizing the energy on $K$, the derivative on a complete trajectory in $K$ must be zero. Thus the maximum is zero, so $K$ is the equilibrium alone. Compactness gives convergence. Positivity of the minimum on a sufficiently small sphere and local decrease give Lyapunov stability.

## A smaller weight on the limit set

Define

$$
\ell=\frac{\log((W^s-1)/(s(W-1)))}{\log W},\qquad
\theta=\gamma\ell,\qquad v=\max(\ell-t,0),\qquad m(x)=\frac{xL(x)}{(x-1)^2}
$$

with $m(1)=1/2$. Put

$$
J_*(v,W)=\begin{cases}
1&0\le v\le1,\\
v/(1-W^{-v})-1/(W-1)&v>1 .
\end{cases}
$$

**Criterion B.** Global asymptotic stability follows if

$$
a+b\ge\theta m(X),\qquad s\ge v J_*(v,W).
$$

Use $\mathcal U$ in Section 4 of the main note with this new $\theta$. We have $0<\ell<s-1$ by the strict bounds on the average of $q^{s-1}$ over $[1,W]$. Put $u=t-\ell$, so $s+u>1+t$. Differentiation still gives (4) there, except that the middle remainder is now $1-w^s+s w^\ell(w-1)$ and the prefactor of $Q$ uses the new $\ell$. The identity follows from $(y/z)^\theta=w^\ell$.

First, $m(x)=\int_0^1 qx/(1-q+qx)\,dq$ is increasing. The cost in the first line of (4), before division by $b$, equals

$$
\frac{(x-1)^2}{x}(a+b-\theta m(x))+\theta P L(x),
$$

positive for $x\ne1$ on $K$ and near equilibrium.

Second, $f(h)=\log\int_0^1(1-q+q\exp h)^{s-1}\,dq$ is strictly convex with $f(0)=0$. Indeed for $0<q<1$ the logarithm of the integrand has strictly positive second derivative, and integration preserves log-convexity by Hölder's inequality. Thus $f(h)/h$ increases strictly, extended by continuity across zero. At $h=\log w$ the integral equals $(w^s-1)/(s(w-1))$ with limiting value 1. Comparing the secant slopes at $\log w$ and $\log W$ gives

$$
1-w^s+s w^\ell(w-1)\ge0\qquad (0<w\le W).
$$

When $w<1$ both the logarithm and $w-1$ reverse the comparisons. Equality requires $w=1$ or $w=W$. The latter cannot occur on $K$ with $x=1$, since then $w'/w\le\gamma(1/\alpha-W)<0$ at a maximum.

Third, if $u\ge0$ the original sign proof of $Q$ applies. For $u=-v<0$, use $T_j(w)=w^j-1-j(w-1)$ to obtain

$$
Q=T_{s-v}-T_{-v}+\frac{s}{v}(1-w^{-v})(w-1).
$$

Here $s-v>1$. For $0<v\le1$ the last two terms sum to $(s/v-1)(1-w^{-v})(w-1)-T_{1-v}\ge0$. If $v>1$, for $w\ne1$ the ratio

$$
j(w)=\frac{T_{-v}(w)}{(1-w^{-v})(w-1)}=\frac{v}{1-w^{-v}}-\frac1{w-1}
$$

extends at 1 with value $(v+1)/2$ and is nondecreasing. Indeed $j'(w)=1/(w-1)^2-v^2 w^{v-1}/(w^v-1)^2\ge0$ since $|\sinh(vh)|\ge v|\sinh h|$ for $h=(\log w)/2$, by convexity on the positive half-line and oddness. Thus $j(w)\le j(W)$ and criterion B gives $Q\ge0$. At $w=1$, $Q=0$ directly and the first square in $E_\theta$ still forces $r=1$ for equality. This proves the required strict decrease.

For example, $p=0,\gamma=1/3,a=b=1/5,\alpha=1/2$ gives $X=2,W=4,s=3$ and $\ell=\log(7)/\log(4)<3/2$. Then $\theta<1/2$, $m(2)=2(1-\log 2)<2/3$, and $vJ_*(v,W)\le v^2<9/4<3$ since $v>1$ and $j(w)$ increases to $v$. The rate condition in the main note fails for its original weight at these parameters.

## A test independent of the rate sum

Take $t<\alpha$ and put $c=B_{-t}(W)/(W-1)$, using $B_0(W)=\log W$.

**Criterion C.** Global asymptotic stability also follows under the two inequalities

$$
s-1\le 2\sqrt{s(\alpha-t)},\qquad
\frac{W^s-1}{W-1}-s\le2\sqrt{s(\alpha-t)c}.
$$

Here $b/a$ enters through $W$. No lower bound on $a+b$ is needed. Write $D(q)=\alpha+\beta q$, $G(q)=q(q-1)/D(q)$. Use

$$
\mathcal F= L(x)/b+\alpha L(y)
+\beta\int_z^y (q-q^p z^{1-p})\,\frac{dq}{q}
+\beta s\int_1^z G(q)\,\frac{dq}{q}.
$$

Each term is nonnegative by the endpoint order and the signs of the integrands. The only zero is the equilibrium. The partial derivatives in $\log y$ and $\log z$ are $y-D(r)$ and $\beta s(G(z)-zB_t(w))$. The identity in Section 3 gives $\mathcal F'=-(1+a/b)(x-1)^2/x-\beta E$, where

$$
\begin{aligned}
E&=(r-1)(y/D(r)-1)+s(zB_t(w)-G(z))(w-1)\\
&=\frac{\alpha(r-1)^2}{D(r)}+G(r)T_s(w)+s(G(r)-G(z)+zB_t(w))(w-1).
\end{aligned}
$$

Since $G''(q)=2\alpha/D(q)^3>0$ and $G'(0)=-1/\alpha$, its divided differences are at least $-1/\alpha$. Use $r-z=t z B_t(w)$ and $zB_t(w)=rB_{-t}(w)$ to get

$$
(G(r)-G(z)+zB_t(w))(w-1)\ge(1-t/\alpha)r B_{-t}(w)(w-1).
$$

This also holds for $r=z$. For $0<w\le W$ the two inequalities of criterion C yield

$$
T_s(w)\le 2\sqrt{s(\alpha-t)B_{-t}(w)(w-1)} .
$$

Indeed $B_{-t}(w)/(w-1)=\int_0^1(1+q(w-1))^{-t-1}dq$ decreases, extended by 1 at 1. For $w<1$ this ratio is at least 1 and $T_s(w)\le(s-1)(1-w)$. For $w>1$ it is at least $c$ and $T_s(w)/(w-1)\le(W^s-1)/(W-1)-s$ by convexity.

For $r\ge1$ all terms in the resulting lower bound for $E$ are nonnegative, and equality requires $r=w=1$. For $r<1$ and $w\ne1$ use $D(r)>r$ to get

$$
D(r)E>\alpha(1-r)^2-r(1-r)T_s(w)+s(1-t/\alpha)r^2B_{-t}(w)(w-1)\ge0
$$

by the arithmetic-geometric mean and the bound on $T_s$. At $w=1$ the first square suffices. This proves the claimed decrease.

For example, $p=0,\gamma=1/2,\alpha=4/5,a=1/1000,b=1/10000$ gives $s=2,t=0,W=11/8,c\ge8/11$. The left sides are 1 and $3/8$, so both bounds hold. Criterion B fails because $\ell\ge1/2$ by the arithmetic-geometric mean and $m(X)\ge1/2$, giving $\theta m(X)\ge1/8>a+b$.

## Why the original global sign proof stops

The [arithmetic checks](limits.py) include two counterexamples to extending the original weight $\theta=1-p-\gamma$ without restrictions. At $p=0,\gamma=1/4,x=1,y=160,z=10,\alpha=1/50,a=b=1$ the original $E_\theta=-84001/1473$. At $p=0,\gamma=1/2,x=2,y=z=20,\alpha=1/2,a=b=1/1000$ one gets $b y^\theta\mathcal U'\ge3847/42000>0$ using $L(2)\ge1/4$. These examples refute global decrease of a particular function. Neither establishes instability. The remaining [numerical checks](limits.txt) are a finite consistency test for criterion B.
