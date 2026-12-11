# Global stability for $\delta>\mu$ via two linear filters

**Result.** The [Lean theorem](FilterGlobal.lean) applies under the hypotheses of [Section 1 of the main note](NOTE.md), including $R_0>1$. The endemic equilibrium is Lyapunov stable and attracts every positive forward solution when $\delta>\mu$. This guide treats the autonomous ODE. It assumes a solution on the whole forward half-line.

The proof uses the energy weighted by $1/D$ from Section 6 of [bdolan02’s note](NOTE.md). Two changes simplify that argument. Every positive solution enters the required region in finite forward time. A single comparison, split only by the order of $y$ and $z$, controls the cross term throughout $0\le p<1$, $0<\gamma\le1-p$, including $p=0$. The [earlier theorem](Global.lean) supplies $p+\gamma\ge1$ and zero saturation. [Equal rates](Stability.lean) are covered separately. Together these give all exponents for $\delta\ge\mu$. The general case below that rate threshold remains open.

## Entry into the region

Use time $\mu t$ and set $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$. Assume $a=\delta/\mu>1$, $b=Q_\ast/V_\ast>0$, $\alpha=(1+\omega M_p Q_\ast)^{-1}=1-\beta\in(0,1)$ and $0\le p\le1-\gamma$ with $\gamma>0$. Write $Y=y^\gamma$, $Z=z^\gamma$, $W=Y/Z$, $r=y^pz^{1-p}$, $D=\alpha+\beta r$ and $P=x/D$. The [normalized equations](FilterOrbit.lean) give

$$
x'=a(1-x)+b(1-yP),\qquad y'=y(P-1),\qquad Z'=\gamma(Y-Z).
$$

Write $d=b/a$, $n=x+by$, $c=1+d$ and $k=(a-1)d$. The [filter coordinate](FilterState.lean) is

$$
f=1+\frac{n-1-b}{k}=\frac{n-c}{k},\qquad
f'=a(y-f),\qquad x=1-d(y-1)+(a-1)d(f-y).
$$

We claim that $c<n<a+b$ is forward invariant and eventually holds for every positive forward solution. Indeed,

$$
(n-c)'+a(n-c)=b(a-1)y,\qquad
(a+b-n)'+(a+b-n)=(a-1)x.
$$

Both right sides are positive, proving invariance by integrating factors. For lower entry, $u=(n-c)/y$ satisfies $u'=b(a-1)-(a-1+P)u$. While $u\le0$ its derivative is at least $b(a-1)>0$.

For upper entry choose $N>\max(n(0),a+b)$. The second identity gives $n<N$ and hence $by<N$. Since $P\le x/\alpha$,

$$
x'\ge a+b-(a+N/\alpha)x .
$$

Thus $x$ stays above a positive constant $m$ chosen smaller than both $x(0)$ and $(a+b)/(a+N/\alpha)$. While $n\ge a+b$, the derivative of $a+b-n$ is at least $(a-1)m>0$. This proves [finite entry](FilterEntry.lean) through both bounds. Thereafter $f>0$ and $d(f-1)<1$.

## Energy and derivative

Set $G(u)=u^\gamma-1$, $H(u)=\int_1^u G(v)\,dv$, $L(u)=u-1-\log u$, $s=(1-p)/\gamma$ and $\eta=(a-1)/a$. On the enlarged region $x\ge0$, $y,z,f>0$, $d(f-1)\le1$, use

$$
U=\frac{L(Y)}{\gamma}+\eta d\,\frac{H(f)}{D}
+\frac{\beta}{\gamma}\int_1^Z\frac{t^s-1}{\alpha+\beta t^s}\,dt .
$$

All three terms are [nonnegative](FilterContinuous.lean). They vanish together precisely at $y=f=z=1$, which forces $x=1$. Write $r_1=z^{1-p}$, $D_1=\alpha+\beta r_1$ and define

$$
\begin{aligned}
A&=(y-1)G(y),\qquad B=(y-f)(G(y)-G(f)),\\
R&=\frac{(r-r_1)G(y)}{D_1}+\frac{D}{D_1}(r_1-1)G(z),\\
\sigma&=\frac{\beta r}{D},\qquad
C=\sigma[1-pP-(1-p)W]=-D'/D .
\end{aligned}
$$

Here $A,B,R\ge0$ by monotonicity, $R>0$ if $z\ne1$, and $C\le\sigma<1$. Using $D(P-1)=x-D$ and $(r-1)D_1-D(r_1-1)=r-r_1$, [differentiation](FilterDerivative.lean) gives

$$
-DU'=d\big[A+(a-1)B-\eta C H(f)\big]+\beta R .
$$

## Strict decrease

Convexity of $H$ gives $H(y)\le A$ and $H(f)-H(y)\le G(f)(f-y)$. Consequently

$$
H(f)\le A+B+G(y)(f-y)=B+G(y)(f-1).
$$

**Outside $f>y>1$.** If $G(y)(f-y)>0$, then $f<y<1$. Concavity of $u^\gamma$ gives $(G(y)-G(f))/(y-f)\ge -G(y)/(1-y)$, hence $G(y)(f-y)\le\sqrt{AB}$. In all these cases

$$
\eta H(f)\le\eta(\sqrt A+\sqrt B)^2\le A+(a-1)B .
$$

The last difference equals $(\sqrt A-(a-1)\sqrt B)^2/a$. If $H(f)>0$, then $C<1$ makes the [bound on $\eta C H(f)$](FilterBudget.lean) strict. If $H(f)=0$, then $f=1$, and either $A>0$ or $y=1$. At $y=f=1$ the term $\beta R$ gives strictness if $z\ne1$.

**The sector $f>y>1$.** Put $\Delta=f-y$ and $T=pP+(1-p)W$. The central [cross-term estimate](FilterCross.lean) is

$$
d C(f-1)G(y)\le dA+\beta R .
$$

Indeed $d\Delta\le1$ and $x(f-1)\ge\bigl(1-d(y-1)\bigr)(f-1)\ge\Delta$ by $d(f-1)\le1$. It suffices to find $j,h\ge0$ such that

$$
T(f-1)\ge j\Delta,\qquad \sigma(1-j)\le\beta h,\qquad hG(y)\le R .
$$

These imply $C(f-1)\le\sigma(y-1)+\sigma(1-j)\Delta\le y-1+\beta h\Delta$. Multiply by $dG(y)$ and use $d\Delta\le1$.

* If $z\le y$, then $D\le y$, $W\ge1$, so $T(f-1)\ge(p/y+1-p)\Delta\ge y^{-p}\Delta$ by concavity. Take $j=y^{-p}$ and $h=(r-r_1)/D_1$. Since $D\ge D_1$, we have $\sigma(1-j)=\beta(r-r_1)/D\le\beta h$. The first term of $R$ is $hG(y)$.
* If $z\ge y$, then $1\le D\le r$ and $r\ge z^\gamma$, using $\gamma\le1-p$. Thus $P(f-1)\ge\Delta/r$ and $W\ge1/r$. Take $j=1/r$ and $h=r-1$. Then $\sigma(1-j)=\beta(r-1)/D\le\beta h$. Replacing $G(z)$ by $G(y)$ in $R$ gives the lower bound $(r-1)G(y)$ by the identity for $D_1$.

For $C\ge0$, combine the cross-term estimate with $H(f)\le B+G(y)(f-1)$ to obtain $dCH(f)\le dA+dB+\beta R$. For $C<0$ the same bound is immediate. Since $\eta<1$, $\eta\le a-1$ and $A>0$, the [loss is strictly positive](FilterSign.lean).

## Trapping and convergence

After entry at time $T_0$, $L(Y)\le\gamma U(T_0)$ bounds $Y$ and $y$ above and away from zero. The two [linear filter equations](FilterFlow.lean) keep $Z$ and $f$ between positive finite bounds determined by these ranges and their values at entry. In coordinates $(n-1-b,Y,Z)$ take a closed box respecting $0<m_f\le f\le1+1/d$. Map it back by $y=Y^{1/\gamma}$, $z=Z^{1/\gamma}$, $W=Y/Z$ and $x=n-by$, then intersect with $x\ge0$. This gives a [compact trapping set](FilterTrap.lean) in the enlarged region, where strict decrease holds even at $x=0$. A [common trap](FilterCompact.lean) works for any family with common upper bounds on $U,Z$ and positive lower bounds on $f,Z$ at entry.

The equilibrium lies strictly inside the invariant region. On each sufficiently small sphere around it the continuous energy has a positive minimum, so sufficiently close forward trajectories cannot exit. This gives Lyapunov stability. If a trapped trajectory avoided any fixed neighborhood, the continuous loss $-U'$ would have a positive minimum on the remaining compact set, contradicting $U\ge0$. Attraction now follows from stability. The [normalization and its inverse](Forward.lean) transfer both conclusions to the original variables.

The [comparison with PR 32](FORMAL.md#check-the-proposed-formulation) checks this implication together with the earlier cases using the proposed definitions of solution, equilibrium and stability.
