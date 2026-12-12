# A rate threshold independent of coupling and saturation

**Theorem.** Assume the parameter hypotheses, including $R_0>1$, of [Section 1 of the main note](NOTE.md). Write $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $h=\omega M_p$. For every $\gamma>0$ and $p\ge0$, the endemic equilibrium of the autonomous ODE is Lyapunov stable and attracts every positive forward solution if

$$
a\ge\frac{1}{1+\gamma}.
$$

Lean checks [the combined theorem](UniGlobal.lean) and [the separate sufficient threshold](SlowThreshold.lean) $a_0$ below. The uniform threshold includes equality and is independent of $b$ and $h$. Combining it with the [signed quadratic estimate](SIGNED.md), put

$$
t=\frac{\gamma b}{1+b},\qquad m=\max\{\gamma,\sqrt t\},\qquad
a_0=\frac{m^2+t^2}{(m+t)^2}.
$$

The combined sufficient condition is

$$
p+\gamma\ge1\qquad\text{or}\qquad h=0\qquad\text{or}\qquad
a\ge\min\left\{\frac{1}{1+\gamma},a_0\right\}.
$$

For example, at $\gamma=1/4$ and $b=1/10$, $a_0=61/72$ while the uniform bound gives $4/5$. Conversely, at $\gamma=1/4$ and $b=1$, one has $t=1/8$ and $m=\sqrt t$, so $a_0=9/(9+4\sqrt2)<4/5$.

The [earlier results](FilterGlobal.lean) supply $p+\gamma\ge1$, $h=0$ and $a\ge1$. In particular they cover every $a>0$ when $\gamma\ge1$. The proof below uses the signed sum from [the quadratic estimate](SIGNED.md) and the idea of different weights on either side of equilibrium from [Section 7](NOTE.md). It gives a mathematical proof for the full range $0<\gamma\le1$, $0\le p<1$ under the uniform rate bound.

The [comparison with the proposed statement](FORMAL.md#check-the-proposed-formulation) preserves the original positive forward-solution hypothesis. The formal result proves stability and attraction. The sharpness argument at the end of this guide is a separate analytical result.

## A signed coordinate with two weights

Take $0<a<1$, $b>0$, $\alpha=(1+hQ_\ast)^{-1}$ and $\beta=1-\alpha\in(0,1)$. Use time $\mu$ times the original time and set

$$
x=V/V_\ast,\quad z=Q/Q_\ast,\quad y=zW^{1/\gamma},\quad
r=y^pz^{1-p},\quad D=\alpha+\beta r,\quad P=x/D .
$$

The normalized equations are

$$
x'=a(1-x)+b(1-yP),\qquad
(\log y)'=P-1,\qquad
(z^\gamma)'=\gamma(y^\gamma-z^\gamma).
$$

Write $\kappa=a/(1-a)$ and $\ell=b/\kappa$. The rate bound is equivalent to $\kappa\gamma\ge1$. Put $Y=y-1$ and $F=-(x-1+bY)/\ell$. Differentiating the sum $x+by$ gives

$$
F'=a(Y-F),\qquad D(P-1)=-bY-\ell F-\beta(r-1).
$$

In particular $F$ is defined directly from the state. It may take any sign and can be less than $-1$.

Set $L(u)=u-1-\log u$, $G(u)=u^\gamma-1$, $H(u)=\int_1^u G(v)\,dv$ and $A=YG(y)$. Use

$$
J(F)=
\begin{cases}
\gamma F^2/2,&F\le0,\\
H(1+F)/\gamma,&F>0 .
\end{cases}
$$

[Both branches](UniJ.lean) have value and first derivative zero at $F=0$, so $J$ is continuously differentiable. Its only zero is $F=0$. Consider the [energy](UniDefs.lean)

$$
U=\frac{L(y^\gamma)}{\gamma}+\frac{\ell J(F)}{aD}
+\beta\int_1^z\frac{v^{1-p}-1}{\alpha+\beta v^{1-p}}v^{\gamma-1}\,dv .
$$

Each term is nonnegative. The integral is positive for $z\ne1$ because the integrand has the sign of $v-1$, including the reversed orientation when $z<1$. The energy vanishes precisely at $y=z=1$, $F=0$, hence $x=1$.

## The derivative

Let $r_1=z^{1-p}$ and $D_1=\alpha+\beta r_1$. Write

$$
\begin{aligned}
C&=-D'/D=\frac{\beta r}{D}
  \left[1-pP-(1-p)(y/z)^\gamma\right],\\
R&=\frac{(r-r_1)G(y)}{D_1}+
   \frac{D}{D_1}(r_1-1)G(z).
\end{aligned}
$$

On $x\ge0$, $y,z>0$, we have $C<1$ since $P\ge0$ and $\beta r/D<1$. Both terms of $R$ are nonnegative by monotonicity. The first vanishes identically at $p=0$, and the second is strictly positive whenever $z\ne1$.

The first term of $U$ has derivative $G(y)(P-1)$. The middle one has derivative $\ell[J'(F)(Y-F)+CJ(F)/a]/D$. For the integral use $z^{\gamma-1}z'=G(y)-G(z)$. [Differentiation](UniDerivative.lean), substitution and the identity $(r-1)D_1-D(r_1-1)=r-r_1$ give

$$
-\frac{D}{\ell}U'
=\kappa A+F G(y)-YJ'(F)+FJ'(F)-\frac{C}{a}J(F)+\frac{\beta}{\ell}R . \tag{1}
$$

Denote the right side before $\beta R/\ell$ by $B$.

**When $F\le0$**, equation (1) gives

$$
B=\kappa A+F\big(G(y)-\gamma Y\big)+\gamma F^2\left(1-\frac C{2a}\right).
$$

Concavity at $1$ gives $G(y)\le\gamma Y$. The rate bound implies $2a\ge1$, so $C<1$ makes the coefficient of $F^2$ strictly positive, even at $a=1/2$. Thus $B\ge0$, with equality only at $F=0$ and $y=1$.

**When $F>0$**, write $f=1+F$. The exact identity $(1+\gamma)H(f)=fG(f)-\gamma F$ and $1/a=1+1/\kappa$ give

$$
\gamma B=\gamma\kappa A+\gamma F y^\gamma-yG(f)
 +\left(\gamma-\frac1\kappa\right)H(f)+\frac{1-C}{a}H(f).
$$

[Concavity at $y$](UniBudget.lean) gives $yG(f)\le yG(y)+\gamma y^\gamma(F-Y)$. Thus for either sign of $Y$ the first three terms satisfy

$$
\begin{aligned}
\gamma\kappa A+\gamma F y^\gamma-yG(f)
&\ge(\gamma\kappa-1+\gamma)A+\gamma Y-G(y)\\
&\ge\gamma A .
\end{aligned}
$$

The penultimate term in $\gamma B$ is nonnegative since $\kappa\gamma\ge1$. The last term is strictly positive because $H(f)>0$ and $C<1$.

Together with the sign of $R$, this proves [strict decrease](UniSign.lean), $U'<0$ at every state other than the equilibrium, including the additional face $x=0$.

## Trapping and convergence

Since $L(y^\gamma)\le\gamma U(0)$, the trajectory stays between positive finite bounds in $y$. The linear equation for $z^\gamma$ gives the same conclusion for $z$ using its initial value. The sum $N=x+by$ satisfies $N'=a+b-aN-(1-a)by\le a+b-aN$. Thus $x$ is bounded above. A [closed box](UniCompact.lean) in $(x,y,z)$ allowing $x=0$ is compact and retains the strict sign of (1) away from equilibrium.

The [continuous energy](UniContinuous.lean) has a positive minimum on every sufficiently small sphere about equilibrium. A trajectory starting sufficiently close has energy below that minimum and cannot exit the sphere. This proves Lyapunov stability. If a trapped trajectory avoided a fixed neighborhood of equilibrium, the continuous function $-U'$ would be bounded below by a positive constant on the remaining compact set, contradicting $U\ge0$. Entry into arbitrarily small neighborhoods combined with stability proves convergence. The continuous inverse normalization and positive time scaling transfer both conclusions to the original variables.

## Sharpness for this energy

Fix $0<\gamma\le1$ and $0<a<1$ with $\kappa\gamma<1$, equivalently $a(1+\gamma)<1$. Set $p=0$ and $z=1$. Choose $\beta\in(0,1)$ close enough to $1$ and $y\in(0,1)$ small enough that

$$
C=\beta(1-y^\gamma)>a(1+\gamma).
$$

Here $D=1$ and $R=0$. For each $F>0$, take $b=\kappa/(2F)$ and $x=1/2-bY>0$. This gives the prescribed signed coordinate $F$. The exact positive-branch identity becomes

$$
-\frac{\gamma D}{\ell}U'
=\gamma\kappa A+\gamma F y^\gamma-yG(1+F)
 +\left(1+\gamma-\frac Ca\right)H(1+F).
$$

The coefficient of $H$ is negative. Since $H(1+F)\sim F^{1+\gamma}/(1+\gamma)$ as $F\to\infty$, the right side is negative for large $F$. Hence $U'>0$ at admissible states. All these parameter choices occur in the original model. Take $\mu=V_\ast=1$, $\delta=a$, $Q_\ast=b$, $h=\beta/((1-\beta)b)$, $\tau=1+hb$ and $\lambda=a+b$. These satisfy both equilibrium equations and $R_0>1$.

The threshold is sharp for this particular pointwise test uniformly over $b>0$ and $0<\beta<1$. Failure of this test gives no evidence of instability or of a periodic orbit.

## Calculation checks

Run `python3 -I -B uniform.py` from the repository root. The [checker](uniform.py) takes $\gamma=1/n$, $p=j/n$ and chooses the coordinates as rational powers with rational roots. It differentiates the three terms separately, compares with (1) and checks the signs, including $F=0$, $F<-1$, $p=0$ and $\kappa\gamma=1$. The [output](uniform.txt) also records a positive derivative for $\gamma=1/4$, $p=0$, $a=1/2$, $\beta=9/10$, $y=10^{-4}$, $z=1$, $F=10^8-1$ and $b=1/(2F)$. The finite checks test the formulas. The inequalities above establish the result for real parameters.
