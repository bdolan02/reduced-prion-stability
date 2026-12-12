# Two pointwise limitations on the low-exponent proofs

These tests concern Lyapunov functions on the entire positive orthant. They exhibit points of increase. They imply neither an unstable equilibrium nor a nonconvergent solution. A proof confined to a smaller invariant set could still work.

Use the [normalized coordinates](NOTE.md) with $p=0$, $0<\beta<1$, $D=1-\beta+\beta z$, $w=(y/z)^\gamma$ and $L(u)=u-1-\log u$. Then

$$
 x'=a(1-x)+b(1-xy/D),\qquad (\log y)'=x/D-1,\qquad z'=z(w-1).
$$

## The signed square

[SlowLimit.lean](SlowLimit.lean) tests the [formal derivative](SlowDerivative.lean) for the [signed energy](SIGNED.md) at $a=1/10$, $b=1/20$, $\beta=1/2$. Allow any real multiplier $m$. For every $\gamma>0$ one of two fixed states has strictly positive rate.

Use $(x,w,z)=(1/5,1/4,1)$ for $m\ge0$. Here $0<y=(1/4)^{1/\gamma}<1$, $D=1$ and $D'=-3/8$. The integral in the energy has zero derivative. The first term has derivative $(w-1)(x-1)=3/5$. Also

$$
 S=x-1+b(y-1)\le-4/5,\qquad
 S'=a(1-x)+b(1-y)\le13/100.
$$

Therefore
$$
 (S^2/D)'=|S|\big((3/8)|S|-2S'\big)\ge(4/5)(3/10-26/100)=4/125.
$$

This gives $U'\ge3/5+(16/45)m$ for $m\ge0$. Lean proves the sufficient lower bound $3/5$ for nonnegative $m$. For $m<0$ use $(x,w,z)=(1/5,1,1)$, where $U'=-(64/45)m>0$. Both states even obey $a+b<x+by<1+b/a$. At $\gamma=1/100$ the separate [weighted mixed energy](ZWEIGHT.md) gives a written convergence proof using restrictions on the limit set.

## An arbitrary multiplier depending on the delayed coordinate

This second argument is a written proof. Let $a,b>0$ be arbitrary and $0<\gamma\le1/6$. The family
$$
 U=A(x,y,z)+c(z)D L(y/D)+\phi(z)
$$
cannot satisfy $U'\le0$ on the whole orthant if $A,c,\phi$ are continuously differentiable, $c>0$ and $\nabla A(1,y,z)=0$ for all $y,z>0$. This includes $A=c(z)L(x)/b$. It allows an arbitrary correction $\phi$.

Fix $x=1$ and $z=1/2$, write $g=y/D$, and define the constants $\rho=-D c'(z)/(\beta c(z))$, $\psi=-z\phi'(z)/(\beta c(z))$. Since $D L(y/D)=y-D-D\log(y/D)$, its derivative is $(y-D)(\log y)'-D'\log g$. Substitution gives
$$
 E=-\frac{U'}{\beta c(z)}
 =(z-1)(g-1)+(w-1)\big[z(\log g+\rho L(g))+\psi\big].
$$

If $\rho>1$, then $\log g+\rho L(g)=(1-\rho)\log g+\rho(g-1)\to+\infty$ as $y\downarrow0$. Thus $E\to-\infty$.

Suppose $\rho\le1$. Write $k=1/\gamma\ge6$ and take $w_+=5/3$, $w_-=1/3$, hence $g_\pm=(z/D)w_\pm^k$. We have $z/D\ge1/2$, so $g_+>6$. Bernoulli's inequality with exponent $k/6$ gives

$$
 g_+-g_-\ge\frac{(5/3)^k-1}{2}
 \ge k\frac{(5/3)^6-1}{12}
 > k\frac53>k\log5=\log(g_+/g_-).
$$

For the penultimate comparison the terms through degree four in $\exp(5/3)$ already sum to more than five. Hence $L(g_+)>L(g_-)$. Adding the two rate expressions cancels $\psi$. Replacing $\rho$ by 1 increases or preserves their sum, giving
$$
 E_++E_-\le1-\frac16g_+-\frac56g_-<0.
$$

At least one state has positive energy derivative. This leaves open energies that couple the first coordinate to the other deviations or use additional information about the orbit.
