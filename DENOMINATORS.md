# A nondecreasing denominator for the normalized equations

The entropy of [Section 2](NOTE.md) admits a generalization. The argument here is analytical. Only the affine, strictly increasing case with $p>1$ has supporting Lean calculations in this repository.

**Proposition.** Let $p\ge1$, $a\ge0$, $b,\gamma>0$. Let $D:(0,\infty)\to(0,\infty)$ be nondecreasing and continuously differentiable with $D(1)=1$. Write

$$
r=y^p z^{1-p},\qquad w=(y/z)^\gamma,\qquad P=x/D(r).
$$

For the abstract system

$$
x'=a+b-(aD(r)+by)P,\qquad
(\log y)'=P-1,\qquad (\log z)'=w-1
$$

the point $(1,1,1)$ is globally asymptotically stable on the open positive orthant. Flat intervals and constant $D$ are allowed.

## Proof

Put $C=(1+(p-1)w)/p$, so $r'=pr(P-C)$. Define $L(q)=q-1-\log q$ and

$$
\begin{aligned}
g(s)&=\log\left(\frac{1+(p-1)s^{\gamma/p}}p\right),\\
H(t)&=\int_1^t\frac{D(u)-1}{u}\,du,\qquad
K(r,z)=\int_z^r D'(u)g(u/z)\,du .
\end{aligned}
$$

Both integrals are nonnegative for either ordering of their limits, since $D$ and $g$ are nondecreasing with $D(1)=1$ and $g(1)=0$. Use the energy

$$
\mathcal E=D(r)L(P)+bL(y)+\frac ap\big(H(r)+(p-1)H(z)\big)+K(r,z).
$$

The lower endpoint in $K_z$ contributes zero. The other partial derivative is $K_r=D'(r)\log C$. By the chain rule,

$$
\begin{aligned}
\mathcal E'={}&-(a+b)(P-1)^2/P-prD'(r)(P-C)(\log P-\log C)\\
&-\frac{a(p-1)}p (D(r)-D(z))(w-1)\\
&-(w-1)\int_z^r D'(u)(u/z)g'(u/z)\,du\ \le0 .
\end{aligned}
$$

Here $w-1$ has the sign of $r-z$. In particular, the last integral has that same weak sign. For $p=1$, $C=1$ and $g$ vanishes identically.

The energy bounds $bL(y)$, so $y$ remains in a compact positive interval. The filter $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ traps $z$ in that interval enlarged to contain $z(0)$. This bounds $r$ and hence $D(r)$ above and away from zero. Now $D(r)L(P)$ bounds $P$ and $x$ the same way. The solution continues for all positive time.

Through any limit point the forward orbit has constant energy, so the first term forces $P=1$ throughout. Along it $y=c$ is constant. The filter gives $z\to c$, hence $r\to c$ and $x=D(r)\to D(c)$. Meanwhile $x'\to a(1-D(c))+b(1-c)$. A finite limit for $x$ forces this limiting derivative to vanish. Monotonicity and $b>0$ imply $c=1$. The orbit thus approaches $(1,1,1)$, so its constant energy is zero.

It follows that the energy of the original solution tends to zero. Therefore $y\to1$, $z\to1$ by the filter, then $D(r)\to1$, $P\to1$ and $x\to1$. For Lyapunov stability, small initial energy traps $y$ uniformly close to 1. If $z(0)$ is also close to 1, the filter gives the same for $z$, and continuity then keeps $D(r)$ close to 1. Small $D(r)L(P)$ keeps $P$ and $x$ close to 1. Initial closeness to the equilibrium suffices for these bounds by continuity of the energy there.

For the affine choice $D(r)=1+\beta(r-1)$, $H(t)=\beta L(t)$ and $K(r,z)=\beta z J(r/z)$, recovering the formula in the main note.
