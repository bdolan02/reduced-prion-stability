# The sharp rate has two changes of mode

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Use the [fixed line](EXTENSION.md) of [Gabriel's autonomous ODE](https://doi.org/10.3934/mbe.2015.12.789) through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Time $t$ is original time, the norm is Euclidean, $e=(4202496/257,1,1/514)$ and $\phi_\gamma(t,\xi)$ is the solution from $\xi$. Write $h=1/640$.

**Theorem.** There is a sharp local exponential rate $\rho(\gamma)>0$ for every $0<\gamma\le h$. On every closed subinterval $J$ of $(0,1/1250]$ and every compact set $K$ of positive initial states, for some finite $C_{J,K}$ one has
$$
 \|\phi_\gamma(t,\xi)-e\|\le C_{J,K}\exp(-\rho(\gamma)t)\|\xi-e\|
 \qquad(\xi\in K,\ \gamma\in J,\ t\ge0).
 \tag{1}
$$
At a fixed parameter a larger exponent is impossible on any neighborhood of $e$. The best common exponent for all such $K$ on $J$ is $\min_J\rho$. It is enough to check the endpoints of $J$ and the local minimum below when it lies inside $J$.

The earlier [rate theorem](../ten-thousand/RATE.md) proved strict increase on $[1/10000,h]$. On the full interval $(0,h]$ the slowest mode changes twice, and the rate also has a smooth local minimum. The approximations in this table are for orientation. See [rational brackets](rate.txt).

| Exponent interval | Mode realizing $\rho$ in the interior | Direction |
|---|---|---|
| $(0,\gamma_1]$ | Real eigenvalue | Increasing |
| $[\gamma_1,\gamma_m]$ | Conjugate pair | Decreasing |
| $[\gamma_m,\gamma_2]$ | Conjugate pair | Increasing |
| $[\gamma_2,h]$ | Real eigenvalue | Increasing |

$$
 \gamma_1\simeq1.1837753620\cdot10^{-7},\qquad
 \gamma_m\simeq3.5778164365\cdot10^{-6},\qquad
 \gamma_2\simeq1.2230896418\cdot10^{-4}.
$$

Both equalities of real parts involve three distinct eigenvalues. At the left edge $\rho(\gamma)=257\gamma+O(\gamma^2)$. Hence no common positive exponential rate works throughout $0<\gamma\le1/1250$, even allowing different finite multipliers at each parameter on a neighborhood of $e$. The [multiplier theorem](UNIFORMITY.md) addresses (1) when the rate follows $\gamma$ all the way down to zero. None of these changes locates failure of global attraction.

## 1. The spectral calculation

Let $a=1/16384$, $b=a/513$, $A=a+b$, $\beta=256/513$, $u=A+\gamma$, $v=b+(A+\beta)\gamma$. In coordinates
$$
 (x,U,V)=(V_{\rm original}/V_*,\ \log(W^{1/\gamma}Q/Q_*),\ \log(Q/Q_*))
$$
the Jacobian and its characteristic polynomial are
$$
 L_\gamma=\begin{pmatrix}
 -A&-b&b\beta\\ 1&0&-\beta\\ 0&\gamma&-\gamma
 \end{pmatrix},\qquad
 P_\gamma(z)=z^3+u z^2+v z+\gamma(b+a\beta).
$$
For $\gamma>0$ the chart is a diffeomorphism. For $\gamma=0$ only the normalized polynomial and matrix are being continued. We have
$$
 P_\gamma'(z)=3(z+u/3)^2+b-A^2/3+\gamma(A+3\beta-\gamma)/3>0
$$
on the real axis for $0\le\gamma\le h$. Hence the roots are a simple real root $-w$ and a simple nonreal pair $-r\pm i\omega$, with $\omega>0$ and $2r=A+\gamma-w$. The coefficients satisfy the strict cubic Hurwitz inequalities at $\gamma>0$ by [the earlier calculation](../ten-thousand/EXTENSION.md). In particular $0<w<A+\gamma$ and $r>0$. At zero $w=0$ and $r=A/2$. All three roots are smooth.

Set
$$
 Q(w)=w^2-(A+\beta)w+b+a\beta,\qquad R(w)=w(w^2-Aw+b).
$$
These two polynomials are local notation. The root identity $\gamma Q(w)=R(w)$ and $4b>A^2$ give $Q(w)>0$ for $\gamma>0$. Implicit differentiation gives
$$
 w'=\frac{Q(w)}{P'_\gamma(-w)}>0,\qquad w'(0)=\frac{b+a\beta}{b}=257.
$$

There is also a strict bound $\rho(\gamma)<257\gamma$ for all $0<\gamma\le h$. Indeed
$$
 257\gamma-w=\frac{w^2(256w+\beta-256A)}{Q(w)}>0 .
$$

The cubic
$$
 C(\gamma)=P_\gamma(-u/3)=2u^3/27-uv/3+\gamma(b+a\beta)
$$
has the sign of $w-r$. Its second derivative $4u/9-2(A+\beta)/3$ is strictly negative. The signs at $0,a,h$ are respectively negative, positive, negative. Thus there are exactly two crossings $\gamma_1<a<\gamma_2$. The rate $\rho=\min(w,r)$ comes from $r$ between them and $w$ outside.

The sign of $r'$ is that of
$$
 D(\gamma,w)=P_\gamma'(-w)-Q(w)
 =2w^2+(\beta-A-2\gamma)w+(A+\beta)\gamma-a\beta.
$$
Both partial derivatives are positive in the range under consideration, by $\beta>A+2h$ and $A+\beta>2(A+h)$. Since $w$ increases, $D$ increases along the root. We have $D(0,0)<0$. Also $P_\gamma(-a)=b(1-a)(\gamma-a)$ gives $w(a)=a$ and $D(a,a)>0$. There is exactly one minimum of $r$, at $\gamma_m$.

One can express the minimum using a single square root. With $c=b+a\beta$ and $G(w)=R(w)/Q(w)$, expansion gives
$$
 Q(w)D(G(w),w)=\beta\big[-(b+\beta)w^2+2cw-ac\big].
$$
Write $q=\sqrt{(1-a)/257}$. Since $a(b+\beta)=c(1-q^2)$, the smaller root is $w_m=a/(1+q)$ and the other is larger than $a$. Now $Q(w_m)=q(c-w_m^2)$ and $R(w_m)=w_mQ(w_m)+\beta w_m(w_m-a)$. Hence
$$
 \gamma_m=w_m-\frac{\beta w_m^2}{c-w_m^2},\qquad
 \rho(\gamma_m)=\frac{A}{2}-\frac{\beta w_m^2}{2(c-w_m^2)} .
$$
The rate formula uses the ordering proved next.

The [exact script](rate.py) bisects $C$ on each side of $a$. It finds the minimum by bisecting $D(G(w),w)$ on $[0,a]$, where $G(w)=R(w)/Q(w)$ is the inverse of the increasing $w(\gamma)$ there. All comparisons are rational. They prove
$$
 0<\gamma_1<\gamma_m<1/131328<1/10000<\gamma_2<1/1250.
$$
Thus the entire new interval of the [finite calculation](EXTENSION.md) belongs to the increasing conjugate-pair branch. The two additional changes both lie in the range of the [small-exponent energy theorem](../periodic-fold/ENERGY.md).

## 2. Attainment and sharpness

On a compact subinterval of $(0,h]$, simplicity and compactness bound the spectral projections uniformly. In original coordinates this yields a linear evolution bound $B e^{-\rho(\gamma)t}$. The nonlinear remainder in a common ball is at most $D_0$ times the square of the displacement. For $U(t)=e^{\rho(\gamma)t}\|\phi_\gamma(t,\xi)-e\|$, variation of constants gives
$$
 U(t)\le B U(0)+BD_0\int_0^t e^{-\rho(\gamma)s}U(s)^2\,ds.
$$
Since the minimum rate is positive on this interval, a sufficiently small $U(0)$ implies $U(t)\le2BU(0)$ by a first-contact argument. In particular the exact rate is attained locally. On $J\times K$, [global attraction](EXTENSION.md), continuous dependence and a finite subcover bound the time to enter this ball. A uniform finite-time Lipschitz estimate relative to equilibrium up to that time proves (1), as in [the previous proof](../ten-thousand/RATE.md). The compactness requirement on $K$ cannot be dropped there.

Differentiating any proposed stronger local estimate at the equilibrium bounds the linear evolution with that rate. Its spectral radius is exactly $e^{-\rho(\gamma)t}$, so no larger exponent is possible. A compact ball at a minimizing parameter gives sharpness for the class of all $K$. Individual trajectories may converge faster.
