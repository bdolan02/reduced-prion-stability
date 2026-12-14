# The interval persists under changes of the parameters

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

We give a qualitative extension of the [fixed-line result](EXTENSION.md). Use [Pierre Gabriel’s positive autonomous equations](https://doi.org/10.3934/mbe.2015.12.789) with $R_0=\lambda\tau/(\delta\mu)>1$, positive rates, $M_p>0$, $\omega\ge0$ and $p\ge0$. Write $(V_*,1,Q_*)$ for the positive equilibrium and
$$
 a=\delta/\mu,\qquad b=Q_*/V_*,\qquad
 \beta=\frac{\omega M_p Q_*}{1+\omega M_p Q_*},\qquad
 \theta=(a,b,\beta,p).
$$
The parameter line through [Taprooted’s periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) is
$$
 \theta_0=(1/16384,\ 1/8404992,\ 256/513,\ 0).
$$

**Theorem.** There are a relative open neighborhood $\mathcal U$ of $\theta_0$ and a number $\epsilon>0$ such that the following hold for every $\theta\in\mathcal U$.

1. The positive equilibrium is globally asymptotically stable for **all** $0<\gamma\le 1/1250+\epsilon$.
2. The periodic fold continues to a smooth function $\gamma_f(\theta)$. At the fold there is a positive periodic orbit. For every $\gamma_f(\theta)<\gamma\le1/640$ there are at least two distinct positive periodic orbits, one attracting and one of saddle type. The equilibrium remains locally asymptotically stable.
3. There is a least exponent $\gamma_*(\theta)>0$ at which the equilibrium fails to attract every positive solution. It satisfies
$$
  1/1250+\epsilon<\gamma_*(\theta)\le\gamma_f(\theta)<.000829.
$$
The function $\gamma_*$ is lower semicontinuous on $\mathcal U$. At any point of equality with $\gamma_f$ it is continuous.

In particular the same neighborhood works for arbitrarily small positive $\gamma$ and includes positive incidence exponents $p$. This argument gives no numerical radius or value of $\epsilon$. The explicit endpoint verified on the central line remains $1/1250$. There is no assertion of equality between first failure and the fold.

The proof adapts the earlier [small-exponent argument](https://github.com/bdolan02/reduced-prion-stability/blob/07d4baa5b54bc34b2058fdb3e3eab284ad21df27/SLOW.md) and [persistence argument](https://github.com/bdolan02/reduced-prion-stability/blob/07d4baa5b54bc34b2058fdb3e3eab284ad21df27/KINETIC.md#6-persistence-near-each-parameter-point). A second rescaling of possible counterexamples near the equilibrium handles the vanishing spectral gap at zero. For the upper bound we use the [fold](../periodic-fold/PROOF.md) and [validated periodic continuation](../periodic-fold/CONTINUATION.md).

## 1. Normalization and compactness

Use time $\mu t$, $x=V/V_*$, $y=W^{1/\gamma}Q/Q_*$, $z=Q/Q_*$, $\alpha=1-\beta$, $A=a+b$, $D=\alpha+\beta y^p z^{1-p}$ and $P=x/D$. Since $\lambda=\delta V_*+\mu Q_*$ and $\tau V_*=\mu/\alpha$, the equations are
$$
 x'=A-ax-byP,\qquad (\log y)'=P-1,\qquad
 (\log z)'=(y/z)^\gamma-1 . \tag{1}
$$
The inverse uses $W=(y/z)^\gamma$. These are smooth changes at every positive exponent. Conversely any $a,b>0$, $0\le\beta<1$ and $p\ge0$ can be realized with $\mu=V_*=M_p=1$, $Q_*=b$, $\delta=a$, $\lambda=a+b$, $\tau=1/\alpha$, $\omega=\beta/(\alpha b)$. Thus the relative neighborhood varies the four normalized parameters independently within their domain.

In coordinates $(x-1,\log y,\log z)$ the derivative at equilibrium is
$$
 L=\begin{pmatrix}
 -A&-b(1-\beta p)&b\beta(1-p)\\
 1&-\beta p&-\beta(1-p)\\
 0&\gamma&-\gamma
 \end{pmatrix}.
$$
The characteristic coefficients after the leading 1 are $c_1=A+\beta p+\gamma$, $c_2=b+a\beta p+(A+\beta)\gamma$ and $c_3=\gamma(b+a\beta)$. They are positive, and
$$
 c_1c_2-c_3=Ab+\gamma(A^2+b\beta)+\gamma^2(A+\beta)
         +\beta p c_2+(A+\gamma)a\beta p>0 .
$$
This gives local asymptotic stability for positive exponents. The [exact script](robust.py) checks the polynomial identities here and in the limiting argument below. Each identity uses one more distinct value per variable than its degree bound, so interpolation checks the full polynomial. See [the expected output](robust.txt).

We work near $\theta_0$ with $0\le p<1$ and $0<\gamma<1$. Since $N=x+by$ satisfies $N'=A-ax-by$, it bounds $x,y$ above along each positive orbit. The equation $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ then bounds $z$ above. If $y\le B$ then $x'\ge A-(a+bB/\alpha)x$, and both log derivatives are bounded below by $-1$. This gives global forward existence and positivity.

For each fixed positive exponent the forward closure is compact in the positive octant. Indeed take $e>0$ small with $e<\alpha$ and $2e<1$. On an excursion $y\le e$, comparison as above forces $x>1$ after bounded time because $A/(a+be/\alpha)>1$. While $z\ge2e$ its log derivative is at most $2^{-\gamma}-1<0$, so it reaches $2e$ or below within bounded time and cannot cross back up during the excursion. Then $D\le1$ and $y'>0$. The lower log derivative bound controls the preceding portion and a possible initial excursion. The minimum bound on $y$ transfers to $z$ by the filter equation for $z^\gamma$.

On compact positive invariant sets made of entire trajectories, the upper bounds and the lower bound for $x$ can be chosen independently of initial conditions and uniformly for parameters near $\theta_0$. Use extrema of $N,x,z$ to get
$$
 N\le A/\min(1,a),\qquad x\ge A/(a+bB/\alpha),\qquad
 \max z\le\max y
$$
with one common upper bound $B>1$ on $x,y,z,N$. If $\gamma$ is bounded away from zero, the excursion time above is uniform on a small closed parameter neighborhood. At a minimum of $y$ below $e$, the preceding interval of that length must include $y>e$, since otherwise $y'>0$ at its minimum. Consequently the lower bounds on the invariant sets are uniform as well.

It follows that global attraction is open relative to these parameters at every positive exponent where it holds. Otherwise take failures tending to a stable parameter. A single attracting neighborhood of $(1,1,1)$ works for all sufficiently nearby parameters, by a quadratic Lyapunov function for the limiting Hurwitz matrix and smooth dependence. The omega-limit sets of nonconverging orbits are nonempty, compact, invariant and avoid this neighborhood. Take one point on each set. A positive subsequential limit has an orbit entering the open neighborhood in finite time, contradicting continuous dependence.

## 2. One neighborhood down to arbitrarily small exponents

Suppose failures approach $\theta_0$ with $\gamma_n\downarrow0$. Take compact invariant sets $K_n$ as above, avoiding the equilibrium. They lie in the common upper bounds of Section 1. Write subscripts $n$ on parameters when needed.

First, $\limsup\max_{K_n} z\le1$. Otherwise fix $\delta_1>0$ and take a subsequence and entire trajectories with $z(0)=\max z\ge1+\delta_1$, hence $y(0)=z(0)$. On each fixed $[-T,0]$ and for sufficiently large $n$ we have $z\ge1+\delta_1/2$ since $z'\le\gamma_n(y-z)\le\gamma_n B$ by concavity. Also $y\ge e^{-HT}$ there for a fixed upper bound $H$ on $P-1$. As $p_n\to0$, this ensures $D\ge1+\nu$ for some fixed $\nu>0$ independent of $T$ once $n$ is large enough for that $T$.

Integrate the filter on this interval. Maximality at time zero gives $\int y^{\gamma_n}\ge\int z^{\gamma_n}\ge T$, so Jensen's inequality gives $\int y\ge T$. Integrating $N'$ yields $\int x\le T+B/a_n$. Thus
$$
 -\log B\le \log\frac{y(0)}{y(-T)}
       \le\frac{B/a_n-\nu T}{1+\nu}.
$$
Choose $T$ sufficiently large and then $n$ sufficiently large for a contradiction.

Now choose $\delta_1$ so small that $1+\delta_1<1+b_n/a_n$ with uniform slack for large $n$. We have $z\le1+\delta_1$ on $K_n$. On $y\le e$ one has $D\le1+\delta_1$, and by reducing $e>0$ we ensure $A_n/(a_n+b_ne/\alpha_n)>1+\delta_1$ uniformly. The same minimum argument as in Section 1 bounds $y$ away from zero without waiting for a change of $z$. At a minimum of $z$ one has $y=z$. All the $K_n$ therefore lie in one compact subset of the positive octant.

Any subsequential limit of points in $K_n$ now lies on a bounded entire trajectory in that compact set for the limiting normalized equations. Indeed take entire trajectories through those points, pass to a subsequence on compact time intervals using the uniform derivative bound and pass to the limit in the integral equation. With $p=\gamma=0$ in (1), $z$ is constant, $z\le1$, and $D=\alpha+\beta z$. Write $Y=(A-aD)/b\ge1$ using the limiting parameters. The function
$$
 x-D-D\log(x/D)+b\big[y-Y-Y\log(y/Y)\big]
$$
is nonnegative with derivative $-A(P-1)^2/P$. On the alpha-limit set its value is constant, hence $P=1$ there. Invariance and the $x$ equation imply $y=Y$. The backward limiting energy is therefore zero and the entire trajectory has $x=D$, $y=Y$. Applying this to points of maximum and minimum $z$ in $K_n$, where $y=z$, gives $z=Y=1$ in the limit, since $Y=1+(a\beta/b)(1-z)$. All points of $K_n$ consequently approach equilibrium uniformly.

To rule out sets shrinking onto equilibrium, write $w=(x-1,\log y,\log z)$ and $d_n=\max_{K_n}\|w\|>0$. In coordinates $w/d_n$ the vector fields converge uniformly on the unit ball to the linear field $L$ at $\theta_0,\gamma=0$. This follows by Taylor's formula since the equilibrium is fixed and (1) is smooth there in the normalized chart. Every limit of rescaled points lies on an entire bounded linear trajectory by the same compactness argument. The last component is constant, and the first two homogeneous eigenvalues are roots of $\lambda^2+A\lambda+b$ with negative real parts. Thus the only bounded entire trajectories are constants
$$
 (w_1,w_2,w_3)=(\beta,-a\beta/b,1)w_3 .
$$
At extrema of the last component in every rescaled set the second component equals the last. Passing to the limit gives $w_3=0$ at both limiting extrema, since $a\beta/b=256$. Hence all limiting rescaled points are zero. This contradicts the presence of a point of norm one in each set.

This proves there is a neighborhood of $\theta_0$ and a common $g_0>0$ on which every $0<\gamma\le g_0$ gives global attraction. Only the normalized fields have been continued to zero.

## 3. Joining the ranges and continuing the fold

Reduce $g_0$ if necessary. By Section 1 and the [central-line theorem](EXTENSION.md), the compact segment $\{\theta_0\}\times[g_0,1/1250]$ is in the relative open set of global attraction. A finite subcover, or positive distance to its complement, gives a common neighborhood and some $\epsilon>0$ extending this to $[g_0,1/1250+\epsilon]$. Intersect with the neighborhood from Section 2.

Near the positive [fold orbit](../periodic-fold/PROOF.md) the flow and transverse section depend smoothly on the parameters. Keep the central chart fixed on the normalized state space. In the notation of that proof it is
$$
 x_{\rm fold}=\log(y/257),\quad y_{\rm fold}=\log(z/257),\quad
 H=\frac{x/(1-\beta_0)-1}{m}+m e^{x_{\rm fold}},
 \qquad \beta_0=256/513,\quad m=1/128 .
$$
Use scaled time $m\mu t$ and the same section $x_{\rm fold}=-1$, $H<0$. At the central parameters this chart agrees for every $\gamma$ with the original one. For the three closing equations, the derivative with respect to the initial $y_{\rm fold}$, the scaled period and $r=6400\gamma$ has the nonzero determinant $B_0$ from the fold proof. Thus the closed orbits locally have a smooth representation $\gamma=G(s,\theta)$ in the first section coordinate $s=H(0)$. Since $G_s=0$ and $G_{ss}>0$ at the central fold, the minimizing coordinate continues smoothly by the implicit function theorem. This gives $\gamma_f(\theta)$ and a common interval of positive width just above it with two nearby cycles. The second multiplier stays strictly inside the unit disk. The simple multiplier through 1 crosses transversely along the solution curve, by the nonzero derivative of $\det(P_{\rm ret}-I)$ in the fold proof. Its crossing and the two stability types persist. Shrinking the neighborhood gives $\gamma_f(\theta)<.000829$.

Choose a fixed $c$ strictly above the central fold and inside that common two-cycle range for all sufficiently near parameters. On the central compact interval $[c,1/640]$ the [validated continuation](../periodic-fold/CONTINUATION.md) gives two hyperbolic cycles of the stated types at every exponent. Each persists with its type on a product neighborhood by the return map implicit function theorem. A finite subcover gives the common neighborhood claimed in part 2. Distinctness follows from the different stability types. No claim that these are the only periodic orbits is needed.

In this neighborhood failure is relatively closed at positive exponents by Section 1. Each vertical failure set intersects the compact interval $[1/1250+\epsilon,1/640]$ by the fold orbit and has no elements below that interval. It therefore has a minimum, strictly above the left endpoint. Along any converging sequence of parameters in the neighborhood take a subsequence realizing the lower limit of these minima. Closedness puts the limit in the failure set of the limiting parameter, proving lower semicontinuity. The smooth upper bound $\gamma_f$ gives continuity wherever it is attained. This proves all assertions.
