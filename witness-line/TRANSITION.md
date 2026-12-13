# A first loss of global attraction and an interval with two attractors

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

Use the positive autonomous system of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789) in [STABILITY.md](STABILITY.md). Keep
$$
 \lambda=\mu=M_p=1,\quad \delta=1/16384,\quad
 \tau=1/8192,\quad \omega=512,\quad p=0.
$$
Only $\gamma>0$ changes.

**Theorem.** There is a least $\gamma_*$ at which the endemic equilibrium fails to attract every positive solution. It satisfies
$$
 \boxed{1/262656 < \gamma_* < .001562492.}
$$
At $\gamma_*$ the equilibrium is still locally asymptotically stable, and there is a compact invariant set in the positive octant disjoint from a neighborhood of it. On the entire closed interval
$$
 \boxed{.001562492\le\gamma\le.001562508}
$$
a locally asymptotically stable periodic orbit coexists with the locally asymptotically stable equilibrium. The orbit is hyperbolic, varies smoothly with $\gamma$ up to choice of phase, and has **least** period between $1839.5$ and $1840.2$ in the original time units.

[Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/386#issuecomment-7657971705) found the example at $g=1/640$, described the approximate period, and gave a contracting return construction. The [Lean proof](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) supplies the polynomial data used below. We use the same coordinates, charts, trial velocity formula and contraction idea. We enlarge the transverse widths by a factor of 96, estimate the field and its derivatives on this larger domain over an explicit parameter interval, check a single crossing for minimality of the period, and combine this result with our attraction estimate. These extensions are written proofs with exact arithmetic checks. They have not been formalized in Lean.

## 1. A family of return maps

Use new coordinates for this part of the proof, independent of the lowercase variables in [STABILITY.md](STABILITY.md). Put $m=1/128$, $\sigma=mt$, and
$$
 x=\log(2W^{1/\gamma}Q),\qquad
 H=(\tau V-1)/m+m e^x,\qquad y=\log(2Q).
$$
The inverse is $Q=e^y/2$, $W=e^{\gamma(x-y)}$, $V=(1+mH-m^2 e^x)/\tau$. With $E=e^x$, $K=32768e^y$, $W=e^{\gamma(x-y)}$, the velocity in $\sigma$ is
$$
 F_\gamma=\left(\frac{H-mE-K}{1+mK},\ 1-mH-(1-m^2)E,\ 128(W-1)\right).
$$
Indeed $dx/dt=\tau V/(1+512Q)-1$, and $512Q=mK$. In $dH/d\sigma$ the terms involving $\tau V E/(1+512Q)$ cancel because $\delta=m^2$ and $\tau=2m^2$.

Take the 27 rows in [Taprooted's pinned file](https://github.com/Taprooted/left-to-solve-biology/blob/e2fc29dfea55206ed4139745317676f892623c62/proofs/prion-general-incidence-global-stability.lean#L1730). Each row gives $h>0$, vectors of polynomials $C,U,V_1$ and three scalar polynomials $E_0,K_0,W_0$. Divide the grid integer and each coefficient by $2^{48}$. Power coefficients are in increasing order. On each closed cube $(s,\xi,\eta)\in[-1,1]^3$ put
$$
 r=3/256,\quad w=3/1024,\quad
 Z=(x,H,y)=C(s)+rU(s)\xi+wV_1(s)\eta,\qquad
 J=[S,A,B]=[Z_s,rU,wV_1].
$$
The triples $C,U,V_1$ at $s=1$ agree with those of the next row at $s=-1$, cyclically. The checks below give $\det J\ne0$, $-32<x<4$, $|H|<10$, $-24<y<-8$. Thus $V>0$, and $Q<e^{-8}/2<1/514$. Here $e<3$ and $e>5/2$ suffice.

Write $p^*=hJ^{-1}F_\gamma(Z)$, with components indexed $0,1,2$. The trial velocity is
$$
 p=(1-\theta_1r\xi-\theta_2w\eta,-hk_1\xi,-hk_2\eta),
 \qquad
 (k_1,k_2,\theta_1,\theta_2)=(15575,40939,2103,5527)/2^{18}.
$$
Put $\rho=\theta_1r+\theta_2w$, $b_0=1-\rho$, $b_i=hk_i$ for $i=1,2$. These $b_i$ denote positive chart bounds. We will bound $|p_i^*-p_i|$ by $e_i$ and $\sum_{n=1}^2|\partial_n(p_i^*-p_i)|$ by $d_i$, where $\partial_1,\partial_2$ differentiate in $\xi,\eta$. Our five tests per row are
$$
 \frac{e_0}{b_0}<4\cdot10^{-6},\qquad
 \frac{e_i}{b_i}<.90,\qquad
 \frac{d_i+(b_i+e_i)(\rho+d_0)/(b_0-e_0)}{b_i}<.71
 \quad (i=1,2). \tag{1}
$$

## 2. What the tests prove

The phase speed $p^*_0/h$ is positive. Use $s$ as time, so that $d\sigma/ds=h/p^*_0$ and the transverse variables solve the smooth system with velocity $f_i=p_i^*/p_0^*$. The field points strictly inward on all four transverse faces by (1). Every trajectory starting in the closed square proceeds from $-1$ to $1$ and ends in the interior. The maps compose across the matching seams. After conversion back to time, velocities on both sides agree with the same smooth field, so concatenation gives a genuine solution.

For each transverse row, by the quotient rule,
$$
 \partial_i f_i+\sum_{j\ne i,\ j=1,2}|\partial_j f_i|
 \le \frac{-b_i+d_i+(b_i+e_i)(\rho+d_0)/(b_0-e_0)}{p_0^*}
 <\frac{-.29 b_i}{p_0^*}.
$$
Thus each chart map is a strict contraction in the maximum norm. Indeed integrate the Jacobian over the segment between two solutions at the same phase. For any coordinate attaining the nonzero maximum absolute difference, its signed difference has derivative at most the displayed negative row bound times that maximum. The upper right derivative of the maximum obeys the same estimate with the least favorable row. Since $p_0^*\le 1+\rho+e_0$, integration over length two gives a factor strictly below one. Coincident solutions coincide thereafter by uniqueness.

The composite map on the closed square has a unique fixed point by contraction, in its interior. This gives a periodic solution. The time for one circuit belongs to
$$
 \left[\frac{256\sum h}{1+\rho+4\cdot10^{-6}},
        \frac{256\sum h}{1-\rho-4\cdot10^{-6}}\right]\subset(1839.5,1840.2).
$$
To rule out a shorter period, use $x=-1$ with $H<0$. Throughout row 00, $H<0$ and hence $dx/d\sigma<0$. This row starts strictly above $x=-1$ and ends strictly below it. Every other row either misses $x=-1$ or has $H>0$ throughout. The crossing therefore occurs exactly once per circuit. Any shorter positive period would repeat it within one circuit.

On the incoming section of row 00 the transverse coordinates give an affine embedding, and transversality follows from $\det J\ne0$ and $p^*_0>0$. The return just constructed is a local Poincaré map near the fixed point. Indeed its time is smooth, the return is transverse, and the local section can be shrunk to exclude earlier intersections of the orbit between departure and the final approach, by minimality of the period and compactness away from the endpoints. No global injectivity assumption on the collection of charts is needed. The return derivative has operator norm below one. Its two eigenvalues therefore have modulus below one, proving hyperbolicity and orbital asymptotic stability. Equivalently, transverse iterates converge and the intermediate arcs vary continuously over bounded return times. Smooth parameter dependence of the fixed point follows from the implicit function theorem applied to the return minus the identity. The maps are smooth locally even at the endpoints since the inequalities are strict. Local branches agree by uniqueness in the square. This proves coexistence with the stable equilibrium of [Section 1 of STABILITY.md](STABILITY.md#1-coordinates-and-compactness). It gives no global count of cycles.

## 3. Exact estimates behind the tests

The calculation in [tube.py](tube.py) uses rational coefficients. Its [output](tube.txt) reports the five ratios rounded **up** in millionths. The following bounds hold on each whole cube. For a polynomial $P$ let $N(P)$ be the sum of absolute coefficients, $P_c$ its constant coefficient and $N'(P)=N(P)-|P_c|$. Thus $|P-P_c|\le N'(P)$. This encloses coordinates and checks the crossing test above, evaluating the central $x$ at $s=\pm1$ for the two end tests. For $L=\det J=S\cdot(A\times B)$ the script verifies $\ell=|L_c|-N'(L)>0$. For a vector of componentwise absolute bounds $v$ set
$$
 \mathcal B_i(v)=\frac1\ell\sum_j N(M_{ij})v_j,\qquad
 M=\begin{pmatrix}(A\times B)^\top\\(B\times S)^\top\\(S\times A)^\top\end{pmatrix}.
$$
These bound the result of multiplying by $J^{-1}$ since $M$ is the adjugate.

### Exponentials

For each of the three exponentials use the following data.

| Target | Central exponent $l$ | Increment $z$ | Scale $q$ | Polynomial $P$ |
|---|---|---|---|---|
| $E$ | $C_x$ | $x-C_x$ | $1$ | $E_0$ |
| $K$ | $C_y$ | $y-C_y$ | $32768$ | $K_0$ |
| $W$ at $g$ | $g(C_x-C_y)$ | $g(x-y)-l$ | $1$ | $W_0$ |

For $q e^{l(s)}$ the error of $P(s)$ is bounded by
$$
 B_c=3^{\lceil N'(l)\rceil}
 \left(|P(0)-q e^{l(0)}|+N(P'-l'P)\right).
$$
Indeed integrate the differential equation for the difference with integrating factor $e^{-l}$. For $t$ between zero and $s$, $|s^j-t^j|\le1$, so $|l(s)-l(t)|\le N'(l)$. Also $|s|\le1$ and $e<3$. For the scalar exponential at $t=l(0)$ sum the Taylor series through degree 160 and add a symmetric tail bound $|t|^{161}/(161!(1-|t|/162))$ for $|t|\le32$. Round both ends outwards to multiples of $2^{-140}$.

Put $\widehat T=P(1+z+z^2/2)$ and $d=N(z)\le1/2$. For the target $T$, an error bound is
$$
 \epsilon_T=2B_c+N(P)d^3/3
$$
by $e^{1/2}<2$ and Taylor's theorem. For $W$ add $1.05\,N(x-y)\Delta$ with $\Delta=8\cdot10^{-9}$. This uses $|\gamma-g|\le\Delta$, $N(x-y)\le28$ and $e^{28(g+10^{-6})}<1.05$ by the same scalar enclosure.

For a transverse derivative $\partial$, the error of $\partial\widehat T$ is bounded by
$$
 \epsilon_{T,\partial}=N(\partial\widehat T-\widehat T\partial z)+N(\partial z)\epsilon_T.
$$
For $W$ add $1.05\Delta N(\partial(x-y))$ since its exact derivative uses $\gamma$ instead of $g$. This follows directly by subtracting the exponential derivative, using the already enlarged $\epsilon_W$.

### Velocity and derivatives

Let $(P_x,P_H,P_y)=Jp$. Form the polynomial residuals
$$
\begin{aligned}
 R_x&=P_x(1+m\widehat K)-h(H-m\widehat E-\widehat K),\\
 R_H&=P_H-h(1-mH-(1-m^2)\widehat E),\\
 R_y&=P_y-128h(\widehat W-1).
\end{aligned}
$$
With the true exponentials these are the components of $R=Jp-hF_\gamma$ with the first one multiplied by $1+mK\ge1$. The following bounds therefore apply to $R$ itself,
$$
\begin{aligned}
 v_x&=N(R_x)+(h+mN(P_x))\epsilon_K+hm\epsilon_E,\\
 v_H&=N(R_H)+h(1-m^2)\epsilon_E,\qquad
 v_y=N(R_y)+128h\epsilon_W.
\end{aligned}
$$
Set $e_i=\mathcal B_i(v)$. For each transverse derivative use
$$
\begin{aligned}
 v_{x,\partial}={}&N(\partial R_x)+mN(\partial P_x)\epsilon_K
 +(h+mN(P_x))\epsilon_{K,\partial}+hm\epsilon_{E,\partial}\\
 &+v_xm N(\partial y)(N(\widehat K)+\epsilon_K),\\
 v_{H,\partial}={}&N(\partial R_H)+h(1-m^2)\epsilon_{E,\partial},\\
 v_{y,\partial}={}&N(\partial R_y)+128h\epsilon_{W,\partial}.
\end{aligned}
$$
The last term in the $x$ bound covers differentiation of the denominator, using $\partial K=K\partial y$. Since $J(p^*-p)=-R$ and only the first column of $J$ depends on transverse coordinates, take
$$
 d_i=\sum_{\partial=\partial_1,\partial_2}
 \mathcal B_i\left((v_{j,\partial}+e_0 N(\partial S_j))_{j=x,H,y}\right).
$$
This completes the derivation of (1). The checks use exact inequalities on all 27 rows without sampling the cube or the parameter interval.

## 4. Existence of a first loss

Return to the coordinates $(x,y,z)$ of [STABILITY.md](STABILITY.md). Its Section 1, including global existence and local asymptotic stability, holds for every $\gamma>0$. We need uniform compactness for **omega-limit sets** as $\gamma$ ranges over $[32b,g]$, where $b=1/8404992$. The large and small excursions used in the energy estimate are unnecessary here.

At extrema on any such set, $x\le X=1+1/513$, $y,z\le X/b$ by (1) of that proof. At a minimum of $x$ we have $x\ge(a+b)/(a+2X)$ using $D>1/2$. Along an entire trajectory in the set, while $y\le1/4$ the comparisons of Section 1 there force $x\ge1$ and $z\le1/2$ after a common finite time $T$. Indeed the lower comparison for $x$ can start at zero with limiting value $(a+b)/(a+b/2)>1$. For $z\ge1/2$ the log derivative of $z$ is at most $2^{-32b}-1<0$, starting with $z\le X/b$. Both conditions then persist until exit, and $(\log y)'\ge 1/(\alpha+\beta/2)-1>0$. An entire past with $y\le1/4$ is impossible by boundedness of $\log y$ on that particular omega-limit set. Starting from the last entry, $(\log y)'\ge-1$ until time $T$ and is positive thereafter. Thus $y\ge e^{-T}/4$, also true outside the excursion. At a minimum of $z$ we have $z=y$. This gives one compact box inside the positive octant containing every such omega-limit set.

The parameters in $[32b,g]$ for which global attraction fails form a closed set. To see this, let failing parameters converge to $\gamma_0$. There is a common attracting neighborhood of the equilibrium for all parameters close to $\gamma_0$. In the translated coordinates take the Hurwitz matrix $A$ of the linearization at $\gamma_0$ and the positive definite matrix
$$
 P=\int_0^\infty e^{A^\top t}e^{At}\,dt .
$$
Then $A^\top P+PA=-I$. By smooth dependence of the vector field, a sufficiently small fixed sublevel of the corresponding positive quadratic form works throughout a neighborhood of $\gamma_0$, since its derivative there is bounded above by minus half the squared Euclidean distance.

For each failing parameter sufficiently far along the sequence, choose the omega-limit set of a nonconverging solution. It avoids that open attracting neighborhood. Take an entire trajectory in each set. Uniform boundedness of velocities in the compact box, subsequence extraction on bounded time intervals and the integral equations give a limiting entire trajectory at $\gamma_0$ that still avoids the neighborhood. The closure of its image is compact and invariant by continuous dependence and time translation. In particular global attraction fails at $\gamma_0$.

This nonempty closed set has a minimum $\gamma_*$. By [STABILITY.md](STABILITY.md) the minimum is strictly above $32b$ and there are no earlier failures below the interval. The minimum is strictly below $g-\Delta$ because the hyperbolic orbit there persists for a small further decrease of $\gamma$, by the same implicit function argument in Section 2. The compact invariant set construction applies also at $\gamma_*$.

The proof leaves the location and nature of the first loss open. It neither makes the failure set an interval nor identifies a cycle at its first point. Both the attraction and coexistence results concern the autonomous reduced equations only. They do not establish oscillations in the full growth-fragmentation equation or in biological observations.
