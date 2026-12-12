# A diagonal area estimate with two exact cancellations

This written argument concerns the normalized autonomous equations in [the main note](NOTE.md). It uses the second additive compound, a route also explored in [Sy-Zhang’s earlier draft](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/221). That draft considered a state-dependent square-root ratio to cancel one off-diagonal pair and pointed out the difficulty from the logarithmic derivative. Here the first coordinate is the logarithm of the delayed linear filter. This permits both off-diagonal pairs to be skew-symmetrized at once. A further scalar multiplier controls the changes of all three area weights. The argument below proves the needed global implication directly.

A [different area weight](HALF.md) gives a single simpler condition for all exponents, including $a=1/2$, $b=\beta/100$. The criterion below can also apply below $a=1/2$.

## Result

Assume $0<a<1$, $b>0$, $0<\beta<1$, $\alpha=1-\beta$, $0\le p<1$ and $0<\gamma<d=1-p$. Write
$$
 L=1+p-\gamma,\qquad s=d/\gamma,\qquad
 M_s=\frac{(s-1)^{s-1}}{s^s},\qquad R=2a-d+\gamma .
$$
The following inequalities suffice for Lyapunov stability and attraction of every positive forward solution.
$$
 2(a+\gamma)\ge1,\qquad R\ge0,\qquad
 a+2\sqrt{(a+b)L/\alpha}\ge2(1-\gamma), \tag{1}
$$
$$
 \frac b\beta\ge
 M_s\max\left\{
 (d+\gamma)\left(1+\frac R{d+\gamma}\right)^{1-s},
 \frac d2\left(1+\frac{2\gamma+p}d\right)^{1-s}
 \right\}. \tag{2}
$$
A simpler sufficient replacement for (2) is $b\ge\beta(d+\gamma)M_s$. The neighboring cases $p+\gamma\ge1$, $a\ge1$ and $\beta=0$ are already covered separately.

## Coordinates and boundedness

Let $r=y^pz^d$, $D=\alpha+\beta r$, $P=x/D$, $h=P-1$, $w=(y/z)^\gamma$, $j=w-1$. Then
$$
 x'=a+b-ax-byP,\qquad (\log y)'=h,\qquad (\log z)'=j.
$$
Put $\ell=b(1-a)/a$, $X_*=1+b/a$ and $f=(X_*-x-by)/\ell$. Then $f'=a(y-f)$. Positive forward orbits have compact closure in the positive orthant, and the equilibrium is locally exponentially stable by [the positive orbit and cubic estimates](FILTERS.md). On the compact omega-limit set each trajectory extends to a bounded complete trajectory. Consequently $f$ on that set is the past exponential average of $y$ at rate $a$ and is strictly positive. This step does not require positivity of $f$ for the original initial state.

Use $I=\log f,H=\log y,K=\log z$. The domain
$$
 \Omega=\{(I,H,K):\ell e^I+b e^H<X_*\}
$$
is convex. In these variables $x=X_*-\ell f-by$, so $0<x<X_*$. It is forward invariant because the equations preserve positivity of $f,y,z,x$.

For clarity, forward images of any compact subset of $\Omega$ stay in one compact subset of $\Omega$. Indeed $y\le X_*/b$ and $f\le X_*/\ell$, and $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ bounds $z$ above. The differential inequality $x'\ge a+b-(a+X_*/\alpha)x$ bounds $x$ below. Fix $0<e<\min(\alpha,1/2)$. During an excursion with $y\le e$, comparison with $x'\ge a+b-(a+be/\alpha)x$ gives $x>1$ after a uniformly bounded time, since the comparison equilibrium exceeds 1. Also $j\le2^{-\gamma}-1<0$ while $z\ge2e$, so $z\le2e$ after another uniformly bounded time and stays there until exit. Then $D<1$ and $h>0$. Since $h\ge-1$ throughout, $y$ has a uniform positive lower bound using the minimum initial value and these times. The equations for $f$ and $z^\gamma$ give their positive lower bounds. The estimates ensure continuation and the asserted uniform compactness.

## Differential area

Put
$$
 A=ay/f,\quad g=\gamma w,\quad c=by/D,\quad
 \sigma=\beta r/D,\quad F=\ell f/D,\quad B=d\sigma P.
$$
The vector field $V=(A-a,h,j)$ in $(I,H,K)$ has Jacobian
$$
 J=\begin{pmatrix}-A&A&0\\-F&-c-p\sigma P&-B\\0&g&-g\end{pmatrix}.
$$
For a tangent variation $v'=Jv$ set $Q=\operatorname{diag}(\sqrt{F/A},1,\sqrt{B/g})$. The matrix $QJQ^{-1}+Q'Q^{-1}$ acting on $Qv$ has skew-symmetric off-diagonal part. Write $X=(\log x)'=(a+b)/x-a-c$ and $U=(\log D)'=\sigma(ph+dj)$. The three doubled diagonal entries are
$$
 m_1=-2a-h-U,\qquad m_2=-2c-2p\sigma P,\qquad
 m_3=-2\gamma+X+(p-\gamma)h+(d-\gamma)j-2U.
$$
Indeed $F/A$ is a constant times $f^2/(Dy)$ and $B/g$ is a constant times $x r/(D^2w)$. For two tangent variations $v_1,v_2$, write $q_{ij}$ for the components of $Qv_1\wedge Qv_2$. The skew-symmetric part generates infinitesimal rotations and contributes zero to the derivative of the squared area. Equivalently differentiate the minors using the product rule, where the cross terms cancel in pairs.

Use the common positive weight $G=D^3/(x y^{p-\gamma}z^{d-\gamma})$. Thus
$$
 \left(G\sum_{i<j}q_{ij}^2\right)'
 =G\sum_{i<j}E_{ij}q_{ij}^2,\qquad
 E_{ij}=m_i+m_j-X-(p-\gamma)h-(d-\gamma)j+3U.
$$
Substitution gives the three exact expressions
$$
 \begin{aligned}
 E_{13}&=-2(a+\gamma)-h,\\
 E_{23}&=-2\gamma-2c-p\sigma(1+P)+d\sigma j,\\
 E_{12}&=-a-c-(a+b)/x+L(1-P)-2p\sigma+(2d\sigma-d+\gamma)j .
 \end{aligned} \tag{3}
$$

## Signs

The first line is strictly negative by $P>0$ and (1). For the other lines use $c=(b/\beta)\sigma w^s$ and $0<\sigma<1$. For $A_0>0$ and $R_0\ge0$,
$$
 \max_{w\ge1}\frac{A_0(w-1)-R_0}{w^s}
 =A_0 M_s(1+R_0/A_0)^{1-s}.
$$
The maximum occurs at $w=s(1+R_0/A_0)/(s-1)$. When $j\ge0$, the second bound in (2) therefore gives $2c\ge\sigma[dj-(2\gamma+p)]$. This implies $E_{23}\le-2\gamma(1-\sigma)-p\sigma P<0$. When $j<0$ the sign is immediate.

For the final line split the term $(a+b)/x$ using the exact weights $\sigma,1-\sigma$. Since $P=(1-\sigma)x/\alpha$ and $x<X_*$,
$$
 (a+b)/x+LP>\sigma a+(1-\sigma)2\sqrt{(a+b)L/\alpha}.
$$
By (1) and (3),
$$
 E_{12}<-c-\sigma R+\sigma(d+\gamma)j-(1-\sigma)(d-\gamma)(1+j).
$$
For $j\le0$ this is negative by $R\ge0$, $j>-1$. For $j>0$ the first bound in (2) gives $c\ge\sigma[(d+\gamma)j-R]$. This proves strict negativity, including equality in the tests.

## From area to convergence

Suppose the compact omega-limit set, now in $\Omega$, does not contain equilibrium. Then the Euclidean speed $|V|$ has a positive minimum $m$ on it, by uniqueness of equilibrium. Its convex hull is compact in $\Omega$. The compactness argument above confines the forward images of this hull to one compact subset of $\Omega$. There $G,Q$ are uniformly bounded and boundedly invertible and $\max E_{ij}$ is bounded above by a strictly negative constant. For some $C,\epsilon>0$ the flow $\phi_t$ therefore reduces the Euclidean area of any parametrized surface in the hull to at most $C e^{-\epsilon t}$ times its initial area, by integrating the squared area estimate.

Choose an orbit arc entirely in the limit set of time length $T$, closed by its straight chord. Span the loop by a cone to one fixed point of the hull. Its parametrized area is at most $C_1(T+1)$ because the diameter and speed there are bounded. This also follows by using the parametrization $(u,v)\mapsto (1-u)q+u\xi(v)$ on each piece $\xi$ of the loop. Apply the flow for time $t$ to this cone and its boundary. Stokes' theorem for the one-form $V\cdot dX$ bounds the absolute boundary integral by $C_2 e^{-\epsilon t}(T+1)$ since the exterior derivative is uniformly bounded on the compact set. Equivalently apply the ordinary two-variable integral formula on each parameter rectangle, so no embeddedness of the cone or the loop is required.

The evolved arc has integral at least $m^2T$, being another orbit arc in the same set. For fixed $t$ the evolved chord contributes at most a constant $C_t$ independent of $T$ because $D\phi_t$ is bounded on the initial hull. Hence
$$
 m^2T-C_t\le C_2e^{-\epsilon t}(T+1).
$$
Divide by $T$, let $T\to\infty$ with $t$ fixed, then let $t\to\infty$. This contradicts $m>0$. The omega-limit set thus contains equilibrium. Local exponential stability gives convergence and Lyapunov stability, and the inverse normalization transfers both conclusions to the original variables.

This argument was developed and checked by OpenAI Codex agents. It is a written sufficient condition for the autonomous equations, with no claim of external review or mathematical priority.
