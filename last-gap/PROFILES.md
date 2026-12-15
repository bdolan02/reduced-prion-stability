# When does a varying exponent preserve one interval of failure?

[bdolan02](https://github.com/bdolan02) · Analysis of [Gabriel's limiting ODE](https://doi.org/10.3934/mbe.2015.12.789) with OpenAI Codex (GPT-6)

Hold the rates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) fixed. At each $\gamma>0$ choose the incidence exponent $p=P(\gamma)\ge0$. Each parameter pair describes a separate autonomous equation. Here a failure means that the equilibrium does not attract every strictly positive solution.

For a sufficiently small **constant** $p$ the [global theorem](README.md) gives exactly one closed interval of failures. We find the sharp bounds on how rapidly $P$ can increase or decrease if the same conclusion is to hold for **every** uniformly small profile. The two sides have different answers at equality.

## 1. Sharp slope criterion

Write $\gamma_-<\gamma_+$ for the endpoints at zero incidence exponent. Use the inward distances and the [fold curve](../fold-connection/README.md)
$$
 F_-(d)=p_f(\gamma_-+d),\qquad F_+(d)=p_f(\gamma_+-d),\qquad
 c_-=F_-'(0),\quad c_+=F_+'(0).
$$
The slopes are positive and satisfy
$$
 12.6649200694<c_-<12.6649200695,\qquad
 24.24830654637\le c_+\le24.24830654638.                         \tag{1}
$$

**Theorem.** Fix finite $D,U\ge0$. On $I=(0,1/20]$ require
$$
 0\le P\le\epsilon,\qquad
 -D\le\frac{P(v)-P(u)}{v-u}\le U\qquad(u<v,\ u,v\in I).            \tag{2}
$$
Beyond $I$ impose only nonnegativity. There exists an $\epsilon>0$ such that *every* profile satisfying (2) has exactly one closed interval of failures on $\gamma>0$ if and only if
$$
                   \boxed{\quad U\le c_-,\qquad D<c_+.\quad}      \tag{3}
$$
In this case, after decreasing $\epsilon$ if necessary, the interval contains $1/640$ in its interior. At its two endpoints there is one cycle each. In the interior there are at least two, one attracting and one of saddle type. Outside the interval every positive solution converges to the equilibrium.

In particular $U=12$ and $D=24$ work, with a sufficiently small amplitude. If either condition in (3) fails, profiles of arbitrarily small amplitude can have infinitely many failure components even when smooth and monotone. Under the same violation, every positive integer occurs as the exact number of components for real analytic monotone profiles. Each sufficiently small real analytic profile has finitely many components. These profiles trace different parameter paths. This is compatible with the single interval on **every** sufficiently small fixed-$p$ line.

## 2. The local data and their global meaning

At both ends $F_\pm(0)=0$. On $0\le d\le1/200000$ the [lower](../fold-connection/curve.out) and [upper](../fold-connection/descending.out) continuation estimates give
$$
 14460<F_-''(d)<20127,\qquad -48759<F_+''(d)<-27981.              \tag{4}
$$
Indeed the first row contains $r\in[5.3,5.4]$ and the last row $r\in[13.6,13.7]$ with $r=6400\gamma$. The two short inward ranges stay in those respective rows. Since $s=640p$, convert an $r$ derivative of $s_f$ by 10 in magnitude, and a second derivative by $6400^2/640=64000$. The first slope also equals the reciprocal of [the lower boundary derivative in $p$](../fold-threshold/sensitivity.txt). The second is minus ten times the [upper slope in $r$](../fold-connection/right.out). The [rational check](profiles.py) verifies the [six input hashes](profiles.sha256), ranges and [rounded bounds](profiles.txt). Run it from the repository root with Python 3.

~~~sh
python3 -I -B last-gap/profiles.py
~~~

Take two disjoint, sufficiently short inward intervals starting at the endpoints. On them both $F_i$ are increasing. For all sufficiently small $p\ge0$, the [identification of the endpoints](../right-recovery/WINDOW.md) and the [exclusion for all larger exponents](README.md) have the following consequences.

* Outside $[\gamma_-,\gamma_+]$ there is global attraction. Both crossings move strictly inward as $p$ increases from zero.
* In either short interval, at distance $d$ from its endpoint, failure holds exactly when $p\le F_i(d)$. Equality is the unique fold cycle and strict inequality gives two cycles if the intervals and the amplitude are chosen small enough.
* The closed middle between the two short intervals lies strictly between the moving crossings and contains $1/640$ in its interior. Every point there has at least two cycles.

For the second item use the inverse of the moving crossing on that side, and the [lower](../fold-threshold/TWO_CYCLES.md) and [upper](../right-recovery/PAIR.md) counts, shrinking the intervals if needed. For the third, use continuity at $p=0$. Beyond $I$ the [large-exponent theorem](../right-recovery/REGION.md) applies for all $p\ge0$. The quantified range in (4) concerns curvature only. These global conclusions use a possibly smaller, unspecified neighborhood.

## 3. Sufficiency and endpoint sensitivity

Use $\widehat P_-(d)=P(\gamma_-+d)$ and $\widehat P_+(d)=P(\gamma_+-d)$. Their upward secant slopes are bounded by $U$ and $D$, respectively. For $0\le x<y$ in the lower interval the increase in $F_- -\widehat P_-$ is at least
$$
       (c_--U)(y-x)+7230(y^2-x^2).
$$
For the upper interval, shrink it until $48759d\le(c_+-D)/2$. The increase in $F_+ -\widehat P_+$ is then at least $(c_+-D)(y-x)/2$. Both differences increase strictly under (3). Each starts nonpositive and ends positive if $\epsilon$ is small enough. Their respective zeros give the two endpoints, including the possibility of a zero at $d=0$. Section 2 proves all the assertions of sufficiency.

For two such profiles at sup distance $\eta$ on $I$, let $\Delta_-,\Delta_+$ be the absolute changes of the two boundary locations. Applying these same inequalities between the zeros gives
$$
 (c_--U)\Delta_-+7230\Delta_-^2\le\eta,\qquad
 \Delta_+\le 2\eta/(c_+-D).                                     \tag{5}
$$
Thus both locations are Lipschitz in the profile for strict inequalities in (3). At $U=c_-$ the exponent $1/2$ in the lower estimate is best possible. Take
$$
       P_0(\gamma)=c_-\min(h,\max(0,\gamma-\gamma_-)),\qquad
       P_\eta=P_0+\eta
$$
with fixed $h>0$ small enough for the amplitude bound with room to spare. The lower boundary for $P_0$ is $\gamma_-$. For small $\eta>0$ the displaced zero lies in $(0,h)$ in the distance coordinate and solves $F_-(d)-c_-d=\eta$. By (4),
$$
         \sqrt{\eta/10064}\ \le d\le\sqrt{\eta/7230}.
$$

## 4. Necessity and multiple components

If $U>c_-$ work at the lower end with $F=F_-$ and $S=U$. If $D\ge c_+$ work at the upper end with $F=F_+$ and $S=D$. In each case
$$
                      0<F'(d)<S
$$
on a sufficiently small **open** interval $0<d<d_0$. At the upper end this uses the negative curvature in (4) even when $D=c_+$. Take $a>0$ arbitrarily small with $3a<d_0$, within the intervals of §2. We continue the inward coordinate $d$ as an affine function of $\gamma$ on the real line.

Choose a smooth $0\le\chi\le1$ supported in $(0,3a)$ and equal to one on $[a,2a]$. Put
$$
             \rho(d)=a+\int_a^d\chi(t)\,dt .
$$
It equals $d$ on $[a,2a]$, takes values strictly between 0 and $3a$, and is constant near either infinity. The baseline $F(\rho(d))$ is increasing in the weak sense and has derivative in $[0,S)$, with a strict margin from both 0 and $S$ on $[a,2a]$. It is positive and uniformly small. Add $\nu b(d)$ for a smooth function supported in $(a,2a)$ and $\nu>0$ sufficiently small. This preserves monotonicity, the derivative bounds and positivity. At the lower end the resulting $P$ is nondecreasing in $\gamma$. At the upper end it is nonincreasing. Its amplitude can be made arbitrarily small by first choosing $a$ and then $\nu$. On $[a,2a]$ the failure condition is exactly $b(d)\le0$.

For infinitely many separated open intervals of failure alternating with open intervals of attraction, take $b$ equal near $z=3a/2$ to
$$
 e^{-1/(d-z)^2}\sin(1/(d-z)),\qquad b(z)=0,
$$
and multiply by a smooth cutoff inside $(a,2a)$. All derivatives extend at $z$.

### An exact count with analytic profiles

Fix any integer $N\ge1$ and any $2N-1$ points $a<z_1<\cdots<z_{2N-1}<2a$. Take $\chi<1$ off $[a,2a]$ and take a smooth $\psi\ge0$ equal to one on $[a,2a]$ and supported on a compact subset of $\{\chi>0\}$. Now use
$$
              b(d)=-\psi(d)\prod_{j=1}^{2N-1}(d-z_j).
$$
On this larger support the derivative of $F\circ\rho$ still has positive slack from both 0 and $S$. Thus the small perturbation is permitted. Since $\rho(d)>d$ to the left of $a$ and $\rho(d)<d$ to the right of $2a$, the perturbed profile minus $F$ has precisely the indicated simple zeros in the chosen short interval. It is positive before the first and negative after the last. At the opposite endpoint the profile is nonincreasing in the opposite inward coordinate, giving exactly one simple zero there. Since the middle stays in failure there are precisely $N$ closed components, each of positive length.

To retain the simple zeros at the selected positions with a real analytic profile, write $P_*$ for this smooth function in $d$ on the whole line. Choose smooth functions $b_j$ supported inside $(a,2a)$ with $b_j(z_i)=[i=j]$. For a centered Gaussian kernel $G_\sigma$ of standard deviation $\sigma>0$, use
$$
       G_\sigma*\Big(P_*+\sum_j t_j b_j\Big).
$$
Include one extra basis function $b_{2N}=1$ in this sum and let $z_{2N}$ be the location of the opposite crossing in the same $d$ coordinate. We may take $a$ so small that $z_{2N}>3a$. Impose the linear constraints that the values at all $z_i$ equal $P_*(z_i)$. The matrix $((G_\sigma*b_j)(z_i))_{ij}$ tends to a block triangular matrix with an identity block for the prescribed positions, last column all ones and zeros elsewhere in the last row. The needed corrections to $(G_\sigma*P_*)(z_i)$ tend to zero. Thus $t_j\to0$. Before smoothing the corrected profile still satisfies the bounds. There is strict derivative slack on the supports of the nonconstant corrections, the constant correction has zero derivative, and $P_*$ has a positive minimum and a maximum strictly below the chosen amplitude cap. Positive averaging preserves these bounds and monotonicity. The convolution is entire by Gaussian domination on compact subsets of the complex plane. There is uniform convergence in $C^1$ to $P_*$ since the functions and first derivatives are bounded and uniformly continuous. Each simple crossing stays unique in a small neighborhood by the derivative sign. On the rest of the two compact intervals the strict separation persists. All $2N$ simple crossing locations are retained exactly. The first $2N-1$ were free choices in the small interval, while the last was determined by the smooth construction. Section 2 excludes any additional components.

Any one sufficiently small profile that is real analytic on the interior of $I$ has only finitely many failure components. The two critical graphs are real analytic on neighborhoods of the respective closed short intervals, after shrinking them. Indeed the finite-time flow in the [shooting chart](../fold-threshold/SENSITIVITY.md) is analytic by analytic dependence for ODEs. The augmented determinant is nonzero, and inversion in $p$ has nonvanishing derivative. Apply the analytic implicit function theorem, including through zero to slightly negative $p$. In each short interval infinitely many zeros of $F_i-\widehat P_i$ would have an accumulation point there, forcing identity and therefore negative values of the profile just outside the original endpoint. This contradicts nonnegativity. Only finitely many zeros can separate the attraction and failure sets, by §2.

### Smooth profiles and closed sets

One can also prescribe **any relatively closed failure set on a smaller closed subinterval** inside $(a,2a)$. For a closed set $E$ there, cover its complement in $(a,2a)$ by countably many open intervals with closures disjoint from $E$ and contained in $(a,2a)$. Use nonnegative smooth bumps positive on each of these intervals and zero off its closure. Normalize the $j$th so that all derivatives through order $j$ are bounded by $2^{-j}$. The sum is smooth, with zero set $E$ on the smaller subinterval. Multiply by a cutoff equal to one there and supported in $(a,2a)$. Use the result as $b$. At points of $E$ the obstruction is the single fold cycle. This last construction encodes the set through the chosen parameter path. It does not entail an infinite number of coexisting cycles in a single system.

## 5. Nearby rates

Both curvature signs persist in sufficiently small endpoint neighborhoods under small changes of the three normalized rates and saturation coordinates, by [smooth continuation](../fold-connection/ROBUSTNESS.md). The global classification persists by the [compactness argument](README.md). Consequently the sharp criterion holds at each such fixed rate triple with its own $c_-,c_+$. With strict slack in both inequalities at the reference, common amplitude and rate neighborhoods work by continuity and compactness. No explicit common amplitude or neighborhood is asserted. This conclusion concerns the parameter dependence of the mathematical model only.
