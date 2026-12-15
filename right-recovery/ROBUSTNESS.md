# The local fold gives a global boundary for nearby parameter lines

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

We use [Gabriel's autonomous equations](https://doi.org/10.3934/mbe.2015.12.789), the parameter line through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453), and the [global conclusion at the upper fold](THEOREM.md). The argument extends the [ordering argument at first loss](../fold-threshold/NEARBY.md) to the opposite orientation. It also gives convergence of the late section iterates themselves.

For admissible rates with $R_0>1$, write $(V_*,1,Q_*)$ for the positive equilibrium. Put

$$
 \theta=(a,b,\beta,p),\quad
 a=\delta/\mu,\qquad b=Q_*/V_*,\qquad
 \beta=\frac{\omega M_p Q_*}{1+\omega M_p Q_*},\qquad
 \theta_0=(1/16384,1/8404992,256/513,0).
$$

The physical parameters have $p\ge0$. Smoothness near $p=0$ means restriction of a smooth function on a neighborhood allowing both signs.

**Theorem.** There are a relative neighborhood $U$ of $\theta_0$, a smooth function $\Gamma$ with $\Gamma(\theta_0)=\gamma_+$ and $\epsilon>0$ such that, for every $\theta\in U$,

* on $\Gamma(\theta)<\gamma\le171/80000$ the equilibrium is globally asymptotically stable in the positive octant,
* at equality $\gamma=\Gamma(\theta)$ there is just one nonconstant positive periodic orbit, a simple fold, and it is the only nonempty compact invariant set disjoint from the equilibrium in the open octant,
* on $\Gamma(\theta)-\epsilon<\gamma<\Gamma(\theta)$ there are exactly two nonconstant positive periodic orbits in the whole octant, one attracting and one of saddle type.

Each periodic orbit is counted once up to phase and repetition. Throughout these ranges every positive solution converges to the equilibrium or has as omega-limit set one of the stated cycles. The equilibrium remains locally exponentially stable. This argument gives no explicit radius for $U$ or $\epsilon$. The [quantitative two-cycle result](PAIR.md) supplies a fixed numerical lower endpoint in place of the one involving $\epsilon$.

## 1. Confinement

In time $\mu t$ set $w=V/V_*$, $n=W^{1/\gamma}Q/Q_*$, $z=Q/Q_*$, $D=1-\beta+\beta n^p z^{1-p}$ and $P=w/D$. Substitution gives

$$
 \dot w=a+b-aw-bnP,\qquad
 (\log n)^{\cdot}=P-1,\qquad
 (\log z)^{\cdot}=(n/z)^\gamma-1.
$$

These coordinates are a smooth diffeomorphism in the positive octant for each $\gamma>0$. Work first on a small compact parameter box containing the segment $\theta=\theta_0$, $\gamma_+\le\gamma\le171/80000$ in its relative interior. We may take $a,b,\gamma,\beta$ bounded away from zero, $1-\beta>1/3$, $0\le p<1$.

As in [§1 of the fixed-line proof](THEOREM.md), the sum $w+bn$ has derivative $a+b-aw-bn$. This gives upper bounds, uniform on compact invariant sets by evaluating at maxima. The filter for $z^\gamma$ bounds $z$ by the upper bound for $n$ on these sets. At a minimum of $w$, $a+b=w(a+bn/D)$ gives a uniform positive lower bound. For individual positive forward trajectories one obtains analogous bounds depending on the initial data. The logarithmic velocities are at least $-1$, so the positive forward solutions are global.

On $n\le1/4$ the derivative of $w$ is at least $a+b-(a+3b/4)w$. Within uniformly bounded time either $n>1/4$ again or $w\ge1$ and $z\le1/2$ hold and persist until exit. Indeed while $z\ge1/2$ the logarithmic velocity of $z$ is at most $2^{-\gamma}-1$. Then $D\le1-\beta/2$ and $(\log n)^{\cdot}$ has a strictly positive lower bound. An entire trajectory in a compact invariant set cannot have $n\le1/4$ on an infinite past interval, as the logarithm would grow without bound from its finite minimum on that set. Hence each point with $n<1/4$ on such a set is preceded by entry from $1/4$. The bound $-1$ until the positive velocity estimate takes over gives a uniform lower bound for $n$. A minimum of $z$ satisfies $z=n$. Thus all compact invariant sets lie in a common compact subset of the positive octant. The individual forward compactness argument also applies, allowing an initial excursion and using the filter to bound $z$ away from zero.

At $(1,1,1)$ the characteristic polynomial is $s^3+A_1s^2+A_2s+A_3$ with

$$
 A_1=a+b+\beta p+\gamma,\quad
 A_2=b+a\beta p+\gamma(a+b+\beta),\quad A_3=\gamma(b+a\beta).
$$

All are positive and

$$
 A_1A_2-A_3=b(a+b+\beta p)+a\beta p A_1
             +\gamma\big[(a+b+\beta)A_1-a\beta\big]>0.
$$

The cubic Hurwitz criterion gives local exponential stability. At each parameter on the segment a positive definite quadratic Lyapunov function for the linearization works in a sufficiently small ball for nearby parameters, by continuity and the common equilibrium. One construction for the matrix is $\int_0^\infty e^{J^T t} e^{Jt}\,dt$ for the central Jacobian $J$ at that parameter. A small sublevel gives a common attracting neighborhood locally in parameter. In particular, a compact invariant set disjoint from the equilibrium misses a fixed open ball there.

Now take any open neighborhood $O$ of the fixed-line fold orbit. All compact invariant sets disjoint from the equilibrium lie in $O$ for all sufficiently close parameters. Otherwise choose a sequence tending to the fold parameters with points outside $O$ on such sets. The entire orbits through these points stay in the common compact region minus the open attracting ball. A subsequence converges on compact time intervals by bounded velocities and a diagonal argument. Its limit solves the central equation by the integral form. The closure of this entire orbit is invariant by the same argument applied to time translates and uniqueness. It avoids equilibrium and contains a point outside $O$, contradicting [the classification at equality](THEOREM.md).

## 2. Geometry in a single section

Use a fixed chart $x=\log(n/257)$, $y=\log(z/257)$ and $H=(w/(1-\beta_0)-1)/m+me^x$ with $\beta_0=256/513$, $m=1/128$. Use scaled time $m\mu t$. This agrees exactly with [the local computation](CENTRAL.md) at $\theta_0$. In the section $x=-1$ choose a small closed convex disk $R$ around the fold mark, with return map $F$ and inverse defined on a neighborhood using crossing times near one fold period, in forward and backward time, respectively. The implicit function theorem gives smoothness also in parameters. At the central cycle no other crossing of the small disk occurs in a period, by transversality and compactness away from the ends. These maps are the next and previous local crossings whenever their inputs and outputs lie in a sufficiently small neighborhood. Indeed the intervening arcs avoid the disk away from the ends, and the crossing speed is strictly negative near each end.

Choose $O$ in §1 sufficiently small that the intersection of its closure with the section near the mark lies in the interior of $R$ and every trajectory starting in $O$ meets the interior of $R$ in bounded forward and backward time. For the first requirement it suffices to work in a slightly enlarged local disk. For the second, take times to transverse crossings along one turn of the central orbit, using another turn at an endpoint, and a finite subcover. Shrink parameters and $R$ as necessary, making these choices after fixing the derivative estimates below. The return maps of points of $R$ land in the enlarged disk. If $\mathcal K$ is a compact invariant set in $O$, its intersection $E$ with $R$ is compact, nonempty if $\mathcal K$ is nonempty, and the two maps preserve $E$ and are inverse there.

Use fixed affine eigenvector coordinates $(u,v)$ centered at the fold mark. At that mark $DF=\operatorname{diag}(1,\lambda_2)$ with $.0142<\lambda_2<.0143$ by [the point calculation](central.txt). Take the entrywise derivative error from this diagonal matrix below $.05$ throughout the disk for nearby parameters. For two inputs, integrate the derivative along their segment. For differences satisfying $|\Delta v|\le|\Delta u|$ this gives

$$
 |\Delta u_+-\Delta u|\le .1|\Delta u|,\qquad
 |\Delta v_+|\le .115|\Delta u|.
$$

The cone is invariant and the order of distinct inputs in it is preserved. Outside it we have $|\Delta v_+|\le.115|\Delta v|$. Every pair in $E$ is in the cone. Otherwise all their predecessors would be outside and their vertical separation would grow unboundedly backwards. Thus projection on $u$ is injective on $E$, and $F$ preserves its order. Its extreme points are fixed. If there is just one fixed point in the disk, $E$ is a singleton, forcing the entire set to be that cycle since every point reaches the disk. If there are none, such a nonempty $\mathcal K$ is impossible. Also every finite periodic orbit of the section in $E$ is fixed, since a strictly increasing permutation of a finite ordered set is the identity. This excludes periodic orbits with arbitrarily many turns inside $O$.

For the omega-limit of an arbitrary forward orbit avoiding the attracting neighborhood, all sufficiently late states lie in $O$. Indeed otherwise a limit point would be outside $O$. Following late crossings gives a sequence remaining in $R$. Once a successive difference lies in the cone, the $u$ sequence is monotone thereafter, and $|\Delta v|\le|\Delta u|$ makes both sequences Cauchy. If no difference enters the cone, the successive $v$ differences decrease geometrically and dominate the $u$ differences, again giving convergence. The limiting mark is fixed. The return arcs have uniformly bounded positive durations bounded away from zero and depend continuously on their initial marks. Thus the whole omega-limit set is the corresponding cycle. No assertion that every point in an arbitrary invariant set must be recurrent is needed.

## 3. Counting and the upper interval

In the notation of [CENTRAL.md, §1](CENTRAL.md), the closing residual $\mathcal G$ has columns $a_0,b_0,c_0,d_0$ with respect to $H,y,L,r$, where $r=6400\gamma$. The determinant $B_0=\det[b_0,c_0,d_0]$ is strictly positive and $c_{0,x}<0$. The implicit function theorem gives a graph $(y,L,r)$ over $(H,\theta)$ of all local fixed points, with $r=\mathcal R(H,\theta)$. At the central fold $\mathcal R_H=0$ and $\mathcal R_{HH}=J/B_0^2<0$. Hence the graph has a unique nearby maximum at $H_f(\theta)$ and its level is $6400\Gamma(\theta)$. Take a small closed $H$ interval about the fold where the second derivative is negative and both endpoint values lie strictly below the maximum. Restricting parameters and the section further, both roots for levels sufficiently close below the maximum are in its interior. This can be done uniformly since the two roots tend to the maximum and the graph covers all fixed points in the chosen disk. Thus there are two, one or zero according as the level is lower, equal or higher.

For the return derivative, eliminating the crossing time gives $\det(I-DF)=\det[a_0,b_0,c_0]/c_{0,x}=-B_0\mathcal R_H/c_{0,x}$. The other eigenvalue remains close to $.01423$, and the eigenvalue near one is real and positive by simplicity and continuity. The smaller-$H$ root is attracting and the larger-$H$ root is a saddle. The cone argument and confinement give the global assertions near the fold.

Finally the upper conclusion extends uniformly to the fixed endpoint $171/80000$. If it failed for arbitrarily close $\theta$, take $\theta_j\to\theta_0$ and failures at $\gamma_j\in(\Gamma(\theta_j),171/80000]$. A subsequential limit of $\gamma_j$ either equals $\gamma_+$, already ruled out locally, or is strictly higher. In the latter case use the compactness and common attracting ball of §1 at the limit to obtain a compact invariant set avoiding equilibrium at a central parameter where [the fixed-line theorem](THEOREM.md) gives global attraction. This is impossible. No numerical perturbation size follows from this argument.
