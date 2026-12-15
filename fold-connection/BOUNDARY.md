# Where can global attraction return?

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Keep the rates in the [fold theorem](README.md) for [Gabriel's autonomous ODE](https://doi.org/10.3934/mbe.2015.12.789) through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Use the relative parameter space $\mathcal P=\{(\gamma,p):\gamma>0,\ p\ge0\}$. Let $\mathcal F$ be the set where the positive equilibrium fails to attract every positive solution. The [disk theorem](surface/README.md) gives the inclusion

$$
 \mathcal D=\{(\gamma,p):\gamma_-\le\gamma\le\gamma_+,\ 0\le p\le p_f(\gamma)\}
 \ \subseteq\ \mathcal F .
$$

Here we separate two questions. Does failure extend immediately past the folds? Can it occur in some other region of parameter space?

## A bounded set of failures

**Proposition.** The set $\mathcal F$ is compact in the plane. There are constants $g_*,\eta>0$ such that every failure satisfies $\gamma\ge g_*$ and $p+\gamma\le1-2a-b-\eta$, with $a=1/16384,\ b=1/8404992$. In particular, for every $p\in[0,p_m]$ there are a first and a last failing $\gamma$. Writing $\ell(p)$ and $u(p)$ for the lower and upper fold crossings, equal at $p_m$, one has

$$
 0<\min\mathcal F_p\le\ell(p)\le u(p)\le\max\mathcal F_p<1-2a-b-p,
 \qquad \mathcal F_p=\{\gamma:(\gamma,p)\in\mathcal F\}.
$$

Every point of $[\ell(p),u(p)]$ fails global attraction, and every $\gamma>\max\mathcal F_p$ has global asymptotic stability. The minimum is lower semicontinuous and the maximum upper semicontinuous in $p$ on this interval. The same extremal conclusions hold on $p=\kappa\gamma$ for $0\le\kappa\le\kappa_*$ using the [two crossings on that ray](POWER.md), with upper bound $(1-2a-b)/(1+\kappa)$.

**Proof.** The [original result](../NOTE.md) gives global attraction for $p+\gamma\ge1$. For $0<\theta=1-p-\gamma\le2a+b$ apply the earlier [weighted inequality](../HOLDER.md). Its auxiliary shape test is automatic since $\theta<1/2$, hence $\theta<p+\gamma$ and $(\theta-p)/\gamma<1$. The [small-exponent theorem](../SLOW.md) for fixed $a,b,1-\beta$ gives a common positive lower cutoff for all $0\le p\le1$. These two inputs are earlier analytical results. The cutoff used here is qualitative.

For closedness, use the normalized coordinates $(X,Y,Z)$ and $P$ of the [perturbation argument](ROBUSTNESS.md). We give the compactness details because the extra parameter $p$ varies. Work on a closed parameter rectangle with $0\le p\le1$ and $0<g_0\le\gamma\le1$. Put $A=a+b$, $\alpha=1-\beta>0$. The quantity $X+bY$ has derivative $A-aX-bY$. It bounds $X,Y$ above along every positive forward orbit. The derivative of $Z^\gamma$ is $\gamma(Y^\gamma-Z^\gamma)$, giving an upper bound for $Z$. With $Y\le B$, one has $X'\ge A-(a+bB/\alpha)X$ and both logarithmic derivatives are bounded below by $-1$. This ensures positivity and forward existence.

Choose $0<e<\min(\alpha,1/2)$. Throughout an excursion $Y\le e$ the comparison for $X$ with $B=e$ has limiting value strictly above one. While $Z\ge2e$ its log derivative is at most $2^{-g_0}-1<0$. Thus after bounded time on the excursion one has $X\ge1$ and $Z\le2e$, and both bounds persist until exit. Now $Y^p Z^{1-p}\le2e<1$ and $Y'>0$. Together with the lower bound on $(\log Y)'$, this bounds $Y$ away from zero for each positive forward orbit, allowing for its initial condition. The filter for $Z^\gamma$ then bounds $Z$ away from zero as well. Each forward closure is compact in the positive octant.

For compact invariant sets made of entire trajectories these estimates are uniform. At extrema, $X+bY\le A/\min(a,1)$ and $\max Z\le\max Y$. Take a common $B$ for the upper bounds and use $A/(a+bB/\alpha)$ for the lower bound of $X$. The excursion time above now has a common upper bound $t_0$. At a minimum of $Y$ below $e$ there must have been a value above $e$ in the preceding time $t_0$, or else $Y'>0$ at that minimum. Consequently $Y\ge e\exp(-t_0)$. At a minimum of $Z$ one has $Z=Y$.

The equilibrium is [locally exponentially stable](README.md#5-coexistence-and-limits). A small open attracting neighborhood works uniformly near any fixed parameter. Indeed a Hurwitz matrix $A_0$ has a positive quadratic Lyapunov matrix $\int_0^\infty \exp(A_0^\top t)\exp(A_0t)\,dt$, and strict quadratic decrease persists near that parameter. Each compact invariant set disjoint from the equilibrium misses this neighborhood. Failure is equivalent to the existence of a nonempty such set, by taking the omega-limit set of a solution that does not converge.

For a convergent sequence of failing parameters, take entire trajectories in their respective sets. The common compact bounds and bounded derivatives give a subsequence converging on compact time intervals to an entire solution at the limit, by the integral equation. It still avoids the open attracting neighborhood. Its closure witnesses failure. This proves closedness on the rectangle. Together with the two exclusion results it proves compactness and strict separation. For the extrema, any sequence of attaining pairs has a convergent subsequence in $\mathcal F$, which gives the stated one-sided semicontinuity by taking subsequences realizing the lower or upper limit. For the rays use the continuous change $(\gamma,p)\mapsto(\gamma,p/\gamma)$ on that compact set.

## A necessary test at a true boundary point

At **any** relative boundary point of $\mathcal F$, each nonconstant positive periodic orbit, if one exists, has transverse multipliers $1$ and $\nu$ with $0<\nu<1$. Indeed if $1$ were absent, a transverse return map near its least period would continue its fixed point to all nearby parameters by the implicit function theorem. The orbit would remain nonconstant and positive. That would make the parameter interior to $\mathcal F$. The [strictly negative divergence](surface/README.md#3-transverse-stability-throughout-the-surface) holds along any positive orbit in the chart, since $1+mH-m^2E=\tau V>0$. Hence the determinant of the transverse return is in $(0,1)$ and the unit multiplier is simple.

In eigenvector coordinates on the section, eliminate the second fixed-point equation by the implicit function theorem since $\nu\ne1$. The first scalar residual must be weakly of one sign on a small interval about the mark. Otherwise two strict opposite signs in the domain of elimination persist for all nearby parameters and give a fixed point by continuity, again contradicting the boundary property. Thus any first nonzero Taylor term of that residual in the remaining scalar coordinate must have even order. This does not force a quadratic fold or even a periodic orbit at an arbitrary boundary point. Finding a hyperbolic cycle at $(\gamma_+,0)$ would immediately imply additional failures beyond that fold.

## A finite-time criterion at one fold

Let $q$ be any point on the upper graph of $\mathcal D$, including its two endpoints, and $C$ its fold cycle. Use the term *invariant* in both time directions. Hold all state-space sets fixed in normalized $(X,Y,Z)$ coordinates. The open attracting neighborhood below is a common small strict sublevel of the quadratic form just described, with closure disjoint from $C$. The following assertions at this **single** parameter are equivalent.

1. The only nonempty compact invariant set in the positive octant disjoint from the equilibrium is $C$.
2. Choose a common compact positive box containing all compact invariant sets for parameters near $q$, as above. Remove a sufficiently small open attracting neighborhood of the equilibrium, and call the remaining closed set $K$. Choose a sufficiently small open tube $O$ around $C$ as specified below. There is an integer $n>0$ for which every trajectory staying inside $K$ for times $[-n,n]$ is in $O$ at time zero.

Either assertion implies that $\mathcal F$ and $\mathcal D$ coincide near $q$. In particular, at the upper zero $(\gamma_+,0)$ this test would give global stability for all $\gamma$ in some interval immediately to its right.

For example, throughout $1/1250\le\gamma\le1,\ 0\le p\le1$, one coarse box valid for all compact invariant sets is

$$
 1/32768\le X\le2,\qquad \exp(-114690)\le Y,Z\le B,\qquad B=514\cdot16384 .
$$

Indeed $X+bY\le514/513$ and $X\ge514/(513+B/\alpha)>1/32768$. For the lower bounds take $e=1/4$ and $t_0=7\cdot16384$. With $k=a+be/\alpha$ one has $\exp(kt_0)\ge\exp(7)>(27/10)^7>514\cdot1028/515=A/(A-k)$, enough for the comparison from $X=0$ to reach one. Also $1-2^{-1/1250}\ge1/2501$ by $\log 2>1/2$ and $\exp(t)\ge1+t$. Hence $t_0/2501>25>\log(2B)$ suffices for $Z$ to reach $1/2$ during a continued excursion. Now $e\exp(-t_0)>\exp(-114690)$. These rough bounds establish compact containment. They do not carry out the finite-time test.

**Local argument.** Take the marked section and return maps in [§5 of the disk proof](surface/README.md#5-why-other-periods-do-not-enter-this-component). Shrink $O$ so its closure meets the section disk only in the smaller convex neighborhood used there. Also require that every point of $O$ for nearby parameters meets that smaller disk in bounded time. This follows by transversality and compactness along one turn of $C$, using the next turn if necessary. For a nonempty compact invariant set inside $O$, its intersection with the closed section disk is compact and nonempty. The forward and backward section maps both preserve the intersection and are inverse there by uniqueness and the local return times.

The cone argument works for this compact intersection even if it is infinite. In the eigenvector coordinates at $q$, any difference outside the cone would expand without bound in the second coordinate under repeated inverse returns. Thus the first coordinate strictly orders the intersection, and the forward map preserves that order. The first-coordinate minimum and maximum are fixed under the bijection. Each fixed point is a nearby solution of the marked equations. At $q$ there is exactly one by the quadratic fold. Both extrema must therefore be the original mark and the entire invariant set is $C$. At nearby parameters outside $\mathcal D$ there is no such fixed point in this neighborhood. This follows from the single maximum in each vertical slice and the strict signs at the auxiliary edges, also at the two zeros of the fold curve.

**Equivalence and persistence.** The sets $K_n$ of central points staying in $K$ for $[-n,n]$ are nested compact sets. For example, extend the smooth field by a smooth cutoff equal to one near $K$ and compactly supported in the positive octant to use globally defined time maps. Their intersection is the largest invariant subset of $K$. Under assertion 1 it equals $C$. Compactness then gives $K_n\subset O$ for some finite $n$. Conversely assertion 2 puts every compact invariant set disjoint from the equilibrium inside $O$, where the local argument applies. This proves the equivalence for any choices as just specified.

The strict inclusion $K_n\subset O$ persists for sufficiently near parameters. Otherwise a converging subsequence of counterexamples in $K\setminus O$ would remain in $K$ on the same closed time interval at $q$ by continuous dependence. All nonempty compact invariant sets disjoint from the equilibrium are thus inside $O$ nearby. Outside $\mathcal D$ the local argument excludes them, proving global attraction. Inside $\mathcal D$ periodic orbits already prove failure. In fact, if the criterion holds, the local counts on and just below the graph are then global counts near $q$. Every periodic image distinct from the equilibrium would lie inside $O$, and the ordering argument on its finite set of hits forces it to be one of the local fixed points.

A way to verify assertion 2 is to cover the compact set $K\setminus O$ by finitely many boxes, on each of which a single signed time sends all points outside $K$ under the cut-off field. The sign and time can differ between boxes. Conversely if assertion 2 holds, each point outside the tube in $K$ has a time giving a strict exit, which persists on an open neighborhood. Compactness gives a finite cover and continuity permits rational times. This is a test on entire boxes of starting states.

## Consequences and limits

At the left zero, assertion 1 is the [earlier threshold theorem](../fold-threshold/THEOREM.md). At the right zero we have **not** proved either assertion. If failures outside $\mathcal D$ accumulate at a fold, then already at that fold a compact invariant set disjoint from the equilibrium must extend outside the small tube. It might contain the fold cycle as well. Searching only for a second periodic orbit would be insufficient.

If the criterion held at every point on the upper graph, then $\mathcal D$ would be an entire connected component of $\mathcal F$. Indeed that graph is its full boundary relative to $\mathcal P$, so $\mathcal D$ would be relatively open in $\mathcal F$, as well as compact and connected. The remaining failures, if any, would even be a positive distance away, by compactness of the complement relative to $\mathcal F$. The unconditional disk result is about a component in the space of periodic solutions. This last conditional statement concerns parameter space.
