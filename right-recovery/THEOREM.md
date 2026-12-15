# Global attraction returns at the upper fold

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

The system is [Pierre Gabriel's autonomous limiting ODE](https://doi.org/10.3934/mbe.2015.12.789). We work on the parameter line and use the coordinates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The exponent varies along the line. In the positive octant the equations are

$$
 \dot V=1-\delta V-\frac{\tau V W^{1/\gamma}Q}{1+512 Q},\qquad
 \dot W=\gamma W\left(\frac{\tau V}{1+512 Q}-W\right),\qquad
 \dot Q=Q(W-1),
$$

with $\delta=1/16384$, $\tau=1/8192$, $\lambda=\mu=M_p=1$, $\omega=512$, $p=0$. Write $e=(4202496/257,1,1/514)$ for the unique positive equilibrium.

**Theorem (computer-assisted).** Define $\gamma_+=r_f/6400$ by the unique zero in [the fold certificate, §1](CENTRAL.md). In particular

$$
 13.6348518482575710 < 6400\gamma_+ < 13.6348518482575711.
$$

1. At $\gamma=\gamma_+$ the fold cycle $\mathcal C$ is the only nonempty compact invariant set in the positive octant disjoint from $e$. Every positive solution converges to $e$ or has omega-limit set exactly $\mathcal C$. The equilibrium is locally asymptotically stable.
2. For every $\gamma_+<\gamma\le171/80000=0.0021375$, the equilibrium is globally asymptotically stable relative to the positive octant.

The left endpoint in part 2 is the **exact fold**. Rounding an endpoint of its enclosure would leave the key one-sided question unresolved. A separate [persistence argument](ROBUSTNESS.md) treats perturbations and the side with two cycles. This theorem allows further losses of attraction at parameters above its upper endpoint.

## 1. Reduction to complete trajectories

Use $w=V/V_*,\ n=W^{1/\gamma}Q/Q_*,\ z=Q/Q_*$ and $a,b,\alpha,\beta$ in [the maximum lemma](TRAP.md). The equations there imply

$$
 S=w+bn,\quad \dot S=a+b-aw-bn\le a+b-aS,\quad
 (z^\gamma)^{\cdot}=\gamma(n^\gamma-z^\gamma).
$$

These give upper bounds depending on the solution. In the equation $\dot w=a+b-(a+bn/(\alpha+\beta z))w$ the coefficient of $w$ is bounded, so $w$ is bounded away from zero. Both logarithmic velocities of $n,z$ are at least $-1$, which suffices for positive forward continuation for all time.

On any excursion $n\le1/4$, $\dot w\ge a+b-(a+b/2)w$ since $\alpha>1/2$. While $z\ge1/2$, $(\log z)^{\cdot}\le2^{-\gamma}-1$. In a bounded time independent of the particular excursion, either it ends or both $w\ge1$ and $z\le1/2$ hold and persist to its end. Then $(\log n)^{\cdot}\ge0$. The lower logarithmic speed bound before this time gives a positive lower bound for $n$, allowing for an initial excursion. The filter for $z^\gamma$ gives one for $z$. Thus each forward orbit has compact closure in the open octant. Its omega-limit set is nonempty, compact and invariant in both time directions, by continuous dependence on finite intervals and subsequences of translates.

The strict energy sublevel of [TRAP.md, §§2–3](TRAP.md) contains an open neighborhood of $e$, and implies both attraction and Lyapunov stability there. For stability one can take the positive minimum of the energy on a sufficiently small sphere. Consequently every orbit failing to converge to $e$ has an omega-limit set disjoint from $e$. Conversely, any nonempty compact invariant set disjoint from $e$ supplies such orbits.

Fix a parameter in the closed interval $[\gamma_+,171/80000]$ and suppose that $\mathcal K$ is such a set. Points in $\mathcal K$ have complete trajectories in $\mathcal K$. In this proof invariance always includes both directions. No recurrence of every point is assumed.

## 2. A scalar on a closed section

Use forward scaled time $\sigma=t/128$ and

$$
 x=\log(2 W^{1/\gamma}Q),\quad y=\log(2Q),\quad m=1/128,\quad
 X=(\tau V-1)/m,\quad H=X+me^x,\quad K=32768e^y .
$$

On the section $x=-1,\ H<0$ a mark is transverse since $dx/d\sigma=(X-K)/(1+mK)<0$. Write $H_f,y_f$ for the fold mark, $k$ for the exact slope from [CENTRAL.md](CENTRAL.md) and $w_r=6400(\gamma-\gamma_+)$. Put

$$
 h=H-H_f,\quad v=y-y_f-kh,\qquad
 t_0=y+9.278201-.746365(H+6.015575).
$$

The closed section window and the smaller central box are

$$
 \mathcal W=\{x=-1,\ -7\le H\le-4.5,\ -2\le t_0\le.5\},\qquad
 \mathcal B=\{x=-1,\ |h|\le.06,\ |v|\le.016\}\subset\operatorname{int}_{x=-1}\mathcal W.
$$

In the code $t_0$ is the section coordinate, distinct from elapsed time. The [interval output](central.txt) gives $|v-t_0|<5\cdot10^{-7}$ on the whole $H$ range and $0< k-.746365<1.8\cdot10^{-7}$. Define

$$
 Z(H,y)=\min_{(d,c)\in\mathcal L}(H-dv+c),\quad
 \mathcal L=\{(1/2,1/128),(3/4,0),(5/4,0),(7/4,1/64)\}.
$$

This $Z$ is a section function, distinct from the clamped energy in [CONTACT.md](CONTACT.md). The two outside slopes help control visits far from the fold. For $|v|\le1/32$ one has $Z=H-\max(3v/4,5v/4)$ by direct comparison. This applies to both a central mark and its first subsequent mark by the bounds on $v_+$ in the [local calculation](CENTRAL.md). We have $0\le w_r<.07$ throughout the required interval. Thus for every mark in $\mathcal B$,

$$
                Z_+-Z\ \ge\ .24h^2+.01|v|+.004w_r.                 \tag{1}
$$

The first forward return is at scaled time in $(14.66,14.84)$, and a second mark is impossible up to scaled time $16.5$. Accordingly an earlier mark in $\mathcal B$ at any reverse elapsed time in $(0,16.5)$ has the original mark as its first forward return. For a strict comparison with a different mark elsewhere in $\mathcal W$ the order of returns will be immaterial.

## 3. Two finite exclusions

Here we state the outputs of the computer-assisted part as implications and explain the order in which they apply. [VALIDATION.md](VALIDATION.md) identifies each test, the enclosure method, the domains and the validation commands. The [primary cover](cover.txt) and the [rescaled check](rescaled/cover.txt) use the full closed interval

$$
                    10907/128\le q=40000\gamma\le171/2 .
$$

It contains the required interval and lies inside $0.00213<\gamma<0.00214$. Only necessary conditions and the location of a central predecessor are checked below the fold. We apply (1) solely at and above the fold.

**Contacts and maxima.** Put $M=\max_{\mathcal K}x$. The [maximum lemma](TRAP.md) gives $M>-.61$. The [energy and contact analysis](CONTACT.md) gives $M<8.525$ and specifies admissible contacts at $y=-28$. The three contact rectangles cover $[-143,-28]\times[-52,128]$ in $(x,H)$. Every leaf gives a contradiction, independently of the other rectangles. Hence no admissible contact exists. In particular, every maximizer of $x$ has $y\ge-28$. If $M\le3.375$ the entire set then has $y\ge-28$.

At a maximizer, $H=K+me^M$ and $y<-5.5$. The seven maximum rectangles cover $[-.625,9]\times[-28,-5.5]$ in $(M,y)$. Every leaf either contradicts the necessary conditions, or proves **both** $M\le3.375$ and the existence of a mark on this trajectory in $\mathcal W$ with $Z\le-5$. The mark may be found in either time direction. In particular the transfer does not require a bound on $M$ obtained from another maximum leaf. We have now deduced

$$
 \boxed{M\le3.375,\quad y\ge-28\text{ on }\mathcal K,\quad
       \mathcal K\cap\mathcal W\ne\varnothing,\quad
       \min_{\mathcal K\cap\mathcal W}Z\le-5.}                       \tag{2}
$$

**Marked calculation.** Take any minimizer in (2), which exists by compactness including the boundary of the window. Ten rectangles cover all of $\mathcal W$ in $(H,t_0)$. They may use (2). After excluding impossible states and $Z>-5$, each remaining leaf gives one of the following conclusions.

* Another mark of the same trajectory in $\mathcal W$ has strictly smaller $Z$.
* An earlier mark of this trajectory in $\mathcal B$ occurs at reverse elapsed time strictly between $0$ and $16.5$.

The first alternative contradicts minimality. In the second, apply (1) from the earlier mark. The proposed minimum is its first forward return. Both marks belong to $\mathcal K\cap\mathcal W$. Equality is necessary, forcing $\gamma=\gamma_+$ and $h=v=0$ at the earlier mark. That mark is fixed by the return map, hence the minimizer itself is the fold mark $p_f$.

This proves global attraction on the open-right side in part 2, including the stated upper endpoint. At equality every such $\mathcal K$ contains $p_f$, and the restriction of $Z$ to $\mathcal K\cap\mathcal W$ attains its minimum $H_f$ uniquely there.

## 4. Why the cycle is the entire obstruction at equality

Set $\gamma=\gamma_+$. Invariance gives $\mathcal C\subseteq\mathcal K$. Take any $b\in\mathcal K$. Its omega-limit set is again a nonempty compact invariant set disjoint from $e$, so by §3 it contains $p_f$. Transversality provides future marks of $b$ arbitrarily close to $p_f$ at arbitrarily late times.

Fix $\epsilon>0$. By continuous dependence choose a relatively open section neighborhood $U$ of $p_f$ in the interior of $\mathcal B$ so that every mark in $U$ has its entire preceding arc of scaled duration $16.5$ within $\epsilon$ of $\mathcal C$, and has a preceding mark in $\mathcal B$ after reverse elapsed time in $(14,16)$. This uses transversality of the fold mark and the bounds on its period. The forward first-return conclusion in §2 applies to this pair.

By compactness and uniqueness of the minimum, some $\eta>0$ makes every point of $\mathcal K\cap\mathcal W$ with $Z<H_f+\eta$ lie in $U$. Choose a future mark of $b$ this close in value. Its preceding mark in $\mathcal B$ has no larger value by (1), so is in $U$ too. Repeat backwards. Each step covers more than 14 time units and the intervening segments stay within $\epsilon$ of $\mathcal C$. They eventually include $b$. Since $\epsilon$ is arbitrary and the cycle is closed, $b\in\mathcal C$. This proves $\mathcal K=\mathcal C$ even if one initially allows connecting trajectories and nonperiodic sets. Applying this conclusion to omega-limit sets finishes part 1.
