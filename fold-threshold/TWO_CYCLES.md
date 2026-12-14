# A closed upper endpoint for the exact count of two cycles

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Use [Gabriel's limiting system](https://doi.org/10.3934/mbe.2015.12.789) on the line through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) with $\lambda=\mu=M_p=1,\ \delta=1/16384,\ \tau=1/8192,\ \omega=512,\ p=0$. Let $\gamma_f$ be [the exact first loss of attraction](THEOREM.md). Put
$$
 \gamma_2=\frac{67897}{81920000}=0.00082882080078125.
$$

**Theorem.** For $\gamma_f<\gamma\le\gamma_2$ there are exactly two nonconstant positive periodic orbits up to time shift. One attracts an open set and the other is a saddle. Each positive solution approaches the equilibrium or one of these two orbits. The set approaching the saddle is the common boundary of the two open basins. There are entire trajectories from the saddle to each attractor.

The upper endpoint is a proof bound. We have no evidence here of a change at that endpoint. The [continuation](../periodic-fold/CONTINUATION.md) gives **at least** two cycles all the way to $1/640$. The exact count on the short interval controls the entire positive octant, including possible orbits far from the two continued branches. Section 5 extends the exact count to sufficiently small perturbations with this same upper endpoint.

## 1. What the section calculation needs to show

Keep the notation and coordinates of [the threshold proof](THEOREM.md), in particular $q=40000\gamma$, $r=6400\gamma$, $r_f=6400\gamma_f$, $v=y-Y(H)$, the two windows $\mathcal B,\mathcal W$ and the function $Z$ of equation (2). We have
$$
 67892/2048<40000\gamma_f<q\le67897/2048,\qquad
 0<r-r_f<.00036.
$$
The entire new interval lies inside the **outer** calculation there. That calculation never discards parameters above the fold. Thus for any nonempty compact invariant set $\mathcal K$ disjoint from the equilibrium, (5) of that proof still holds. In particular, the minimum of $Z$ on its marks in $\mathcal W$ exists and is at most $-31/8$.

For the **marked** calculation we cover the full window $\mathcal W$ on $[67892/2048,67897/2048]$ again. We forbid all discards on the basis of the parameter (code 14). The [extra integer check](above/verify.py) uses the [same projection and comparison inequalities](fixed/README.md), with fresh roots specified in [check.cpp](above/check.cpp). The [transcript](above/cover.txt) has 1,302 leaves. Of these 775 give a strictly smaller value at a mark in the window, 50 produce an earlier mark in $\mathcal B$ at reverse elapsed time in $(0,13.75)$, and the others violate necessary conditions for the minimum. Hence **each minimizer has a predecessor in $\mathcal B$**. The earlier mark belongs to $\mathcal K\cap\mathcal W$.

On $\mathcal B$ the [first-return bounds](../first-loss/passage/PASSAGE.md#2-finite-differences-off-the-graph) apply throughout this larger range. With $d=R(H)-r$ we still have
$$
 H_+-H=Av+Bd,\qquad v_+=Cv+Fd,
$$
with [the same bounds (3)](THEOREM.md#2-an-analytic-inequality-on-the-central-window) and also $B-3F<.14$. Indeed, the second averaging segment from $R(H)$ to $r$ now goes in either direction. Its endpoints and every intermediate value are in $[5.25,5.31]$. The averages of the integrands are taken with positive unit mass, keeping the sign in $d$. The full secant interval for $Y$ was used in bounding the integrands.

The forward first return of the predecessor occurs at time in $(12,15)$ and has
$$
 H_+<-4.02+3.1\cdot.008+.30\cdot.00036<-3.995 .
$$
A further mark would require reaching $H>0$ and hence elapsed time greater than $12+3.995/2>13.75$, as in the threshold proof. The minimizing mark is therefore the first return. The issue is to explain what a nonincrease $Z_+\le Z$ implies when $d$ may be negative.

## 2. A nonincrease forces a fixed point or capture by the attracting cycle

On $I=[-4.08,-4.02]$ the graph has its unique minimum at $-4.045<H_f<-4.044$. From the [determinant estimates](../first-loss/passage/PASSAGE.md#1-bounds-on-the-graph),
$$
 R(H)-r_f\ge .75(H-H_f)^2,\qquad
 |R'(H)|\le(3.13/.91^2)|H-H_f|.
$$
The latter follows from $R'=-D/B_0$, $D'=-J/B_0$ and $D(H_f)=0$ in that proof. The same signs show strict decrease and then strict increase. Since $.75(.022)^2>.00036$, the two solutions of $R(H)=r$ on $I$ satisfy
$$
 H_f-.022<H_a<H_f<H_s<H_f+.022 .
$$
By [continuation and the multiplier tests](../periodic-fold/CONTINUATION.md) the fixed marks $(H_a,0),(H_s,0)$ in $(H,v)$ correspond respectively to the attracting cycle $\mathcal C_a$ and saddle cycle $\mathcal C_s$.

For $d\ge0$ equation (4) in the threshold proof holds unchanged since $d\le.056$. Thus $Z_+\le Z$ requires $d=v=0$, which gives one of these marks. Otherwise $d<0$, $H_a<H<H_s$, and we put
$$
 w=-d,\qquad h(H)=\min(H-H_a,H_s-H).
$$
We have $0<w\le.00036$ and $w\le.084h(H)$ by the derivative bound between the two roots.

On $\mathcal B$ with $d<0$, $|v_+|\le.31\cdot.008+.14\cdot.00036<1/64$. The last penalty in $Z$ vanishes at both marks and
$$
 6v^2-6v_+^2\ge (6-12\cdot.31^2)v^2-12\cdot.14^2w^2\ge-.000085w .
$$
For output slope $\alpha\in\{13/4,5\}$ compare $H_+-\alpha v_+$ with the input minimum of the two linear branches. The difference is
$$
 (A-\alpha C+\alpha_{\rm in})v-(B-\alpha F)w,\quad
 \alpha_{\rm in}=5\ \text{if } v\ge0,\ \ 13/4\ \text{otherwise}.
$$
For $v\ge0$ the first coefficient is at least $.40$. For $v<0$ it is at most $-3.30-(\alpha-3)\cdot.13+13/4$. Also $B-\alpha F<.14+(\alpha-3)\cdot.14$. Thus the following lower bounds hold after including the quadratic term.

| Output slope | Lower bound on its change from the input minimum |
|---|---|
| $13/4$ | $.0825\lvert v\rvert-.175085w$ |
| $5$ | $.31\lvert v\rvert-.440085w$ |

If the output minimum does not increase then at least one bound is nonpositive. In particular $|v|\le2.13w<.18h(H)$. This places the predecessor in
$$
 \mathcal D=\{H_a\le H\le H_s,\quad |v|\le.18h(H)\}\subset\mathcal B .
$$

## 3. Forward dynamics in $\mathcal D$

The endpoints are fixed. Elsewhere in $\mathcal D$ we have
$$
 |H_+-H|\le(3.1\cdot.18+.30\cdot.084)h(H)=.5832h(H),
$$
$$
 |v_+|\le(.31\cdot.18+.14\cdot.084)h(H)=.06756h(H)
       <.18(1-.5832)h(H)\le.18h(H_+).
$$
Consequently the interior in $H$ is preserved and all iterates remain in $\mathcal D$. Use a different scalar there,
$$
 P=\max(H-3v,H-5v).
$$
It satisfies $P_+-P\le-.30|v|-.04w$. Indeed if $v\ge0$, then $v_+=Cv-Fw\ge0$ and the coefficient of $v$ is $A-3C+3<-.30$. If $v<0$ the coefficient is $A-\alpha C+5$ for output slope $\alpha=3$ or 5, hence at least $.40$. In both cases $B-\alpha F>.04$.

The decreasing scalar is bounded below. Thus $v_n,w_n\to0$, and $H_n$ has a limit since $H_n-P_n\to0$. This limit is an endpoint. For any starting point with $H<H_s$ we have $P\le H+5|v|\le H+.90(H_s-H)<H_s$. The only possible limit for such a point is $H_a$. The bounded return times and continuous dependence along the intervening arcs imply convergence in distance to $\mathcal C_a$.

## 4. Global classification

Suppose $\mathcal K$ avoids both the equilibrium and $\mathcal C_a$. Then among its marks in $\mathcal B$ the only possible nonincrease of $Z$ is at the fixed saddle mark. Otherwise §3 and closedness would put $\mathcal C_a$ in $\mathcal K$. Every minimizing mark from §1 must therefore be the saddle mark. This gives a unique minimum on $\mathcal K\cap\mathcal W$.

In fact $\mathcal K=\mathcal C_s$. For $b\in\mathcal K$ the same minimum argument applied to its omega-limit set gives future marks arbitrarily close to the saddle mark. For any $\varepsilon>0$, take a sufficiently small section neighborhood $U$ of that mark in the interior of $\mathcal B$. Each point of $U$ has a preceding mark in $\mathcal B$ whose first return is this point, with intervening arc within $\varepsilon$ of $\mathcal C_s$. This follows from the local inverse of the transverse return at the fixed point (the local map between transverse disks is a diffeomorphism). Times are in $(12,15)$. By compactness a sufficiently small sublevel above the minimum on $\mathcal K\cap\mathcal W$ is contained in $U$. The preceding mark of each point in this sublevel belongs to it by nondecrease. Iterating back from a sufficiently late future mark in this sublevel covers $b$ by such arcs, putting $b$ on the saddle cycle as $\varepsilon\to0$.

This rules out any third periodic orbit. Every positive forward trajectory has compact closure in the octant. If its omega-limit meets either attractor it approaches that attractor. Otherwise this limit must be $\mathcal C_s$. Inside a compact invariant set disjoint from the equilibrium, any nonperiodic entire trajectory approaches $\mathcal C_s$ in the past and $\mathcal C_a$ in the future. Indeed Lyapunov stability prevents its alpha-limit meeting $\mathcal C_a$, and a trajectory approaching $\mathcal C_s$ in both directions would have compact closure disjoint from both attractors, which was just ruled out.

To see that both connections exist, each attractor basin is a nonempty proper open set in the connected octant. Its relative boundary is nonempty and consists only of points tending to $\mathcal C_s$. This closed boundary is forward invariant by continuity and invariance of basin membership under time shifts. It therefore contains $\mathcal C_s$. For each basin take initial points in it tending to a saddle mark. Their first exits from a small precompact open tube about $\mathcal C_s$ with closure missing both attractors occur at times tending to infinity. A subsequential limit on the tube boundary has its full past in the closed tube by continuous dependence. Its alpha-limit is $\mathcal C_s$. Its future cannot approach $\mathcal C_s$ by the compact closure argument, or the other attractor by openness of that basin. This gives an entire connection to the chosen attractor. The [local contraction argument at the saddle](BASINS.md#4-both-basins-meet-every-neighborhood-of-the-stable-set) now shows that both basins meet every neighborhood of every point tending to the saddle, proving the claimed equality of boundaries.

## 5. The same endpoint for nearby lines

Use the normalized parameters $\theta$ and $\theta_0$ of [the neighborhood theorem](NEARBY.md). After shrinking its relative neighborhood, the conclusion here holds for
$$
 \gamma_f(\theta)<\gamma\le\gamma_2.
$$
In particular one can keep a common upper endpoint even though the lower endpoint moves. No numerical radius in $\theta$ is claimed.

To prove this, fix any central exponent strictly between the fold and $\gamma_2$, or equal to $\gamma_2$. Both cycles persist and remain hyperbolic near this parameter pair by the implicit function theorem on their sections. There are fixed neighborhoods of the equilibrium and of the central attracting cycle lying in the respective basins for all sufficiently close parameters. For the cycle, choose a section norm in which the derivative at the fixed point has norm less than one. Such a norm exists for a matrix of spectral radius below one, for example by scaling a Jordan basis. A small closed ball then maps strictly into itself by contraction, uniformly after small parameter changes. Finite-time transverse hits of its interior persist on a neighborhood of the entire central cycle by compactness. For the equilibrium use the common Lyapunov sublevel.

Every compact invariant set missing both continued attractors must avoid these two neighborhoods. The [common compactness argument](NEARBY.md#1-confinement-near-the-central-cycle) at this positive exponent confines all such sets to an arbitrarily small tube about the central saddle for nearby parameters, by §4. In a sufficiently small tube the continued saddle is the only nonempty compact invariant set. Indeed, its transverse disk meets all orbits staying in that tube, with forward and backward returns in a fixed small section square as in [the section argument](NEARBY.md#2-one-local-section-sees-every-such-invariant-set). In eigenvector coordinates centered on the continuing saddle, the simultaneous update of [the saddle argument](BASINS.md#4-both-basins-meet-every-neighborhood-of-the-stable-set) on **bi-infinite** sequences in the square, with no prescribed endpoints, is a contraction in the supremum norm. Its only fixed sequence is zero. The eigenvalues satisfy $\Lambda>1$, $|\lambda|<1$ and the needed derivative margins persist in a neighborhood of this fixed parameter pair. This proves isolation and hence the classification, with the same boundary argument.

Finally take a fixed central exponent $c$ strictly between the fold and $\gamma_2$ and within the uniform upper range in [the neighborhood theorem](NEARBY.md). By continuity this theorem covers up to $c$ near $\theta_0$. A finite subcover of $[c,\gamma_2]$ by the product neighborhoods just proved finishes the argument.

The [rational checks](above/bounds.py) record the numerical margins of §§1–3. The marked test supplements the global proof and is unnecessary for identifying the first loss itself. No exact count is claimed on $(\gamma_2,1/640]$ as a whole.
