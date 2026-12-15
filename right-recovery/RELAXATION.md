# How fast trajectories approach the disk at a fold

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Consider either endpoint of [the first interval](WINDOW.md) for [Gabriel's autonomous system](https://doi.org/10.3934/mbe.2015.12.789) on the fixed line from [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The same endpoint has a [time coefficient](TRANSITION.md) $C$ for passage on the outside and a [distance coefficient](BOTH_ENDS.md) $C_{\rm shape}$ for the change of disks on the inside. Their product divided by $\pi$ gives a third constant **at the endpoint**, measuring attraction to the entire disk.

The scalar saddle-node scaling law on the side with fixed points is classical. See [Corral, Sardanyés and Alsedà](https://www.nature.com/articles/s41598-018-30136-y), [Corral](https://arxiv.org/abs/2405.19947) and [Martin, Tang and Chialvo](https://arxiv.org/abs/2505.24673) for finite-time scaling of local maps. We prove a statement about the global orbit geometry, the maximum over phase, and all positive initial states in a compact set for this flow.

## 1. The observable and the result

Write $\gamma_f$ for the chosen endpoint. Use signed displacement $g=\gamma-\gamma_f$ at the upper fold and $g=\gamma_f-\gamma$ at the lower, so $g>0$ is always the side of global attraction to equilibrium. Work close to the chosen fold and write $\phi^\gamma$ for the flow in original model time. Use Euclidean distance in the chart $(x,H,y)$ fixed at $\gamma_f$ from [the main theorem](THEOREM.md). Compare with the following closed disk of states

$$
 \mathcal D_\gamma=
 \begin{cases}
 \mathcal A_\gamma & g\le0,\\
 \mathcal A_{\gamma_f} & g>0.
 \end{cases}
$$

Here $\mathcal A$ is the compact global attractor of [the disk theorem](DISK.md). On the outside the reference disk is frozen at the fold. The **actual** global attractor there is the single equilibrium. Closeness to the reference disk can occur long before entrance near equilibrium.

For any fixed nonempty compact set $K$ in the open octant, consider
$$
 E_K(t,\gamma)=\sup_{b\in K,\ s\ge t}
       \operatorname{dist}(\phi^\gamma_s b,\mathcal D_\gamma).
$$
Let $I_K$ be 1 if $K$ contains a point of the open basin $B_c$ of algebraic approach to the cycle **at the fold**, and 0 otherwise. In particular the fold cycle itself is in the exponential set $S$ and has indicator 0. For $t>0$ put
$$
 z=\pi t\sqrt{|g|}/C,\qquad
 F(g,z)=
 \begin{cases}
  2z/(e^{2z}-1) & g<0,\\
  1 & g=0,\\
  z\cot z & g>0,\ 0<z<\pi/2,\\
  0 & g>0,\ z\ge\pi/2 .
 \end{cases}
$$
Both nonconstant formulas extend continuously to 1 at zero.

**Theorem.** In the joint limit $t\to\infty,\ \gamma\to\gamma_f$, including $\gamma=\gamma_f$ itself and with no restriction on $t\sqrt{|g|}$,
$$
 \boxed{\quad t E_K(t,\gamma)= I_K D\, F(g,z)+o_K(1),\qquad
                  D=\frac{C C_{\rm shape}}{\pi} .\quad}             \tag{1}
$$
The same result holds observing just **one period** $t\le s\le t+T$ in place of $s\ge t$, where $T$ is the period at the fold. The supremum accommodates oscillation with phase, even for a single initial state. The error in (1) is absolute. No uniform relative approximation in the small tail is asserted.

| Endpoint | $D$ |
|---|---|
| Lower | $(7096.99454991,7096.99454994)$ |
| Upper | $(16995.79056706,16995.79056707)$ |

## 2. Return and distance estimates

Write $A,B,\kappa=A/B>0$ as in [the time proof](TRANSITION.md) and [the delay calculation](DELAY.md), using the corresponding [lower coefficients](../fold-threshold/DELAY.md) at the other fold. Let $\ell=80\sqrt{|g|/\kappa}$. Thus $z=A\ell t/T$. Use the contracting coordinate $v=y-y_f-kh$ of the disk proof, and construct $U$ as in [TRANSITION §2](TRANSITION.md). At the lower end the earlier $y-Y(H)$ differs from this $v$ by $O(h^2)$. The linear diagonalization and the quadratic neutral coefficient are unchanged, since the two coordinate systems have the same derivative and the neutral multiplier is one. In small rectangles about zero, for either sign of $g$, one step and its duration $P$ satisfy

$$
 \begin{aligned}
 U'-U&=A(U^2+\operatorname{sign}(g)\ell^2)
         +O((|U|+|v|+\ell^2)(U^2+\ell^2)),\\
 |v'|&\le q|v|+c_0(U^2+\ell^2),\quad q<1,\\
 P&=T+O(|U|+|v|+\ell^2).
 \end{aligned}                                                     \tag{2}
$$

The smooth change straightens the fast curve and sets the first derivative on that curve to one at zero displacement. Taylor expansion in the signed parameter then gives the first estimate also for $g<0$. As before $U$ has linear part $h-\alpha v$ in the section coordinates of the relevant fold, $h=H-H_f$, for a constant $\alpha$. We may take a rectangle $|U|,|v|\le d$ as small as desired and then $\ell\ll d$. All successive local marks from a smaller rectangle remain there until a possible exit through $U>d$. Indeed the vertical estimate prevents vertical escape, and the horizontal increment is positive near either horizontal extreme and small compared with $d$.

We record how the estimates extend to all initial data in $K$. By the classification at the fold, each state either enters a small common exponentially attracting ball about equilibrium or hits the interior of a still smaller starting rectangle around the mark in finite time. Each entrance persists nearby by openness or transversality. Use finitely many such neighborhoods, with uniformly bounded entrance times. At a hit the new mark varies by $O(|g|)$ from the hit at the fold for the same initial state. When $I_K=0$ the fold hit always has $U\ge0$, since negative $U$ there implies algebraic approach. When $I_K=1$ we can choose one fixed state in $B_c$ with a hit at a fixed strictly negative $U$ at equality.

By taking the starting rectangle and then the parameter range sufficiently small, all exits through $U>d$ reach the common attracting ball in bounded additional time. Otherwise there would be starting marks tending to zero and parameters tending to the fold with exit marks avoiding entrance for arbitrarily long times. The number of returns to exit tends to infinity by continuity. A limiting exit has an entire past in the closed local tube, avoiding equilibrium, and lies off the cycle. Its future must approach equilibrium by the [disk classification](BOTH_ENDS.md). This gives a finite entrance, a contradiction. This argument works on both sides even if some initial states never leave the rectangle.

Let $w$ denote the invariant graph of [DISK §2](DISK.md) or [BOTH_ENDS §2](BOTH_ENDS.md). Use the graph at $\gamma$ if $g\le0$ and the one at the fold if $g>0$. Its initial segment in the disk starts at
$$
 h_\partial=-\ell+O(\ell^2)\quad(g<0),\qquad h_\partial=0\quad(g\ge0).
$$
The graph exists on both sides of $h_\partial$ as a local graph. Near zero it satisfies $w(h)=O(h^2+\ell^2)$ by [DISK §4](DISK.md). On the $n$-th local mark,
$$
 \big|v_n-w(h_n)\big|\le c_1(\rho^n+g_+),\qquad
 h_n=U_n+O(U_n^2+\ell^2+\rho^n),                                 \tag{3}
$$
where $0<\rho<1$ and $g_+=\max(g,0)$. This follows from the strict graph discrepancy contraction. On the outside use the fold estimate with an additive $O(g)$ perturbation per step by smoothness and the graph Lipschitz bound. The small rectangles including the first exit marks lie in the interiors of the larger graph domains. In comparing different parameters one may use the smooth section chart at the respective parameter. Changes to the fixed metric chart on compact sets are $O(|g|)$ in value and first derivative.

For $h_n\ge h_\partial$ the entire next arc is within $O(\rho^n+g_+)$ of the target disk by comparing to the graph arc of the same label. The same bound controls all future times from an exit mark. Indeed its label is strictly positive for sufficiently small starting rectangles and parameters, by (3) and the arbitrarily large minimum number of returns before exit. The actual point enters the common ball in bounded time. The comparison point enters a common contracting neighborhood within a bounded time as well, by the closeness up to that entrance, taking the ball strictly inside the neighborhood. Continue the comparison by contraction there as in [DISK §4](DISK.md), with vector-field difference zero on the inside and $O(g)$ on the outside. In addition the distance is bounded by a constant times an exponential in the time since exit, by convergence to equilibrium.

For $h_n<h_\partial$, write $Q_\perp(s)$ for the variation in the neutral direction projected orthogonally to the fold cycle's tangent at fractional phase $s\in[0,1]$, and put $M=\max_s\|Q_\perp(s)\|$. Writing $R_n(s)$ for the distance from that point of the actual return arc to the comparison disk, we have
$$
 R_n(s)\le (h_\partial-h_n)\|Q_\perp(s)\|+O(h_n^2+\ell^2+\rho^n).           \tag{4}
$$
At a fixed interior maximizer the reverse inequality holds up to the same error as $h_n,\ell,\rho^n\to0$. To see this, expand both the actual arc and the boundary arc as in [DISK §4](DISK.md). Their common linear variation is $Q(s)$ per unit $h$, before projection. Shift the phase on the boundary cycle to remove the tangential component of the difference. This works across the seam because the boundary is periodic. For a lower bound, a nearest disk point must have labels $h'\ge h_\partial$ and $s'$ tending to $0$ and $s$, respectively. Indeed the graph annuli converge in their parametrizations, the caps converge uniformly including the collapsed end, and the limiting disk is embedded. The first-order columns $Q(s),c'(s)$ for the fold cycle $c$ are independent. Hence $|h'|+|s'-s|=O(|h_n|+\ell+\rho^n)$ by the upper bound and Taylor expansion, absorbing the quadratic remainder. Project onto $Q_\perp(s)$ to obtain the reverse estimate. Interior maximizers at both ends were checked in [BOTH_ENDS.md](BOTH_ENDS.md).

## 3. The scale $t\ell=O(1)$

It suffices to consider sequences along which the sign is fixed and $z$ tends to a finite $z_0$. For an observation after exit at a time $s\ge t$, either the exit occurred before $s/2$ and exponential convergence applies, or its index is at least a fixed positive multiple of $s$ up to a bounded term. In the latter case use the estimate following (3). Both give $o(1/t)$ since $g_+=O(1/t^2)$. Direct entrance near equilibrium gives the same conclusion. An observation on a local arc has
$$
 n\ge \frac{t}{T+\varepsilon}-O_d(1)
$$
for $\varepsilon=\varepsilon(d)\downarrow0$ by (2). For observations up to $t+3T$ there is also the upper bound $n\le t/(T-\varepsilon)+O_d(1)$. The bounded terms include the chosen entry times. First take the limits for fixed small $d$, then let $d$ decrease.

Write $\xi=-U$, increasing towards the exterior of the disk at the mark. For $g<0$ the next $\xi$ is bounded above and below by the respective increasing maps
$$
 \xi\longmapsto \xi-(A\mp\varepsilon)\xi^2+(A\pm\varepsilon)\ell^2 .
$$
For $g\ge0$ the analogous bounds are $\xi\mapsto \xi-(A\mp\varepsilon)(\xi^2+\ell^2)$. Enlarge $\varepsilon(d)$ if necessary. The inequalities hold throughout the rectangle. The upper comparison can start at a fixed positive value $d$. For $I_K=1$ the lower comparison for the chosen state can start at a fixed positive value smaller than its entry value. For $I_K=0$ all starts have $\xi\le O(\ell^2)$, so on the inside the upper comparison never exceeds $\sqrt{(A+\varepsilon)/(A-\varepsilon)}\,\ell$, and on the outside the positive part never exceeds its initial bound. The same latter conclusion holds for $\ell=0$.

Here are the scalar estimates for a fixed positive starting value. On the inside the comparison has the form $X'=X-a(X^2-r^2)$ with $a=A\mp\varepsilon$ and $r=\ell\sqrt{(A\pm\varepsilon)/(A\mp\varepsilon)}$. It decreases to $r$. For the outside use $X'=X-a(X^2+r^2)$ with $r=\ell$ and stop when it becomes nonpositive. Its role as an upper bound for the positive part then ends with zero since the true $\xi$ cannot increase. Use respectively
$$
 Y(X)=\frac{1}{2r}\log\frac{X+r}{X-r},\qquad
 Y(X)=\frac{1}{r}\operatorname{arccot}(X/r)
$$
with arccotangent in $(0,\pi)$, and $Y(X)=1/X$ for $r=0$, $X>0$. The increment of $Y$ is $a(1+O(d))$ uniformly, even on the last sign-crossing step. Indeed the corresponding denominator $X^2\mp r^2$ in the integral changes by a relative $O(d)$ over the step by the mean value theorem. The starting value of $Y$ stays bounded for fixed positive starting $X$. The negative overshoot in the outside comparison is $O(r^2)$ since $X-aX^2\ge0$ while $0\le X\le d$.

Invert these formulas at the lower bound on $n$ for an upper estimate, using monotonicity up to any sign crossing. Use the upper bound on $n$ for a lower estimate when the limiting positive part is strictly positive. In that case the lower comparison stays positive through the observation period, so there is no earlier exit. More explicitly $X=r\coth(rY)$ or $X=r\cot(rY)$ up to the first sign crossing in the latter case, and $rY\to z_0$ in the successive limits when $n=t/(T\pm\varepsilon)+O_d(1)$ for comparisons still positive and $r>0$. More precisely on the outside with $r>0$, let $\tau$ be the comparison's first nonpositive index. Since $X_\tau\ge-ar^2$,
$$
 0\le rY(X_\tau)-\pi/2\le ar,\qquad
 \min\{rY(X_{\min(n,\tau)}),\pi/2\}\longrightarrow\min\{z_0,\pi/2\}.
$$
The second assertion follows from the bounds on the increments up to $\tau$. If $z_0<\pi/2$ the lower comparison therefore has not stopped by the indicated upper bound on the index for sufficiently small $d$ and large $t$. For $z_0=0$ use the continuous limits of $u\coth u$ and $u\cot u$. On the outside take zero after the first crossing, including the limiting case $z_0=\pi/2$ by continuity. On the inside subtract the distance $\ell$ to the boundary mark to first order. Thus for all the relevant late arcs
$$
 \limsup\ t\,(\xi_n-\ell\,{\bf1}_{g<0})_+
       \ \le\ I_K\,\frac{T}{A}\lim F(g,z).
$$
Here $z(\coth z-1)=2z/(e^{2z}-1)$. For $I_K=0$ on the inside use the previous upper bound differing from $\ell$ by $O(\varepsilon\ell)$. For $I_K=1$ and a positive right side the matching lower bound holds for the chosen trajectory's local arcs between $t$ and $t+3T$.

If $h_n<h_\partial$ then (3) and the bound on $(\xi_n)_+$ give $|h_n|=O(1/t)$, using smallness to absorb the quadratic term. Conversely for the chosen lower estimate with positive limit, (3) puts the label strictly below $h_\partial$ for large $t$ and sufficiently small $d$. Thus (4) gives the required upper bound after multiplication by $M$. A complete return arc at late times fits within $[t,t+3T]$ since each return duration is at most $T+\varepsilon$ with $\varepsilon<T/2$. Evaluating at the interior maximizing phase gives the matching lower bound there.

In fact $[t,t+T]$ suffices. In the case of a strictly positive lower limit the same comparisons work for the chosen trajectory throughout $[t-2T,t+3T]$, by changing only the bounded terms in the index estimates. Thus $U_n=O_d(1/t)$, $v_n=O_d(1/t^2)$ and each of the relevant periods $P_n=T+O_d(1/t)$ by (2)–(3). Consecutive visits to a maximizing interior phase $s_*$ are separated by $(1-s_*)P_n+s_*P_{n+1}=T+O_d(1/t)$. The shorter interval therefore contains a visit or a point whose phase differs by $O_d(1/t)$ from $s_*$. The lower projection estimate in (4) works along such phases by the same argument at their interior limit, and the projected norm is continuous. This proves (1) for bounded $z$ with $D=TM/A$.

## 4. Unbounded scaled time

Assume $t\ell\to\infty$. For $g>0$ the [compact-set delay estimate](TRANSITION.md) gives entrance near equilibrium in $O_K(1/\ell)$ uniformly. Hence $tE_K\to0$ by exponential convergence.

For $g<0$ we need control arbitrarily close to the boundary of the moving disk. Let $h_a=h_\partial<h_s$ be the two fixed marks, $h_s-h_a=2\ell+O(\ell^2)$. In the notation of [DISK §2](DISK.md) write $G$ for the horizontal coordinate on the invariant graph, and $f(h)=P(h,\psi(h))-h$ for the displacement after solving the vertical fixed-point equation. Here $P$ denotes the horizontal map as in that note. The function $f$ is smooth with strictly positive second derivative in a fixed small neighborhood. Indeed, in diagonal linear coordinates at the fold the vertical equation gives $v=O(h^2)$, and its horizontal displacement in $h$ equals that in $u=h-\alpha v$ when $v'=v$, giving $f(h)=Ah^2+O(h^3)$ there. This works at either end. Interpolating at the two roots and using the graph comparison in [DISK (3)](DISK.md) or [BOTH_ENDS §2](BOTH_ENDS.md) gives, for $h<h_a$ nearby,
$$
 G(h)-h\ge c(h_a-h)(h_s-h)
$$
with $c>0$ independent of small $\ell$. The map $G$ is increasing and fixes $h_a$. Thus for $X_n=(h_a-h_n)_+$, (3) with $g_+=0$ gives
$$
 X_{n+1}\le X_n-c'X_n(X_n+\ell)+c_2\rho^n .
$$
Consequently $X_n=O(1/(n+1))$ uniformly. For example add $L\rho^n$ with $L(1-\rho)>c_2$ to define $Z_n$. Then $Z_{n+1}\le Z_n-c_3 Z_n^2$ for a sufficiently small $c_3>0$, using $(X_n+L\rho^n)^2\le2X_n^2+2L^2\rho^n$. Take reciprocals. Over the last half of the returns use instead the contraction by $1-c'\ell$ and sum the geometric errors to obtain
$$
 X_n\le \frac{c_4}{n+1}e^{-c_5\ell n}+c_4\rho^{n/2}.
$$
The distance to the moving disk is at most a constant times $X_n+\rho^n$ by comparing to the graph at $\max(h_n,h_a)$, uniformly over the arc. This estimate uses the actual graph and involves no additive $O(\ell^2)$ error. For $s\ge t$ still in the local tube, $n$ is at least a positive multiple of $s$ up to a constant. For exits use the same time split as in §3 with $g_+=0$. It follows that $tE_K\to0$ also on this side. Subsequences now give the full joint limit.

Finally $C_{\rm shape}=80M/\sqrt\kappa$ and $C=\pi T/(80\sqrt{AB})$, proving the identity in (1). The [arithmetic check](relaxation.py) uses both profile runs, both time enclosures and the full $10^{-22}$ period cubes at each end to compare $TM/A$ and $C C_{\rm shape}/\pi$. The product enclosures give the displayed precision, with wider bounds from the direct calculation. The check encloses $\pi$ by the Machin formula with 18 alternating terms and the next-term bound. Run the following from the repository root after the main comparison to reproduce [the table](relaxation.txt).

~~~sh
python3 -I -B right-recovery/relaxation.py --check
~~~
