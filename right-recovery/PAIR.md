# Exactly two cycles on an explicit interval up to the upper fold

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Take [Gabriel's autonomous equations](https://doi.org/10.3934/mbe.2015.12.789) on the fixed line through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). We give a numerical lower endpoint for the two-cycle conclusion in [ROBUSTNESS.md](ROBUSTNESS.md). The [earlier two-cycle proof](../fold-threshold/TWO_CYCLES.md) at the lower fold compares to a graph of periodic solutions. Here we use a different graph. Only the second coordinate of the return has to close along it.

**Theorem (computer-assisted).** Put $\gamma_2=10907/5120000=.0021302734375$. For every

$$
                         \gamma_2\le\gamma<\gamma_+
$$

there are exactly two nonconstant periodic orbits up to phase in the entire positive octant, an attracting cycle $\mathcal C_a$ and a saddle cycle $\mathcal C_s$. Every positive solution converges to equilibrium $e$ or approaches one of the two cycles in distance. The set of initial conditions approaching $\mathcal C_s$ is the common relative boundary of the other two basins. There are entire trajectories from the saddle cycle to each attractor. The same statements hold with the same lower endpoint and moving upper fold for sufficiently small admissible perturbations of the normalized rates and incidence exponent. No numerical perturbation size is asserted.

At the upper endpoint the count drops to one, and [the recovery theorem](THEOREM.md) applies. The lower endpoint is a certificate limit. No transition is claimed there.

## 1. A convex scalar equation for the fixed points

Use [the marked coordinates](CENTRAL.md) $h=H-H_f$, $v=y-y_f-kh$, $r=6400\gamma$ and write $\delta_r=r_f-r$. Throughout the interval $0<\delta_r<.001125$. On $|h|\le.06$, $|v|\le.016$, $0\le\delta_r\le.001125$ let the first return be $(P,V)$ in **centered** coordinates $(h,v)$. Its scaled time is in $(14.66,14.84)$. With subscripts denoting partial derivatives, the [interval calculation](pair.txt) gives

$$
 \begin{array}{c|c|c|c}
     & h & v & r\\ \hline
 P & (.96,1.04)&(-1.113,-.99)&(.298,.343)\\
 V & (-.06,.06)&(-.036,.065)&(.187,.235).
 \end{array}                                                     \tag{1}
$$

Combining the central tangent bounds at $v=0,r=r_f$ from [CENTRAL §2](CENTRAL.md) with integration first in $v$, then in $r$, gives

$$
 P-h=E h^2+A v-B\delta_r,\qquad
 V=G h^2+C v-F\delta_r,
$$

where $.074<E<.149$, $-.336<G<-.222$ and $A,B,C,F$ have the bounds for $P_v,P_r,V_v,V_r$ in (1). In particular $H_f+P<-5.91$, $|V|<.0026$. A further mark would require more than $5.91/2$ additional units of time to reach $H>0$, as in CENTRAL §2. Hence a reverse predecessor in this rectangle with elapsed time in $(0,16.5)$ returns first to the original mark.

For fixed $h,r$ the map $v\mapsto V(h,v,r)$ sends $[-.002,.002]$ into its interior by these bounds and is a contraction. Write $\psi(h,r)$ for its unique fixed point. All fixed points of the two-dimensional return on the larger rectangle must lie on this graph, by the same derivative bound and uniqueness. Since $(1-C)\psi=G h^2-F\delta_r$, we have $-.0016<\psi\le0$. The graph is smooth by the implicit function theorem. Put

$$
 f(h,r)=P(h,\psi(h,r),r)-h,\quad
 \rho=\frac{V_h}{1-V_v},\qquad \eta=-\frac{P_v}{1-V_v}
$$

with derivatives evaluated on the graph. Implicit differentiation gives

$$
 \psi_h=\rho,\qquad f_r=P_r-\eta V_r,\qquad
 f_{hh}=\mathcal D_2 P-\eta\mathcal D_2 V,\quad
 \mathcal D_2 U=U_{hh}+2\rho U_{hv}+\rho^2 U_{vv}.
$$

Evaluating the right sides on the entire smaller rectangle $|v|\le.002$ gives the following bounds on the graph.

$$
              |\rho|<.046,\qquad .075<f_r<.117,\qquad
              .45<f_{hh}<1.25 .                                  \tag{2}
$$

At $r_f$ we have $f(0,r_f)=f_h(0,r_f)=0$ by the fold tangent. For $0<\delta_r\le.001125$, $f(0,r)<0$ whereas

$$
 f(\pm.025,r)\ge .45(.025)^2/2-.117\delta_r>0.
$$

Strict convexity gives exactly two roots $-.025<h_a<0<h_s<.025$. Between them $d=-f>0$ satisfies

$$
 d\le.117\delta_r,\qquad |f_h|\le1/32,\qquad
 d\le \min(h-h_a,h_s-h)/32 .                                      \tag{3}
$$

Indeed $f(h,r_f)\ge0$, and subtracting the average derivative zero on $[h_a,h_s]$ from any derivative there costs at most $1.25(h_s-h_a)/2$. Integrating from either end proves the last inequality.

At a fixed point $\det(I-D(P,V))=-(1-V_v) f_h$. By (1) the trace exceeds $.92$ and the determinant of the derivative has magnitude below $.14$. The eigenvalues are real, the larger exceeds $.46$ and the other has magnitude below $.31$. Thus the sign of $f_h$ makes the left root attracting and the right root a saddle. Transverse first returns give two distinct cycles.

## 2. When the section value fails to increase

Fix $r$ and extend $\psi$ by its constant endpoint values outside $[-.06,.06]$. Its global Lipschitz bound remains $.046$. Write $u=v-\psi(h,r)$ and on the marked window $\mathcal W$ of [THEOREM §2](THEOREM.md) take

$$
 Z_2=\min_{(s,c)}(H-su+c),\qquad
 (s,c)\in\{(1/2,1/128),(3/4,0),(11/8,0),(7/4,1/64)\}.
$$

Everywhere $Z_2\le Z$ for the earlier scalar, since $u\ge v$ and replacing the slope $5/4$ by $11/8$ can only increase the maximum penalty. For negative arguments the $5/4$ term was already dominated by $3/4$. For $|u|\le1/32$ only the two unshifted branches are needed. This holds at any input in the central rectangle and its output by (1) and the bounds above.

At a central input, write $h_+=P$, $v_+=V$ and $u_+=v_+-\psi(h_+,r)$. Averaging in $v$ from $\psi$ to the input gives

$$
 h_+-h=f+A u,\qquad u_+=C u-\sigma(f+A u),
$$

where $A,C$ have the respective bounds in (1) and $|\sigma|\le.046$ is the secant of the extended $\psi$ between $h$ and $h_+$ (zero if equal). For each output slope $s=3/4,11/8$,

$$
 -1.275<(1+s\sigma)A-sC<-.85,\qquad 0<1+s\sigma<1.1.
$$

Subtracting the active input branch, which uses $11/8$ for $u>0$ and $3/4$ for $u<0$, gives for both output branches

$$
             (H_+-su_+)-Z_2\ge(1+s\sigma)f+.1|u|.                 \tag{4}
$$

Thus $Z_{2,+}\le Z_2$ implies either $f=u=0$, a fixed point, or $h_a<h<h_s$ and $|u|\le11d$. In the latter case the orbit approaches the attracting cycle, as follows.

Starting with $|u|\le k_0d$, one has $|h_+-h|\le(1+1.113 k_0)d$. Use a larger coefficient $b_0<32$ in this bound. By (3) the next $h$ is still strictly between the roots and $d_+\ge(1-b_0/32)d$. The next transverse error satisfies

$$
                 |u_+|\le (.065 k_0+.046 b_0)d .
$$

The following rows are checked by [rational arithmetic](pair_bounds.py). Each last column gives the next bound on $|u_+|/d_+$.

| $k_0$ | $b_0$ | Next bound |
|---:|---:|---:|
| 11 | 14 | $5/2$ |
| $5/2$ | 4 | $2/5$ |
| $2/5$ | 4 | $2/5$ |

Every step stays in the central rectangle since $|v|\le.0016+11\cdot.117\cdot.001125<.0031$. From the third row onward $h_+-h\le-.55d$. The sequence decreases to $h_a$, since an interior limit would keep $d$ bounded away from zero. Also $u\to0$. This proves capture. The return arcs depend continuously on the marks and have uniformly bounded durations, so capture holds for the flow.

## 3. From a local inequality to a global count

Let $\mathcal K$ be any nonempty compact invariant subset of the positive octant disjoint from $e$ and $\mathcal C_a$. The full **outer** calculation in [THEOREM §3](THEOREM.md) covered $10907/128\le q=40000\gamma\le171/2$, without any use of the central drift sign. Its conclusion (2) applies here, with $Z_2$ in place of $Z$ since $Z_2\le Z$. In particular the minimum on the closed window exists and is at most $-5$.

Repeat the **marked** calculation over the whole window for $10907/128\le q\le2727/32=85.21875$, which contains $40000\gamma_+$ in its interior. Use $Z_2$ for both comparisons. As in [the marked exclusion](VALIDATION.md), a minimizer has either another mark in the window with strictly smaller value, impossible, or an earlier mark of the same trajectory in the central rectangle at reverse elapsed time in $(0,16.5)$. The latter returns first to the minimizer. Apply §2. Capture is impossible since the set is closed and avoids $\mathcal C_a$. Thus the preceding mark is fixed and is the saddle mark. It is also the unique minimizer.

The backwards argument of [THEOREM §4](THEOREM.md) now applies around the saddle. To spell out the change, every point of $\mathcal K$ has an omega-limit set satisfying the same hypotheses, so has late marks arbitrarily near the saddle mark. Every mark of $\mathcal K$ sufficiently near that mark has a central predecessor after a reverse time between 14 and 16 by transversality and the period bounds. Its value of $Z_2$ is no greater by §2, since its orbit cannot be captured. Given any $\epsilon>0$, choose the neighborhood so these preceding arcs stay within $\epsilon$ of the saddle cycle. A sufficiently low relative sublevel on $\mathcal K\cap\mathcal W$ lies in this neighborhood by compactness and uniqueness of the minimum. Iterating predecessors from a late visit to that sublevel puts the original point within $\epsilon$ of the saddle cycle. Consequently $\mathcal K=\mathcal C_s$.

Any additional periodic orbit would be such a set. Any omega-limit set missing both attractors must also be the saddle cycle. Meeting an attractor implies approach to it by local asymptotic stability. This proves both the count and the classification of all positive solutions.

## 4. Basins and small perturbations

Denote the two open basins by $B_e,B_a$ and the set approaching $\mathcal C_s$ by $W_s$. Each basin is a proper nonempty open subset of the connected octant. Its nonempty relative boundary is contained in $W_s$ and is forward invariant by continuity and invariance of basin membership under time shifts. Thus each boundary contains the whole saddle cycle. To obtain a connection to either attractor, take states in its basin tending to a saddle mark. Their first exits from a small precompact open tube around the saddle cycle, with closure disjoint from the two attractors, occur at times tending to infinity. A limit on the tube boundary has its entire past in the closed tube. Its alpha-limit is the saddle cycle by §3. It cannot approach the saddle again since then its full orbit closure would contradict §3. It cannot approach the other attractor by openness of that other basin. Hence it approaches the chosen one.

For clarity, the local argument transferring these connections to every point of $W_s$ is recalled from [the first-loss basin proof](../fold-threshold/BASINS.md). Use a section square centered at the saddle mark, with eigenvector coordinates and map $(u,v)\mapsto(\Lambda u+g,\lambda v+j)$ where $\Lambda>1$, $|\lambda|<1$, $g,j$ vanish at zero and have Lipschitz constants in the maximum norm at most $\epsilon<\min(\Lambda-1,1-|\lambda|)$. Take a late crossing $a$ from any point of $W_s$ with all future returns in this square. Take an early crossing $b$ on one chosen connection with all past returns in the square. For a segment of length $n$ fix $v_0=v(a)$, $u_n=u(b)$. Update all other entries simultaneously from the old sequence by

$$
 u_i\gets (u_{i+1}-g(u_i,v_i))/\Lambda,\qquad
 v_{i+1}\gets\lambda v_i+j(u_i,v_i),\qquad 0\le i<n.
$$

The map sends the product of squares into itself with contraction factor $\max((1+\epsilon)/\Lambda,|\lambda|+\epsilon)<1$. Its unique fixed segment starts arbitrarily close to $a$ and ends arbitrarily close to $b$ as $n\to\infty$. To see the first limit, initialize the iteration with the forward segment from $a$. Resetting the terminal coordinate affects at most one earlier index per iteration, whereas the distance to the fixed sequence decays geometrically with a uniform initial bound. For the second limit start with the backward segment from $b$. Openness at $b$ gives points of the chosen basin arbitrarily close to $a$. A local inverse of the fixed-time flow to the late crossing brings them near the original point of $W_s$. Thus $\partial B_e=\partial B_a=W_s$.

Finally the same lower endpoint persists for all sufficiently close normalized parameters. Apply ROBUSTNESS §1 to a compact parameter box extending below $\gamma_2$. All positive lower bounds there can still be chosen uniformly. Near the moving fold the qualitative proof in [ROBUSTNESS.md](ROBUSTNESS.md) gives the count, classification and confinement to a small section for invariant sets avoiding equilibrium. For a compact invariant set there missing both attractors, the two extreme points of its ordered section are fixed. Both must be the saddle mark, so §3's conclusion holds there too. For a fixed central $\gamma\in[\gamma_2,\gamma_+)$ away from the fold the two hyperbolic cycles continue and the attractors have common attracting neighborhoods for nearby parameters. For the attracting cycle take a section norm with derivative norm below one and a common small contraction ball, then use finite-time transverse hits. For the equilibrium use the common Lyapunov ball of ROBUSTNESS §1.

By that compactness argument every compact invariant set avoiding both continued attractors is then confined to an arbitrarily small tube about the continuing saddle. In such a tube the only nonempty compact invariant set is the saddle. Indeed on **bi-infinite** sequences in the small square the same simultaneous update as above with no prescribed entries has a unique fixed sequence, the zero one. The estimates persist on a neighborhood of that hyperbolic parameter. If there were failures arbitrarily close to the central normalized rates, a subsequential limit of exponents in the closed central interval would contradict either this local hyperbolic argument or the moving-fold one. The connection and boundary argument now applies throughout the stated nearby range.

## 5. Verification details

The [return calculation](pair.cpp) uses [the same panel and mark tests](section.hpp) as [CENTRAL §3](CENTRAL.md). It runs two halves $h=\pm.03+.03z_1$, $v=c z_2$ and $r=r_f-.0005625+.0005625 z_3$ for $-1\le z_i\le1$. Use $c=.016$ for (1), $.002$ for (2), and respective return-time tolerances $.00085,.0006$. Each run uses 204 panels, order 22 and total-degree-four models with the same linear predictor. In the ten-slot derivative arrays the three fixed-time directions are $h,v,r$ with initial section variations $(0,1,k),(0,0,1),(0,0,0)$ in $(x,H,y)$ and only the last carrying $\partial_r\gamma=1/6400$. The second slots in order are $hh,hv,hr,vv,vr,rr$.

For $i,j$ in $h,v$, take the fixed-time derivatives $U_i,U_{ij}$ at the true crossing, the field $b$, $\tau_i=-(U_i)_x/b_x$ and

$$
 W_{ij}=U_{ij}+(b_zU_i)\tau_j+(b_zU_j)\tau_i+(b_z b)\tau_i\tau_j .
$$

Twice differentiating the section condition gives $W_{ij}-b(W_{ij})_x/b_x$ as the return second derivative, taking the $H$ entry for $P$ and the $y$ entry minus $k$ times the $H$ entry for $V$. Formula (2) is evaluated as a model expression on each entire smaller half-box before taking ranges. The additional $5/4$ slope diagnostics in the output play no part in (4). [pair.txt](pair.txt) and [pair_bounds.txt](pair_bounds.txt) record the derivative enclosures and the [rational checks](pair_bounds.py).

The compile option `-DPAIR_TEST` restricts both global programs to the section, changes the upper $q$ edge and selects the slopes in §2 and the following error allowances. All flow tests, first-return identification, strict comparisons and tree rules in [VALIDATION.md](VALIDATION.md) still apply. The original central test uses $v$, not the shifted value, so its guards are unchanged. In the marked comparison $u=t_0+e$ with $-.0000005<e<.0016005$ since $-.0016\le\psi\le0$. The first program uses $.0008\pm.000803$, the second $.0008\pm.000801$. Between marks

$$
 |\Delta u-\Delta t_0|\le(.046+.00000018)|\Delta H|
$$

by the global Lipschitz bound for the clipped graph. The primary uses $.0461$ here and the alternative tests both endpoint slopes $\pm.04601$ or uses the individual enclosures. Direct comparison of affine branches in either case gives a strictly smaller $Z_2$ on success. See the [first](pair_marked.txt) and [second](rescaled/pair_marked.txt) section transcripts.
