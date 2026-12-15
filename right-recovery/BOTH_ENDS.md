# Global attractors at the two ends of the interval

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

This is a companion to [the upper-fold disk theorem](DISK.md), for [Gabriel's autonomous system](https://doi.org/10.3934/mbe.2015.12.789) on the line of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Write

$$
 \gamma_L=67897/81920000,\qquad \gamma_R=10907/5120000,\qquad
 \gamma_U=171/80000 .
$$

**Theorem.** Use the compact global attractor and metric of [DISK.md](DISK.md). The following table applies at $p=0$ and the fixed rates in [THEOREM.md](THEOREM.md).

| Parameter | Compact global attractor in the positive octant |
|---|---|
| $0<\gamma<\gamma_-$ | Equilibrium alone |
| $\gamma=\gamma_-$ | Closed disk bounded by the lower fold cycle |
| $\gamma_-<\gamma\le\gamma_L$ | Closed disk bounded by the attracting cycle, with the saddle cycle in the interior |
| $\gamma_R\le\gamma<\gamma_+$ | Closed disk of the same type |
| $\gamma=\gamma_+$ | Closed disk bounded by the upper fold cycle |
| $\gamma_+<\gamma\le\gamma_U$ | Equilibrium alone |

![The two-cycle disk, the disk at either fold and the isolated equilibrium on the outside](topology.svg)

The dynamical description of [DISK §§1–3](DISK.md) holds for every disk in this table. The table persists for sufficiently close admissible normalized parameters with the two smooth thresholds moved and the other three cutoffs fixed. The middle range $(\gamma_L,\gamma_R)$ is deliberately omitted. There [the continuation](../fold-connection/surface/README.md) supplies at least two cycles, which leaves room for more invariant objects.

On the fixed line put $g_-=\gamma-\gamma_-$, $g_+=\gamma_+-\gamma$. At the corresponding endpoints as $g_\pm\downarrow0$ on the inside,

$$
 \begin{aligned}
 d_H(\mathcal A_\gamma,\mathcal A_{\gamma_\pm})
      &= C_\pm\sqrt{g_\pm}+O(g_\pm),\\
 79.58866720334&<C_-<79.58866720350,\\
 142.01579496819&<C_+<142.01579496822.
 \end{aligned}
$$

Each distance in the reverse direction alone, from the endpoint disk to the two-cycle disk, is $O(g_\pm)$. On the outside the attractor is a point all the way up to the discontinuous change. These constants concern distances of sets in the specified coordinates. They are distinct from the [settling time coefficients](DELAY.md).

## 1. Inputs on the lower side

The [first loss of global attraction](../fold-threshold/THEOREM.md), [lower cycle count](../fold-threshold/TWO_CYCLES.md) and [persistence](../fold-threshold/NEARBY.md) provide the classifications used in [DISK §1](DISK.md) with $\gamma_-$ replacing $\gamma_+$. The full-orbit argument for the saddle case uses §4 of the lower cycle count, which excludes every nonempty compact invariant set off both attractors except the saddle. The connection to equilibrium follows from [the basin argument](../fold-threshold/BASINS.md), or directly as in [PAIR §4](PAIR.md). Uniform bounds for compact invariant sets on the lower closed interval follow from [ROBUSTNESS §1](ROBUSTNESS.md) by enlarging the parameter box while keeping $\gamma$ bounded away from zero. Below $\gamma_-$ the convergence is uniform on each compact set at each fixed $\gamma>0$, using local stability.

It remains to supply graph estimates and compare the disks. Let $H_f,y_f,L_f,r_f$ denote the lower fold from the [earlier proof](../periodic-fold/PROOF.md), $k$ the slope of its neutral eigenvector with first component one in $(H,y)$, $h=H-H_f,\ v=y-y_f-kh$, $r=6400\gamma$. Use the first return $(P,V)$ in $(h,v)$. The earlier [graph estimates](../first-loss/passage/PASSAGE.md) give $.509<Y'<.531$ and the earlier count gives $|h_a|,|h_s|<.022$. By $.52012<k<.52013$ this puts both fixed marks in $|v|<.001$. Their abscissae are in the earlier graph interval even at the two extremal possibilities. At the fold take $h_a=h_s=0$.

On the whole box $|h|\le.032,\ |v|\le.001,\ 0\le r-r_f\le.00036$, which covers $\gamma_-$ through $\gamma_L$, the [first-return calculation](lower.cpp) gives

$$
\begin{array}{c|c|c|c}
     & h & v & r\\ \hline
P & (.984,1.016)&(-3.06,-2.94)&(.27,.30)\\
V & (-.01,.01)&(.20,.26)&(.117,.126).
\end{array}                                                       \tag{1}
$$

These are derivative bounds. The [program output](lower.txt) uses two halves $h=\pm.016+.016z_1$, $v=.001 z_2$ and $r=r_f+.00018(1+z_3)$, $|z_i|\le1$. It reads the four entries of the [lower seed](../periodic-fold/seeds/fold.txt) at radius $10^{-22}$, and computes $k=-\det[a,c,d]/\det[b,c,d]$ with the closing residual columns as in [CENTRAL.md](CENTRAL.md). It proposes the affine arrival time with coefficients $\det[a,b,d]/\det[b,c,d],-b_x/c_x,-d_x/c_x$ in the three input directions. The [slab and crossing check](section.hpp) is as in [PAIR §5](PAIR.md) with 192 panels of order 22, half-width $.00055$ on the last symmetric slab and time bounds $(11.95,12.25)$. The predictor is used only to locate the slab. The calculation verifies the first return independently of its quality.

## 2. The lower graph

Take $I=[-.026,.026]$, $J=[-.001,.001]$ and graph Lipschitz constant $.04$. Integration of (1) from the fold gives

$$
 |V|\le.01(.032)+.26(.001)+.126(.00036)<.001,\quad
 |P-h|\le.016(.032)+3.06(.001)+.30(.00036)<.006.
$$

As in [DISK §2](DISK.md), extend graphs constantly as far as $\pm.032$. The smallest horizontal quotient is bounded below by $.984-3.06(.04)=.8616$. The vertical change per horizontal distance is at most $.01+.26(.04)=.0204$, with ratio below $.04$. The contraction factor of the transform and of the vertical discrepancy in (2) there is at most $.26+.0204\cdot3.06/.8616<.34$. For $V(h,\psi,r)=\psi$ the factor in the second inequality of (3) there is at most $3.06\cdot.04/(1-.26)<.17$.

Consequently the horizontal displacement on the invariant graph has the sign of $f=P(h,\psi,r)-h$ when the output stays in $I$. Zeros of $f$ are fixed marks. There are no others in this rectangle because every such mark is periodic, the count in §1 is global, and each known cycle returns to its own mark before any other negative-$H$ mark. At a fixed point $\det(I-D(P,V))=-(1-V_v)f_h$. At the attracting mark this determinant is positive and at the saddle it is negative. For the latter, the unstable multiplier is positive since the trace is greater than one and the other multiplier has modulus below one. Thus $f$ is negative strictly between the two roots and positive outside. At equality the latter sign follows by continuity and absence of any other zero. The same signs for the horizontal displacement extend to outputs beyond the ends of $I$ by continuity and absence of additional fixed marks.

Now set $a=.024$ in [DISK §3](DISK.md). Exactly the same annulus and exit curve construction gives the disk and all its connections. These estimates are strict on closed boxes, so persist on shrinking the uniform parameter neighborhood. The two marks remain inside the required intervals by the continued hyperbolic cycles and the local fold. This also proves the nearby assertion for the lower disk.

## 3. The lower coefficient

The determinant sign changes at this end. With $B_0=\det[b,c,d]<0$ and $J_{\rm aug}>0$, put $\kappa=J_{\rm aug}/(2B_0^2)>0$. Then $r-r_f=\kappa h^2+O(h^3)$ on the fixed-point branch, by implicit differentiation as in [the lower delay calculation](../fold-threshold/DELAY.md). The neutral slope makes $\psi(h,r_f)=O(h^2)$ and $f(h,r_f)=O(h^2)$ as before. Thus [DISK §4](DISK.md) applies with $\epsilon=6400g_-$, and the same expression (6) with lower-fold data gives $C_-$. The two [lower-fold enclosures](profile_lower.txt) from [profile.cpp](profile.cpp) with the lower input flag give projected maxima between $1.138477479835$ and $1.138477479839$. The seam value is at most $\sqrt{1+k^2}<1.138477479835$, so a maximizing parameter is interior. The [rational checks](disk_bounds.py) include the graph estimates, size comparisons and both strict seam bounds. The upper result was established in [DISK §§4–5](DISK.md).
