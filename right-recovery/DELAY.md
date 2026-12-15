# Settling time on the side where global attraction returns

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

Work on the fixed parameter line in [the theorem](THEOREM.md) for [Gabriel's autonomous ODE](https://doi.org/10.3934/mbe.2015.12.789) through [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). Time here is the original model time. Inverse square-root delay at a generic saddle-node is classical, as discussed by [Kuehn](https://arxiv.org/abs/0807.1546). We adapt the [first-loss passage argument](../fold-threshold/DELAY.md) to prove a **global first-entrance law** at the second fold, with a different orientation, coefficients and compact-invariant-set calculation.

Fix a sufficiently small open quadratic Lyapunov sublevel $N$ about the equilibrium, positively invariant for nearby exponents with closure disjoint from the fold orbit $\mathcal C$. Such a sublevel exists by [local exponential stability](ROBUSTNESS.md). Write $\tau_\gamma(b)$ for the first-entrance time, i.e. the infimum of times $t\ge0$ with the solution from $b$ in $N$. Holding $b$ fixed refers to the original positive coordinates.

**Theorem.** Classify initial states by their outcome at $\gamma_+$.

* $B_e$ consists of points converging to the equilibrium.
* $B_c$ consists of points whose distance to $\mathcal C$ decays between two positive multiples of $1/t$ for sufficiently large $t$.
* $S$ consists of points approaching $\mathcal C$ exponentially, including $\mathcal C$ itself.

These sets partition the positive octant. Both basins $B_e,B_c$ are nonempty and open, with common relative boundary $S$. Points in $S$ approach a definite time shift of the fold solution. Points in $B_c$ have no such limiting phase. For successive late crossings near the fold mark from $B_c$,

$$
 t_n=nT_f+D\log n+C_b+O_b((\log n)/n),\qquad
 420.52361495<D<420.52361496,\qquad T_f=128L_f.
$$

For **every nonempty compact set of positive initial states** $K$,

$$
 \boxed{
 \lim_{\gamma\downarrow\gamma_+}
 \sqrt{\gamma-\gamma_+}\ \sup_{b\in K}\tau_\gamma(b)
 =
 \begin{cases}
 C & K\cap B_c\ne\varnothing,\\
 C/2 & K\cap B_c=\varnothing,\ K\cap S\ne\varnothing,\\
 0 & K\subset B_e,
 \end{cases}
 \qquad
 375.97121362<C<375.97121363 .}
$$

Singletons give the law for fixed initial states. In particular the coefficient $C$ does not apply to every initial state. These are asymptotic results in the mathematical model, with no estimate of the finite-parameter error or of an empirical time scale. The [uniform profile](TRANSITION.md) resolves the logarithmic correction for fast initial states and treats changes of the incidence exponent.

## 1. Normal form and verified constants

Set $\Delta=6400(\gamma-\gamma_+)\ge0$. Center the local return map $F_\Delta$ at the fold mark in the section of [CENTRAL.md](CENTRAL.md). In its notation use coordinates $v=y-y_f-k(H-H_f)$ and $u=H-H_f-\alpha v$, held fixed as functions of section coordinates. The linearization at zero for $\Delta=0$ is diagonal with entries $1,\lambda_2$, $0<\lambda_2<.015$. Smoothness gives

$$
\begin{aligned}
 u_+-u &= A u^2+B\Delta+
 O(|u|^3+|uv|+v^2+\Delta(|u|+|v|)+\Delta^2),\\
 |v_+|&\le q|v|+K_0(u^2+\Delta),\\
 P_\Delta(u,v)&=T_f+P_u u+O(u^2+|v|+\Delta).
\end{aligned}                                                     \tag{1}
$$

Here $P_\Delta$ is the return time in original units, $\lambda_2<q<1$ and $K_0$ is a fixed constant. The coefficient $B$ is the positive $\beta$ of CENTRAL §4. The fixed-point graph has $\Delta=-\kappa u^2+o(u^2)$ and $v=O(u^2)$, so $A=\kappa B>0$.

With columns $a,b,c,d$ of the closing residual, $B_0=\det[b,c,d]$, and augmented determinant $J$ as in CENTRAL §1,

$$
 B=-\frac{B_0}{c_x(1-\lambda_2)},\qquad
 \kappa=-\frac{J}{2B_0^2},\qquad P_u=128\,\frac{\det[a,b,d]}{B_0}.
$$

Indeed eliminate the first entries of $b,d$ using $c$ to project onto the return section. Expanding at $c_x$ and applying the determinant-one shear $(H,y)\mapsto(h,v)$ gives $B_0=-c_x[A_f F_f-(\lambda_2-1)B_f]=-c_x(1-\lambda_2)B$ with the subscripts of CENTRAL §4. Differentiating the closing equations on the fixed-point graph gives $L'(H_f)=\det[a,b,d]/B_0$. Along that graph $u'=1$, $v'=0$, $r'=0$ at the fold, proving the period formula.

The constants are

$$
                     D=-P_u/A,\qquad C=\frac{T_f\pi}{80\sqrt{AB}} . \tag{2}
$$

[delay.cpp](delay.cpp) uses the entire [fold cube](right.txt) of radius $10^{-22}$ in the four unknowns, at $p=0$. It reruns the [interval flow](../periodic-fold/PROOF.md) with 288 panels and order 40, then 320 panels and order 42. At scale $Q=2^{224}$ a positive interval $[a,b]/Q$ gives square-root endpoints $\lfloor\sqrt{aQ}\rfloor/Q$ and $(\lfloor\sqrt{bQ}\rfloor+1)/Q$. For $\pi$ the code uses $16\arctan(1/5)-4\arctan(1/239)$ with 21 alternating terms and the next term bound. The [two enclosures](delay.txt) give the displayed bounds in the theorem and $P_u<-171.85$. They agree with the [separate left-covector calculation](central.txt).

## 2. One passage is sufficient

Use a small section square around zero inside a larger return domain. The successive local return arcs there have uniformly positive bounded durations and stay in a compact set avoiding $\overline N$. Choose $K_1$ large enough that $\rho=q+K_0/K_1<1$. In the region

$$
                           |v|\le K_1(u^2+\Delta)                   \tag{3}
$$

equation (1) gives $u_+-u=A u^2+B\Delta+O((u^2+\Delta)^{3/2})$. The ratio $(u_+^2+\Delta)/(u^2+\Delta)$ is $1+O(\sqrt{u^2+\Delta})$ away from the zero denominator. Since $|v_+|\le\rho K_1(u^2+\Delta)$, the region maps strictly inside its output bound except at the fold point. Outside (3), $|v_+|\le\rho |v|$ and $|u_+-u|\le K_2|v|$ by (1) for a fixed $K_2$. These estimates may all be taken on a square twice as large as the one used for exit.

Use exit level $u=h>0$ sufficiently small. From a sufficiently small starting disk the accumulated displacement before first entry to (3) is at most $K_2|v_{\rm start}|/(1-\rho)$. Thus all pre-entry iterates including entry stay in the inner half of the square of radius $h$. For $\Delta>0$ entry occurs in $O(1+|\log\Delta|)$ steps because the boundary in (3) is at least $K_1\Delta$. The increasing $u$ then reaches $u\ge h$ in finite time. Its overshoot is $O(h^2+\Delta)$ and vertical escape is impossible, by (3). At $\Delta=0$, a negative $u$ in (3) stays negative and increases to zero, a positive one exits, and an orbit remaining outside forever approaches exponentially since $u^2<|v|/K_1$. Hitting the origin also gives exponential approach.

After shrinking the starting disk and the parameter interval, **every exit reaches $N$ within a common bounded time**, including at $\Delta=0$. Otherwise choose starting marks tending to zero, $\Delta\to0$, with exits whose subsequent waiting times tend to infinity, allowing infinite times. The number of iterates before exit tends to infinity by continuous dependence at the fixed point. Hence a limiting exit has an entire past in the compact set of local arcs, away from equilibrium. It is off $\mathcal C$ since $u\ge h$ on the section. If its future approached $\mathcal C$, its entire orbit closure would be compact, invariant and disjoint from equilibrium, in contradiction with [the equality theorem](THEOREM.md). Its only other possible limit is equilibrium. Thus a finite future segment enters the open $N$, and the same holds for nearby exits, a contradiction.

For any compact set of initial states, time to either $N$ or this starting disk is uniformly bounded near the fold. At equality every state has one of these finite entrances, using a transverse crossing inside the disk for an orbit approaching $\mathcal C$. Both alternatives persist on open neighborhoods of the data. Take a finite subcover. This deals with visits far from the section without assuming an orbit cannot return after departing.

## 3. The two approaches and their boundary

At the fold an orbit tending to the cycle eventually reaches the starting disk without any subsequent exit. Exponential approach was treated in §2. On the negative side of (3), $w_n=-1/u_n$ satisfies $w_{n+1}-w_n=A+O(1/w_n)$, hence $w_n/n\to A$ and $w_n=An+O(\log n)$. Consequently

$$
 u_n=-1/(An)+O((\log n)/n^2),\qquad v_n=O(1/n^2).
$$

Distance to the cycle on this section is comparable with distance to the fold mark by transversality. The comparison extends over the intervening bounded arcs by smooth dependence of time maps and their local inverses on a neighborhood of the cycle. Summing (1) for the return time proves the asserted logarithmic term, since the summable remainder has tail $O((\log n)/n)$. The residues of $D\log n+C_b$ modulo $T_f$ approach every value on subsequences, by taking first indices past successive translates of that value. The increments tend to zero and $D>0$. A single asymptotic phase would require convergence of those residues, as the limiting mark is unique and the period is least. Exponential approach gives summable timing corrections instead, hence a limiting phase by continuous dependence between marks.

The strict negative interior of (3) at zero parameter gives an open nonempty set with slow approach. Every slow orbit eventually enters this interior, making $B_c$ open. The equilibrium basin is open by local stability. For a fast approach choose a late mark whose successors remain near zero. Perturb only its $u$ coordinate. The difference cone $|\delta v|\le|\delta u|$ is preserved in the square by [the order estimate](ROBUSTNESS.md), with the same sign of $\delta u$ and $|\delta u_+|\ge r_0|\delta u|$ for any fixed $\sqrt\rho<r_0<1$ after shrinking the square. Two fast approaches in the cone would contradict this lower bound since each is $O(\rho^{n/2})$ by §2. The smaller-$u$ perturbation cannot exit above the fast orbit and therefore approaches slowly. The larger one cannot approach slowly, since its $u$ stays above that of the fast orbit while a slow approach has $u_n\sim-1/(An)$. It exits and reaches equilibrium. Pull back to the original point by the fixed-time map to this late crossing, a local diffeomorphism. This proves both boundary identities.

## 4. Entrance times

For $\Delta>0$ write $f_\Delta(u)=Au^2+B\Delta$. During a passage in (3) the integral of $du/f_\Delta(u)$ over a step is $1+O(\sqrt{u^2+\Delta})$ by (1) and the relative variation of $f_\Delta$ on that step. With $h$ small this integral is at least $1/2$, so there are $O(1/\sqrt\Delta)$ steps. Outside any fixed $|u|<a$ there are only $O_a(1)$ steps by the positive lower increment. Inside, the error per step is $O(a+\sqrt\Delta)$. Multiply by $\sqrt\Delta$, let $\Delta\to0$ and then $a\to0$. Using the same split for the return times gives, uniformly from entry index $i$ to exit index $j$,

$$
 \sqrt\Delta\,(t_j-t_i)=
 \frac{T_f}{\sqrt{AB}}\left[
 \arctan\left(u_j\sqrt{\frac A{B\Delta}}\right)
 -\arctan\left(u_i\sqrt{\frac A{B\Delta}}\right)
 \right]+o(1).                                                   \tag{4}
$$

This also holds starting at a later iterate already in (3). The pre-entry steps, the initial time to $N$ or the disk, and the time from exit to $N$ give vanishing scaled contributions. The angle difference is at most $\pi$. Since $\sqrt{\gamma-\gamma_+}=\sqrt\Delta/80$, the upper bound $C$ follows for every compact set. At a fixed $b\in B_c$ choose a late crossing strictly inside (3) at negative $u$ bounded away from zero. This persists for small positive $\Delta$. Positive invariance of $N$ excludes earlier entrance, and the angle difference tends to $\pi$. This proves the first case. Compact subsets of $B_e$ give bounded entrance times by finite subcovers.

For a point of $S$ use a sufficiently late fold crossing. Choose $d>0$ with $\rho^{d/2}<e^{-1}$, then shrink the square so the Lipschitz constant of the return maps in maximum norm is $\le1+\epsilon$ with $d\log(1+\epsilon)<1/4$. The constants in §2 can be fixed before this choice. For $n_\Delta=\lceil d\log(1/\Delta)\rceil$, perturbed and unperturbed crossings differ through that index by at most $O(\Delta(1+\epsilon)^{n_\Delta})=O(\Delta^{3/4})$. This follows by summing the geometric error bound, including an $O(\Delta)$ change of the selected transverse crossing in the chart. The comparison keeps perturbed points in the square by induction. The unperturbed mark at this index is $O(\rho^{n_\Delta/2})=O(\Delta)$. Any remaining pre-entry displacement is $O(\Delta^{3/4})$ by §2. Thus (4) starts with $u_i=o(\sqrt\Delta)$, giving $C/2$.

For completeness, consider moving starts in a compact $K$ disjoint from $B_c$. Take any sequence $\Delta\to0$ and a subsequence along which the starts converge. Only a limit in $S$ needs attention. Use a fixed late transverse crossing for the limiting state and continue it for both the perturbed and unperturbed trajectories of each moving start. All selected crossings lie in the small starting disk. If a perturbed orbit exits before $n_\Delta$, its scaled wait tends to zero along that subsequence. Otherwise the two sequences of marks stay within $O(\Delta^{3/4})$ through $n_\Delta$ by the same estimate, using the unperturbed return on the twice larger square. This follows inductively since the perturbed iterates remain in the inner square.

At index $n_\Delta$ the unperturbed mark either stayed outside (3) throughout and is $O(\Delta)$, or it is in (3) with $u\ge0$. Indeed the region is preserved while the iterates stay in the larger square, and negative $u$ there would put the unperturbed start in $B_c$. To make the choice of square explicit, put $L=K_2/(1-\rho)$ and take $2hLK_1<1/2$ as well. Until the next entry into (3), or an earlier exit, the extra horizontal displacement is at most $L|v_{n_\Delta}|$. In the first case above this gives an entry coordinate bounded below by $-O(\Delta^{3/4})$. In the second case let $a$ be the unperturbed horizontal coordinate at the comparison index. Then $0\le a\le 2h$ and
$$
 u_{\rm entry}\ge a-LK_1a^2-(1+L)O(\Delta^{3/4})
                 \ge a/2-O(\Delta^{3/4}).
$$
This includes immediate entry. Any exit during this remaining pre-entry phase takes only logarithmically many steps, followed by bounded time to $N$. Otherwise the negative part of the starting coordinate in (4) is $o(\sqrt\Delta)$, so the limiting upper angle difference is at most $\pi/2$. Together with the fixed fast point lower bound this proves the remaining supremum case.
