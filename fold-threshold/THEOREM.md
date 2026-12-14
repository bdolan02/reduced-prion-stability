# The first loss of global attraction is the fold of periodic orbits

[bdolan02](https://github.com/bdolan02) · 14 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6)

Consider [Gabriel's autonomous limiting equations](https://doi.org/10.3934/mbe.2015.12.789) on strictly positive states. Vary only $\gamma>0$ on the line
$$
 \lambda=\mu=M_p=1,\qquad \delta=1/16384,\qquad
 \tau=1/8192,\qquad \omega=512,\qquad p=0.
$$
The parameters and scaled chart come from [Taprooted's periodic example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) at $1/640$. Write $e=(4202496/257,1,1/514)$, and let $\gamma_f$ denote the [previously certified fold of positive periodic solutions](../periodic-fold/PROOF.md).

**Theorem.** The least value $\gamma_*$ at which $e$ fails to attract every positive solution on this line is
$$
 \boxed{\gamma_*=\gamma_f},\qquad
 0.000828765891437608503154<\gamma_f<0.000828765891437608503155.
$$

| Range | Dynamics established here or in the cited prior results |
|---|---|
| $0<\gamma<\gamma_f$ | The equilibrium is globally asymptotically stable in the positive octant. |
| $\gamma=\gamma_f$ | The fold cycle is the only nonempty compact invariant set in the positive octant disjoint from $e$. Every positive trajectory converges to $e$ or has the fold cycle as its omega-limit set. |
| $\gamma_f<\gamma\le1/640$ | At least two positive periodic orbits coexist with $e$, one attracting and one of saddle type, by [validated continuation](../periodic-fold/CONTINUATION.md). |

All positive solutions are global forward and the equilibrium is locally asymptotically stable for every fixed $\gamma>0$. In the middle row convergence to a cycle means the distance to its image tends to zero. The [phase and entrance-time theorem](DELAY.md) distinguishes two ways of approaching that cycle. The [exact count](TWO_CYCLES.md) also applies on a short interval above the fold. The decimal bounds enclose a parameter defined by the fold equations. Neither rounded endpoint replaces $\gamma_f$.

**Idea of proof.** A nonconvergent solution below the fold would have a compact invariant limit set avoiding $e$. We force that set to cross a particular section. We then minimize a continuous scalar over its crossings in a closed window. A finite calculation either rules out a proposed minimizer or locates another crossing. Away from the fold we compare the two values directly. Close to the fold we prove they occur one return apart and use a strict analytic inequality. This last step works even when the number of returns in a near-fold passage becomes arbitrarily large. At equality the same argument identifies the unique possible minimizer, which determines the whole limit set.

## 1. The upper interval and section

The [preceding theorem](../upper-strip/EXTENSION.md) handles $0<\gamma\le13/16000$. In what follows assume
$$
 13/16000\le\gamma\le\gamma_f,\qquad q=40000\gamma,\qquad r=6400\gamma,
 \qquad r_f=6400\gamma_f .
$$
In particular $32.5\le q<33.15065<33.15625$ and $5.2\le r\le r_f$. The finite cover uses the enclosing dyadic interval $[32.5,33.15625]$. Every assertion about stability below the fold retains the strict hypothesis $\gamma<\gamma_f$.

Fix a nonempty compact invariant set $\mathcal K$ disjoint from $e$. Invariance means equality under the flow. All trajectories in $\mathcal K$ are entire. Use [§§1–3 of the preceding theorem](../upper-strip/EXTENSION.md), whose analytical bounds hold through $.000829$. In its notation,
$$
 m=1/128,\quad l=1-m^2,\quad x=\log(2W^{1/\gamma}Q),\quad y=\log(2Q),
 \quad E=e^x,\quad K=32768e^y,
$$
$$
 X=(\tau V-1)/m,\quad H=X+mE,\quad D=1+mK,\quad G=128(e^{\gamma(x-y)}-1).
$$
Reverse time is $s=-mt$. Forward scaled time is $\sigma=mt$. The reverse field is
$$
 x'=(K-H+mE)/D,\qquad H'=mH-1+lE,\qquad y'=-G. \tag{1}
$$

A **mark** is an intersection with $x=-1,\ H<0$. All marks are transverse since $x'>0$ there in reverse time. We use the [earlier marked return proof](../first-loss/passage/PASSAGE.md) and its [reproducible bounds](../first-loss/passage/CHECKS.md). In the interval $I=[-4.08,-4.02]$ the central graph of fixed points of the forward first return is
$$
 y=Y(H),\qquad r=R(H),\qquad R(H_f)=r_f .
$$
The fold mark $p_f$ has coordinates $(H_f,Y(H_f))$. Extend $Y$ by lines of slope $.52$ from both endpoints of $I$. Define
$$
 \ell(H)=-9.502495+.52(H+4.05),\quad t_0=y-\ell(H),\quad v=y-Y(H).
$$
The return proof gives $|Y-\ell|<.00008$ on the entire extension, with every secant slope in $[.509,.531]$. We use two closed windows of marks
$$
 \mathcal B=\{H\in I,\ |v|\le .008\},\qquad
 \mathcal W=\{-5.25\le H\le-2.5,\quad -.75\le t_0\le.25\}.
$$
Thus $\mathcal B$ lies in the interior of $\mathcal W$. On marks put
$$
 \boxed{\quad Z(H,y)= H-\max(13v/4,5v)-6v^2-128\max(0,v-1/64)^2 .\quad} \tag{2}
$$
The last term only changes the comparison away from the central window. This $Z$ is distinct from the clamped energy used in the contact argument.

## 2. An analytic inequality on the central window

Assume $5.25\le r\le r_f$. For any point of $\mathcal B$ the first subsequent mark in **forward** time occurs at a scaled time in $(12,15)$. Write $+$ for that mark and $d=R(H)-r$. From [the return estimates, §§1–2](../first-loss/passage/PASSAGE.md) we have
$$
 0\le r_f-r+.75(H-H_f)^2\le d\le5.306-5.25=.056,
$$
$$
 H_+-H=A v+B d,\qquad v_+=C v+F d ,
$$
where the averages denoted here by $A,B,C,F$ satisfy
$$
 \begin{gathered}
 -.30<B<-.26,\quad -3.1<A<-2.8,\quad .13<C<.31,\quad -.14<F<-.11,\\
 -4<A-3C<-3.30,\quad -4.60<A-5C<-3.30,\\
 B-3F>.04,\quad B-5F>.04 .
 \end{gathered} \tag{3}
$$
The earlier proof calls $F$ the coefficient $E$. Its bounds already include the secant of the extended graph. They cover the entire path between parameters, even if the return leaves $\mathcal B$.

For $\alpha=13/4$ or $5$ the difference between the output branch $H_+-\alpha v_+$ and the input minimum $\min(H-13v/4,H-5v)$ equals
$$
 (A-\alpha C+\alpha_{\rm in})v+(B-\alpha F)d,
$$
where $\alpha_{\rm in}=5$ for $v\ge0$ and $13/4$ otherwise. By convexity in $\alpha$ and (3) this is at least $.05|v|+.04d$. For $v<0$ we use $A-\alpha C\le-3.30$. The last penalty in (2) vanishes at both marks because $v\le.008$ and $v_+\le.31\cdot.008$. Also
$$
 6v_+^2\le12(.31^2v^2+.14^2d^2)
       \le12(.31^2\cdot.008|v|+.14^2\cdot.056d).
$$
Dropping the favorable $6v^2$ term yields
$$
 \boxed{\quad Z_+-Z\ \ge\ .04|v|+.026d.\quad} \tag{4}
$$
Thus $Z_+>Z$ unless $r=r_f$ and the source mark is $p_f$.

**Identifying a first return.** Suppose we locate an earlier mark in $\mathcal B$ at reverse elapsed time strictly between 0 and 13.75 from a current mark in $\mathcal K$. Its first forward mark has $H_+<-4.02+3.1\cdot.008<-3.995$ and occurs after time 12. Between two downward crossings of $x=-1$ there must be an intersection with forward derivative of $x$ nonnegative. There $H\ge K+mE>0$. Since $dH/d\sigma=1-mH-lE<2$ along $\mathcal K$, it takes more than $3.995/2$ after the first mark to reach such a point. Consequently the current mark has to be the first one. This permits use of (4) based on a short enclosure of elapsed time. No timing assertion is needed for a direct strict comparison of two marks.

## 3. Forcing a mark and comparing the minimum

We state precisely what the [computer-assisted cover](VALIDATION.md) certifies. Each claim uses closed starting boxes. All numerical decisions used to prove an inequality include truncation and rounding bounds. The [first checker](verify.py) generates the trees afresh. The [second checker](rescaled/README.md) repeats the implication using a different time variable.

**Outer calculation.** First exclude all admissible contacts. These are the three contact rectangles of [the preceding proof, §4](../upper-strip/EXTENSION.md), now crossed with $32.5\le q\le33.15625$. Then cover its seven maximum rectangles with the same $q$ interval. The contact tests are independent of the maximum tests. Use $M=\max_{\mathcal K}x$. The original exit tests still apply, including the transfer $M\le3,\ y<-18$ to an impossible contact. The two additional outcomes for a maximum are as follows.

* A rising trajectory must exceed $M$ by the short comparison below. This excludes the box.
* $M\le95/32$ and a point of $\mathcal K$ lies on a mark in $\mathcal W$ with $Z\le-31/8$. This passes the problem to the marked calculation.

For clarity, the short comparison only needs $M\le3$. Thus $y\ge-18$ everywhere by the independent contact exclusion. If $x>2,\ y<-9.5$ and $V_x=x'>0$, follow (1) while $V_x>0$. Here $y$ decreases, $K<2.46$, $0<V_x<128$ and $H'\le lE$. Differentiation gives
$$
 D V_x'=-KG(1-m V_x)-H'+mE V_x,
 \qquad e^3+2.46\cdot128(e^{21\cdot.000829}-1)<26.
$$
Hence $V_x'>-26$. From the current point with speed $V_x$ we can follow for $V_x/26$ and gain at least $V_x^2/52$ in $x$. If $x+V_x^2/52$ exceeds an upper bound on $x$, the starting point is impossible.

The [outer transcript](cover.txt) has 22,183 leaves, of which 42 transfer to the marked calculation. We conclude
$$
 M\le95/32,\qquad y\ge-18\ \text{on }\mathcal K,\qquad
 \mathcal K\cap\mathcal W\ne\varnothing,\qquad
 \min_{\mathcal K\cap\mathcal W}Z\le-31/8. \tag{5}
$$

**Marked calculation.** Pick any minimizer in (5), which exists by compactness. The mark window is bounded away from $H=0$, so its closed boundaries are included. We cover **all** of $\mathcal W$ times the same interval in $q$. This calculation uses (5). It cannot be used to justify the contact or maximum bounds themselves.

The [marked transcript](cover.txt) has 5,109 leaves. At the putative minimizer it excludes $q>33.15065$, $Z>-31/8$ and violations of the established bounds on $\mathcal K$, including the rising-speed comparison. On every remaining leaf one of the following holds.

1. There is another point on the same orbit in $\mathcal W$ with strictly smaller $Z$. This occurs on 4,017 leaves.
2. There is an earlier mark on the same orbit in $\mathcal B$ with $5.25\le r$ and reverse elapsed time strictly between 0 and 13.75. This occurs on 66 leaves.

The first alternative contradicts minimality. In the second alternative the previous mark belongs to $\mathcal K\cap\mathcal W$. By §2 the current mark is its first forward return, so (4) contradicts minimality unless $r=r_f$ and the previous mark is $p_f$. In that exceptional case the current mark is also $p_f$ by the fixed-point equation. We have proved both implications
$$
 \begin{aligned}
 r<r_f&\ \Longrightarrow\ \mathcal K\text{ cannot exist},\\
 r=r_f&\ \Longrightarrow\ p_f\in\mathcal K,\quad
 Z|_{\mathcal K\cap\mathcal W}\text{ has unique minimum }H_f\text{ at }p_f .
 \end{aligned} \tag{6}
$$
This reasoning never assumes that a compact invariant set is periodic, that every orbit starts near the section, or that an orbit leaving the central window never returns.

## 4. What happens at the fold

Set $r=r_f$ and let $\mathcal C$ be the fold cycle. We prove $\mathcal K=\mathcal C$ using (6), without assuming that $\mathcal K$ is minimal. Invariance gives $\mathcal C\subseteq\mathcal K$. For $b\in\mathcal K$, its omega-limit set is a nonempty compact invariant subset disjoint from $e$. Apply (6) to that set to see that $p_f$ lies in it. Transversality at $p_f$ implies that the forward orbit of $b$ has marks arbitrarily close to $p_f$ at arbitrarily late times.

Fix $\varepsilon>0$. Choose a sufficiently small relatively open section neighborhood $U$ of $p_f$ inside $\mathcal B$. For every mark in $U$, the backward arc of scaled length 15 stays within $\varepsilon$ of $\mathcal C$ and there is a previous mark in $\mathcal B$ after a backward time in $(12,13.75)$. Indeed the fold orbit returns transversely within that interval, by the [certified period](../periodic-fold/point.txt) divided by 128, and these assertions persist by continuous dependence and transversality. For marks on $\mathcal K$ the first-return argument of §2 then applies.

By compactness and the unique minimum in (6), choose $\eta>0$ so every point of $\mathcal K\cap\mathcal W$ with $Z<H_f+\eta$ lies in $U$. Take a future mark of $b$ this close in value. Its previous mark has no larger value by (4), hence belongs to $U$ as well. Iterate backwards. The intervals between successive marks are longer than 12 and shorter than 15. Their arcs cover the whole past of this future mark, including $b$, and each stays within $\varepsilon$ of $\mathcal C$. Letting $\varepsilon$ tend to zero proves $b\in\mathcal C$. This proves the middle row of the theorem for invariant sets. In particular no other periodic orbit or compact recurrent set disjoint from the equilibrium is possible there.

For an arbitrary positive solution the omega-limit set is compact in the open octant. If it contains $e$, local attraction gives convergence to $e$. Otherwise (6) rules it out below the fold and the preceding argument identifies it with $\mathcal C$ at the fold. Compact forward closure then gives convergence in distance to the cycle. Together with the previously verified existence of $\mathcal C$, this identifies the first failure exactly. We have used no monotonicity in $\gamma$.

## Scope and credit

The new steps are the global connection from an arbitrary obstruction to the marked window, the minimum argument with (2), the resulting exact threshold on this line, and the classification at equality. We use [Gabriel's model](https://doi.org/10.3934/mbe.2015.12.789), [Taprooted's example and coordinates](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453), and earlier computer-assisted bounds by [bdolan02](https://github.com/bdolan02/reduced-prion-stability/tree/22d74115d7d2843eb1b6b80741e6be3bc991d76d). The conclusion is for one fixed family of limiting equations. It does not classify arbitrary parameters, count all cycles over the full upper interval, or establish a statement about an experiment or the full growth-fragmentation equation. The proof is written mathematics with reproducible calculations. It has no Lean certification or human peer review.
