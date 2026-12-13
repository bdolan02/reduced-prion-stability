# Simultaneous small rates in the reduced prion equations

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematical research with OpenAI Codex (GPT-6)

**The equal-rate case.** For $R_0>1$, take $a=b>0$ and $\gamma=b/200$. Every positive solution of the autonomous limiting equations converges to the endemic equilibrium, and that equilibrium is Lyapunov stable. This holds for every $p\ge0$ and every admissible saturation, even for arbitrarily small $b$. Hence no nonconstant positive periodic orbit exists on this line.

The new analytical argument is in [ALL](analysis/ALL.md), especially equations (4) and (5). For $a=b$ it directly covers $0<b\le1/14$. The step to larger rates uses the [earlier computer-assisted theorem](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/uniform-rates/strip/FOURTEENTH.md). These are written proofs with [reproducible supporting calculations](CHECKS.md). The unrestricted [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open. No Lean verification of these new theorems is claimed.

## Scope

Consider [Pierre Gabriel's 2015 model](https://doi.org/10.3934/mbe.2015.12.789), [equations (13)–(18)](https://arxiv.org/abs/1406.1807), in the autonomous limit. Use its positive parameters, $p\ge0$, $h=\omega M_p\ge0$, $R_0>1$ and positive initial data. The equilibrium is $(V_\ast,1,Q_\ast)$. Write
$$
 a=\delta/\mu,\qquad b=Q_\ast/V_\ast,\qquad
 \beta=hQ_\ast/(1+hQ_\ast)\in[0,1).
$$
Here $\beta$ denotes the normalized saturation fraction. In these proofs $\lambda=a/b$ denotes a rate ratio. The original production parameter retains its meaning in the [normalization and inverse transformation](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/NOTE.md#1-statement-and-normalization). All conditions below are sufficient. Each row gives the same stability and attraction conclusion.

| Rate range | Exponent range | Additional restrictions | Proof |
|---|---|---|---|
| $0<a\le b$ | $0<\gamma\le a/200$ | None | [LINEAR](analysis/LINEAR.md) building on [ALL](analysis/ALL.md) |
| $0<a\le10^{-10}$ and $1\le a/b\le2$ | $0<\gamma\le b/200$ | None | [TWO](analysis/TWO.md) |
| $1/2\le a/b\le1$ | $0<\gamma\le b/200$ | $\beta\le5/6$ | [EXTENDED](averaging/EXTENDED.md) |
| $0<a\le b$ | $0<\gamma\le a/16$ | $p=0$ | [SIGN](history/SIGN.md) |
| $0<b\le a$ | $0<\gamma\le b/[100\lambda(1+a\log\lambda)]$ | $p=0$ | [LARGER_RATIO](history/LARGER_RATIO.md) |

All rows use the [positive-orbit and local stability estimates](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/FILTERS.md). Where a proof restricts $a\le1/14$, the complementary case follows from the one-fourteenth theorem. For $\beta=0$ or $p\ge1$ the [previous results](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/NOTE.md) suffice. The third row has its own large-rate reduction.

In particular, for $0<a\le10^{-10}$ and $a/b\le2$, we have the compact statement
$$
 0<\gamma\le\min(a,b)/200
 \quad\Longrightarrow\quad\text{global asymptotic stability on the positive octant.}
$$
The small threshold in the second row allows a simple estimate on how far $x$ can move over 425 units of normalized time. It has no proposed intrinsic significance.

## Why this helps

At $a=b=10^{-4}$ the [previous explicit polynomial bounds](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/uniform-rates/SMALL_EXPONENT.md) give $\gamma\le10^{-21}$. The first row gives $\gamma\le5\cdot10^{-7}$. This compares two sufficient inequalities. It measures neither the actual threshold for stability nor the speed of convergence.

In normalized coordinates put $u=\log y$, $v=\log z$ and $D(s,v)=1-\beta+\beta e^{ps+(1-p)v}$. The reference value $\hat y$ solves
$$
 \hat y-1+\lambda\left[D(\log\hat y,v)-1\right]=0.
$$
The energy measures a shifted version of $x+by$ relative to this graph. Integrating $D$ in the logarithmic correction makes the coefficient of the square in its derivative independent of the size of $D$. The leading product $(D(u,v)-D(\log\hat y,v))(y-\hat y)$ has a fixed sign by monotonicity. For small $\lambda$, separating the two sign patterns of $u,v$ preserves a positive coefficient on the $v$ term. Above one, the graph can bend in the opposite direction. [The past-entry argument](analysis/TWO.md#2-bounding-a-large-excursion-where-the-graph-bends-downward) then bounds how far $u$ can fall.

The energy decreases strictly away from equilibrium on the compact positive limit set of any solution. A minimum must be the equilibrium. Local stability and attraction give convergence. This avoids a global coercivity requirement on the energy.

## The two earlier obstruction states

The [earlier obstruction](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/uniform-rates/BARRIER.md) tests a different energy at $a=b=1/n$, $p=0$, $\beta=1/2$, $n\ge600$. Set $\gamma=b/200$. The new energy from ALL gives the following signs.

* At $x=1-20/n$, $y=z=1$, its exact scaled dissipation is $-\mathcal E'/b=200/n$.
* At $x=3/4$, $y=1$, $z=1/4$, one has $G=-3/8$ and $r=(3/n-1)/8$. Even dropping the positive $v$ term, $-\mathcal E'/b\ge n(1-3/n)^2/128+.8(9/64)>0$.

These pointwise checks use the explicit formula, with all the bounds needed for its estimate satisfied at these two states. The stronger exclusion follows from the theorem. On any compact invariant set contained in the positive octant the same estimates apply, and both extrema of the energy must occur at equilibrium. The energy is then constant and the set consists of that single point. Thus neither state can lie on a complete trajectory with compact closure inside the positive octant. There is no analogous exclusion of transient visits by general forward solutions.

## Other proofs and attribution

[SHIFT](analysis/SHIFT.md) gives an initial version for $a=b\le1/14$, $\beta\le1/2$ in the nontrivial exponent range. [QUADRATIC](averaging/QUADRATIC.md) and [INTEGRATED](averaging/INTEGRATED.md) give a separate route to the equal-rate test at $\beta=1/2$ and support the extension through $5/6$. These notes preserve the different choices of energy and their ranges.

Gabriel derived the equations and established the cooperative result. Background and comparisons with theopavlove, Sy-Zhang and Taprooted are given in the [earlier work](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/README.md), [Sy-Zhang's note](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/221/files) and the [problem board](https://lefttosolve.com/api/desk/board?problem=prion-general-incidence-global-stability). The contribution here is the collection of sufficient conditions and energy estimates above. We make no priority claim. A separate AI review checked the arguments and independently expanded the identities. Human mathematical review is welcome.

For this reduced system these bounds exclude sustained positive periodic behavior and give convergence of the modeled quantities. They give no conclusion for the full growth-fragmentation PDE, experimental data or clinical outcomes.
