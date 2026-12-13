# Checking full saturation at equal rates

The [proof](PROOF.md) concerns the autonomous limit of [Gabriel’s equations](https://arxiv.org/abs/1406.1807) under $R_0>1$, $a=b>0$, $0\le\beta<1$, every $p\ge0$ and $0<\gamma\le b/4$. Because $R_0=2/(1-\beta)$ here, the theorem has no finite upper cutoff on $R_0$. The auxiliary endpoint $\beta=1$ is excluded.

## Reproduction

In this directory, run the following commands with Python 3, assertions enabled and shasum available.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

[verify.py](verify.py) uses the standard library to rerun each check and compare its output byte for byte. See [replay.txt](replay.txt).

* [identities.py](identities.py) expands 34 polynomial equalities over the rationals. These include the characteristic polynomial, reference graph derivatives, derivatives of the shifted variables, the kernel in (5), dissipation in (6) and comparisons for both orientations of the integral. The code uses $j=1/w$, $Q=q/c$ and $I$ for the integral of $K$ before multiplication by $q$. It checks $-bD\mathcal E'$ against $b^2D$ times the right side of (6). The symbol $\eta$ covers both choices of correction. [Output](identities.txt).
* [bounds.py](bounds.py) checks rational constants and endpoints. The exponential enclosures for $0\le t<16$ use the Taylor sum through degree 14 as a lower bound and add the degree-15 term divided by $1-t/16$ for an upper bound. The [output](bounds.txt) gives the exact margins, including $772/46875$ at the upper barrier. The forward estimates have $.041G^2$ and $.224G^2$ left for $v\ge0$ and $v<0$ respectively after retaining $.15G^2$.

The derivative rules, reductions to endpoints, trajectory bounds, integration and convergence arguments are supplied in the written proof. The programs check their algebraic and arithmetic consequences.

## Dependencies

| Range under the theorem hypotheses | Argument |
|---|---|
| $0\le\beta\le2/3$ | [Previous two-thirds proof](https://github.com/bdolan02/reduced-prion-stability/blob/e34e847a907eda586139f1b1d4c4172c5ebfbe6b/two-thirds/PROOF.md) at $a/b=1$ |
| $p\ge1$ | [Earlier entropy argument, Sections 2 and 5](https://github.com/bdolan02/reduced-prion-stability/blob/e34e847a907eda586139f1b1d4c4172c5ebfbe6b/NOTE.md) |
| $a=b\ge1/14$ | [Earlier computer-assisted theorem](https://github.com/bdolan02/reduced-prion-stability/blob/e34e847a907eda586139f1b1d4c4172c5ebfbe6b/uniform-rates/strip/FOURTEENTH.md) |
| $0<b\le1/14$, $0\le p<1$, $2/3\le\beta<1$ | Sections 1–6 of the new proof |

The [two-thirds checks](https://github.com/bdolan02/reduced-prion-stability/blob/e34e847a907eda586139f1b1d4c4172c5ebfbe6b/two-thirds/VERIFICATION.md) were replayed separately. For the [one-fourteenth computation](https://github.com/bdolan02/reduced-prion-stability/blob/e34e847a907eda586139f1b1d4c4172c5ebfbe6b/uniform-rates/strip/REPLAY.md) the six inputs and four output tables, including counts, matched the retained computation. This update did not rerun the earlier interval inequalities.

## Points for scrutiny

1. For negative $u=-t$ and $1\le t\le18$ the worst exponent in (2) is $p=1/t$, including the junctions. In the proof of the upper barrier, apply the maximum argument on $z\ge1$ only.
2. The graph at $p=0$ has $w=1-\beta(z-1)\ge.6$ on the required range. Here $\Delta=0$. Neither the graph argument nor the integral comparison divides by $p$. At $v=0$ the correction uses the continuous product $\eta C$ because $C(0)=0$.
3. In (6) reversing the endpoints when $u<v$ cancels the sign of $q$. If $u=v$ the integral and correction vanish. When $G=0$ and $v>0$, the reverse estimate retains at least $.09C M_u(v-u)>0$. When $G=0$ and $v<0$, the forward estimate retains at least $.011\alpha(-C)q/c>0$. These terms matter because all three of $G,N,\Delta$ vanish on the reference graph.
4. All comparisons apply to each fixed admissible parameter choice. In particular $\alpha/8$ can be arbitrarily small. The argument gives no common convergence rate as $\beta$ tends to one.

Two AI agents helped derive separate estimates and checked the opposite branches. A further AI reviewer who did not derive the argument independently examined all six sections. Independent human review and Lean verification remain outstanding. The [unrestricted question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open.
