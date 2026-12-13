# Checking the two-thirds saturation theorem

The [written proof](PROOF.md) treats the autonomous limit of [Gabriel’s equations](https://arxiv.org/abs/1406.1807) for $R_0>1$, $b>0$, $3/4\le\ell=a/b\le5/4$, $0\le\beta\le2/3$, all $p\ge0$ and $0<\gamma\le b/4$. At each fixed ratio the saturation range is equivalent to $1+1/\ell\le R_0\le3(1+1/\ell)$ with the other hypotheses retained. An interval for $R_0$ obtained by forgetting the dependence on $\ell$ would overstate this result.

## Reproduction

Run in this directory with Python 3 and assertions enabled. The second command checks the SHA-256 manifest with shasum.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

[verify.py](verify.py) uses the standard library to run each program separately and compare its output byte for byte. See [replay.txt](replay.txt).

* [identities.py](identities.py) checks 34 polynomial equalities over the rationals, including the characteristic polynomial, clipped derivative, curvature factorization, shifted variables, signed integral, both weights in (8) and final quadratic comparison. It keeps $\ell$ and $b$ independent with $a=\ell b$ and $k=\ell/3$. In (5) the two choices of $\eta$ are covered by a symbolic coefficient. The script compares $-bD\mathcal E'$ computed directly with $b^2D$ times the displayed expression for $-\mathcal E'/b$. In the code $Q=q/c$ and $I$ is the integral of $K$ before multiplication by $q$. The calculus rules are supplied as inputs. See [identities.txt](identities.txt).
* [bounds.py](bounds.py) checks rational comparisons and endpoint arithmetic. For each positive exponential argument $t$ used it takes the Taylor sum through degree 14 and adds the degree-15 term divided by $1-t/16$ for an upper bound. The [output](bounds.txt) includes the barrier, graph, kernel, mixed terms and remaining quadratic comparison. Some intermediate allowances in (12)–(13) are attained in this arithmetic. The final comparison after reserving $.01(Y^2+L+T)$ has strict slack $3457/39375$.

## Dependencies

| Range under the theorem hypotheses | Argument |
|---|---|
| $0\le\beta\le1/2$ | [Previous rate interval theorem](https://github.com/bdolan02/reduced-prion-stability/blob/b8f805f8b3796eec497b6a7196b50c1ea3327eca/rate-interval/PROOF.md) |
| $p\ge1$ | [Earlier entropy proof, Sections 2 and 5](https://github.com/bdolan02/reduced-prion-stability/blob/b8f805f8b3796eec497b6a7196b50c1ea3327eca/NOTE.md) |
| $a\ge1/14$ | [Earlier computer-assisted theorem](https://github.com/bdolan02/reduced-prion-stability/blob/b8f805f8b3796eec497b6a7196b50c1ea3327eca/uniform-rates/strip/FOURTEENTH.md) for all positive coupling |
| $1/2\le\beta\le2/3$, $0<a\le1/14$, $0\le p<1$ | Sections 1–6 of the new proof |

The runner checks algebra and scalar bounds for the new argument. The reductions to endpoint tests, trajectory estimates, integration and convergence argument are given in the written proof. The [previous rate interval checks](https://github.com/bdolan02/reduced-prion-stability/blob/b8f805f8b3796eec497b6a7196b50c1ea3327eca/rate-interval/VERIFICATION.md) were replayed separately. For the [one-fourteenth certificate](https://github.com/bdolan02/reduced-prion-stability/blob/b8f805f8b3796eec497b6a7196b50c1ea3327eca/uniform-rates/strip/REPLAY.md), six inputs and four output tables, including their counts, matched the retained computation. This update did not rebuild that earlier certificate.

## Points for scrutiny

1. In (2), negative $u=-t$ with $1\le t\le16$ has the worst exponent at $p=1/t$. The auxiliary maximum uses concavity at $42\gamma\le1$ including equality. The two cap tests in (3) have margins $24757/2400000$ and $10477/750000$ using the stated lower bounds.
2. The correction to the potential uses the continuous product $\eta(v)C(v)$ since $C(0)=0$. Only a continuous first derivative of the potential is needed. At $\beta=2/3$ every positive state still has $D>1/3$.
3. For $u\le v$ reversing the endpoints cancels the negative sign of $q$. In (8) the factor $\theta_s^\circ$ is the smaller of $1$ and $d_s/d_*$. In (9) the integral of the triangle cancels $C_v$, which can be arbitrarily small but remains positive at every fixed $p<1$ in the direct range.
4. The forward product derivative is used only for $s\ge0$. The case $p=0$ has $\Delta=0$ and requires no division by $p$. At $u=v$ the integral cost vanishes. The reserve applies on the compact positive limit set and gives no common convergence speed.

Two AI agents helped derive separate estimates and cross-checked the opposite branches. Another AI reviewer who did not derive the argument examined the full proof independently. This is a written result for further review. Independent human review and Lean verification remain outstanding. The [unrestricted problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) stays open.
