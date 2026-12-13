# Checking the interval theorem

The [proof](PROOF.md) covers the autonomous limit of [Gabriel's equations](https://arxiv.org/abs/1406.1807) for $R_0>1$, $b>0$, $3/4\le\ell=a/b\le5/4$, $0\le\beta<1$, $p\ge0$ and $0<\gamma\le b/4$. At fixed $\ell$ the relation $R_0=(1+1/\ell)/(1-\beta)$ permits an unbounded range of finite $R_0$. The statement does not apply to $\beta=1$.

## Reproduction

Run in this directory with Python 3, assertions enabled and shasum available.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

[verify.py](verify.py) uses the standard library to reproduce the two outputs and compare each byte. See [replay.txt](replay.txt).

* [identities.py](identities.py) expands 52 polynomial identities over the rationals. Two more lines in the [output](identities.txt) name the shifts. The script checks the characteristic polynomial, comparison formulas, reference graph, derivatives, both kernels, weighted damping numerator and scalar rearrangements. It keeps $\ell$, $b$ and $\beta$ independent. In the energy calculation $j=1/w$, $Q=q/c$, $I$ is the integral before multiplication by $q$, and the symbol cor stands for $\delta_1$. The script compares $-bD\mathcal E'$ directly with the expression before discarding nonnegative squares in (10).
* [bounds.py](bounds.py) checks rational coefficients and endpoints, including the four rows in (14) and both tables of scalar costs. For $0\le t<16$ its exponential lower bound is the Taylor polynomial through degree 14. It adds the degree-15 term divided by $1-t/16$ for an upper bound. The [109-line report](bounds.txt) includes exact differences between the compared constants. Some intermediate bounds are attained in this arithmetic.

The calculus rules, reduction to endpoint comparisons, integration, trajectory estimates and convergence argument are in the written proof. These checks support the algebra and arithmetic. They are not a formal verification.

## Dependencies

| Range under the theorem hypotheses | Argument |
|---|---|
| $0\le\beta\le2/3$ | [Two-thirds proof](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/two-thirds/PROOF.md) |
| $p\ge1$ | [Earlier entropy argument, Sections 2 and 5](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/NOTE.md) |
| $a\ge1/14$ | [Earlier computer-assisted theorem](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/uniform-rates/strip/FOURTEENTH.md) |
| $0<a\le1/14$, $2/3\le\beta<1$, $0\le p<1$ | Sections 1–7 of the present proof |

The [two-thirds](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/two-thirds/VERIFICATION.md) and [equal-rate](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/full-saturation/VERIFICATION.md) checks were replayed separately. The equal-rate proof motivated the present argument. For the [one-fourteenth computation](https://github.com/bdolan02/reduced-prion-stability/blob/a7ae5950065d3d074fcada29e1522e8cd014fa5c/uniform-rates/strip/REPLAY.md) six inputs and four output tables, including counts, matched the retained computation. This update did not rerun the earlier interval inequalities.

## Points for scrutiny

1. When $u<v$, the reversed integral has a positive factor $|q|$ after exchanging endpoints. The history restriction (5) is needed on complete trajectories. Freely chosen positive states need not satisfy it.
2. In (12) the constant $\ell-1$ survives. For $\ell>1$ the linear proof uses $p\ge b$ to absorb it. For $p<b$ at these ratios, the weighted choice changes the kernel and uses the entire $\nu J^2/b$ term in $U$. The two shifts are selected by parameters alone. At $p=b$ both estimates apply when $\ell>1$.
3. To see $E_1/\rho\le9/64$ in Section 4 when $v\le0$ and $E_1>0$, use $R\le5/4$. If $pR\ge1$, the numerator $pR^2-1$ is at most $9/16$ and the denominator at least 4. Otherwise the numerator is at most $1/4$ and $pR=\sqrt p(\sqrt p R)>.8$, so the denominator exceeds $1.8^2$.
4. In (14) the smallest lower bound from the four rational rows exceeds $.5799$. At $p=0$ use the integral definition of $L_s$, which gives $s-\hat u$. The formula $pY_s=\Delta_s$ still holds without division by $p$.
5. For $v\ge0$ in the forward direction, the square comparison retains at least $.103G^2$. For negative $v$ the weighted product coefficient is at most $.876875<.877$. This cost multiplies $G\Delta/b$, separate from the square costs. At $G=0$ and $v\ne0$, the reverse direction leaves at least $.09C M_u(v-u)>0$ and the forward direction leaves at least $.015\alpha(-C)q/c>0$. These statements apply for each fixed admissible parameter choice.

Two AI agents helped derive estimates and cross-checked the opposite portions of the argument. Another AI reviewer who did not derive the proof examined all seven sections independently. Independent human review and Lean verification remain outstanding. The [unrestricted question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) stays open.
