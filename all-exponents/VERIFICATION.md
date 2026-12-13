# Verification and scope of the all-exponent result

The [theorem](PROOF.md) concerns [Gabriel’s reduced autonomous system](https://arxiv.org/abs/1406.1807) with $R_0>1$, $a=b>0$, $\beta=1/2$ and $0<\gamma\le b/4$. It covers every $p\ge0$ subject to those assumptions. Saturation here means the normalized fraction $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. Because $R_0=(1+b/a)/(1-\beta)$ by the two equilibrium equations, the conditions imply $R_0=4$. The value $R_0=4$ alone is insufficient to invoke the theorem.

## Reproduction

Run these commands from this directory with Python 3 and assertions enabled. The second command checks the file digests with shasum.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

[verify.py](verify.py) uses the standard library to run both programs and compare their output with the saved bytes. See the [expected replay](replay.txt).

* [identities.py](identities.py) checks 23 polynomial equalities by rational expansion. The first part reuses the energy calculations from the [positive-exponent proof](https://github.com/bdolan02/reduced-prion-stability/blob/bb3ec848a76965e80598397d9c5e4168ba3930af/positive-exponent/PROOF.md). The second checks the decomposition of $K_0$, the derivative of the product, the slack in its comparison, the residuals before dropping signed terms in (5) and (8), the three terms in the bound for $I_+$ and the final square. The calculus rules are inputs. See [identities.txt](identities.txt).
* [bounds.py](bounds.py) checks the endpoint arithmetic using exact fractions. For the positive arguments used here the exponential is enclosed by the Taylor sum through degree 14 and the same sum plus the degree-15 term divided by $1-t/16$. The chord comparisons use squared positive quantities. See [bounds.txt](bounds.txt).

## What each part establishes

| Parameters on the stated slice | Argument | Evidence |
|---|---|---|
| $0<b\le1/14$, $0\le p\le1/2$ | Sections 1–5 of the new proof | Written proof and the two calculations above |
| $b>0$, $p\ge1/2$ | [Earlier positive-exponent theorem](https://github.com/bdolan02/reduced-prion-stability/blob/bb3ec848a76965e80598397d9c5e4168ba3930af/positive-exponent/PROOF.md) | [Checks](https://github.com/bdolan02/reduced-prion-stability/blob/bb3ec848a76965e80598397d9c5e4168ba3930af/positive-exponent/VERIFICATION.md) |
| $b\ge1/14$, $p\ge0$ | [Earlier uniform theorem](https://github.com/bdolan02/reduced-prion-stability/blob/bb3ec848a76965e80598397d9c5e4168ba3930af/uniform-rates/strip/FOURTEENTH.md) since $a=b$ | [Separate computer-assisted replay](https://github.com/bdolan02/reduced-prion-stability/blob/bb3ec848a76965e80598397d9c5e4168ba3930af/uniform-rates/strip/REPLAY.md) |

The new runner covers the first row. The earlier positive-exponent checks were also rerun separately. For the last row, the six inputs and four result tables were matched to the retained earlier computation and the table counts rechecked. The earlier full rebuild was already recorded in that package. It was not recomputed for this update.

## Sensitive steps

1. At $p=0$ the graph is defined on an open neighborhood of the required interval. The term involving its product derivative vanishes identically. For $p>0$ the new comparison remains bounded as $p$ tends to zero.
2. Below the diagonal the orientation reverses and $q$ is negative. The potentially positive part of the integrand for $v>0$ is bounded by a triangle. Its area introduces $1/c$, canceled by $|q|\le c(v-u)$ for every fixed $c>0$.
3. Above the diagonal, split the integral at zero if $v<0<u$. The $tu^2$ term in the positive segment uses $u^2 e^{u/2}\le Y^2$. The resulting cost on $Y^2$ is at most $17983/100000$, just below $.18$. The final square uses $C^2\le.5T$ only when $v<0$.
4. A minimum on the compact positive limit set forces the equilibrium. The local stability comparison then yields convergence. This argument requires no assertion that the energy decreases along the entire transient.

Two additional AI agents separately reviewed the mathematical argument and performed their own rational checks of the close inequalities. There is no independent human review, Lean verification or official acceptance of the [unrestricted question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability).
