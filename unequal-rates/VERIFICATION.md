# Verification of the unequal-rate theorem

The [written argument](PROOF.md) assumes $R_0>1$, $p=0$, $b>0$, $3/4\le a/b\le5/4$, $0\le\beta\le2/3$ and $0<\gamma\le b/4$. It contains the smaller rectangle $1/8\le\gamma/b\le1/4$ and $1/3\le\beta\le2/3$ at the same rate ratios.

## Replay the exact checks

Run these commands from this directory with Python 3 and assertions enabled. The scripts use only the standard library. The second command verifies file digests on systems with shasum installed.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

The [runner](verify.py) compares the two outputs byte for byte. The [expected replay](replay.txt) gives the line counts.

* [identities.py](identities.py) expands 20 polynomial identities over the rationals, including the characteristic polynomial, the shift and its derivative, the kernel (6), the scaled dissipation (7), and the entropy and filter calculations. It uses $Q=q/c$ as a symbol and multiplies (7) by $b^2D$. Differentiating that expanded polynomial in $x$ gives zero. The calculus rules for the coordinates and the integral are inputs from the proof. [Expected identities](identities.txt).
* [bounds.py](bounds.py) checks the endpoint arithmetic for the scalar inequalities. For positive $t$ in these tests it encloses $\exp(t)$ with terms through degree 14 and bounds the remaining terms by the degree-15 term divided by $1-t/16$. The [expected bounds](bounds.txt) include the strict comparisons used for $H$, $R$, the two costs in (8), and the joins at $b=1/6$ and $b=1/\lambda$.

## What to check in the argument

1. In Section 3, the comparison for $J$ is used on $z\ge1$ only. At a maximum with $z>1$ the trajectory has time on both sides and $J'$ would be negative. The comparison bounds all points of $\Omega$, without requiring any bound on initial data.
2. In (7) the kinetic square drops out of the derivative. At an isolated point with $y=z=1$ the derivative can vanish for arbitrary $x$. The forward trajectory through a minimum on $\Omega$ stays minimizing, so $y=z=1$ persists and forces $x=1$.
3. The cost $I_1$ is nonpositive for $u\le v$. For $v>0$ and $u>v$ the sharper $1/6$ coefficient applies. The largest rounded coefficient attached to $KT$ is $1079/1200$, leaving $121/1200$ before rounding down to $1/10$. The $G^2$ term retains at least $1/5$. No division by $T$ or $G^2$ is needed.
4. Zero saturation is handled separately. The sections for larger $b$ join at $b=1/\lambda$ with a strict filter comparison even at equality. The estimates are pointwise for each admissible parameter choice and do not give a uniform convergence time.

Two other AI agents reviewed Sections 1–5 separately, including the sign cases, scalar constants and limiting-set argument. One also reviewed Sections 6–7. One independently expanded the shift, its derivative, the kernel and the dissipation with a separate polynomial calculation. This is a partial mathematical result for review. There has been no independent human review, Lean certification of the theorem or official acceptance as a solution to the [unrestricted problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability).
