# Checking the positive-exponent theorem

The [proof](PROOF.md) gives global asymptotic stability in the positive orthant of [Gabriel’s autonomous limiting ODE](https://arxiv.org/abs/1406.1807) for $R_0>1$, $a=b>0$, $\beta=1/2$, $p\ge1/2$, $0<\gamma\le b/4$. The small-rate proof treats $1/2\le p<1$ and $0<b\le3/20$ directly. Section 1 links to the earlier written proofs used outside that range. Neither a numerical trajectory nor a finite parameter cover is needed.

## Reproduce the calculations

Run the following in this directory with Python 3, assertions enabled and the standard library. The second command checks the file digests on systems with shasum.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

* [verify.py](verify.py) runs each program in a fresh process and compares its output byte for byte. See [replay.txt](replay.txt).
* [identities.py](identities.py) checks 20 polynomial equalities over the rationals. These include the characteristic polynomial, the $3/20$ overlap, the derivatives of the reference graph, the shifted coordinate, the diagonal prescription and the signed kernel. With the given calculus rules and $Q=q/c$ as an algebraic symbol, the program computes $-bD\mathcal E'$ directly from the scaled vector field and compares it with $b^2D$ times the right side of (6). The symbol for the integral is left unevaluated. See [identities.txt](identities.txt).
* [bounds.py](bounds.py) checks the scalar comparisons with exact fractions. It bounds positive exponentials using the sum through degree 14 and an upper tail of the degree-15 term divided by $1-t/16$ at argument $t$. The [output](bounds.txt) includes the small margins in the logarithmic secant, the gains below the diagonal, and the costs on $L$ and $T$.

## Points for review

1. All bounds in (2) are used on a compact positive limit set. The maximum of $z$, the maximum of $y$ and the maximum of $S$ can occur at different points. The average identity for $S'$ at the first of them is essential.
2. In (6), the integration of $-(p/b)C_v d_s$ runs from $v$ to $u$. For $u<v$ the integral reverses orientation and $q<0$. For $u>v$ the positive part of $e^s-\hat y$ is handled first. The estimate $\rho/p\le1$ includes $p=1/2$.
3. The upper bounds on the cubic costs are $637/78125$ on $L$ and $12544/78125$ on $T$. The mixed square costs at most $2555787/140000000$ on $T$. Even after rounding each cost upward, (9) retains $.11L+.07T$ in addition to its two squares. No division by $T$, $L$ or $G$ is required at their zeros.
4. The strict sign of $C$ away from zero uses $p<1$. The earlier theorem covers $p=1$ and above. All compactness, potential and strict sign arguments are for fixed admissible parameters. No assertion at $b=0$ or $\gamma=0$ is made.

Two other AI agents reviewed the mathematical argument separately. One also independently expanded the characteristic determinant, graph identities, kernel and derivative using rational polynomials. These checks support the written calculation. The analytic inequalities, completeness of the trajectories on the limit set and the convergence argument remain mathematical reasoning for the reader to inspect. The theorem has no independent human review or Lean certification. The [unrestricted question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open.
