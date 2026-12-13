# Checking the variable-saturation theorem

The [written proof](PROOF.md) treats the autonomous limit of [Gabriel’s equations](https://arxiv.org/abs/1406.1807) for $R_0>1$, $a=b>0$, $0\le\beta\le1/2$, $p\ge0$ and $0<\gamma\le b/4$. Here $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. Under $a=b$, the equilibrium identities give $R_0=2/(1-\beta)$. The interval $[2,4]$ for $R_0$ therefore replaces the saturation condition only when all the other hypotheses hold.

## Reproduce the new calculations

Run these commands in this directory with Python 3 and assertions enabled. The second command checks file digests with shasum.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

[verify.py](verify.py) runs each calculation separately with the standard library and compares its output byte for byte. See [replay.txt](replay.txt).

* [identities.py](identities.py) checks 26 polynomial equalities over the rationals. It leaves $\beta$ symbolic, including in $D$, $d_*$ and the kinetic term. It checks the characteristic polynomial, the zero-saturation entropy, the implicit derivatives, the shift, the diagonal prescription and the signed integral. In the full energy check it computes $-bD\mathcal E'$ directly and compares it with $b^2 D$ times the right side of (5). The variable $Q$ in this program represents $q/c$. The calculus rules and the unevaluated integral are inputs. See [identities.txt](identities.txt).
* [bounds.py](bounds.py) uses exact fractions to check the endpoint arithmetic. At each positive argument $t$ used for exponentials it takes the Taylor sum through degree 14 and bounds the tail by the degree-15 term divided by $1-t/16$. The [output](bounds.txt) includes the two saturation-dependent estimates in (8) and (9), the triangle area in (10), the mixed terms of (13) and (14), and the square remaining after reserving $1/100$.

## Coverage and dependencies

| Range under the theorem hypotheses | Argument |
|---|---|
| $p\ge1$ | [Earlier entropy proof, Sections 2 and 5](https://github.com/bdolan02/reduced-prion-stability/blob/e46364c92fe9f821801d13ae7f9f0c3e7f7dccf2/NOTE.md) |
| $b\ge1/14$ | [Earlier computer-assisted theorem](https://github.com/bdolan02/reduced-prion-stability/blob/e46364c92fe9f821801d13ae7f9f0c3e7f7dccf2/uniform-rates/strip/FOURTEENTH.md) since $a=b$ |
| $0<b\le1/14$, $0\le p<1$, $\beta=0$ | Direct entropy and complete-trajectory argument in Section 1 |
| $0<b\le1/14$, $0\le p<1$, $0<\beta\le1/2$ | Sections 1–7, including the new quantitative comparison (6) |

The runner checks algebra and scalar bounds in the new proof. The [one-fourteenth replay](https://github.com/bdolan02/reduced-prion-stability/blob/e46364c92fe9f821801d13ae7f9f0c3e7f7dccf2/uniform-rates/strip/REPLAY.md) is separate. Its six inputs and four result tables were compared with the retained earlier computation, including the table counts. This update did not rerun that full computation.

## Points for scrutiny

1. The maximum of $z$ uses the complete past and $\langle x\rangle\ge1-\beta$. Keeping this factor gives $z\le1.25+.75\beta$. This is used at $h\ge1$ below the diagonal.
2. At $p=0$ the implicit graph is explicit and positive near the whole required range. The product estimate is valid with $\Delta=0$. Division by $C_v$ occurs only for $p<1$ and $\beta>0$.
3. For $u\le v$ $q\le0$ and reversing the integration endpoints contributes a second minus sign. Thus $I=|q|\int_u^v K\,ds$. The coefficient of $T$ in the local lower bound for $U-.035T-I$ is $799/45000$, above $1/100$.
4. For $v<0<u$, keep $C^2\le\beta T$ and the dependence of (13) on $\beta$. After reserving $1/100$, the final comparison is $4(.72)(.69)-1.39^2=.0551>0$.
5. The energy estimate is needed only on the compact positive limit set. It gives no uniform decay rate for all transients. The weights can degenerate as $\beta$ or $1-p$ tends to zero.

Two additional AI agents helped derive separate estimates and checked each other’s branches. A third AI agent who did not help derive the proof reviewed the full argument independently. These checks support a written result for further review. There has been no independent human review or Lean verification of this theorem. The [unrestricted problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open.
