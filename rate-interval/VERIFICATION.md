# Checking the rate interval theorem

The [written proof](PROOF.md) concerns the autonomous limit of [Gabriel’s moment equations](https://arxiv.org/abs/1406.1807) for $R_0>1$. It covers $b>0$, $3/4\le\ell=a/b\le5/4$, $0\le\beta\le1/2$, every $p\ge0$ and $0<\gamma\le b/4$. Under the other hypotheses, $\beta\in[0,1/2]$ is equivalent to $1+1/\ell\le R_0\le2(1+1/\ell)$ **at each ratio**. Taking the union of the numerical $R_0$ intervals and forgetting the dependence on $\ell$ would overstate the theorem.

## Reproduction

Run in this directory using Python 3 with assertions enabled. The second command checks the SHA-256 manifest with shasum.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

[verify.py](verify.py) runs two calculations using only the Python standard library and compares their output byte for byte. See [replay.txt](replay.txt).

* [identities.py](identities.py) checks 29 equalities over rational polynomials with $\ell$ and $b$ independent and $a=\ell b$. It checks the characteristic polynomial, the zero-saturation entropy, the graph derivatives, the auxiliary maximum argument, the signed kernel and the shift of the energy. In the full derivative calculation it compares $-bD\mathcal E'$ computed directly with $b^2D$ times the right side of (5). In this program $Q=q/c$ and $I$ represents the integral of $K$ before multiplying by $q$. The calculus rules are supplied as inputs. See [identities.txt](identities.txt).
* [bounds.py](bounds.py) checks the scalar arithmetic with exact fractions. For each positive exponential argument $t$ used in the comparison it sums the Taylor series through degree 14 and bounds the tail by the degree-15 term divided by $1-t/16$. The [output](bounds.txt) includes the endpoint margins for the two bounds on $Z$, the mixed terms, the two integral orientations and the final squares after reserving $1/100$.

## Coverage and dependencies

| Range under the theorem hypotheses | Argument |
|---|---|
| $p\ge1$ | [Earlier entropy proof, Sections 2 and 5](https://github.com/bdolan02/reduced-prion-stability/blob/4efb91e75aabadaf840162c44002ff32c6c94a29/NOTE.md) |
| $a\ge1/14$ | [Earlier computer-assisted theorem](https://github.com/bdolan02/reduced-prion-stability/blob/4efb91e75aabadaf840162c44002ff32c6c94a29/uniform-rates/strip/FOURTEENTH.md) at every positive coupling |
| $0<a\le1/14$, $0\le p<1$, $\beta=0$ | Entropy and compact limit set in Section 1 |
| $0<a\le1/14$, $0\le p<1$, $0<\beta\le1/2$ | New argument in Sections 1–7 |

The runner checks the new algebra and scalar bounds. The proofs of the reductions to endpoints, integral estimates and statements about trajectories are written arguments. The earlier [one-fourteenth replay](https://github.com/bdolan02/reduced-prion-stability/blob/4efb91e75aabadaf840162c44002ff32c6c94a29/uniform-rates/strip/REPLAY.md) is separate. Its six inputs and four output tables, including the counts, matched the retained earlier computation. This update did not rebuild that older certificate.

## Points for scrutiny

1. The bound $Z\le1.25+\beta$ keeps the weak-saturation dependence. For (3) use $g(u)=1+\beta\max(pu,-1)$ only on $z\ge1$. At $z=1$ the positive part of the primitive costs at most $.25+.43\beta p$ after multiplication by $a$. The lower bounds on the left side of the barrier inequality exceed the two thresholds by $.0034$ and $.01575$ respectively.
2. The cases $p=0$ and $u=v$ require no division by $p$ or $u-v$. All divisions by $C_v$ occur with $\beta>0$ and $p<1$. For $h\le1$ the estimate for $W_s-1$ uses $C\le d_*/3$.
3. In the reversed integral the negative sign of $q$ cancels the reversal of the endpoints. In the tail the factor $C_v$ cancels when the triangle is integrated, even when the derivative is arbitrarily small. For $v>0$ and small $p$, (10) uses $18769/114240<.165$.
4. In the forward integral keep the unsplit kernel for $s<0$. At the two left endpoints of the final comparison the gaps after the reserve are $63701/1125000$ and $506231/2000000$. The split at $\ell=1$ includes equality in the first subinterval.
5. The energy argument is on the compact positive limit set. The reserve gives no common decay time across this family. In particular $T$ can degenerate as $\beta$ or $1-p$ goes to zero.

Two AI agents helped derive estimates for opposite orientations and checked one another’s branches. A third AI agent who did not derive this argument reviewed the full proof independently. These checks support a written result for further review. There has been no independent human review or Lean verification of this theorem. The [unrestricted problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open.
