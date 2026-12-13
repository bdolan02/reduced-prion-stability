# Checking the equal-rate theorem through $\gamma=b/2$

The [proof](PROOF.md) treats the autonomous limit of [Gabriel's system](https://doi.org/10.3934/mbe.2015.12.789) with $R_0>1$, $a=b>0$, $p=0$, $0\le\beta\le1/2$ and $0<\gamma\le b/2$. This is a written proof with exact supporting calculations. It has no Lean formalization. It includes the complementary rates in Section 6 and does not depend on the earlier computer-assisted $a\ge1/14$ theorem.

## Reproduction

Run with Python 3 and assertions enabled. The calculation uses the standard library. In this directory the commands are

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS
~~~

[verify.py](verify.py) reruns the algebra and coefficient tests and compares the two outputs byte for byte with the retained files. See [replay.txt](replay.txt).

* [identities.py](identities.py) checks [40 identities](identities.txt) by sparse polynomial expansion over the rationals. The differentiation rules for logarithms, exponentials and reciprocals are supplied explicitly. In the energy calculation $Q=q/c$, $j=1/w$ and the code's $I$ is the integral of $K$ before multiplication by $q$. The script computes $-bD\mathcal E'$ from the unsimplified energy derivative. It keeps the logarithmic coefficient independent of the saturation parameter. It also tests the complementary energies and the linear filter.
* [bounds.py](bounds.py) checks [55 endpoint comparisons](bounds.txt) and exponential enclosures. For $0\le t<16$ it bounds $e^t$ below by the degree-14 Taylor polynomial and above by adding $t^{15}/(15!(1-t/16))$. For example, $\log(7/3)>.841$ suffices for $g(1)<.37$. The final line checks the parameter conversion for the separate counterexample below.

The proof supplies the calculus, reduction to endpoint comparisons, trajectory bounds, orientation of integrals and convergence argument. The scripts do not check those logical steps.

## Where strictness matters

1. The maximum argument uses a complete trajectory in the compact limit set. Keeping $S\ge b\max z$ at the maximum of $z$ is what extends the estimate to $b=3/20$.
2. For $u\le v$ the orientation gives $I=|q|\int_u^v K\,ds$. Equation (8) keeps a term of order $c$ even as $c\downarrow0$. At $v>0$ the triangular bound costs less than $.302C|q|/c$ for $u<v$. The diagonal supplies $C|q|/(3c)$.
3. For $u>v$ and $v<0$, separating the $2d$ and $\alpha$ parts of $D+d$ leaves a cost at most $.282(-C)q/c$ on the reference graph. The diagonal supplies $(-C)q/(3c)$. Thus the dissipation is strictly positive even at $G=0$ away from $v=0$ in both orientations. This argument uses $\beta>0$. Section 1 treats $\beta=0$ directly.
4. At $b=3/20$ both arguments apply. At $b=1$ use the bounded linear filter. In Section 6.1 the join at $x=1$ is continuously differentiable since the value and first derivative of $\mathcal L(x)$ vanish there.

One AI reviewer independently derived the estimates. A second AI reviewer who had no role in their derivation examined all six sections, checked 12 polynomial identities and 33 rational bounds independently, and found no defect. The proof then clarified the notation and the domain of $q_s$. Independent human review remains outstanding.

## What the periodic orbit changes

[Taprooted](https://github.com/Taprooted) supplied the [proposed statement in PR 386](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/386) and [proof in PR 453](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The proof gives a nonconstant positive periodic solution. It refutes global attraction over the unrestricted parameter range. The credit for that construction and proof belongs to Taprooted.

For the parameters $(\lambda,\tau,\delta,\mu,\omega,M_p,\gamma,p)=(1,1/8192,1/16384,1,512,1,1/640,0)$ one has $R_0=2$, $Q_\ast=1/514$ and $V_\ast=4202496/257$. In the notation of our theorem this gives

$$
 a=\frac1{16384},\qquad b=\frac1{8404992},\qquad
 \beta=\frac{256}{513},\qquad \frac ab=513,\qquad
 \frac{\gamma}{b}=\frac{65664}{5}.
$$

Although $p=0$ and $\beta<1/2$, both rate restrictions fail. The counterexample and the theorem are consistent.

We reproduced the [submitted proof](https://github.com/Taprooted/left-to-solve-biology/blob/e2fc29dfea55206ed4139745317676f892623c62/proofs/prion-general-incidence-global-stability.lean) against the [proposed statement](https://github.com/Taprooted/left-to-solve-biology/blob/79a2fab93e832ae1dfec05181f8487751d7c5b83/Statements/prion-general-incidence-global-stability.lean) locally with Lean 4.33.1, Mathlib at 0df444a360eaa60ab8c11dca51a86af692955474 and the [unchanged biology checker](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/a84d25c5621c4f1c416613194da4408ccc15bc2b/tools/guard.py). In a separate checkout at that checker revision, place each of the two linked files at its original path. After preparing the pinned dependencies, run

~~~sh
id=prion-general-incidence-global-stability
python3 -I -B tools/guard.py "Statements/$id.lean"
mkdir -p .lake/build/lib/lean/Statements
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false -o ".lake/build/lib/lean/Statements/$id.olean" "Statements/$id.lean"
python3 -I -B tools/guard.py "proofs/$id.lean"
~~~

The proposal has the expected placeholder in the statement file. The checker accepted the proof of the exact disjunction with only propext, Classical.choice and Quot.sound. A separate local audit of the same proof also checked the types and axiom lists of **periodic_witness** and **gas_branch_false**, and derived admissibility together with existence at the explicit parameters using only those three axioms. The replay verifies existence of the orbit and failure of global attraction over the full range. We make no formal claim here about the numerical period, uniqueness or the basin of attraction.

Both upstream proposals were open at the 13 December 2026 check. Local reproduction is distinct from the project's review of the statement, merger and credit decisions.
