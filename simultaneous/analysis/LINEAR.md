# A proportional bound for every ratio up to one

13 December 2026 · [bdolan02](https://github.com/bdolan02) with OpenAI Codex (GPT-6) · Written proof for review

**Theorem.** In the positive autonomous limiting equations of [Pierre Gabriel (2015), equations (13)–(18)](https://arxiv.org/abs/1406.1807), assume $R_0>1$. Use the [normalization and hypotheses](ALL.md) of the all-saturation proof. The endemic equilibrium is Lyapunov stable and attracts every positive solution whenever
$$
 \boxed{0<a\le b,\qquad 0<\gamma\le a/200,\qquad p\ge0,\qquad 0\le\beta<1.}
$$
In particular $a=b$ and $\gamma=b/200$ are included for every $b>0$. This strengthens the width $a^2/(200b)$ in [ALL](ALL.md), especially for small $a/b$.

Use the same previous results as in ALL for $a\ge1/14$, $\beta=0$ or $p\ge1$. In particular the large-$a$ portion uses the earlier computer-assisted theorem. For the analytical part assume $0<a\le1/14$, $0<\beta<1$, $0\le p<1$. We cite equation numbers from ALL. Finite decimals below are exact rationals.

## 1. Retaining a weight when the rates separate

Set $\lambda=a/b\in(0,1]$, $c=\gamma/b\le\lambda/200$, $h=.0051$. All state bounds in (1) still hold. Indeed the maximum-$z$ argument uses
$$
 \lambda\gamma\log(2/a)\le .00125,\quad
 c(3+1/\lambda)\le .02 .
$$
Hence the same excursion argument gives $-.5\le au,av\le .25$. In (2) we have $|\gamma(s-v)|\le.75/200$ and therefore
$$
 .99\le M_s\le1.01,\qquad c e^{\gamma(s-v)}\le h\lambda,\qquad
 |q_s|\le h\lambda|s-v| .
$$
At the proposed maximum of $D$ in Section 1 the contradiction still uses $pu(1-P)\le h a u^2$. The reference graph, its derivatives and (3) are unchanged.

Put $\eta=(5+3\lambda)/8$. In the diagonal condition (4) replace only the last term by
$$
 \frac{m\lambda\eta}{2c}D_0 C .
$$
This adds a function of $v$ alone to the potential $W$. It leaves $F$ and $K$ unchanged, and replaces the diagonal term of (5) by $-m\lambda\eta D_0 Cq/(2c)$. Write $U=\lambda D_0 L$ as before and **use $V_1=\lambda D_0 T$**. We estimate the scalar terms according to the signs of the two logarithms. This lets us retain a positive multiple of $V_1$ even as $\lambda$ decreases to zero.

## 2. Terms outside the integral

Combine the linear part of $mGA$ with the new diagonal term to obtain
$$
 \frac{m\lambda D_0}{2}\left[L+\eta M_u T+(\lambda-\eta M_u)Cu\right].
 \tag{12}
$$
Here $Cu$ means the product of $C$ and $u$. Because $\eta\ge\lambda$ and $5/8\le\eta\le1$,
$$
 \eta M_u\ge .61875,\qquad -.01\le\eta M_u-\lambda\le .63125 .
$$
The upper bound uses $1.01\eta-\lambda= .63125-.62125\lambda$.

* **Opposite signs, $uv<0$.** Then $Cu<0$. Applying $|Cu|\le2L+T$ from Section 4, (12) is at least
$$
 \frac{13}{28}(.98U+.60875V_1)\ge .45U+.28V_1 .
$$
* **Same signs or a zero, $uv\ge0$.** We have $0\le Cu\le L+.26T$. For $u,v\ge0$ this follows from $Cu\le u^2+C^2/4$, $u^2\le L$ and $C^2\le1.03T$. For $u\le v\le0$ use $|C|\le1-z\le1-y$. For $v<u\le0$ put $t=u/v\in[0,1)$. Concavity of $1-e^{-s}$ for $s\ge0$ gives $1-y\ge t(1-z)\ge t|C|$. Thus $Cu-L\le t(1-t)T\le T/4$. Consequently (12) is at least
$$
 \frac{13}{28}\left[(1-.63125)U+(.61875-.26\cdot.63125)V_1\right]
 \ge .17U+.21 V_1 .
$$
In this second case the nonlinear term $m\lambda EG/2$ costs only $.25\Delta G/b$. For $u,v\ge0$ it is nonnegative. For $u,v\le0$ use $d\le d_0\le d_*$ and $E\le|u|(d_0-d)\le|u||\Delta|$, with $a|u|\le.5$.

In the first case keep the full cost $.25U+.25\Delta G/b$. For both cases (6) holds as written. In (7) the prefactor $a h^2\lambda^4/8$ becomes $a h^2\lambda^2/8$, which suffices since $\lambda^2\le\lambda$. Also $b|q|\le .75h<.005$. Combining these bounds gives a lower bound before the integral of
$$
 \lambda r^2/(2b)+.92G^2+
 \begin{cases}
 .12 U+.28 V_1,& uv<0,\\
 .094 U+.21 V_1,& uv\ge0.
 \end{cases} \tag{13}
$$

## 3. Integral and convergence

Use $h\lambda$ in place of $h\lambda^2$ for each factor coming from $c$ or $q_s$. In particular $D_s c e^{\gamma(s-v)}\le2.1 h$ remains valid. The three integral estimates proceed as follows.

* For $u<v$ the bound from Section 5 is $1.1h(3U+2.1\cdot3V_1)\le.04(U+V_1)$.
* For $u>v$ and $y\le3$, (9) uses $14 h\lambda$ in its second term. When $uv<0$, apply (10) as written. For $uv\ge0$, the first two cases of its proof give the stronger bound $\rho d_0 (u-v)(y-z)\le D_0(L+2T)$. The respective costs, using the cubic estimate in Section 6 and $\lambda^2\le\lambda$, are at most
$$
 \begin{aligned}
 5h(2U+10V_1)+28h^2(1.2U+2V_1)&\le .053U+.26 V_1,\qquad uv<0,\\
 5h(U+2V_1)+28h^2(1.2U+2V_1)&\le .027U+.053 V_1,\qquad uv\ge0 .
 \end{aligned}
$$
* For $u>v$ and $y>3$, the first two costs are still bounded by $.097G^2$ and $.010G^2$ using $h\lambda\le .0051$ and $a(u-v)\le.75$. In (11) replace $\lambda^4$ by $\lambda^2$. The term involving $T$ is covered by $\alpha\lambda^2T\le V_1$. All other parts use $\lambda^2\le1$, giving the same total bound $.12G^2+.001V_1$.

The integral vanishes at $u=v$. Subtraction from (13) gives throughout the compact positive limit set
$$
 \boxed{-\mathcal E'/b\ge \lambda r^2/(2b)+.80G^2+.05U+.02V_1 .}
$$
As in Section 7, a minimum on the limit set must therefore be the equilibrium. Local asymptotic stability gives convergence of the original forward solution. No uniform rate of attraction is asserted. This is a sufficient condition for the autonomous equations. The unrestricted question remains open.

[Exact arithmetic for the new estimates](linear.py) · [Output](linear.txt) · [Underlying energy checks](../review/all_exact.py)
