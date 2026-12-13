# A cubic small-exponent bound at every positive rate

13 December 2026 · AI-assisted mathematical argument for review

**Theorem.** In the [autonomous problem](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/NOTE.md) from [Pierre Gabriel (2015)](https://arxiv.org/abs/1406.1807), assume $R_0>1$. For every $a,b>0$, $0\le\beta<1$ and $p\ge0$, the positive endemic equilibrium is Lyapunov stable and attracts every positive solution when
$$
 0<\gamma\le10^{-9} b^3 .
$$
Together with [the fourth-power theorem](POLYNOMIAL.md), this gives the larger of the two widths. The cubic bound improves the fourth-power bound when $0<b<1/100$. Neither constant is intended to be sharp.

Use all notation and preliminary reductions of [the fourth-power proof](POLYNOMIAL.md), including $A=a+b$, $0<a,b\le1$, $0<\gamma<1-p$ and $0<\beta<1$. The proof uses its individual estimates below, with a new bound on the maximum of $z$ because the new hypothesis need not imply the old one.

## 1. The interval for z

We first allow $\gamma\le 10^{-7} b^3$. The initial bounds $X_m\le101$, $S\le102$, $M\le102/b$ in the fourth-power proof hold since $\gamma\le b/100$. If $Z>1+b/4$ at time zero, consider any length $s>0$ with $z\ge1+b/8$ on $[-s,0]$. The derivation of (1) there uses only $z\ge1$ and maximality at zero, so applies to every such $s$. Now keep the negative term of $z'\le\gamma(y-z)$. This yields
$$
 Z-z(-s)\le\gamma\left[(\gamma\log M/b-b/8)s+(M+102)/b\right].
$$
The slope is strictly negative because $\gamma\log M/b\le102\cdot10^{-7} b$. The constant term including its factor $\gamma$ is at most $204\cdot10^{-7}b<b/8$. Thus first contact with $1+b/8$ is impossible at every finite lag. The right side eventually becomes negative, contradicting maximality. This proves $Z\le1+b/4$.

Section 2 of [the previous proof](POLYNOMIAL.md) now applies. We have $x\le16$, $y,z\ge e^{-6/b}/4$ and $|\log(y/z)|\le13/b$. The same graph $X,Y$ exists for every $0<z\le1+b/4$, and the same variables $U,u,\xi,\zeta,n,R,\ell,r,v,E,k$ obey (2)–(4) of that proof. In particular
$$
 E'_{\rm fixed}\le-AR^2/40,\quad
 |\xi|\le5|u|,\quad |\zeta|\le6R/b,\quad
 |r|\le20|\zeta|/b,\quad r_-=\max(0,-r)\le9/b,
 \qquad \ell'=\gamma k(r-v),\quad 1/2\le k\le2.
$$
Here and below “fixed” holds $\ell$ constant. The filter displacement is $v=\ell-\log Y(e^\ell)$ and $r=\log(y/Y)$.

## 2. The case $A\ge\sqrt b$

Improve the excursion estimate. From entry at $y=1/4$ and until $V=S-b/4$ reaches $1+b/2$, $V\ge0$, and for $V\le1$,
$$
 V'\ge a(1-V)+3b/4\ge (A/2)(1-V).
$$
Once $V\ge1$ it stays above one on the excursion. The integral of $(1-V)_+$ is thus at most $2/A$. Also $1-P\le(1-V)_++b/4$ because $x\ge V$ and $D\le1+b/4$. A minimum below $1/4$ occurs within $6/b$ of entry by the preceding proof, whence
$$
 \log(1/(4\min_K y))\le2/A+3/2\le5/A .
$$
As $\sqrt b\log(8/b)\le3$ on $0<b\le1$, we obtain $r_-\le8/\sqrt b$. Repeating the estimates of Section 3 of the fourth-power proof gives
$$
 |r|\le(20/\sqrt b)|\zeta|\le120 R/b^{3/2},\qquad
 |E_\ell|\le300 A R/b^{3/2}.
$$
Indeed, the integral term is now bounded by $b[(9A/(4b))(20/\sqrt b)+7A/(2b)]|\zeta|$. The other two parts are bounded by $(5/4)|u|+(A/16)|n|$. The final square comparison there with $b^{3/2}$ in place of $b^2$ proves strict decrease off equilibrium for $\gamma\le10^{-7}b^3$ in this case.

## 3. The case $A\le\sqrt b$

In the rest of the proof assume $\gamma\le10^{-9}b^3$. We need more damping when $y$ is very small. Introduce
$$
 q=\int_Y^y\frac{D(t,z)}X\,\frac{dt}{t},\qquad
 \varepsilon=10^{-5},\qquad F=E+\varepsilon A b\,n q .
$$
The sign of $q$ is that of $\zeta$. Since $D(t,z)/X\le\max(1,t/Y)$ and $Y>1/2$,
$$
 |q|\le |r|+2|\zeta|\le22|\zeta|/b,\quad
 |q_\ell|\le |q|+|Y_\ell|/Y,\qquad q'_{\rm fixed}=U-D_f .
$$
The middle bound follows from $0\le D_\ell/D,X_\ell/X\le1$. We have $D_f=D(y,z)/X$, $|D_f-1|\le2|\zeta|$ by monotonicity of $D$ and $t/D(t,z)$, and $|n|\le122$ from $x\le16$, $X\le5/4$, $by\le102$, $bY\le2$.

At fixed $\ell$ we have $n'=-a\xi-b\zeta$, so
$$
 b(nq)'_{\rm fixed}
 =-ab\xi q-b^2\zeta q+bn(U-1)-bn(D_f-1).
$$
For $\zeta\ne0$, the first term is at most
$$
 b^2\zeta q/4+25 a^2 |q/\zeta|u^2\le b^2\zeta q/4+550u^2
$$
by the square inequality and $a^2\le b$. It vanishes for $\zeta=0$. For $1/2\le U\le2$ use $|U-1|\le2|u|$ and obtain $b|n(U-1)|\le R^2$. Otherwise $|U-1|\le2u^2$, giving a bound $244R^2$. Finally $b|n(D_f-1)|\le12R^2$. By (2) of the previous proof,
$$
 F'_{\rm fixed}
 \le A\left[-(1/40-806\varepsilon)R^2-\tfrac34\varepsilon b^2\zeta q\right]
 \le -A R^2/80-3\cdot10^{-7}A b^3 q^2. \tag{1}
$$

To restore $\ell$, express the integral part of $E$ as $b(y-Y)-bYq$. The lower endpoint cancels when differentiating. Hence
$$
 |E_\ell|\le(5/4)|u|+(A/16)|n|+b(|Y_\ell|+Y)|q| .
$$
Use $|n_\ell|\le5/4$, $|Y_\ell|/Y\le5A/(2b)$ and $|n|\le122$ in the added term, giving
$$
 |F_\ell|\le2R+3A|q| . \tag{2}
$$
For example the extra cost is at most $\varepsilon A b[(5/4+122)|q|+5 A |n|/(2b)]$.

## 4. A one-sided cubic correction

Use the energy
$$
 \mathcal J=F+A\int_0^\ell [s-\log Y(e^s)]\,ds+
             \frac{32\gamma A}{3}r_-^3 .
$$
Since $r'=P-1-(Y_\ell/Y)\ell'$, the last term has derivative
$$
 -32\gamma A r_-^2(P-1)+32\gamma A r_-^2(Y_\ell/Y)\ell' .
$$
Here $32\gamma r_-^2|Y_\ell|/Y\le |r|$ by $r_-\le9/b$, $A\le1$ and the assumed width. Set $B=2R/A+3|q|$. In units of $\gamma k A$, all terms involving $\ell'$ are at most
$$
 B(|r|+|v|)+2|r||v|+r^2-v^2
 \le12R^2/A^2+27q^2+6r^2-v^2/2 .
$$
Indeed use $B|r|\le(B^2+r^2)/2$ and $(B+2|r|)|v|\le v^2/2+B^2+4r^2$. Thus
$$
 \mathcal J'\le F'_{\rm fixed}
 +\gamma A\left[24R^2/A^2+54q^2+12r^2-v^2/4-32 r_-^2(P-1)\right]. \tag{3}
$$

The last correction is useful precisely where $|r|$ need not be bounded by a fixed multiple of $|q|$.

* When $r\ge0$, $r\le q$ by $D(t,z)\ge X$ on the interval of integration.
* When $r<0$ and $D_f\ge1/2$, $|r|\le2|q|$ by monotonicity. Hence $12r^2-32r_-^2(P-1)\le176q^2$.
* When $r<0$, $D_f<1/2$ and $U\ge3/4$, $P=U/D_f>3/2$ and the same expression is nonpositive.
* Otherwise $U<3/4$, so $u^2>1/12$. The bound $r_-\le9/b$ gives $12r^2-32r_-^2(P-1)\le42768R^2/b^2$.

Using $A\ge b$ yields
$$
 \mathcal J'\le F'_{\rm fixed}
 +\gamma A\left[43000 R^2/b^2+230 q^2-v^2/4\right].
$$
For $\gamma\le10^{-9} b^3$, (1) absorbs both positive terms strictly. The only point of zero drift has $R=v=0$ and hence $x=y=z=1$. A minimum on $K$ gives the equilibrium, and local stability completes the argument. The proof requires no global lower bound on the constructed energy outside the compact limit set. The [exact coefficient check](review/cubic_exact.py) verifies the mixed quadratic form and the positive margins at the stated endpoints.

