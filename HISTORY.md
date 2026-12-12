# A history bound for two filters with equal rates

**Theorem.** For the [positive autonomous equations](NOTE.md) with $R_0>1$, assume

$$
 a=\delta/\mu=\gamma=1/10,\qquad p=0,\qquad
 \beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)=1/2,\qquad
 1/100\le b=Q_\ast/V_\ast\le1/10 .
$$

The endemic equilibrium is Lyapunov stable and attracts every positive solution. This is a computer-assisted written proof. The [rational checker](history.py) proves bounds on whole rectangles. The differential argument has no Lean verification.

This range starts above the $b\le1/1000$ region in [the excursion proof](BARRIER.md) and meets the [all-exponent result at $b=1/10$](ROOTS.md). The [extension to all positive coupling strengths](BRIDGE.md) covers the intervening interval and also connects the upper endpoint to the logarithmic estimate. The method adapts the [earlier kinetic energy](KINETIC.md). The additional step bounds the delayed average by the current ratio $f/y$. This gives a lower bound on the dissipation when the instantaneous and delayed quantities are far apart.

## 1. Coordinates on complete histories

Write $\alpha=1-\beta=1/2$, $D=b/a$, $\sigma=1+D$, $\ell=(1-a)D$ and $T=\sigma/\alpha=R_0$. Thus $1/10\le D\le1$ and $11/5\le T\le4$. Here $D$ is a constant. Denote the saturation denominator by $D_z=\alpha+\beta z$. With normalized time $u$ the equations are

$$
 \dot x=a\sigma-ax-byP,\qquad
 P=x/D_z,\qquad (\log y)^{\cdot}=h=P-1,\qquad
 (\log z)^{\cdot}=j=(y/z)^a-1 .
$$

It suffices to find the equilibrium in the compact positive omega-limit set of any forward solution. The [positive orbit and cubic estimates](FILTERS.md) give compactness, complete trajectories through its points and local exponential stability. Work on this set. Define $f=(\sigma-x-by)/\ell$. Then $\dot f=a(y-f)$. On a complete trajectory $f$ and $z^a$ are the averages of $y$ and $y^a$ with the same exponential probability kernel. Thus $0<z\le f$ by concavity.

Set

$$
 t=\log(f/y),\quad q=\log(z/f),\quad Q=-q\ge0,\quad
 U=e^{-t},\quad A=a(U-1),\quad \Delta=j-A .
$$

Then $j=e^{a(Q-t)}-1$, $\dot t=A-h$ and $\dot q=\Delta$. At the maximum of $U$ its logarithmic derivative $h-A$ is zero. Since $x\le\sigma$, $U\le1+(T-1)/a\le31$ and $t>-3.5$.

## 2. Using the shared history

From [the divided-difference energy proof](DIFFERENCE.md), $y\le M$ where

$$
 M=\frac{D+\beta}{b+\ell a/(a+T-1)+\beta T^{-10}}.
$$

For any parameter band $l\le D\le u_1$ in the checker we have

$$
 DM\le m_*=\frac{u_1+1/2}{a+.09/(a+1+2u_1)} .
$$

At the minimum of $x$ the equation gives $x\ge \sigma/(1+2DM)$. At the maximum of $f$ we have $y=f$, hence $x=\sigma-D f$. Therefore $f\le(\sigma/D)2m_* /(1+2m_*)$.

For $t\ge0$ put $X=-A=a(1-e^{-t})$ and define

$$
 I(t)=\int_0^t\frac{X(s)}{1-X(s)}\,ds
     =-t+\frac1{1-a}\log((1-a)e^t+a).
$$

Extend $I$ by zero for $t<0$. On $t>0$,

$$
 \frac{d}{du}(\log f+I(t))
 =-X+\frac X{1-X}(1-X-P)=-\frac{XP}{1-X}<0 .
$$

Consequently this function attains its maximum on the limit set at $t\le0$. Since $(10/9)^{10/9}<9/8$, for $t\ge0$ we obtain

$$
 f\le\frac{\sigma}{D}F,\qquad F=\frac98\frac{2m_*}{1+2m_*}e^{-t/9},\qquad
 P\ge P_-:=\frac{\sigma[1-(.9+.1U)F]}{1/2+(\sigma/D)e^{-Q}F/2}. \tag{1}
$$

Indeed $P=[\sigma-(\ell+bU)f]/[\alpha+\beta e^{-Q}f]$ decreases in $f$. Only when $P_->1$ will we use the lower bound $(P_--1)^2/P_-$ for $h^2/P$.

## 3. Kinetic energy and its correction

Use the [kinetic coordinates](KINETIC.md#2-kinetic-term) with common weight one. Set

$$
 r=\frac{T\beta}{\ell}e^{-Q},\quad \lambda_r=\frac1{1+r},\quad
 d=\frac1{1+\lambda_r U/9},\quad N=\frac{\lambda_r r}{\sigma},\quad
 m=\frac{\lambda_r d}{\alpha},\quad n=Nd,\quad c=am(1+U/9).
$$

Here $\lambda_r$ is a weight, unrelated to the original production rate. Write

$$
 W(P)=-\frac{\log P}{\sigma}
 -\frac{\sigma-\alpha}{\alpha\sigma}
   \log\frac{\sigma-\alpha P}{\sigma-\alpha}.
$$

Since $0<P<T$, this function is well defined and $W_P=h/[P(\sigma-\alpha P)]$. Differentiate $D_zP+by+\ell f=\sigma$ to obtain $D_z\dot P=-byh-\ell f A-\beta zPj$. With $C=(\sigma-\alpha P)D_z/y$ one has $m=\ell f/(yC)$, $n=\beta z/(yC)$, $c=b/C-mA$. Hence

$$
 \dot W=-c h^2/P-h(m A+n j).
$$

Choose $\chi=.72$ on $2.5\le Q\le4.7$ for $D\le1/5$, or $\chi=.50$ on $1.5\le Q\le4.7$ for $D\ge1/5$, and zero off the chosen band. Either choice works at $D=1/5$. Write $j_0=e^{aQ}-1$. Define a potential by $H(0,0)=0$ and

$$
 H_q(0,q)=-n(0,q)j(0,q)+N\chi j_0,\qquad
 H_t=-(mA+n j).
$$

Use the first formula as a piecewise integration density in $q$, then integrate the second in $t$. No derivative at a switch is needed. Off the switching levels, $m_q=-\sigma mn$, $n_t-n_q=-\alpha mn$ and $j_t=j_q$, so

$$
 H_q=-nj+N G,\qquad G=\chi j_0+\lambda_r\int_0^t d(s)^2(TA(s)-j(s))\,ds. \tag{2}
$$

Here $Q$ is held fixed and the $G$ of the earlier kinetic proof has been divided by $N$. Thus with $w=T/r=1.8D e^Q$ we have

$$
 -\frac{1}{N}\frac{d}{du}(W+H)
 = a w d(1+U/9)h^2/P + d(wA^2+j^2)-\Delta G . \tag{3}
$$

The potential is locally Lipschitz. At the switching levels $\dot q=0$ almost everywhere on their time preimages, so the same identity holds almost everywhere along the trajectory. The checker includes both adjacent values at each switch.

## 4. Bounds used in the certificate

All integrals here keep $Q$ fixed.

**Negative $t$.** Put $v=-t>0$. We have $j,A>0$. If $\Delta\le0$, then $NG\ge-mA$ because $G(0)=\chi j_0\ge0$ and

$$
 (mA)_v=m(a+dA)\ge N\lambda_r d^2(TA-j)=-N G_v .
$$

Indeed $N\lambda_r d^2 T=\lambda_r r m d\le m d$. Thus the last two terms in (3) are at least $(m A j+n j^2)/N>0$. If $\Delta>0$, (2) gives $G\le\chi j_0+\lambda_r vj$, by monotonicity in $v$. This upper bound alone suffices in the rectangles.

**Nonnegative $t$.** Let

$$
 J=\int_0^t(TA-j)\,ds=aT(1-U-t)-10e^{aQ}(1-e^{-at})+t .
$$

If $\Delta\ge0$, it is nonnegative throughout $[0,t]$ because $\Delta_t=a(e^{-t}-e^{a(Q-t)})\le0$. Thus $TA-j\le0$ there. As $d$ increases in $t$,

$$
 G\le\chi j_0+\lambda_r J/(1+\lambda_r/9)^2 .
$$

When $\chi=0$ this proves the sign directly, except at $t=Q=0$.

If $\Delta<0$, use

$$
 G\ge\chi j_0+\lambda_r
 \left[J-\frac{\lambda_r}{45}\min(e^{-Q},t^2/2)+g\right], \tag{4}
$$

where one can take $g=0$ everywhere, or $g=\lambda_r(e^{a(Q-1)}-1)/10$ when $Q,t\ge1$. Indeed $1-d(s)^2\le2\lambda_r e^{-s}/9$ and $(TA-j)_+\le a(s-Q)_+$. The integral of $e^{-s}(s-Q)_+$ over $[0,t]$ is bounded by both $e^{-Q}$ and $t^2/2$. For the gain on $[0,1]$, $j(s)-TA(s)\ge e^{a(Q-1)}-1$. Also $1-(1+x)^{-2}\ge(3/2)x$ for $0\le x\le1/9$. Integrating this with $x=\lambda_r e^{-s}/9$ and using $1-e^{-1}>3/5$ gives the stated gain.

## 5. Outside the rectangles

It remains to prove strict positivity of (3) unless $t=Q=0$. The following bounds account for all unbounded and near-zero pieces.

- For $0<v\le.1$, $\Delta>0$, we have $d>.89$, $\Delta\le j$, $j_0\le j$ and $G\le(.72+.1)j$. For $v\ge.1$, $Q\ge15$, $\Delta>0$, use $d>1/5$, $A\ge.1v$, $w\ge.18e^Q$ and $\chi=0$. Thus $dwA^2\ge.00036 e^Q v^2> v e^{.2Q+.7}\ge\Delta G$ since $v<3.5$ and $e^{12}>100000$.
- For $0\le t\le.2$ and $\Delta<0$, $Q<t$ and $0<-\Delta\le.1t$. On $[0,t]$, $|A(s)|\le .1t$, $j(s)\le .11t$, so $G\ge-.51\lambda_r t^2$. We have $|A(t)|\ge .1t/1.2$, $d\ge.9$ and $w\ge2.2\lambda_r$. Hence $dw A^2>.051\lambda_r t^3\ge\Delta G$.
- For $t\ge0$, $Q\ge15$ and $\Delta<0$ we have $t>Q$, $|A|>.09$ and $-\Delta<1$. The integrand in (2) is nonnegative after $Q+6$ since $1-e^{-.6}>.4$. Integrating the negative part up to that point using $j(s)_+\le .1(Q-s)_+ e^{.1Q}$ gives $G\ge-.4(Q+6)-.05 Q^2 e^{.1Q}$. The magnitude of this lower bound is less than $.9\cdot.18 e^Q(.09)^2\le dw A^2$. Divide by $e^Q$ and check at $15$, after which both terms decrease.
- For $0\le Q\le15$ and $t\ge80$, we have $j\le e^{-6.5}-1<-.1\le A$, so $\Delta<0$. Also $J\ge .6t-10 e^{1.5}>3$. Thus (4) gives $G>0$.

At $t=Q=0$ the first term of (3) is strictly positive unless $h=0$. In that case $y=f=z$, $x=D_z$ and the affine identity for $x$ gives $x=y=z=1$.

## 6. Finite certificate and conclusion

Run `python3 -I -B history.py` in this directory. The [output](history.txt) records 58,849 accepted rectangles over 19 closed bands covering $1/10\le D\le1$. Within each band the code splits $0\le Q\le15$ at the two switches. It covers $-3.5\le t\le-.1$ and either $0\le t\le80$ for positive $\chi$ or $.2\le t\le80$ for zero $\chi$. All omitted pieces have been treated above.

The code uses the outward integer arithmetic of [the earlier checker](kinetic.py), with denominator $10^{18}$. For nonnegative arguments up to 128 it divides by 128, encloses the exponential through degree 21 with error at most $3/22!<10^{-18}$, then squares seven times. Negative arguments use reciprocals. Every denominator interval is checked positive. The bound in (1) uses $F$ from the upper end of the band, enclosing the remaining factors separately. The code calls the factor $r e^Q=10(1+1/D)/9$ `kernel`. The other band constants enclose $w e^{-Q}$, $aT$ and $\sigma$.

For negative $t$ only the positive part of $\Delta$ needs the interval test. For nonnegative $t$ the two possible signs are tested separately using the appropriate bounds on $G$. The first term in (3) is omitted whenever the simpler sign bound suffices. For $\Delta<0$ the code also uses (1) if its entire lower enclosure exceeds one. Any inconclusive box is split into two closed halves. The depth limit causes an error if reached without proof. These are bounds over continuous ranges, independent of any numerical trajectory.

By (3), $W+H$ is nonincreasing along every orbit in the limit set. At a minimum on the set the forward orbit has constant energy. Away from the equilibrium the derivative is strictly negative almost everywhere, which by absolute continuity excludes any such time interval. Thus the equilibrium belongs to the limit set. Its local stability gives convergence of the original forward solution. This conclusion applies only to the autonomous moment equations.
