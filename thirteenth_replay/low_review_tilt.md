# Check of the added energy term for $D\le x<1$, $y\ge1$

**Result.** For the 63 supplied high-side profiles the corrected energy has strictly negative derivative on this sector of the normalized autonomous system. Both one-sided estimates hold at the interior knots. The proof uses inequalities in the state variables and [a separate rational check](low_review_tilt.py). It does not require a history restriction.

## Definitions and drift

Assume $1/13\le a\le1/12$, $\lambda=a/b>0$, $0<\beta<1$, $0<\gamma<d=1-p\le1$, $x,y,z>0$. Write
$$
 X=1-x,\quad P=x/D,\quad Q=X^2/x,\quad k=1+\lambda X,\quad
 D=1-\beta+\beta y^p z^d,\quad D_1=1-\beta+\beta z^d .
$$
For $t=y^{1/13}\ge1$ the row specifies positive constants $c,M$ and a nonnegative continuous function $\psi(t)$ interpolated linearly on the given knots and extended by zero after the last. Put
$$
 m=\frac{y^\gamma-1}{y-1},\quad r=m/\gamma,\quad
 U=\frac{y^\gamma-1}{\gamma}=r(y-1),\quad
 g=ct\,r/13,\quad J=1+\lambda Xg,\quad
 \chi(X)=\min\{(X/M)^3,1\},\quad q=t\psi'(t)/13 .
$$
Use $m(1)=\gamma$. Concavity of $y^\gamma$ gives $0<r\le1$ and $\ell=-ym'/m\ge0$. The correction is $\mathcal V=\mathcal V_{\rm base}+\gamma\chi\psi$. With $X'=(a/\lambda)(yP-k)$ and $y'/y=P-1$, its additional contribution to $D\mathcal V'/\gamma$ is
$$
 \chi q(x-D)+(a/\lambda)\chi'\psi(xy-kD). \tag{1}
$$

For clarity, the base terms consist of $V_0$ with $DV_0'=X(1-y^\gamma)-R$ and the integral
$$
 \frac1b\int_0^X\frac{s\,m}{(1-s)(1+\lambda s g)}\,ds,\qquad
 R=(1-D/D_1)(1-y^\gamma)+(D/D_1)(1-D_1)(1-z^\gamma).
$$
Here $D_1\le D\le x<1$ and $z\le D_1$. Thus $R/\gamma\ge(1-D)^2$ from the second term, since $(1-z^\gamma)/\gamma\ge1-z$. The derivative of the integrand in $\log y$ has sign equal to that of
$$
 -\ell-\frac{\lambda s g}{1+\lambda s g}(1/13-\ell)
 =-\frac{\ell+\lambda s g/13}{1+\lambda s g}\le0 .
$$
Since $P\ge1$, this derivative contributes a nonpositive term. The moving upper limit contributes $Xr(xy-kD)/(xJ)$ after scaling the derivative by $D/\gamma$.

Set $\Delta=1-D$ and $s=x-D=\Delta-X\ge0$. Using $xy-kD=x(y-1)+s-\lambda XD$ and $Xs/x=X\Delta-DQ$ gives
$$
 \frac{D\mathcal V_{\rm base}'}{\gamma}
 \le-\Delta^2+\frac rJ X\Delta
   -\frac{r(1+\lambda)}J DQ-\frac{\lambda gU}J X^2.
$$
The term $-r(1+\lambda)DQ/J$ is strictly negative. Also $-\Delta^2+(r/J)X\Delta=-\Delta s-(1-r/J)X\Delta\le-Xs-(1-r/J)X^2$. Therefore
$$
 \frac{D\mathcal V_{\rm base}'}{\gamma}
 <-Xs-\left(1-\frac rJ+\frac{\lambda gU}J\right)X^2. \tag{2}
$$

In (1), bound $xy-kD$ by $s+x(y-1)$. Use $\chi\le X/M$, $\chi'\le3X/M^2$, and $a\le1/12$. For $X\le M$ use also $\chi'=3X^2/M^3$ on the increasing branch. For $X>M$ the derivative of $\chi$ vanishes. Thus (1) is at most
$$
 Xs\left(\frac{q_+}{M}+\frac{\psi}{4\lambda M^2}\right)
 +\mathbf1_{\{X\le M\}}X^2\frac{\psi(y-1)(1-X)}{4\lambda M^3}.
$$
At $X=M$ the same upper bound holds for either one-sided derivative. By (2) it suffices that
$$
 \frac{q_+}{M}+\frac{\psi}{4\lambda M^2}\le1,\qquad
 \frac{\psi(y-1)(1-X)}{4\lambda M^3}\le1-\frac rJ+\frac{\lambda gU}J . \tag{3}
$$
The second estimate for $X>M$ may be omitted since $1-r/J+\lambda gU/J\ge0$. Where $\psi$ and $q$ both vanish, the conclusion already follows.

## Rational segment test

Take an active segment $[l,T]$, meaning that at least one endpoint value of $\psi$ is positive. Let $\psi_*$ be the larger endpoint value, $\alpha$ the lower exponent bound and $L>0$ the lower ratio bound. Every row with lower ratio bound zero has identically zero correction. The first left side in (3) is at most
$$
 A=\frac{T(\psi')_+}{13M}+\frac{\psi_*}{4LM^2}.
$$
For $y>1$ write $H=(y-1)/U$, so $1/g=13H/(ct)$. Multiplying the second estimate of (3) by $J$, discarding the nonnegative terms $1-r$ and $\lambda Xg$ on its right, and dividing by $\lambda gU>0$ gives the sufficient test
$$
 \frac{\psi H}{4M^3\lambda}(1-X)\left(\frac{13H}{ct\lambda}+X\right)\le1.
$$
At $y=1$ the original second left side is zero. To bound $H$, use
$$
 U\ge\log y\,(1+\alpha\log y/2),\qquad
 \frac{y-1}{\log y}=\int_0^1 y^v\,dv ,
$$
so the latter quotient increases. With $\log t\ge2(t-1)/(t+1)$ we obtain
$$
 H\le H_*=\frac{(T^{13}-1)(T+1)}
 {26(T-1)\bigl(1+13\alpha(l-1)/(l+1)\bigr)} .
$$
As $0\le X(1-X)\le1/4$, the second test follows if
$$
 B=\frac{\psi_*H_*}{4M^3L}
    \left(\frac{13H_*}{clL}+\frac14\right)\le1.
$$
The tests are independent of the instantaneous state and use only rational operations on each row. They cover both sides of every join and the constant continuation. The corrected energy is locally Lipschitz. At a knot the corresponding coordinate has derivative zero almost everywhere on its level set.

## Reproduction and result

Run `python3 -I -B low_review_tilt.py ../high_rows.txt` with the supplied high-side table. The program checks parameter coverage, the zero endpoints, the sign and support of the correction and the bounds $A,B<1$ on all active segments. In the integer input, the first two columns are endpoints of $1000\gamma$, the next two are endpoints of $\lambda$ with zero for an infinite upper endpoint, the next two are $10000c,10000M$, and the remaining columns are $10000\psi(1+i/100)$ from $i=0$.

The primary tilt check splits $0\le X\le M$ into twelve panels per active segment, keeping the term $1-r/J$ in (3). Its upper bound for $r$ uses that $(y^\gamma-1)/\gamma$ increases in $\gamma$. On the active rows $\gamma\le1/4$, so
$$
 r\le\frac4{1+t^{13/4}+t^{13/2}+t^{39/4}}
 \le\frac4{1+t^3+t^6+t^9}.
$$
On $[l,T]$ use $g\ge cl\log(T)/(T^{13}-1)$ because $\log(t)/(t^{13}-1)$ decreases. Both $(1-r/J)$ and $\lambda g/(1+\lambda Xg)$ increase in $\lambda g$. The first increases and the second decreases in $X$, giving the two panel endpoints. Retaining three terms of the atanh expansion gives the lower logarithms used by that implementation. I checked the bounds and ran the primary test on the same 866 active segments, giving 10,392 successful panels.

The [output](low_review_tilt.txt) reports 1,331 segments in 63 profiles. The 866 active segments satisfy $A<0.666426$ and $B<0.877798$. The largest upper bounds occur at row 5, segment 15 and row 31, segment 39 respectively, with both indices starting at zero. The other 465 segments have identically zero correction. This verifies the strict sign including $D=x$, since the negative term in (2) was strict before either test.
