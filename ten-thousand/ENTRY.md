# A lower bound on the maximum for $1/10000\le\gamma\le71/320000$

We prove the necessary lower bound used in [EXTENSION.md](EXTENSION.md). This adapts the [earlier proof](../lower-extension/ENTRY.md), based on the [original attracting neighborhoods](../first-loss/TRAP.md). Here we allow a smaller maximum, shrink the box and increase the weight of the last energy term. The constants and inequalities below hold throughout the new closed interval.

Use the **normalized** coordinates in this note,
$$
 x=V/V_*,\qquad y=e^u=W^{1/\gamma}Q/Q_*,\qquad z=e^v=Q/Q_*,
 \qquad D=\alpha+\beta z.
$$
Here $V_*=4202496/257$, $Q_*=1/514$. Put
$$
 a=1/16384,\quad b=1/8404992,\quad \alpha=257/513,\quad\beta=256/513,
 \quad X=2\alpha,\quad B=b/\beta,\quad A=a+B .
$$
With the original forward time the equations give
$$
 x'=a+b-ax-b yx/D,\quad u'=-q,\quad v'=f,
 \quad q=1-x/D,\quad j=u-v,\quad f=e^{\gamma j}-1.
$$

**Claim.** On any nonempty compact invariant set of positive states disjoint from equilibrium, $\max y>35$ for the entire closed interval $[g,h]=[1/10000,71/320000]$. As $y=257\exp(x_{\rm chart})$, this gives $\max x_{\rm chart}>-2$.

## 1. Neighborhood and estimates

Take
$$
 l=.87,\qquad P=.065,\qquad J=4.39,\qquad r=34,\qquad L=8.2829,\qquad J_0=3.7.
$$
Work in $l\le x\le X$, $|q|\le P$, $|j|\le J$. Put $\rho=x-\alpha$, $R=l-\alpha$, $s=\log(\rho/\beta)$, $\theta=A(x-1)/\rho$ and $\eta=\gamma/4$. We have $R>\alpha P$ and $e^v=(\rho+\alpha q)/(\beta(1-q))$, so this box is compact in the positive region. Write
$$
 d_0=\theta+B(e^j-1),\qquad U=B\alpha e^j/\rho,\qquad d=d_0+Uq.
$$
Then $x'=-\rho d$, $s'=-d$, $\theta'=-(A-\theta)d$ and $j'=-q-f$. At $x=l$ we have $x'>0$ by $A(1-l)>B[(R+\alpha P)e^J-R]$. At $x=X$ we have $x'<0$ by $aX=a+b$.

Write $D(t)=\alpha+\beta e^t$ inside integrals. Define
$$
 k=\int_s^v\frac{dt}{D(t)}=\alpha^{-1}\log(1+\alpha q/\rho),\qquad
 H_0=\int_s^v(1-x/D(t))\,dt .
$$
Both $k$ and $H_0$ use directed integrals. Since $D(s)=x$, the integrand of $H_0$ vanishes at $s$ and increases with its argument. The energy is
$$
 \mathcal V=H_0+\int_0^j(e^{\gamma t}-1)\,dt+\theta j+B(e^j-1-j)
             +\eta k j+rA(s+e^{-s}-1).
$$
Denote $T=A(1-l)/R$, $k_0=1/(X-\alpha+\alpha P)$ and $k_1=1/(R-\alpha P)$. Then $-T\le\theta\le B$ and $k_0\le k/q\le k_1$ using the continuous limit at zero. The derivative of $q$ with respect to $v$ at fixed $x$ is positive and at most $X/(4\alpha)=1/2$, so $H_0\ge q^2$. Integration of $t/(A-t)$ between 0 and $\theta$ gives
$$
 \theta^2/[2(A+T)]\le A(s+e^{-s}-1)\le \theta^2/[2(A-B)] .
$$
Put $i=.994$, $o=1.006$. We have $i<e^{\gamma j}<o$. Completing squares for the two cross terms gives
$$
 \mathcal V\ge .8 q^2+c\gamma j^2,\qquad
 c=i/2-\frac{A+T}{2rg}-\frac{h(k_1/4)^2}{.8}.
$$
Here $\theta j$ is paired with $r\theta^2/[2(A+T)]$ at a cost of $(A+T)j^2/(2r)$. The other cross term costs at most $.2q^2+\gamma^2(k_1/4)^2j^2/.8$. The exponential correction with coefficient $B$ is nonnegative.

If $j=q=0$ and $\theta\ne0$ the last energy term is positive. Both $cJ^2>L$ and $.8P^2>Lh$ hold, so $\mathcal V\le L\gamma$ misses the $j,q$ faces.

## 2. Strict energy decay

Set $Y=\gamma j$, $F=f/Y$, $N=B(e^j-1)/Y$, $C_0=(A-\theta)/\gamma-1/(4x)$. With $G=q/\rho$ put $\Delta=(G-k)/(kG)$. Use continuous limits at zero. The logarithm bounds $G/(1+\alpha G)\le k\le G$ give $0\le\Delta\le\alpha$ and $\Delta kq=q-\rho k$.

Since $D(s)=x$, differentiation gives $k'=f/D+d/x$ and $H_0'=q f+\rho k d$. Substituting these derivatives and $\theta=d_0-NY$ yields the identity in [Section 3 of the earlier proof](../first-loss/TRAP.md),
$$
 \begin{aligned}
 -\mathcal V'={}&F(F-1/(4D))Y^2+(F+C_0-rN)Yd_0+r d_0^2\\
 &+kq(\eta-B\alpha e^j+\Delta d_0)+\eta F kY
   +U[(C_0-rN)Y+r d_0]q .
 \end{aligned}
$$
This expansion is also checked algebraically by the pinned [trap.py](../first-loss/trap.py).

We have $i\le F\le o$, $d_0\ge-T-B$, $D^{-1}\le(1+P)/l$ and $F+C_0\ge i-1/(4l)>0$. Define
$$
 \begin{aligned}
 N_*&=B(e^J-1)/(Jg), & U_*&=B\alpha e^J/R,\\
 A_1&=i\big(i-(1+P)/(4l)\big),&
 A_2&=k_0\big(g/4-B\alpha e^J-\alpha(T+B)\big),\\
 C_1&=\max(o+(A+T)/g,rN_*),&
 C_2&=\max((A+T)/g,1/(4l)+rN_*),\\
 C_3&=ho k_1/4+U_*C_2,& C_4&=rU_* .
 \end{aligned}
$$
The exponential secant is increasing, so $0\le N\le N_*$. The term in parentheses in $A_2$ is positive. Also $|F+C_0-rN|\le C_1$ by $F+C_0>0$, and $|C_0-rN|\le C_2$ since $0<A-\theta\le A+T$. The expression for $-\mathcal V'$ is bounded below by the quadratic form in $(|Y|,|q|,|d_0|)$ with matrix
$$
 \begin{pmatrix}
 A_1&-C_3/2&-C_1/2\\
 -C_3/2&A_2&-C_4/2\\
 -C_1/2&-C_4/2&r
 \end{pmatrix}.
$$
In [bounds.py](bounds.py) all exponential upper bounds in its entries are replaced by rational overestimates, making the lower bound conservative on nonnegative arguments. All three leading principal minors are positive. The determinant exceeds $.0001856713$. There is also a direct check by weighted squares. With $e^{4.39}<81$ one may use the deliberately coarser bounds
$$
 A_1>.683,\quad A_2>.0000082,\quad
 C_1<1.835,\quad C_3<.000213,\quad C_4<.000892 .
$$
For $z=(|Y|,|q|,|d_0|)$ and weights $w=(1,100,1/10)$, bound each product by
$$
 z_i z_j\le \tfrac12\big((w_j/w_i)z_i^2+(w_i/w_j)z_j^2\big).
$$
Subtracting the three resulting costs gives the explicit estimate
$$
 -\mathcal V'\ \ge\ .5806\,Y^2+.000006689\,q^2+24.379\,d_0^2 .
$$
The rational script checks these constants as well. Thus the energy strictly decreases except at $Y=q=d_0=0$, exactly equilibrium. The sublevel in the box is positively invariant by the face tests and the derivative. Every orbit there converges by strict decay and compactness.

## 3. Entry from a maximum

On the invariant set put $S=x+by$. Then $S'=a+b-ax-by$. At either extremum of $S$ one has $S=X-(1/513-b)y$. Indeed $S'=0$ gives $x=X-y/513$. The upper bound on $S$ gives $x\le X$ everywhere. If $y\le35$ everywhere, subtract $by\le35b$ from the lower bound on $S$ to obtain $x\ge X-35/513=479/513$. We use the slightly weaker $x\ge x_0=1-34/513-35b>l$.

At $m_0=\max y$ one must have $m_0\ge1$. Otherwise $\max z\le m_0$ by the maximum of $v$, while the minimum of $S$ gives $x\ge1+(1-m_0)/513>1$ everywhere. This forces $u'>0$, a contradiction. Now at a maximum of $u$ we have $q=k=0$ and $v=s$, so
$$
 -\log((X-\alpha)/\beta)\le j\le\log(35\beta/(x_0-\alpha)),\qquad |j|<J_0<J.
$$
Also $|\theta|\le T_0=A(1-x_0)/(x_0-\alpha)$ since $T_0\ge B$. For $j<0$ we have $v>u\ge0$ and $\theta>0$. Hence always $\theta j\le BJ_0$. The function $e^j-1-j$ is convex, and at the left endpoint $-J_0$ it is no larger than at $J_0$ since $\sinh(J_0)\ge J_0$. Thus at this point
$$
 \frac{\mathcal V}{\gamma}\le
 \frac{oJ_0^2}2+
 \frac{BJ_0+B(e^{J_0}-1-J_0)+rT_0^2/[2(A-B)]}{g}<L .
$$
The [checked margin](bounds.txt) is greater than $1.0574$. The forward orbit from this maximum converges to equilibrium, which would put the equilibrium in the compact invariant set. This proves the claim.
