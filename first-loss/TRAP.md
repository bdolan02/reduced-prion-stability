# An attracting neighborhood and a section for recurrent sets

Use the positive limiting ODE of [Pierre Gabriel](https://doi.org/10.3934/mbe.2015.12.789) on the parameter line through [Taprooted’s example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) as in [ENERGY.md](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/ENERGY.md), with $a=1/16384$, $b=1/8404992$, $\alpha=257/513$, $\beta=256/513$, $X=2\alpha=1+1/513$. We use its normalized variables $x=V/V_*$, $y=e^u=W^{1/\gamma}Q/Q_*$, $z=e^v=Q/Q_*$ and $D=\alpha+\beta z$. The model exponent $p$ stays zero. Write $q=1-x/D=-u'$.

Throughout, compact invariant sets carry entire trajectories in the set through every point. Section 1 of the earlier energy proof supplies compactness for all positive exponents, independently of its narrower energy theorem.

**Claims.** For $1/131328\le\gamma\le .000829$ there is an explicit attracting ellipsoid in local coordinates, and the larger neighborhoods below give the following necessary conditions on a nonempty compact invariant set $\mathcal K$ in the positive region which avoids the equilibrium.

* Throughout this interval, $\max_{\mathcal K} y>3.86$.
* If $1/2500\le\gamma\le .000829$, then $\max_{\mathcal K} y>95$.
* If $3/4000\le\gamma\le .000829$, then $\max_{\mathcal K} y>140$. This includes $1/1280$ and the certified fold parameter.

Every such **minimal** set meets an upward transverse section $u=1.35$ in the first case. In the last two cases one may also take $u=\log257-1$. In the coordinates of [PROOF.md](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/PROOF.md) this latter section has $x_{\rm chart}=-1$ and $H>m/e+K>0$, with $m=1/128$ and $K=32768e^{y_{\rm chart}}$. The downward crossing with $H<0$ used there is a different condition. No numerical bound on the time between these crossings, uniqueness of intersection per orbit, or exclusion of earlier recurrent sets is asserted.

All finite decimals denote rationals. [trap.py](trap.py) checks the numerical inequalities below with rational arithmetic. The script also verifies the derivative expansions by polynomial arithmetic after differentiating the integrals by hand. The analytical arguments are part of the proof.

## 1. Moving equilibrium coordinates

For $x>\alpha$ put
$$
 \rho=x-\alpha,\quad s=\log(\rho/\beta),\quad
 j=u-v,\quad A=a+B,\quad B=b/\beta,\quad
 \theta=A(1-e^{-s})=A(x-1)/\rho.
$$
For fixed $x$ the oscillator in $(u,v)$ would have equilibrium $(s,s)$. At $q=0$ one has $v=s$. Define
$$
 f=e^{\gamma j}-1,\qquad
 d_0=\theta+B(e^j-1),\qquad
 U= B\alpha e^j/\rho,\qquad d=d_0+U q .
$$
The equations of [ENERGY.md](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/ENERGY.md) give
$$
 \begin{aligned}
 x'&=-\rho d, & s'&=-d, & \theta'&=-(A-\theta)d,\\
 j'&=-q-f, & v'&=f, &
 q'&=(1-q)[(\rho+\alpha q) f+\rho d]/x .
 \end{aligned} \tag{1}
$$
Indeed $y x/D=(\rho+\alpha q)e^j/\beta$. The map to $(j,q,\theta)$ is smooth and invertible for $\rho=\beta A/(A-\theta)>0$, $q<1$, $\rho+\alpha q>0$, using $e^v=(\rho+\alpha q)/(\beta(1-q))$.

## 2. A constant quadratic form with explicit nonlinear bounds

Let $r=64$, $\eta=\gamma/4$. For the entire interval in the claims the ellipsoid $\mathcal Q\le 10^{-12}$ is positively invariant, with strict decay away from the origin, where
$$
 \mathcal Q=\frac{q^2}{2\beta}+\frac{(\gamma+B)j^2}{2}+\theta j+
 \frac{\eta qj}{\beta}+\frac{r\theta^2}{2A}.
$$
Completing squares gives $\mathcal Q\ge .5 q^2+.2\gamma j^2+r\theta^2/(4A)$. Indeed $\theta j$ costs at most $A j^2/r+r\theta^2/(4A)$ and the other cross term at most $.5q^2+(\eta/\beta)^2j^2/2$. Thus the ellipsoid lies in
$$
 |q|<.0001,\qquad |j|<.001,\qquad |\theta|<6\cdot10^{-9}.
$$

To include all nonlinear remainders, set $Y=\gamma j$, $F=f/Y$, $N=B(e^j-1)/Y$, $n=B/\gamma$, using continuous values at zero. Write
$$
 m_1=\frac{(1-q)\rho}{x\beta},\quad l_1=\frac{(1-q)(\rho+\alpha q)}{x\beta},\quad
 C=(A-\theta)/\gamma-m_1/4,\quad R=r(1-\theta/A).
$$
Directly from (1),
$$
 -\mathcal Q'=[(1+n)Y+\theta+\eta q/\beta](q+FY)
 -(q+Y/4)l_1FY+(C Y+R\theta-m_1q)(\theta+NY+Uq).
$$
The successive square coefficients on $Y,\theta,q$ are
$$
 (1+n-l_1/4)F+CN,\qquad R,\qquad \eta/\beta-m_1 U.
$$
They exceed $.74,63,.0000035$, respectively. The mixed coefficients on $Y\theta,Yq,\theta q$ are
$$
 F+C+RN,\quad 1-l_1 F+n-m_1 N+(\eta/\beta)F+CU,\quad 1-m_1+RU .
$$
Their absolute values are below $12,.0009,.0003$, respectively. In the middle expression keep $n-m_1N=n[1-m_1(e^j-1)/j]$ together. These bounds follow by using $\beta A/(A\pm 6\cdot10^{-9})$ for the endpoints of $\rho$ and $e^{-|t|}\le(e^t-1)/t\le e^{|t|}$ in the displayed coefficients. The routine `quadratic` gives the endpoint arithmetic. Subtracting the cost $(12|Y|+.0003|q|)^2/(4\cdot63)$ from $.74Y^2+.0000035q^2$ leaves a positive definite form. This proves strict decay. Compactness and strict decrease imply attraction, for example by taking a minimizer on the omega-limit set.

## 3. Larger invariant neighborhoods

The following rows specify the constants. The lower endpoint is $g$ and the upper endpoint is always $h=.000829$.

| $g$ | $l$ | $P$ | $J$ | $r$ | $L$ | $M$ | $J_0$ |
|---|---|---|---|---|---|---|---|
| $1/131328$ | .99 | .06 | 1.7 | 64 | 1.15 | 3.86 | 1.365 |
| $1/2500$ | .73 | .125 | 5.4 | 6 | 13.1 | 95 | 5.02 |
| $3/4000$ | .63 | .14 | 6.15 | 10 | 17.4 | 140 | 5.73 |

Take the closed box $l\le x\le X$, $|q|\le P$, $|j|\le J$. Define
$$
 k=\int_s^v \frac{dt}{D(t)}=\frac{1}{\alpha}\log(1+\alpha q/\rho),\quad
 H_0=\int_s^v \left(1-\frac{x}{D(t)}\right)dt,\quad D(t)=\alpha+\beta e^t .
$$
Then $k'=f/D+d/x$, $H_0'=q f+\rho k d$. Use the nonlinear energy
$$
 \mathcal V=H_0+\int_0^j (e^{\gamma t}-1)\,dt
 +\theta j+B(e^j-1-j)+\eta k j+r A(s+e^{-s}-1).
 \tag{2}
$$
The desired neighborhood is the intersection of the box with $\mathcal V\le L\gamma$. The moving lower endpoint in $H_0$ contributes zero on differentiation. The term $\theta j+B(e^j-1-j)$ is chosen to cancel $q d_0$.

### Box boundaries and energy size

Write
$$
 R_*=l-\alpha,\qquad T=A(1-l)/R_*,\qquad
 k_-=(X-\alpha+\alpha P)^{-1},\qquad k_+=(R_*-\alpha P)^{-1}.
$$
All rows have $R_*>\alpha P$, so the box is compact in the positive region. We have $-T\le\theta\le B$, $k_-\le k/q\le k_+$ and $.994\le F\le1.006$. At $x=X$, $x'=a+b-ax-b y x/D<0$. At $x=l$, $x'>0$ by $A(1-l)> B[(R_*+\alpha P)e^J-R_*]$.

At fixed $x$, $dq/dv=x\beta e^v/D^2\le X/(4\alpha)=1/2$, so $H_0\ge q^2$. Also
$$
 \frac{\theta^2}{2(A+T)}\le A(s+e^{-s}-1)
 \le\frac{\theta^2}{2(A-B)}
$$
by integrating $t/(A-t)$ from $0$ to $\theta$. Completing the squares in $\theta$ and $q$ yields
$$
 \mathcal V\ge .8 q^2+c\gamma j^2,\qquad
 c=\frac{.994}{2}-\frac{A+T}{2rg}-\frac{h(k_+/4)^2}{4\cdot .2}.
$$
Both $cJ^2>L$ and $.8P^2>Lh$. The energy sublevel thus misses the $j$ and $q$ faces. The energy is positive away from the origin, including when $j=q=0$ and $\theta\ne0$.

### Strict decay in the box

Put $G=q/\rho$, $\Delta=(G-k)/(kG)$ with the continuous value $\alpha/2$ at zero. We have $0\le\Delta\le\alpha$ by $G\ge k\ge G/(1+\alpha G)$, using the integral for the logarithm. Direct differentiation gives
$$
 \begin{aligned}
 -\mathcal V'={}& F(F-1/(4D))Y^2+
 (F+C_0-r N)Y d_0+r d_0^2\\
 &+ k q(\eta-B\alpha e^j+\Delta d_0)
 +\eta F kY+U[(C_0-rN)Y+r d_0]q,\qquad
 C_0=(A-\theta)/\gamma-1/(4x).
 \end{aligned} \tag{3}
$$
For detail, $\rho kd-q d_0=\rho(k-G)d_0+B\alpha e^j k q$. The terms $-f d_0-[(A-\theta-\eta/x)j+r\theta]d$ in $\mathcal V'$ give the mixed terms of (3) after replacing $\theta$ by $d_0-NY$.

For exact numerical checks define
$$
 \begin{aligned}
 i&=.994,\quad o=1.006,\quad
 N_*=B(e^J-1)/(Jg),\quad U_*=B\alpha e^J/R_*,\\
 L_1&=i(i-(1+P)/(4l)),\qquad L_2=k_-[g/4-B\alpha e^J-\alpha(T+B)],\\
 C_1&=\max(o+(A+T)/g,rN_*),\quad
 C_2=\max((A+T)/g,1/(4l)+rN_*),\\
 C_3&=h o k_+/4+U_* C_2,\qquad C_4=rU_* .
 \end{aligned}
$$
Indeed $D=x/(1-q)$, $0\le N\le N_*$ by the monotone exponential secant, $F+C_0>0$, and $d_0\ge-T-B$. Hence (3) is at least
$$
 L_1Y^2+L_2 q^2+r d_0^2-C_1|Y d_0|-C_3|Yq|-C_4|q d_0|.
$$
Both $l_1^*=L_1-C_1^2/(4r)$ and $l_2^*=L_2-C_4^2/(4r)$ are positive and $4l_1^*l_2^*>(C_3+C_1C_4/(2r))^2$. Completing the square in $|d_0|$ proves strict decay unless $Y=q=d_0=0$, which forces the equilibrium. The sublevel in the box is therefore positively invariant. Every orbit in it converges to the equilibrium by the same compactness argument as for the quadratic ellipsoid.

## 4. Consequences for recurrence

On a compact invariant set, the maximum of $S=x+by$ satisfies $ax+by=a+b$, hence $S\le X$, and $x\le X$ throughout. Suppose $y\le M$ there. At a minimum of $S$ the same identity gives $S\ge1-(M-1)/513$, so everywhere
$$
 x\ge x_0=1-(M-1)/513-b M>l.
$$
Also $\max y\ge1$. In fact if $m_0=\max y<1$, then $z\le m_0$ by the maximum of $v$, and at a minimum of $S$,
$S=X-(1/513-b)y\ge X-(1/513-b)m_0$. Thus $x\ge1+(1-m_0)/513>1$ throughout, forcing $u'>0$.

At a maximum of $u$ we now have $q=k=0$ and $v=s$. Thus $-\log((X-\alpha)/\beta)\le j\le\log(M\beta/(x_0-\alpha))$, giving $|j|<J_0$. Put $T_0=A(1-x_0)/(x_0-\alpha)\ge B$. When $j<0$, $v>u\ge0$ gives $\theta>0$, so always $\theta j\le BJ_0$. At this maximum, (2) yields
$$
 \frac{\mathcal V}{\gamma}\le\frac{1.006 J_0^2}{2}+
 \frac{B J_0+B(e^{J_0}-1-J_0)+r T_0^2/[2(A-B)]}{g}<L.
$$
The forward orbit therefore converges to the equilibrium. Its limit belongs to the compact set. This proves the three lower bounds on $\max y$ whenever the equilibrium is excluded.

### An upward section

For any nonempty compact invariant set, $\min u\le\min v\le\log((X-\alpha)/\beta)<.004$. At a minimum of $v$, $j=0$, and $v''=\gamma u'\ge0$, so $D\le x\le X$. At a point with $u\ge1.35$ and $u'=0$, one has $x=D>\alpha$, $v<.004$ and $f>0$. If also $u''=0$, then by (1) $d=d_0=-f$ and
$$
 q''=\frac{\rho}{x}f[A-\theta-B e^j-\gamma(1+f)]
 =\frac{\rho}{x}f[a+f-\gamma(1+f)]>0 .
$$
Indeed $f\ge\gamma j$, $(1-\gamma)j>1$. Therefore $u'''<0$ in this tangency case. A zero with $u''\ne0$ is a local extremum. Neither possibility allows an upward change of sign of $u-u_{\rm section}$. On a minimal set each forward orbit visits both sides of each stated section arbitrarily late, since its omega-limit is the whole set. Every ascending passage is transverse.

For the last two rows, $1.35<\log257-1<4.55<\log95$. At an ascending crossing, $D<x\le X$ implies $v<\log(257/256)$, and [PROOF.md](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/PROOF.md) gives
$$
 y_{\rm chart}=v-\log257<-\log256,\qquad
 0<K<H-m/e\le128 .
$$
The section is bounded in $(H,K)$, with $K>0$. The [earlier compactness result](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/witness-line/TRANSITION.md) also supplies a positive lower bound on $K$ on the relevant omega-limit sets.

### Further cuts for $3/4000\le\gamma\le .000829$

In the last row one can restrict the section of stationary points of $u$. For any $q=0$ on $\mathcal K$,
$$
 K<33\quad\text{or}\quad j<-5.35\quad\text{or}\quad j>5.62.
$$
Indeed $q=0$ gives $x=\alpha(1+K/128)$, so $K\ge33$ puts $x$ in $[l,X]$. The slow term $rA(s+e^{-s}-1)$ in (2) is at most $\Psi_*=rA[\beta/R_*-1-1.35]$. By convexity in $s$ it suffices to check the endpoints. At the lower endpoint $s=\log(R_*/\beta)<-1.35$ and at the upper endpoint use $r B^2/[2(A-B)]<\Psi_*$. For $0\le j\le J_+=5.62$ use $\theta j\le B J_+$. Put $J_-=5.35$. For $-J_-\le j\le0$ use $\theta j\le T J_-$. For $t\ge0$ use $e^{-t}-1+t\le e^t-1-t$. The two checks for $(J',T')=(J_+,B),(J_-,T)$ are
$$
 .503(J')^2+[T'J'+B(e^{J'}-1-J')+\Psi_*]/g<L.
$$
Thus the excluded strip at $q=0$ enters the attracting neighborhood. In particular at a global maximum of $u$ one has $j>5.62$, including when $K<33$. In that case use $x<\alpha(1+33/128)$ and $y>140$ directly.

At an ascending crossing $x_{\rm chart}=-1$ on $\mathcal K$ one further has
$$
 K<116,\qquad
 K\ge94\ \Longrightarrow\ H-m/e-K>.05(128+K).
$$
To prove this, take $K\ge94$, $-.05\le q<0$. Then $x\ge x_1=\alpha(1+94/128)>l$ and $0<j=\log(32768/K)-1\le4.86$. At this fixed $x$, for intermediate values of $q$ between the given value and zero,
$$
 \frac{dq}{dv}=\frac{(1-q)(\rho+\alpha q)}{x}>
 .34,
$$
so $H_0\le .05^2/.68$. Here $\eta kj\le0$. Put $T_1=A(1-x_1)/(x_1-\alpha)>B$. The upper bound in (2) with $J'=4.86$ is
$$
 \mathcal V/\gamma\le .503(J')^2+
 [.05^2/.68+B J'+B(e^{J'}-1-J')+r T_1^2/(2(A-B))]/g<L.
$$
Thus necessarily $-q=(H-m/e-K)/(128+K)>.05$ whenever $K\ge94$. Since $H-m/e\le128$, this also gives $K<116$.

## 5. A uniform return alternative without a numerical time bound

Fix any row and its indicated section, and any compact set of positive initial states. There exist $T<\infty$ and $\epsilon>0$ uniform over that compact set and the row's closed parameter interval such that every solution has, at some time in $(0,T)$, either been inside $\mathcal Q<10^{-12}$ or crossed the section upward with $u'>\epsilon$. For the last row on $x_{\rm chart}=-1$, the selected crossing may also be required to have $K<116$ and either $K<94$ or $u'>.05$.

Indeed fix a state and parameter. If the trajectory never enters the open ellipsoid, its compact positive omega-limit set from [ENERGY.md](https://github.com/bdolan02/reduced-prion-stability/blob/d750b0317a883c956d8ae0bf24f4056f0b7e71f8/periodic-fold/ENERGY.md) avoids the equilibrium. It contains a nonempty minimal compact invariant set by compactness and the nested intersection property. This minimal set has a transverse upward crossing with the indicated strict conditions. Choose a point on its orbit a short time before that crossing. The original trajectory approaches that point along a sequence of large times and therefore has such a crossing by continuous dependence and transversality. In either alternative, the event persists in a neighborhood of the chosen state and parameter with a finite time bound and, in the crossing case, a positive speed bound. Take a finite subcover, the largest time bound and the smallest positive speed bound (arbitrary if no crossing neighborhood is used). One may start on the section because the argument gives strictly positive times.

This only guarantees some suitable crossing if entry fails. A trajectory can cross the section repeatedly. For a subinterval, the separate [global argument](ATTRACTION.md) rules out recurrent sets disjoint from the equilibrium.

Run `python3 -B trap.py` with assertions enabled. The script bounds $e^t$ on $0\le t\le7$ by the degree 40 Taylor sum and that sum plus $t^{41}/[41!(1-t/42)]$. In particular it checks the coefficient estimates and all three rows, without sampled trajectories.
