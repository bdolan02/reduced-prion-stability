# A necessary maximum in the upper strip

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

The equations are due to Pierre Gabriel. Use the example and scaled chart from Taprooted's periodic example, as in the earlier [energy proof](../periodic-fold/ENERGY.md). The moving-equilibrium energy comes from [TRAP.md](../first-loss/TRAP.md), §§1, 3–4. Its original parameter range ends at $0.000829$. Here we extend the argument with a logarithmic slope bound, sharp exponential secant bounds, and two separate square completions for the two faces. The original small quadratic ellipsoid is unnecessary.

**Lemma.** In the positive octant consider the autonomous system
$$
 \dot V=1-\delta V-\tau V W^{1/\gamma}Q/(1+512Q),\qquad
 \dot W=\gamma W(\tau V/(1+512Q)-W),\qquad
 \dot Q=Q(W-1),
$$
where $\delta=1/16384,\ \tau=1/8192,\ p=0$ and
$$
                 0.00213\le\gamma\le0.00214 .
$$
A nonempty compact invariant set $\mathcal K$ disjoint from the positive equilibrium satisfies
$$
 \max_{\mathcal K}\frac{W^{1/\gamma}Q}{Q_*}>140,\qquad
 M:=\max_{\mathcal K}\log(2W^{1/\gamma}Q)>-0.61>-0.625.
$$
Here $Q_*=1/514$, and invariance is in both time directions. No periodicity, minimality or recurrence of every point is assumed. A separately checked row at the end gives the same conclusion through $\gamma=1/400$.

## 1. Normalization

The equilibrium is $(V_*,1,Q_*)=(4202496/257,1,1/514)$. In original time let
$$
 w=V/V_*,\qquad n=W^{1/\gamma}Q/Q_*,\qquad z=Q/Q_*,\qquad u=\log n,\quad v=\log z.
$$
Write
$$
 a=1/16384,\quad b=1/8404992,\quad
 \alpha=257/513,\quad\beta=256/513,\quad \Xi=2\alpha=1+1/513,
$$
$$
 B=b/\beta,\quad A=a+B,\quad D(t)=\alpha+\beta e^t,\qquad D=D(v).
$$
The inverse uses $W=(n/z)^\gamma$. Since $\tau V_*=1/\alpha,\ b=Q_*/V_*$, substitution gives
$$
 \dot w=a+b-aw-bn w/D,\quad \dot u=w/D-1,\quad
 \dot v=e^{\gamma(u-v)}-1,\quad \frac{d}{dt}(w+bn)=a+b-aw-bn.      \tag{1}
$$
For $w>\alpha$ set
$$
 \rho=w-\alpha,\quad s=\log(\rho/\beta),\quad
 \theta=A(1-e^{-s})=A(w-1)/\rho,\quad q=1-w/D,\quad j=u-v,
$$
$$
 f=e^{\gamma j}-1,\qquad d_0=\theta+B(e^j-1),\qquad
 U=B\alpha e^j/\rho,\qquad d=d_0+Uq .
$$
The identity $nw/D=(\rho+\alpha q)e^j/\beta$ turns (1) into
$$
 \dot w=-\rho d,\quad \dot s=-d,\quad \dot\theta=-(A-\theta)d,\qquad
 \dot v=f,\quad \dot j=-q-f.
$$
The coordinates $(w,q,j)$ have a smooth inverse wherever $w>\alpha,\ q<1,\ \rho+\alpha q>0$, since $z=(\rho+\alpha q)/(\beta(1-q))$ and $n=ze^j$.

## 2. A positively invariant neighborhood

Let $g=.00213,\ h=.00214$, so $g\le\gamma\le h$. The constants for the main check are
$$
 l=.625,\quad P=.20,\quad J=6,\quad r=4,\quad L=16.8,\qquad
 i=.993,\quad o=1.007,\quad k_+=17 .
$$
All finite decimals are exact rationals. Consider the closed box
$$
             l\le w\le\Xi,\quad |q|\le P,\quad |j|\le J.
$$
It is compact in the positive domain since $R:=l-\alpha>\alpha P$ and $P<1$. We use
$$
 T=A(1-l)/R,\qquad -T\le\theta\le B,\qquad
 k_-=(\Xi-\alpha+\alpha P)^{-1},\qquad \eta=\gamma/4 .
$$
The upper bound on $\theta$ follows from $A(\Xi-1)/(\Xi-\alpha)=B$.

Define
$$
 k=\int_s^v\frac{dt}{D(t)}
   =\frac1\alpha\log(1+\alpha q/\rho),\qquad
 H_0=\int_s^v (1-w/D(t))\,dt,
$$
$$
 \mathcal V=H_0+\int_0^j(e^{\gamma t}-1)\,dt
   +\theta j+B(e^j-1-j)+\eta k j
   +r A(s+e^{-s}-1).                                                  \tag{2}
$$
Use continuous values at zero for all secants. Put $Y=\gamma j,\ F=f/Y$. From $F=\int_0^1 e^{tY}\,dt$,
$$
 i<1-hJ/2\le F\le(e^{hJ}-1)/(hJ)<o.
$$
In particular, averaging the exponential gives a sharper upper bound than its endpoint. The second improved secant is
$$
 k_-\le \frac{k}{q}=\int_0^1\frac{dt}{\rho+\alpha tq}
 \le\frac{\log(R/(R-\alpha P))}{\alpha P}<k_+ .
$$
The last comparison is verified by exponentiating the proposed bound.

At $w=\Xi$, $\dot w=-bn w/D<0$ since $a+b=a\Xi$. At $w=l$,
$$
         \dot w\ge A(1-l)-B[(R+\alpha P)e^J-R]>0 .
$$
At fixed $w$, $1-w/D(t)$ vanishes at $t=s$ and has positive derivative bounded by $\Xi/(4\alpha)=1/2$. Changing variables in $H_0$ therefore gives $H_0\ge q^2$, for either sign of $q$. Also
$$
 \frac{\theta^2}{2(A+T)}\le A(s+e^{-s}-1)
 =\int_0^\theta\frac{t\,dt}{A-t}\le\frac{\theta^2}{2(A-B)}.
$$
The term $B(e^j-1-j)$ is nonnegative. The integral in $j$ is at least $i\gamma j^2/2$. Absorbing $\theta j$ in the quadratic bound for the slow term gives
$$
 \mathcal V\ge q^2+c_0\gamma j^2-\gamma k_+|qj|/4,\qquad
 c_0=i/2-(A+T)/(2rg)>0 .
$$
For the $j$ face minimize this bound over $q$, and for the $q$ face minimize it over $j$. These are two **separate** inequalities
$$
 \mathcal V\ge c_j\gamma j^2,\qquad
 \mathcal V\ge c_q q^2,\qquad
 c_j=c_0-h k_+^2/64,\qquad c_q=1-h k_+^2/(64c_0).
$$
For this row $c_j J^2>17.005>L$ and $c_q P^2/h>18.316>L$. Thus $\mathcal V\le L\gamma$ misses both kinds of faces. Positivity away from equilibrium follows from these estimates and the slow term in (2) when $j=q=0$.

## 3. Strict decay

Differentiation gives $\dot k=f/D+d/w$ and $\dot H_0=qf+\rho kd$, since $D(s)=w$. Write
$$
 N=B(e^j-1)/Y,\quad C_0=(A-\theta)/\gamma-1/(4w),\qquad
 \Delta=(q-\rho k)/(kq).
$$
The continuous value of $\Delta$ at zero is $\alpha/2$. With $G=q/\rho$, the logarithmic inequalities $G/(1+\alpha G)\le k\le G$ show $0\le\Delta\le\alpha$. Indeed $\Delta=1/k-1/G$ for $q\ne0$, with $kG>0$. Differentiating (2) first gives
$$
 -\dot{\mathcal V}
 =(f+d_0+\eta k)(q+f)-(q+Y/(4D))f+(C_0Y+r\theta-\rho k)d .
$$
Use $d=d_0+Uq$, $\theta=d_0-NY$, $\rho U=B\alpha e^j$ and $f=FY$ to obtain
$$
 \begin{aligned}
 -\dot{\mathcal V}={}&F(F-1/(4D))Y^2+(F+C_0-rN)Yd_0+r d_0^2\\
 &+kq(\eta-B\alpha e^j+\Delta d_0)
   +\eta F kY+U[(C_0-rN)Y+r d_0]q .
 \end{aligned}                                                       \tag{3}
$$
The uniform quantities are
$$
 \begin{aligned}
 N_*&=B(e^J-1)/(Jg),\qquad U_*=B\alpha e^J/R,\\
 L_1&=i(i-(1+P)/(4l)),\qquad
 L_2=k_-[g/4-B\alpha e^J-\alpha(T+B)],\\
 C_1&=\max(o+(A+T)/g,rN_*),\\
 C_2&=\max((A+T)/g,1/(4l)+rN_*),\\
 C_3&=ho k_+/4+U_*C_2,\qquad C_4=rU_* .
 \end{aligned}
$$
Here $D=w/(1-q)$, $i>(1+P)/(4l)$, $F+C_0>0$, $0<N\le N_*$ by the increasing exponential secant, $U\le U_*$ and $d_0\ge-T-B$. In particular $|F+C_0-rN|\le C_1$ and $|C_0-rN|\le C_2$. The bracket in $L_2$ is positive. Thus (3) is at least
$$
 L_1Y^2+L_2 q^2+r d_0^2-C_1|Yd_0|-C_3|Yq|-C_4|qd_0|.
$$
Complete the square in $|d_0|$. The remaining lower bound is
$$
 p_1Y^2+p_2q^2-c_3|Yq|,\qquad
 p_1=L_1-C_1^2/(4r),\quad p_2=L_2-C_4^2/(4r),\quad
 c_3=C_3+C_1C_4/(2r).
$$
The exact checks give $p_1>.42,\ p_2>.00064,\ 4p_1p_2-c_3^2>.00095$. This is strictly positive when $(Y,q)\ne(0,0)$. When $Y=q=0$, (3) equals $rd_0^2$, which vanishes only for $w=n=z=1$.

The box intersected with $\mathcal V\le L\gamma$ is now positively invariant. There is strict decay on its sublevel boundary, strict inward motion on either $w$ face and no contact with the other faces. The compact set lies inside the domain of the smooth flow. Every solution in it converges to the unique zero of $\mathcal V$. Indeed any accumulation point at arbitrarily late times has a forward orbit on the limiting energy level by continuity, forcing that point to be the equilibrium.

## 4. Entry from a small maximum

Suppose $n\le m_0=140$ throughout $\mathcal K$. At either extremum of $w+bn$ on this set, (1) implies
$$
                 w+bn=\Xi-(1/513-b)n .
$$
Hence $w\le\Xi$ and $w\ge w_0:=1-(m_0-1)/513-bm_0>l$ everywhere. In fact if $m'=\max_{\mathcal K} n$, the same lower estimate with the $bn$ term retained gives $w\ge1+(1-m')/513$. A maximum of $z$ satisfies $n=z$, so $m'<1$ would imply $w>1>D$ and prevent a maximum of $u$. Thus $m'\ge1$.

At a maximum of $u$, we have $q=k=0$ and $v=s$. Consequently
$$
 -\log((\Xi-\alpha)/\beta)\le j\le\log(m_0\beta/(w_0-\alpha)),\qquad |j|<J_0=5.73<J .
$$
If $j<0$, then $v>u\ge0$, $w=D>1$, and $\theta j<0$. In both cases $\theta j\le BJ_0$. Put $T_0=A(1-w_0)/(w_0-\alpha)>B$. The upper bound for the slow term in §2 and the exponential secant give
$$
 \frac{\mathcal V}{\gamma}
 \le \frac{oJ_0^2}{2}
   +\frac{BJ_0+B(e^{J_0}-1-J_0)+rT_0^2/(2(A-B))}{g}
 <16.648<L .
$$
For negative $j$, the exponential remainder is bounded by its value at $|j|$ by the odd terms of the series. This maximum therefore enters the attracting neighborhood. Its limiting equilibrium belongs to the closed invariant set, which contradicts the assumption. Thus $m'>140$. Since $m'=257e^M$ and $140e^{.61}>257$, $M>-.61$.

## 5. Arithmetic and separate extension

Run `python3 -I -B trap19.py` for the main interval. The [script](trap19.py) uses rational numbers, the degree-48 Taylor sum for $e^s$ at $0\le s\le9$, and the upper tail $s^{49}/[49!(1-s/50)]$. It also checks the accompanying [contact inequalities](CONTACT.md). See the [main output](main.out) and the [polynomial identities](algebra.py) with their [transcript](algebra.out). Mathematical differentiation and the compactness argument above are written proofs.

For the optional row take $h=1/400,\ P=.21,\ i=.992,\ o=1.008,\ k_+=18$, leaving $g,l,J,r,L,m_0,J_0$ unchanged. Use the same argument with the exact inequalities $c_jJ^2>16.8,\ c_q P^2/h>16.8$ and entry below $16.8$. These replace the tighter numerical margins for the main interval. The stated lower bounds for $p_1,p_2$ and the determinant remain valid. Run `python3 -I -B trap19.py --extended` for the [separate output](extended.out). No assertion about exclusion of other invariant sets or global stability past the second zero follows from this lemma.
