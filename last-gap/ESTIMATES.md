# Necessary conditions on complete trajectories for $1/400\le\gamma\le1/20$

[bdolan02](https://github.com/bdolan02) · Analysis with OpenAI Codex (GPT-6)

Use the fixed rates and coordinates of [Taprooted's example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453) for [Pierre Gabriel's limiting system](https://doi.org/10.3934/mbe.2015.12.789). Keep $p=0$. Assume that a nonempty compact invariant set $\mathcal K$ in the positive octant avoids the equilibrium. Every point of this set lies on a trajectory defined for all real time in it. We derive necessary inequalities. The [finite calculation](VALIDATION.md) separately tests them.

## 1. Two energies and one marked point

Use the chart and forward scaled time of the [earlier maximum argument](../longer-recovery/README.md). The notation is
$$
 \begin{gathered}
 m=1/128,\quad l=1-m^2,\quad x=\log(2W^{1/\gamma}Q),\quad y=\log(2Q),\quad
 E=e^x,\quad t=1-E,\quad P=1-m^2 E,\\
 X=(\tau V-1)/m,\quad H=X+mE,\quad h=H-m,\quad
 K=32768e^y,\quad D=1+mK,\quad G=128(e^{\gamma(x-y)}-1).
 \end{gathered}
$$
We use $t$ for an auxiliary variable. With the prime denoting **forward** time differentiation for now, the equations are
$$
 x'=(X-K)/D,\qquad h'=lt-mh,\qquad y'=G,\qquad X=h+mt.
$$
Define
$$
 f(x)=e^x-1-x,\quad \Phi(X)=X/m-\log(1+mX)/m^2,\quad
 U(x)=f(x)-m^2t^2/2,\quad
 \mathcal E(x,h)=h^2/2+U(x).
$$
Set $M=\max_{\mathcal K}x$ and $C=\max_{\mathcal K}\mathcal E$. By a mark we mean any point attaining $C$.

The reverse equations and the identities for $f+\Phi$ in [CONTACT §1](../right-recovery/CONTACT.md) hold at every positive $\gamma$. The maximum of $H$ gives $X<H<128$. If $M>0$, the argument from $x=M$ back to $x=0$ there gives $M<8.525$ and $f(M)<5028$. At negative $X$ we have $\Phi(X)\le f(M)$, strengthened to $\Phi(X)+f(x)\le f(M)$ for $x\ge0$. If $M\le0$, a negative minimum of $X$ is impossible because the reverse derivative there would be at most $2mX<0$. These arguments give
$$
                 M<8.525,\qquad -76<X<H<128 .                    \tag{1}
$$
In particular, none of the small-$\gamma$ lower bounds on $M$ in CONTACT is needed.

The potential $U$ has minimum zero at $x=0$ for $x\le8.53125$, by $U'=-tP$. The argument at a minimum of $y$ and the stationarity identity in [the maximum argument, §2](../longer-recovery/README.md) use only (1), the equations and $\gamma>0$. Thus
$$
 C\ge\log32768-\tfrac12(1+m)^2>9.889,\qquad y+C>-1.001
                                                                 \tag{2}
$$
on the set. At the mark,
$$
 \begin{gathered}
 A=m[(P+mh)t^2+h^2],\quad B=t(P+mlh)-m^2h^2,\qquad D\mathcal E'=KB-A,\\
 A>0,\quad B>0,\quad x<0,\quad K=A/B,\quad y>-15.5,\\
 KBG+(KB_t-A_t)t'+(KB_h-A_h)h'\le0 .                            \tag{3}
 \end{gathered}
$$
The last line is the second derivative condition, with subscripts denoting partial derivatives in $(t,h)$. The lower bound for $y$ in (3) is only at the mark.

There is a useful strengthening of the energy constraint. At a maximum with $M>0$ one has $X=K>0$, so $h=K+m(e^M-1)>m(e^M-1)$. This gives $C>f(M)$, including the contribution that $U$ subtracts. Hence if $M_0\ge2$ and $f(M_0)>C$, then $M<M_0$. With any known upper bound $M_0\ge2$ we have, for $X<0$,
$$
 \Phi(X)+f(\max(x,0))\le\min(C,5028,f(M_0)).                     \tag{4}
$$
Here $M$ must be positive because $X$ is negative somewhere. In particular if $0<z<1$ and $\Phi(-128z)>\min(C,5028,f(M_0))$ then $H>X>-128z$ throughout. The same conclusion holds for $128z\ge76$ by (1).

## 2. The difference of the two log coordinates

In this section and the next, derivatives refer to **reverse** scaled time. Write
$$
 s=x-y,\qquad F=(K-X)/(128+K),\qquad x'=128F,\quad y'=-128(e^{\gamma s}-1).
$$
At an extremum of $s$,
$$
 \exp(\gamma s)=1-F=\frac{128+X}{128+K}.
$$
For any $U_*\ge\sqrt{2C}+m$ we have $X\le U_*$ everywhere. Thus throughout $\mathcal K$,
$$
 0<e^{\gamma s}\le\min(2,1+mU_*),\qquad |G|\le128.
$$
At a maximum of $x$ we have $K=X\le U_*$. At a minimum of $h$ we have $h=128l(1-e^x)$. Consequently, whenever $a>0$ satisfies $e^{\gamma a}>1+mU_*$,
$$
 s<a,\qquad M<\log(U_*/32768)+a,\qquad 128l(1-e^M)\le\sqrt{2C}.   \tag{5}
$$
For instance when $\gamma\ge1/50$, $U_*=19$ cannot be an upper bound on $\sqrt{2C}+m$. Indeed $e^M\le(19/32768)(1+19m)^{50}$ would force the left side of the last inequality above 19.

A second use of $s$ bounds the height. Define
$$
 B_\gamma(s)=s+(e^{-\gamma s}-1)/\gamma.
$$
This function is nonnegative, increases with $\gamma$ by $e^v\ge1+v$ and increases as $s$ moves away from zero on either half-line. For a differentiable function $A_0$ of $y$,
$$
 \frac1{128}\frac{d}{d\sigma}\big(A_0(y)+B_\gamma(s)\big)
 =(1-e^{-\gamma s})\big[F-A_0'(y)+(e^{\gamma s}-1)(1-A_0'(y))\big], \tag{6}
$$
where $\sigma$ denotes reverse scaled time. This is nonnegative if $s\ge0$ and $A_0'\le F<1$, or if $s\le0$ and $F\le A_0'\le1$.

Let $b_0=-\log256$ and $J(y)=2\log\cosh((y-b_0)/2)$. If $y_{\max}>b_0$, start at a maximizer of $y$, so $s=0$. While $y\ge b_0$ we have $F>J'(y)=\tanh((y-b_0)/2)\ge0$. The compact portion with $y\ge b_0$ has a strictly positive lower bound for $F$. Hence $s$ increases from zero and $y$ decreases to $b_0$ in finite time. Applying (6) at arrival gives
$$
           J(y_{\max})\le B_\gamma(M-b_0)\le B_\gamma(14.1).
$$
The four strict upper bounds in the next table follow by comparing $J(c)$ with the right side at the upper parameter endpoint. If $y_{\max}\le b_0$ they hold directly. Here $q=40000\gamma$. The last column is an upper bound on $128(e^{37\gamma}-1)/(37\gamma)$ for the speed comparisons.

| $q$ | $y<c$ | Speed coefficient $R$ |
|---|---:|---:|
| $[100,200]$ | $-4$ | 141 |
| $[200,400]$ | $-3.375$ | 156 |
| $[400,800]$ | $-2.375$ | 191 |
| $[800,2000]$ | $-.125$ | 372 |

## 3. Four further tests at any point

**Conditional height comparison.** Suppose $M\le M_0$ and $-128z\le X\le128u$ on the whole set for $0<z,u\le1$. In terms of $D(y)=1+256e^y$ put
$$
 A_-(y)=(1+u)\log D(y)-uy,\qquad A_+(y)=(1-z)\log D(y)+zy .
$$
We have $A_-'\le F\le A_+'\le1$. Choose $b<M_0$ with $256e^b>u$. If $s\ge0,\ y\ge b$, the trajectory reaches $y=b$ with $s\ge0$, possibly at time zero, by the same argument as for $J$. Thus
$$
 A_-(y)+B_\gamma(s)\le A_-(b)+B_\gamma(M_0-b).
$$
Adding $A_+(y)-A_-(y)=(u+z)(y-\log D(y))<-(u+z)\log256$ bounds $A_+(y)+B_\gamma(s)$ as well.

If $s<0$, follow the trajectory until first reaching $s=0$. If this never occurs, $y$ increases to a finite limit and $s\to0$ along some sequence, since $y'$ has finite integral. Let $Y$ denote the resulting height in either case. By (6), $A_+(y)+B_\gamma(s)\le A_+(Y)$. If $Y\ge b$ the preceding bound applies at the arrival or compact limit point. If $Y<b$ use $A_+(Y)\le A_+(b)$. We conclude that whenever $s<0$ or $y\ge b$,
$$
 B_\gamma(s)\le B_\gamma(M_0-b)+\log\frac{D(b)}{D(y)}
   +u\log(1+e^{-b}/256)+z\log(1+e^{-y}/256).                    \tag{7}
$$
The right side is decreasing in $y$. One may use different endpoint bounds for $\gamma$ on the two sides, taking the lower one on the left and the upper on the right.

**Negative values of $H$.** If $x<0,H<0$, reverse flow reaches $x=0$ with $H$ decreasing and $0<x'<128$. With starting value $H_0$ one has $dH/dx\le m(mH_0-1+le^x)$ by the sign of the numerator. Integration gives at arrival
$$
 -X=m-H_{\rm end}\ \ge\ -H_0 +m[e^x-x+mH_0 x+m^2(1-e^x)] =v .
$$
The right side uses the starting $x$ and decreases in each of $x,H_0$. Thus $v<76$ and $\Phi(-v)\le \min(C,5028,f(M_0))$ are necessary by (1) and (4). For $H<0$ at any $x$ we can always apply (4) with $\Phi(H)\le\Phi(X)$.

**Rising flights.** Use [CONTACT (7)](../right-recovery/CONTACT.md) with any upper target $Y\le c$ and $X>-128z$ as above. From $x\le x_U<y_L\le y<Y$ a sufficient condition for reaching $Y$ in finite reverse time with $x<y$ is, for $0<g\le\gamma$ and $d=y_L-x_U$,
$$
       gd^2(1/2+gd/6)>z(Y-y_L)+(1-z)\log D(Y).
$$
That derivation uses no upper bound on $\gamma$ or $Y$. Arrival at $c$ is impossible. For the mark in (3), with $g=1/400$, $y_L=-15.5$, $z=76/128$ and $Y=0$, the test excludes $x\le-110$ since
$$
 .0025(94.5)^2(1/2+.0025\cdot94.5/6)>
 (76/128)15.5+(52/128)5.55,\qquad\log257<5.55.
$$
Here the pure arrival argument applies at $Y=0$ because $y<0$ everywhere. No estimate of $H$ along the rising flight is used for this conclusion.

**Speed.** With $2\le M_0\le8.53125$, use [CONTACT (8)](../right-recovery/CONTACT.md) with $-28\le b<Y<c$ and the coefficient $R$ of our table in place of 140. Indeed $M_0-b<37$ and $128(e^{\gamma(x-y)}-1)\le R\gamma(x-b)$ whenever $y\ge b$ and $x>y$. All other inequalities in that derivation are unchanged. If $y\ge Y$ the test starts immediately. When a rising flight is needed to reach $Y$ before the speed test, **also require** $Y\le-4.5$ so that $H\le h_0\le126$ persists to arrival, by $126m-1+e^{-4.5}<0$.

## 4. Sufficient search domain

The [sharper stationarity argument](SHARPER.md) now gives $h>-28$ and $K<130$ at the mark. The latter implies $y<-5.52$ there. For each row of the table it suffices to check
$$
 [-110,0]\times[-28,0]\times[q_{\rm left},q_{\rm right}]
 \quad\text{and}\quad
 [-110,0]\times[0,128]\times[q_{\rm left},q_{\rm right}]
$$
in $(x,h,q)$, reconstructing $y$ from (3). Every point of the trajectory through a mark has energy at most $C$ and avoids the [trapping sublevel](TRAPS.md). The numerical bounds in this note and the sharper stationarity argument use [rational comparisons](bounds.py) with [their output](bounds.txt).
