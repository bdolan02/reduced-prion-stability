# A shifted average for the simultaneous regime

For the normalized [autonomous equations](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/NOTE.md) of [Gabriel (2015)](https://arxiv.org/abs/1406.1807), use $a=b\in(0,1/14]$, $c=\gamma/b\in(0,1/200]$, $0<\beta\le1/2$, $\alpha=1-\beta$, $0\le p<1$, $\rho=1-p$. Write
$$
 u=\log y,\quad v=\log z,\quad Y=y-1,\quad
 D(s,v)=\alpha+\beta e^{ps+\rho v},\quad d_s=D(s,v)-\alpha,\quad
 q_s=(e^{cb(s-v)}-1)/b.
$$
At $s=u$ omit subscripts. The system is $x'=b(2-x-y x/D)$, $u'=x/D-1$, $v'=bq$. Work on a complete compact positive trajectory. Write $m=1-b$.

## Graph and energy

Choose $\hat y(v)>0$ from $m(\hat y-1)+D(\log\hat y,v)-1=0$. Put $C=m(1-\hat y)$, $d_*=\beta+C$, $\Delta=d_u-d_*$, $w=u-v$, $k=1/2$. Let
$$
 r=1+b-x-by+C-b k u,\quad B=Y+k u,\quad
 H=mY+C-bk u+C_v q,\quad
 J=\Delta+bB .
$$
Then $u'=-(r+J)/D$ and $r'=b[H-r-k u']$. Define
$$
 F(u,v)=D H+k J,\qquad
 W_u=F,\qquad
 W_v(v,v)=C_v B(v)+C_v(\beta e^v-d_*)/b+k C/c .
$$
Here $B(v)=e^v-1+kv$. Existence follows by taking $\int_v^u F(s,v)\,ds$ plus an antiderivative in $v$ of $F(v,v)+W_v(v,v)$. The energy $\mathcal E=r^2/(2b)+W$ has
$$
 -\mathcal E'=(1-k/D)r^2+J H+kJ^2/D-bqW_v .
$$
Consequently
$$
\begin{aligned}
 -\mathcal E'/b={}&(1-k/D)r^2/b+kJ^2/(bD)
 +B(mY+C-b k u)-k C q/c\\
 &+m(y-\hat y)\Delta/b-k u\Delta
 + C_v(d_u-\beta e^v) q/b-q\int_v^u K(s,v)\,ds , \tag{1}\\
 K(s,v)={}&\rho d_s\big[m(e^s-1)+C-b k s+k\big]
 +(D(s,v)-2k-e^s) C_v\\
 &+(\rho d_s C_v+D(s,v) C_{vv}) q_s-D(s,v) C_v c e^{cb(s-v)} .
\end{aligned}
$$
Indeed $K=F_v-C_v(e^s+k)$ and the terms of (1) containing $C_v$ outside $K$ have nonnegative sign. The advantage is that the leading size $1/b$ terms are nonnegative for all $p$. Only the residual integral and the two scalar products need a comparison.

For $0<z\le1.51$, implicit differentiation gives
$$
 R=d_* /(m\hat y),\quad C_v=\rho d_* /(1+pR),\qquad
 C_{vv}=\rho C_v(1-pR^2)/(1+pR)^2 .
$$
For $v\ge0$, $1\le e^{\rho v}\le1.51$ and $0\le C\le\beta(e^{\rho v}-1)\le .255$. For $v\le0$, $0\le-C\le\beta(1-e^{\rho v})$. In both cases $\hat y-1$ has the opposite sign to $z-1$, and $|C|\le\beta |z-1|$. We will use the range $-.64\le b u,bv\le.25$.


## Bounds on the compact set

All finite decimals below denote rationals. We claim
$$
 x+by\le2,\quad z\le1.51,\qquad -.64\le b u,b v\le .25. \tag{2}
$$
Use the [positive orbit and stability estimates](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/FILTERS.md) and take extrema on a compact invariant set in the positive octant. The sum $S=x+by$ has derivative $b(2-x-y)$, giving the first bound at its maximum. At extrema of $z$, $y=z$. At a maximum of $z$, write angle brackets for the exponential average into the past with density $\gamma e^{-\gamma t}$. Then $z^\gamma=\langle y^\gamma\rangle$, $\langle y\rangle\ge z$, $\langle u\rangle\le v$ and $\langle x/D\rangle=1+\gamma(u-\langle u\rangle)\ge1$. Thus $\langle x\rangle\ge\alpha$. Integration of $S'$ gives
$$
 2b=\gamma S+(b-\gamma)\langle x\rangle+b(1-\gamma)\langle y\rangle
 \ge b z+(b-\gamma)\alpha.
$$
Consequently $z\le2-(1-c)\alpha\le1.5025$. The upper logarithmic bounds follow from $b\log(2/b)\le(\log 28)/14<.25$.

While $y\le1/5$, we have $D\le1.255$ and $V=S-b/5\le x$ satisfies $V'\ge b(1.8-V)$. From entry at $y=1/5$ we have $V\ge1.8(1-e^{-bt})$ at elapsed time $t$ until exit. An excursion with unbounded past gives $V\ge1.8$ by taking arbitrarily early starting times, incompatible with a minimum of $y$ there. Integrating the positive part of $1-1.8(1-e^{-bt})/1.255$ bounds the fall in $u$. Hence
$$
 -b\min u\le b\log5+1+\frac{1.8-1.255}{1.255}\log(1-1.255/1.8)<.64
$$
when $\min y<1/5$. The other case is immediate. This finishes (2). In particular all $s$ between $u,v$ satisfy
$$
 q_s=c(s-v)M_s,\qquad .99\le M_s=\int_0^1 e^{cb(s-v)r}\,dr\le1.01 .
$$

## Scalar terms in the drift

Write $L=uY$, $T=Cv$ where juxtaposition in $Cv$ denotes a product and $C_v$ denotes a derivative. Both $L,T$ are nonnegative. We have $.72\le\hat y\le1.54$, $|\log\hat y|\le.44$, $0<d_*\le .755$, $R\le1.13$. If $p\ge1/2$, the graph bound $C\le\frac12(\sqrt{1.51}-1)<.115$ gives $R<.76$. In particular $pR^2<1$ and
$$
 0\le C_{vv}\le\rho C_v,\qquad C_v\le1.51\rho\beta,\qquad
 C^2\le .76T.
$$
The last inequality uses $|z-1|\le1.51 |v|$. For $v\ge0$, $C\ge\rho\beta v/2.13$ by integrating $C_v$. For $v<0$ we will also use
$$
 \beta(1-e^{\rho v})\le1.54|C|,\qquad
 C_v\le1.54\rho\beta e^{\rho v}. \tag{3}
$$
The first follows from $|C|=\beta(1-e^{\rho v}\hat y^p)$ and $\hat y^p-1\le\hat y-1=|C|/m$.

The first two scalar expressions in (1) give
$$
 B(mY+C-b k u)-k C q/c
 =mY^2+k(m-b)L-bk^2 u^2+CY+kM_u T+k(1-M_u)Cu.
$$
Use $b |u|/|Y|\le b+b u_-\le.712$, with $u_-=\max(0,-u)$, by $t/(1-e^{-t})\le1+t$. Use $CY\ge-.70Y^2-C^2/2.8$ and $|Cu|\le L+T$. For the latter, when $|u|\ge1$, $|Y|\ge1-e^{-1}>.5\ge |C|$. When $|u|\le1$, $u^2\le2L$ suffices. Therefore the displayed expression is bounded below by
$$
 .22Y^2+.24 L+.21T . \tag{4}
$$

Monotonicity and concavity give $|\Delta|\le(d_*/\hat y)|y-\hat y|\le1.06|y-\hat y|$ and $\Delta(y-\hat y)\ge0$. With $\hat u=\log\hat y$ we have $k|\hat u|\le .75 |C|$ and
$$
 b k |u-\hat u|\le \frac{k}{.72}(b+b|\hat u|+bu_-)|y-\hat y|\le .52|y-\hat y|.
$$
Thus by a square comparison
$$
 m(y-\hat y)\Delta/b-k u\Delta
 \ge \frac{.40}{1.06 b}\Delta^2-.75|C\Delta|
 \ge-\frac{1.06 b\cdot .75^2}{1.6} C^2 \ge-.021T . \tag{5}
$$

## The integral when $u<v$

Let $l=v-u>0$. The cost $q\int_v^u K\,ds$ is $|q|\int_u^v K\,ds$. Here $|q|\le c l$ and $q_s\le0$. If $v\le0$ then $D(s,v)\le1$ and $-m+C-bks+k<0$ by (2). Hence
$$
 K\le\rho d_s e^s,\qquad
 |q|\int_u^v K\,ds\le c|u|\beta(1-y)\le.003 L .
$$

Suppose $v>0$, so $v<.42$. The integral of $\rho d_s[-m+C-bks+k]$ is nonpositive. For $s\ge0$ this is immediate, and for $s\in[u,0]$ the increasing weight $d_s$ gives weighted mean $-s\le |u|/2$. This follows by pairing the two halves of the interval. Use $-m+C+k+.64k/2<0$. Therefore
$$
 \int_u^v K\,ds\le
 \int_u^v \left[\rho d_s e^s+(D(s,v)-1) C_v +D(s,v) C_{vv}q_s\right]ds . \tag{6}
$$
When $l\le2$, the upper bound on the integrand on the right is $(1.51^2+.255\cdot1.51)\rho\beta$. Thus the cost is at most $.014\rho\beta\,l^2\le .034L+.061T$, using $l^2\le2(u^2+v^2)$, $u^2\le2.32L$ for $u\ge-2$, and $\rho\beta v^2\le2.13T$.

When $l>2$, $u<-1.58$ and $l\le1.61L$. The first term of (6) integrates to at most $.755\cdot1.51<1.15$. For $p\ge1/20$, the second term can be positive only on an interval of length at most $v/p$, since $ps+\rho v>0$ there. Its integral is at most $.255\cdot .755\cdot .42\cdot20<1.62$. For $p\le1/20$, $C_{vv}\ge .78 C_v$ by the formula for $R$. Wherever $D(s,v)>1$, the last two terms are together bounded by $C_v[.255-.77c(v-s)]$. Elsewhere their sum is nonpositive. The integral of the positive part is at most $.755\cdot .255^2/(1.54c)$. Multiplying by $c l$, in either case the cost is at most $.063 L$.

## The integral when $u>v$

Now put $l=u-v>0$, $c_0=.0051$. We have $d_s=\beta e^s e^{-\rho(s-v)}$, $D(s,v)-1-e^s\le0$, $q_s\le c_0(s-v)$ and $-m+C-bks+k\le0$. For the latter, if $s<0$ use $C\le0$ as well as (2). Hence
$$
 K\le \rho d_s e^s+(1+2d_s)\rho C_v c_0(s-v) .
$$
The first term, after integration and multiplication by $q$, costs at most
$$
 c_0 \rho\beta y^2 e^{-\rho l}l\min(l,1)
 \le c_0\beta y^2\min(\rho l^2,1).
$$
Let $u_+=\max(0,u)$, $v_-=\max(0,-v)$. Since $l\le u_++v_-$, use $\min(\rho l^2,1)\le2u_+^2+2\min(\rho v_-^2,1)$. By (3), $\beta\min(\rho v_-^2,1)\le2.5T$ using $1-e^{-t}\ge(1-e^{-1})\min(t,1)$ and $0<\rho\le1$. Applying $y^2\le2Y^2+2$ with the trivial bound one in the $Y^2$ term and $u_+^2\le Y^2$ in the other gives at most $.016 Y^2+.051T$.

For the remaining terms note
$$
 \rho C_v l^3\le 4(\rho C_v u_+^3+\rho C_v v_-^3)\le4(Y^2+2.4T).
$$
Here $u_+^3\le Y^2$ by $e^u-1\ge u(1+u/2)$ when $u\ge0$. The second estimate uses (3) and $t^2\le e^t-1$ for $t\ge0$, which follows by $e^t\ge 2t$. The constant part of $1+2d_s$ costs at most $c_0^2\rho C_v l^3/2$. For $y\le2$ the same bound multiplied by three covers both parts, since $2d_s\le y$.

If $y>2$, the part with $2d_s$ costs at most
$$
 c_0^2 \rho C_v y e^{-\rho l} l^2\min(l,1/p)
$$
with $1/0=+\infty$. For $p\le1/2$, $l^3e^{-\rho l}\le216e^{-3}<11$ and $y\le2Y^2$. For $p\ge1/2$ use $\rho C_v v_-^2\le1$ from (3) and $t^2 e^{-t}\le1$, so $\rho C_v l^2\le2(u_+^2+1)\le2(y+1)$. Then $4y(y+1)\le24Y^2$. In all cases the integral cost, including the first term, is bounded by $.017Y^2+.052T$.

## Conclusion

By (1), (4), (5) and the three bounds on the integral, the derivative satisfies
$$
 -\mathcal E'/b\ge (1-k/D)r^2/b+.20Y^2+.17L+.12T.
$$
The term $1-k/D$ is strictly positive, including when $\beta=1/2$, and $T=0$ forces $z=1$. Zero drift requires $y=z=1$ and $r=0$, hence $x=1$. A minimum of $\mathcal E$ on the compact omega-limit set gives the equilibrium. The [local stability result](https://github.com/bdolan02/reduced-prion-stability/blob/ab4bf3c7f1c0f1664cbab15b8bbef7f66694d20b/FILTERS.md) implies convergence and Lyapunov stability. Maxima and minima give the same conclusion on any compact positive invariant set.

