# Two tighter restrictions at a maximum of the energy

[bdolan02](https://github.com/bdolan02) · Mathematical analysis and checks with OpenAI Codex (GPT-6)

Consider a compact two-sided invariant set as in the extended maximum argument, on $1/400\le\gamma\le1/20$. Use the notation of [the energy maximum](../longer-recovery/README.md), equations (2), (4)–(7) and (9), with the [height and flight bounds for these four bands](ESTIMATES.md). In particular, at an energy maximum $x<0,\ t=1-e^x>0,\ B>0,\ K=A/B,\ K=32768e^y$. On the whole set $X>-76,\ y<0$. Here $C=\max\mathcal E$, $M=\max x$, $f(x)=e^x-1-x$, $m=1/128$, $l=1-m^2$, and
$$
 \Phi(X)=X/m-\log(1+mX)/m^2.
$$

## A restriction using negative $X$

If $X<0$ anywhere then $M>0$, by the strict reverse derivative at a minimum of $X$ if $M\le0$. The negative-branch bound from [CONTACT §1](../right-recovery/CONTACT.md) gives $\Phi(X)\le f(M)$. At a maximizer of $x$ we have $h=K+m(e^M-1)>m(e^M-1)$, hence $C>f(M)$. This implies $\Phi(X)<C$ whenever $X<0$.

Start at any point with $x<0,\ X<0$. In reverse time $X'\le2mX<0$ and $x'=(K-X)/(1+mK)\ge-X>0$ until $x=0$, which is reached in finite time. Writing $d=-x$ for the initial distance, the slope obeys
$$
 -\frac{dX}{dx}-m(1-mX)=\frac{(1+mX)(1-mX-e^x)}{K-X}>0 .
$$
Thus with the starting value $X$ on the right,
$$
 76>-X_{\rm end}>(128-X)e^{m^2 d}-128
          \ \ge\ -X+m(1-mX)d.                                     \tag{1}
$$
A lower bound on the middle expression, followed by monotonicity of $\Phi$ on $X<0$, supplies a trajectory test without integration. It applies even when the initial $H$ is nonnegative. Equivalently integrate $dH/dx\le m(mH-1+le^x)$ with the factor $e^{-m^2x}$ when $H<0$, retaining $H$ instead of its initial upper bound. For a purely polynomial sufficient test, replace the exponential in (1) by any lower Taylor sum at the nonnegative argument.

**Claim.** At an energy maximum $h>-28$.

Suppose $u=-h\ge28$. Then $B\le1$, $K\ge m u^2>6$, and $y>-9$. With $L=76,\ y_L=-9,\ x_U=-90,\ Y=0,\ g_0=1/400$, the pure arrival comparison [CONTACT (7)](../right-recovery/CONTACT.md) excludes $x\le-90$. Indeed
$$
 g_0\,81^2(1/2+g_0\,81/6)>(76/128)9+(52/128)5.55,
 \qquad \log257<5.55 .
$$
Here only arrival is needed, so no preservation of an upper bound on $H$ through the flight is assumed. Arrival at zero contradicts $y<0$.

Hence $d=-x<90$, $C\le u^2/2+d$. Put $v=u-m$. At this point $X=h+mt<-v<0$, so (1) gives $-X_{\rm end}>v+m(1+mv)d$. Since $z\mapsto\Phi(-z)$ is convex with derivative $z/(1-mz)$, its tangent at $v$ and its series there give
$$
 C>\Phi(X_{\rm end})\ge T(v)+\frac{mv(1+mv)}{1-mv}d,\qquad
 T(v)=v^2/2+v^3/384+v^4/65536.
$$
The function $T(u-m)-u^2/2$ is increasing for $u\ge28$, since its derivative is $-m+mv^2+m^2v^3>0$. It exceeds 66 at 28. The increasing coefficient of $d$ exceeds $1/3$ already at 28. Therefore $C>u^2/2+66+d/3>u^2/2+d$, a contradiction.

## Height on the stationary surface

Use the forward scaled time of the energy argument. Write $r=mh$, so $-28m\le r\le1$. Assume $K\ge130$. Then $x'<0,\ t'>0$. Stationarity gives
$$
 t(P+lr)=r^2+A/K\le(1+128/K)r^2+2m/K,\qquad P+lr\ge l(1+r).
$$
The curvature expression that must be nonpositive is
$$
 KBG+(KB_t-A_t)t'+(KB_h-A_h)h'.                                  \tag{2}
$$
We have $B_t\ge l(1+r)>.609$, $B\le t B_t$, and $A_t=m[m^2t^2+2(P+mh)t]<.032$. In particular $KB_t-A_t>.999KB_t$. For $h>0$, stationarity gives $h'=tP x'/h<0$. Consequently $lt<mh$, $B_h=m(lt-2mh)<0$, $A_h>0$, and the last term in (2) is positive. For $h\le0$, $B_h\ge0,\ A_h\le m^2,\ 0\le h'\le2$. The last term in (2) is then at least $-2m^2$.

For $K\ge256$, the preceding bound on $t$ gives $t<.751$ by checking both endpoints in $r$ for the resulting convex quadratic. We have $x'\le-128/3,\ E>.249,\ t'>.249\cdot128/3,\ G\ge128\gamma x>-9$, using $y<0$. Hence the first two terms of (2) sum to more than $KB_t(.999\cdot.249\cdot128/3-9\cdot.751)>3KB_t$, a contradiction.

For $130\le K\le256$, the following inequality holds at the four corners, even using $r\in[-50m,1]$,
$$
 l(1+r)K(1-K/32768)-(K+128)r^2-2m>0.
$$
The left side is concave in each variable separately, so the inequality holds on the rectangle. Thus $t<1-K/32768$, or $e^x>e^y$. In particular $G>0$. For $h>0$ every grouped term of (2) is positive. For $h\le0$, $X\le m,\ -x'\ge(130-m)/(1+130m)>64$, so $t'>64\cdot130/32768>1/4$. This overwhelms $2m^2$ in (2). Both cases are impossible.

We have proved $K<130$, hence $y<-5.52$ at the mark. With the earlier $x>-110$ this gives the two sufficient closed rectangles
$$
 [-110,0]\times[-28,0],\qquad [-110,0]\times[0,128]
$$
in $(x,h)$, before the graph restrictions. These are necessary conditions only. The strict scalar comparisons are verified in [bounds.py](bounds.py).
