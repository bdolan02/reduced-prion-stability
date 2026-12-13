# A necessary inequality for the past of a limit point

This is an analytical comparison for the [normalized autonomous system](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/NOTE.md) from [Gabriel (2015)](https://arxiv.org/abs/1406.1807). It excludes certain states from compact positive limit sets even as the rate $a$ tends to zero. It applies to every positive real $0<a<1$. It gives no convergence conclusion on its own.

## 1. A bound without a choice of root

Work at any point of a complete trajectory in a compact subset of the positive octant. Write $b>0$, $\lambda=a/b$, $0\le p\le1$, $0\le\beta<1$, $\gamma>0$ and
$$
 D=1-\beta+\beta y^p z^{1-p},\quad P=x/D,\quad k=1+\lambda(1-x).
$$
The equations are $x'=b(k-yP)$, $(\log y)'=P-1$, $(z^\gamma)'=\gamma(y^\gamma-z^\gamma)$ in scaled time. Put
$$
 K=k/y,\quad c=(k-ay)/\lambda,\quad q=\max(1,(y/z)^\gamma).
$$
For any $0<\theta<1$ let
$$
 T=\frac{\log(1+(1-\theta)(K-a)/a)}{(1-\theta)(1-a)} .
$$
Then $K>a$, $c>0$, and if $\gamma qT<1$,
$$
 \boxed{\displaystyle
 D e^T(1-\gamma qT)^{1/\gamma}
 \le\frac{c}{(1-a)\log(1+\theta c/x)} .} \tag{1}
$$
This is a necessary condition, with $\theta$ free. No hypothesis on the instantaneous energy derivative or on the sign of $P-1$ is required.

**Proof.** A subscript $s$ denotes evaluation at lag $s\ge0$. Use the [weighted integral identities](https://github.com/bdolan02/reduced-prion-stability/blob/dbce6b5a954ed92cb990204bb53a07b2052d8c38/THIRTEENTH.md) from the one-thirteenth proof. For clarity, $k'=a(yP-k)$, so $f=(k-ay)/(1-a)$ satisfies $f'=a(y-f)$ and
$$
 f=\int_0^\infty ae^{-as}y_s\,ds>0.
$$
This proves $K>a$, $c>0$. Let
$$
 \nu=1-e^{-as}f_s/f,\quad H_0=\frac{a}{K-a},\quad
 H=H_0e^{-as}y_s/y,\quad B=H_0+\nu-H.
$$
The variable $\nu$ runs strictly increasingly from $0$ to $1$, never reaching $1$ at finite lag. Direct differentiation and $k_s=ay_s+(1-a)f_s$ give
$$
 B(0)=0,\qquad
 \frac{ds}{d\nu}=\frac1{(1-a)H},\qquad
 \frac{dB}{d\nu}=\frac{x_s}{(1-a)D_s},\qquad
 x_s=1+\frac1\lambda-e^{as}\left(1+\frac1\lambda-x-cB\right).
$$
The bracket is $e^{-as}k_s/\lambda>0$, whence $x_s\le x+cB$.

Suppose (1) fails, and write $E=D e^T(1-\gamma qT)^{1/\gamma}$. Thus
$$
 \frac{x}{c}\left(e^{c/((1-a)E)}-1\right)<\theta .
$$
As long as $B\le\theta\nu$, we have $H\ge H_0+(1-\theta)\nu$, hence $y_s\ge y$ and
$$
 s\le \frac{\log(1+(1-\theta)\nu/H_0)}{(1-\theta)(1-a)}\le T.
$$
Also $y_s\le ye^s$ since $P_s>0$. Integration of the $z$ equation now gives
$$
 z_s^\gamma=e^{\gamma s}\left(z^\gamma-\gamma\int_0^s e^{-\gamma v} y_v^\gamma\,dv\right)
 \ge z^\gamma e^{\gamma s}(1-\gamma q s).
$$
The function $e^s(1-\gamma q s)^{1/\gamma}$ starts at one and decreases weakly up to $T$ because $q\ge1$. Its power $1-p$ is at least the function itself, so $D_s\ge E$.

Consequently $dB/d\nu\le(x+cB)/((1-a)E)$, and the scalar linear comparison followed by the chord of the exponential yields
$$
 B\le\frac{x}{c}\left(e^{c\nu/((1-a)E)}-1\right)
 \le\nu\frac{x}{c}\left(e^{c/((1-a)E)}-1\right)<\theta\nu
 \quad(0<\nu<1).
$$
The initial derivative is strictly below $\theta$ by the same exponential bound, since $D\ge E$. A first contact is impossible. Thus the estimate holds up to every $\nu<1$ and contradicts $s\to\infty$ as $\nu\uparrow1$. This proves (1).

## 2. A concrete exclusion with a log-squared condition

Suppose $0<a\le1/18$ and $\lambda\ge5/2$. Define
$$
 T_*=\frac{720}{119}\log\!\left(1+\frac{7(1+\lambda)}{40a}\right).
$$
If
$$
 0<\gamma\le\frac1{10T_*^2+T_*},
$$
no such trajectory can contain a point with $x\le2/5$ and $1\le y\le z$.

To see this, put $\theta=33/40$. Here $D\ge1$, $q=1$, $K\le1+\lambda$ and $T\le T_*$. Since $\log(1-u)\ge-u-u^2/(2(1-u))$ for $0\le u<1$ by the power series,
$$
 e^T(1-\gamma T)^{1/\gamma}
 \ge \exp\!\left(-\frac{\gamma T^2}{2(1-\gamma T)}\right)
 \ge e^{-1/20}\ge19/20 .
$$
While $0\le B\le\theta\nu$ we have
$$
 x+cB=x(1-B)+(1+(1-ay)/\lambda)B
 \le \tfrac25(1-B)+\tfrac75B=\tfrac25+B .
$$
Use this affine majorant in the previous proof. The resulting upper chord coefficient is at most
$$
 \frac25\left(\exp(360/323)-1\right)<0.819280<\frac{33}{40}.
$$
Again the bound holds from the initial derivative onward and forces bounded lag for all $\nu<1$, a contradiction.

In particular, for $n\ge19$, $1/n\le a\le1/(n-1)$, $5/2\le\lambda\le4$ and $0<\gamma\le1/(200n)$ this excludes **every** such state. Indeed,
$$
 T_*\le\frac{720}{119}\log(1+7n/8)<4\sqrt n.
$$
The last comparison holds at $19$ by $2<\log(141/8)<23/8$. The ratio $\log(1+7n/8)/\sqrt n$ decreases thereafter, by differentiation and the lower bound two on the logarithm. Hence $10T_*^2+T_*<160n+4\sqrt n<200n$. This covers the particular test $x=2/5$, $y=z=1$, $\lambda=3$, $\gamma=1/(200n)$ where the instantaneous derivative argument fails. Larger exponents outside the displayed bounds require a separate argument. [Rational constants](past.py) · [Output](past.txt)

## 3. A singular limit

Take a sequence of the points in Section 1, with $a\to0$, $\lambda\to\lambda_*\in(0,\infty]$, $x\to x_*\in(0,1)$ and $y,z$ in a fixed compact subinterval of $(0,\infty)$. Assume
$$
 \gamma\log^2\big((1+\lambda)/a\big)\longrightarrow0 .
$$
Then for $c_*=1-x_*+1/\lambda_*$, with $1/\infty=0$,
$$
 \limsup D\le\frac{c_*}{\log(1+c_*/x_*)}.
$$
Indeed, for each fixed $\theta<1$ positive, $T=O(\log((1+\lambda)/a))$, $q-1=O(\gamma)$, and $\gamma qT\to0$. The logarithm of the factor $e^T(1-\gamma qT)^{1/\gamma}$ lies between $-(q-1)T-\gamma q^2T^2/[2(1-\gamma qT)]$ and zero, hence tends to zero. Pass to the limit superior in (1), then let $\theta$ increase to one. If $\lambda_*=\infty$ this yields
$$
 \limsup D\le\frac{1-x_*}{-\log x_*}<1.
$$
The common bounds on $y,z$ are hypotheses of this limit statement. Compactness for each individual parameter choice does not imply a common bound along a sequence.

## 4. Removing the compact-range hypothesis when $y,D\ge1$

Assume $0<\beta<1$ and $d=1-p>0$. At a point with $y\ge1$ and $D\ge1$, let $L=\log((1+\lambda)/a)$. For any fixed $0<\theta<1$,
$$
 y< k/a\le e^L,\qquad z\ge y^{-p/d},\qquad
 1\le q\le e^{\gamma L/d},\qquad
 T\le \frac{L}{(1-\theta)(1-a)} .
$$
Indeed $K>a$, and $D\ge1$ forces $y^p z^d\ge1$. The bound on $T$ follows from $1+(1-\theta)(K-a)/a\le K/a\le e^L$.

**Finite exclusion.** When $0<a\le 1/18$, $\lambda\ge5/2$ and $\gamma L^2\le d/1000$, these points must satisfy $x>2/5$, with no ordering required between $y$ and $z$. For $\theta=33/40$, $L\ge\log(63)>4$, $T\le(720/119)L<6.1L$. Since $0\le\gamma L/d<1/4000$, the power series bound $e^u\le1/(1-u)\le1+2u$ for $0\le u\le1/2$ gives $q\le1+2\gamma L/d<1.01$. Thus $\gamma qT<0.002$ and
$$
 (q-1)T+\frac{\gamma q^2 T^2}{2(1-\gamma qT)}
 \le\frac{12.2}{1000}+\frac{6.1^2\cdot1.01^2}{2000\cdot0.998}
 <0.032<1/20.
$$
Hence $E\ge19/20$ as in Section 2. Its affine comparison rules out $x\le2/5$.

**Limit exclusion.** Along any sequence of such points with $y,D\ge1$, $0<\beta<1$, $d>0$, assume
$$
 a\to0,\qquad \lambda\to\infty,\qquad
 \gamma L^2/d\to0 .
$$
Then $\liminf x\ge1$. In particular this holds if $d$ stays bounded below by a positive constant and $\gamma L^2\to0$. The finite thresholds in the preceding paragraph are not needed as assumptions here.

For each fixed $0<\theta<1$, the preceding bounds give $T=O(L)$, $q-1=O(\gamma L/d)$ and $\gamma qT\to0$. The logarithmic loss bounded in Section 3 tends to zero, so (1) gives
$$
 1\le\liminf\frac{c}{(1-a)\log(1+\theta c/x)}.
$$
If a subsequence has $x\to x_*\in[0,1)$, use $0<c\le1-x+1/\lambda$ in this expression. The ratio $c/\log(1+\theta c/x)$ is increasing in each of $c$ and $x$, by $\log(1+u)>u/(1+u)$ for $u>0$. When $x_*=0$, replacing $c$ by $1+1/\lambda$ gives an upper bound tending to zero, a contradiction. When $0<x_*<1$, replacing $c$ by $1-x+1/\lambda$ and then letting $\theta$ increase to one yields $1\le(1-x_*)/(-\log x_*)<1$, also impossible. Since $x>0$, this proves the limit claim without common bounds on $y$ or $z$.

In fact $x\to1$, since $k>ay>0$ already gives $x<1+1/\lambda$. The existence of sequences of nonequilibrium points satisfying these hypotheses is not asserted.
