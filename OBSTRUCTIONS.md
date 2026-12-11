# Two limits of the filter arguments

## The isolated average

The calculation below concerns **only the last two equations** with prescribed positive $P$. The first equation is essential to the open question.

Write $h=P-1=(\log y)'$, $j=w-1=(\log z)'$, $w=(y/z)^\gamma$, $\sigma=\beta r/D$, $k=ph+(1-p)j$. For any stationary average with vanishing total derivatives, one has

$$
\left\langle h(\log D)'\right\rangle=
\left\langle \sigma\left[p h^2+(1-p)j^2-\frac{1-p}{\gamma}(1-\sigma)k L(w)\right]\right\rangle .
$$

Indeed $(\log D)'=\sigma k$, $\sigma'=\sigma(1-\sigma)k$ and $hj=j^2+L(w)'/\gamma$, for $L(w)=w-1-\log w$. The last term can be adverse only when $k>0$.

### Explicit sign reversal for prescribed input

Take $p=0$, $\alpha=\beta=1/2$, $\gamma=1/100$. Define a periodic continuous piecewise linear $j$ by the following segments.

1. Increase from $-1/100$ to $1/2$ at slope $1/100$ for 51 units.
2. Return to $-1/100$ at slope $-1/200$ for 102 units.
3. Stay at $-1/100$ for $7497/2$ units.

The total integral is zero since the ramps contribute $153(49/200)$ and the dwell cancels that value. Let $z'/z=j$ with $\max z=1$, $w=1+j$, $y=zw^{100}$ and $P=w+100j'/w$. Then $P>0$ almost everywhere, as $w\ge99/100$ and $100j'\ge-1/2$. The two equations hold on each piece.

Consider the period integral of $h(\log D)'$, where $D=(1+z)/2$. On the descending ramp, $z=\exp(-100j^2)$ by integration from its maximum at $j=0$. For $0\le j\le1/5$, $h=j-1/[2(1+j)]\le-13/60$. On that segment $\log D$ increases by $\log 2-\log(1+e^{-4})>2/3-1/50$. Its negative contribution exceeds $0.14$ in magnitude.

On the earlier part of the descending ramp $1/5<j\le1/2$, $h\le1/6$ and $\log D$ rises by less than $e^{-4}<1/50$. On the negative part $-1/100\le j<0$, $|h|<1$ and $\log D$ falls by at most $1/100$. On the dwell the total opposing contribution is at most $(\log 2)/100<1/100$. The rising ramp ends at $z=e^{-25}$, which is also its largest $z$ since the net change in $\log z$ is positive. There $|h|<2$ and the total variation of $\log D$ is at most $2e^{-25}$. These terms together are below $0.03$. Consequently the period integral is strictly negative. The elementary bound $e^4>50$ follows by summing the exponential series through degree seven.

Periodic smooth approximation also works. Convolution with a nonnegative smooth approximate identity preserves zero mean, the range of $j$ and the derivative bounds. With the same normalization of $z$, the smooth variables converge uniformly and $P$ converges almost everywhere with a common bound. The integral converges by dominated convergence.

Thus a nonnegative sign for the full autonomous equations, if true, must use more information such as the first equation or a coupled balance. Setting $x=DP$ in this example does not impose that first equation.

## The rescaled primitive

Use Section 7 of [the main note](NOTE.md), writing $\ell=b/\kappa$ as there. Even allowing an arbitrary nonnegative constant multiplier for $f>1$, the derivative need not be nonpositive on the full state space. Set $p=0$, $\gamma=1/2$, $a=1/4$, $b=1/1000$, $\alpha=\beta=1/2$, $y=1/10000$, $z=1$, $f=100$, and $x=1-bY-\ell F=7039999/10000000$. Then $D=1$, $R=0$, $H(f)=567$, $C=99/200$. Direct substitution gives

$$
-\frac{D}{\ell}U'=-\frac{97680033}{1000000}-m(f)\frac{2226609}{10000}<0 .
$$

This rules out a global pointwise proof with these constant multipliers. The state has not been shown to belong to a limit set, and there is no instability claim.

[Exact checks](rescale.py) cover the arithmetic of both examples and the sufficient conditions in Section 7.
