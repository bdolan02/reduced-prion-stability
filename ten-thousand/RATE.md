# The sharp exponential rate on compact sets of starting states

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

We use the fixed line of [Gabriel’s autonomous equations](https://doi.org/10.3934/mbe.2015.12.789) through [Taprooted’s example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453), with the system and parameters as in [the stability proof](EXTENSION.md). Time $t$ here is the **original** time of that system. Write $e=(4202496/257,1,1/514)$ for the equilibrium and $\phi_\gamma(t,x)$ for the solution from a positive state $x=(V,W,Q)$. Set
$$
 g=1/10000,\qquad I=[g,1/1250],\qquad J=[g,1/640].
$$

**Theorem.** There is a positive, strictly increasing rate $\rho$ on $J$ with the following properties.

* For every compact set $K\subset(0,\infty)^3$ there is a finite constant $C_K$ such that
$$
 \|\phi_\gamma(t,x)-e\|\le C_K e^{-\rho(\gamma)t}\|x-e\|
 \qquad(x\in K,\ \gamma\in I,\ t\ge0). \tag{1}
$$
* On the larger interval $J$, the bound holds for all initial states in a fixed neighborhood of $e$, with a uniform constant. For any fixed $\gamma\in J$ no larger rate can satisfy such a bound on a neighborhood of $e$.
* The best common exponent in (1) is $\rho(g)$, satisfying
$$
 0.000050013149848970877183 < \rho(g)
 < 0.000050013149848970877184 .
$$
In particular $1/20000$ is a slightly weaker simple rate. No fixed positive rate admits one finite constant for the **entire** open positive octant, even at a single fixed exponent.

Here and below the norm is Euclidean. The assertion about compact sets uses the [joined global theorem](README.md). The local assertion on $J$ uses only the linearization and smooth dependence. The local rate continues to increase up to the parameter of the periodic example, so the local estimate alone cannot establish global attraction.

## 1. Three simple eigenvalues

Use $a=1/16384$, $b=1/8404992$, $A=a+b$, $\alpha=257/513$, $\beta=256/513$. The symbol $A$ here denotes the coefficient $a+b$ throughout this note. The notation in [the entry lemma](ENTRY.md) is local to that proof. In particular $A=2\alpha a$ and $2\beta a=a-b$. In the [normalized coordinates](ENTRY.md) $(V/V_*,\log(W^{1/\gamma}Q/Q_*),\log(Q/Q_*))$ the Jacobian at equilibrium is
$$
 \begin{pmatrix}
 -A&-b&b\beta\\
 1&0&-\beta\\
 0&\gamma&-\gamma
 \end{pmatrix}.
$$
The change of coordinates is smooth with smooth inverse, so this is similar to the original Jacobian. Its characteristic polynomial is
$$
 P_\gamma(z)=z^3+u z^2+v z+\gamma(b+a\beta),\qquad
 u=A+\gamma,\qquad v=b+(A+\beta)\gamma .
$$
The [Hurwitz calculation](EXTENSION.md) gives negative real parts. For $h=1/640$ we have $3b>A^2$, $A+h<b+\beta$ and, for all real $z$,
$$
 P'_\gamma(z)=3(z+u/3)^2+v-u^2/3,\qquad
 v-u^2/3=b-A^2/3+\gamma(A+3\beta-\gamma)/3
 > g(A+3\beta-h)/3>400b .
$$
Thus the roots are a simple real root $-w$ and a conjugate pair $-r\pm i\omega$ with $w,r,\omega>0$. These are smooth functions of $\gamma$ and
$$
 r=(A+\gamma-w)/2,\qquad
 \omega^2=v-u^2/3+(w-r)^2/3>400b>1/150^2 .
$$
In particular even equal **real parts** never cause a repeated eigenvalue.

## 2. The slowest rate changes from the conjugate pair to the real root

Define $\rho(\gamma)=\min(w(\gamma),r(\gamma))$. Since $P_\gamma(-a)=b(1-a)(\gamma-a)>0$, we have $a<w<A+\gamma<b+\beta$. Write
$$
 Q(w)=w^2-(A+\beta)w+b+a\beta .
$$
The equation $P_\gamma(-w)=0$ gives $\gamma Q(w)=w(w^2-Aw+b)>0$ by $A^2<4b$. Also
$$
 Q(w)=b(1-a)+(w-a)(w-b-\beta)<b .
$$
Consequently
$$
 0<w'(\gamma)=\frac{Q(w)}{P'_\gamma(-w)}<\frac1{400},
 \qquad \frac{399}{800}<r'(\gamma)<\frac12 .
$$
Both rates and their minimum are strictly increasing. At $\gamma=2a=1/8192$,
$$
 P_{2a}(z-a)=(z+b)(z^2+a(1-a)),
$$
so $w=A$, $r=a$, $r-w=-b$. Since $397/800<(r-w)'<1/2$, the unique crossing $\gamma_c$ lies in
$$
 2a+2b<\gamma_c<2a+800b/397<71/320000 .
$$
On the lower side the slower decay is from the conjugate pair, on the upper side from the real eigenvalue. The crossing concerns the linearized rates. It is unrelated to a loss of stability. It satisfies
$$
 P_{\gamma_c}\big(-(A+\gamma_c)/3\big)=0,\qquad
 0.000122308964178812110218<\gamma_c<0.000122308964178812110219 .
$$
The polynomial in this test has the sign of $w-r$, since its argument differs from the real root by $2(w-r)/3$. At $g$ the rate is $r(g)$, the unique real zero in $s$ of $P_g(2s-A-g)$. The [exact script](rate.py) evaluates signs at rational endpoints. It also checks the identities above by interpolation on grids exceeding their coordinate degrees. Run python3 -I -B rate.py and compare with [rate.txt](rate.txt).

## 3. Attaining the linearized rate for the nonlinear system

Write $L_\gamma$ for the original Jacobian at $e$. For each eigenvalue $\lambda$ its spectral projection is
$$
 \Pi_\lambda=\prod_{\mu\ne\lambda}\frac{L_\gamma-\mu\,\mathrm{Id}}{\lambda-\mu}.
$$
The three eigenvalues are simple and uniformly separated on the compact interval $J$. The projection norms are uniformly bounded. For some $B\ge1$ this gives
$$
 \|\exp(tL_\gamma)\|\le B\,e^{-\rho(\gamma)t}\qquad (t\ge0,\ \gamma\in J).
$$
Smoothness on a common closed ball of radius $R>0$ about $e$ inside the positive region bounds the nonlinear remainder by $D\|z\|^2$ there, uniformly for $\gamma\in J$, where $z=\phi_\gamma(t,x)-e$. Take $D>0$. Variation of constants for $U(t)=e^{\rho(\gamma)t}\|z(t)\|$ gives, while in the ball,
$$
 U(t)\le B\|z(0)\|+BD\int_0^t e^{-\rho(\gamma)s} U(s)^2\,ds.
$$
Choose $\varepsilon>0$ with $2B\varepsilon<R$ and $4B^2D\varepsilon<\rho(g)$. If $0<\|z(0)\|\le\varepsilon$, then as long as $U\le2B\|z(0)\|$, the right side is strictly less than $2B\|z(0)\|$. There can be no first equality or exit from the ball. The equilibrium itself satisfies the bound trivially. This proves the uniform local assertion at the exact rate, without a loss in the exponent.

Now take $K$ as in (1). For every $(\gamma,x)\in I\times K$, global attraction gives a finite time with $\|\phi_\gamma(t,x)-e\|<\varepsilon$. Continuous dependence gives the same entry time for a neighborhood of the pair. A finite subcover supplies an upper bound $T$ on the selected entry times. On $[0,T]$ the closed convex hull of the compact image of $[0,T]\times I\times K$ together with $e$ is compact in the positive octant. A common bound $L$ on the spatial derivative there and Grönwall's inequality give $\|\phi_\gamma(t,x)-e\|\le e^{Lt}\|x-e\|$ up to entry. Applying the local estimate from the selected time proves (1) with $C_K=2B\exp((L+\rho(1/1250))T)$.

## 4. Why the rate and the dependence on the initial set are sharp

For fixed $\gamma$, suppose an estimate of the form (1) holds on an entire neighborhood with a constant independent of the starting state. Differentiating the flow at $e$ for each $t$ by taking directional difference quotients gives the same operator bound for $\exp(tL_\gamma)$. Its spectral radius is exactly $e^{-\rho(\gamma)t}$. A strictly larger decay exponent is therefore impossible. Taking a closed ball around $e$ and using $\gamma=g$ proves optimality of the common rate on $I$. An individual trajectory may converge faster.

Finally, let $V(0)=V_*$, $W(0)=1$ and $0<Q(0)<Q_*$. Since $\dot V\le1-\delta V$, we have $V(t)\le16384$. Thus $\dot W\le\gamma W(2-W)$, so $W(t)\le2$ and $Q(t)\le Q(0)e^t$. For any fixed $t$, letting $Q(0)$ decrease to zero gives
$$
 \liminf_{Q(0)\downarrow0}\frac{\|\phi_\gamma(t,x)-e\|}{\|x-e\|}
 \ge \lim_{Q(0)\downarrow0}\frac{Q_*-Q(0)e^t}{Q_*-Q(0)}=1.
$$
An all-octant bound by $C e^{-ct}$ with fixed $c>0$ and finite $C$ would imply $1\le C e^{-ct}$ for every $t$. This contradiction explains the compact-set quantifier in (1).
