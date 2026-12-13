# Every incidence exponent at equal rates and half saturation

[bdolan02](https://github.com/bdolan02) · 13 December 2026 · AI-assisted mathematics with OpenAI Codex (GPT-6)

**Theorem.** For [Gabriel’s autonomous reduced equations](https://arxiv.org/pdf/1406.1807#page=7) with $R_0>1$, every positive solution converges to the endemic equilibrium, which is Lyapunov stable, whenever

$$
 \boxed{a=b>0,\qquad \beta=\tfrac12,\qquad p\ge0,\qquad 0<\gamma\le b/4 .}
$$

Here $a=\delta/\mu$, $b=Q_\ast/V_\ast$ and $\beta=\omega M_p Q_\ast/(1+\omega M_p Q_\ast)$. The [normalization and hypotheses](https://github.com/bdolan02/reduced-prion-stability/blob/bb3ec848a76965e80598397d9c5e4168ba3930af/positive-exponent/PROOF.md) are unchanged. This is a written partial answer to the [Left to Solve question](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability). It concerns the limiting ODE. The unrestricted problem remains open.

The new part is $0<p<1/2$ at small rates. The proof below covers the closed interval $0\le p\le1/2$ for $0<b\le1/14$ by hand estimates. It avoids division by $p$ and includes $p$ comparable to or much smaller than $b$. For $p\ge1/2$ use the [previous theorem](https://github.com/bdolan02/reduced-prion-stability/blob/bb3ec848a76965e80598397d9c5e4168ba3930af/positive-exponent/PROOF.md). For $b\ge1/14$ use the [computer-assisted one-fourteenth theorem](https://github.com/bdolan02/reduced-prion-stability/blob/bb3ec848a76965e80598397d9c5e4168ba3930af/uniform-rates/strip/FOURTEENTH.md) since $a=b$. These are earlier written results. See the [checks and dependencies](VERIFICATION.md).

## 1. The shifted energy

Work with $0<b\le1/14$, $0\le p\le1/2$, $\rho=1-p$, $0<c=\gamma/b\le1/4$, $m=1-b$, $k=1/2$. Finite decimals denote rationals. For $x=V/V_\ast$, $z=Q/Q_\ast$, $y=zW^{1/\gamma}$, $u=\log y$, $v=\log z$ and time multiplied by $\mu$, put

$$
 d_s=\tfrac12 e^{ps+\rho v},\quad D_s=\tfrac12+d_s,\quad
 q_s=(e^{\gamma(s-v)}-1)/b .
$$

Drop the subscript at $s=u$. With $P=x/D$ and $S=x+by$ we have

$$
 x'=b(2-x-yP),\quad u'=P-1,\quad v'=bq,\quad
 S'=b(2-x-y),\quad (z^\gamma)'=\gamma(y^\gamma-z^\gamma).
$$

The compactness and local stability arguments of Section 1 of the previous theorem use only $0\le p<1$ in this range. In particular $D\ge1/2$, $S'\le b(2-S)$, and on a long excursion $y\le1/4$ eventually $x>1$ and $z\le1/2$, so $u'>0$. The cubic stability comparison there allows $p=0$. It suffices to force the equilibrium into the compact positive omega-limit set $\Omega$ of an arbitrary positive orbit. Through each point is a complete trajectory in $\Omega$.

### Bounds used on this set

As in Section 2 of the previous theorem, at a maximum of $S$ one has $x+y=2$, at a maximum of $y$ one has $x=D\ge1/2$, and at a maximum of $z$ one has $y=z$. Thus $S\le2$, $y\le1.5/b$. At that maximum of $z$, average into the past with weight $\gamma e^{-\gamma t}$. Then $z^\gamma=\langle y^\gamma\rangle$, $\langle y\rangle\ge z$, $\langle u\rangle\le u$ and $\langle P\rangle=1+\gamma(u-\langle u\rangle)\ge1$. Integration by parts gives $2=c S+(1-c)\langle x\rangle+(1-\gamma)\langle y\rangle\ge z+(1-c)/2$. Hence $z\le13/8$ and $bu\le b\log(1.5/b)\le(\log21)/14<.22$.

For $y\le1/4$ one now has $D\le21/16$ by the weighted geometric mean bound. On this interval $N=S-b/4\le x$ satisfies $N'\ge b(7/4-N)$. A stay extending to the infinite past would imply $x\ge7/4$ and $u'\ge1/3$ throughout, contradicting compactness. From entry with $N=x>0$ we get $P\ge(4/3)(1-e^{-bt})$ at elapsed time $t$. Integrating the positive part of the deficit from one gives $-bu\le1-(1/3-b)\log4<.64$. The same bounds hold for $bv$ by the extrema of $z$. Consequently

$$
 -.64\le bu,bv\le.22,\qquad |\gamma(s-v)|\le.215,\qquad
 |bq_s|\le.24,\quad q_s=c(s-v)M_s,\quad .892\le M_s\le1.12 \tag{1}
$$

between $u$ and $v$. Here $M_s=\int_0^1 e^{t\gamma(s-v)}dt$. Use the tangent and chord bounds and $e^{.215}<1.24$. In particular $|q_s|\le.28|s-v|$ and for $s\le v$ the sharper $|q_s|\le c|s-v|$ holds.

### Graph and notation

Define $\hat y>0$ by $m(\hat y-1)+d_*-\tfrac12=0$ with $d_*=\tfrac12\hat y^p e^{\rho v}$. Put $\hat u=\log\hat y$, $C=d_*-\tfrac12=m(1-\hat y)$, $R=d_* /(m\hat y)$. For $p>0$ the equation is strictly increasing in $\hat y$ from a negative value to infinity. At $p=0$ we need the graph only near $\Omega$ and along segments in $v$ to zero, where $e^v<1+2m$ and $\hat y=1-(e^v-1)/(2m)>0$. In both cases the graph is smooth, $C$ has the strict sign of $v$ away from zero, and

$$
 C_v=\frac{\rho d_*}{1+pR},\qquad C_{vv}=\rho C_v\frac{1-pR^2}{(1+pR)^2}.
$$

For $v\ge0$ we have $d_*\le13/16$ and $C\le5/16$. For $v\le0$ we have $d_*\le1/2$ and $C\ge-1/2$. Hence

$$
 .66\le\hat y\le1.54,\quad R\le\frac{13/16}{13/14-5/16}<1.32,\quad
 0<C_v\le13/16,\quad 0\le C_{vv}\le\rho C_v . \tag{2}
$$

For the sign use $pR^2\le .5(1.32)^2<1$. Write $Y=y-1$, $L=uY$, $T=Cv$ (a product), $G=y-\hat y$ and $\Delta=d-d_*$. We have $L,T,G\Delta\ge0$ and $C^2\le(13/16)T$.

### Identity

Use exactly the energy of Section 4 of the previous theorem. To fix all signs, set

$$
 r=1+b-S+C-bku,\quad B=Y+ku,\quad J=\Delta+bB,\quad
 H=mG-bku+C_vq,\quad F=DH+kJ .
$$

Take $\Psi_u=F$ and $\Psi_v(v,v)=C_v[e^v-1+kv+(e^v/2-d_*)/b]+kC/c$. Integrate $F$ from $v$ to $u$ and add a primitive of $F(v,v)+\Psi_v(v,v)$ in $v$. With $\mathcal E=r^2/(2b)+\Psi$,

$$
\begin{aligned}
 -\mathcal E'/b&=(1-k/D)r^2/b+kJ^2/(bD)+U+mG\Delta/b-ku\Delta-q\int_v^u K\,ds, \tag{3}\\
 U&=mY^2+k(m-b)L-bk^2u^2+CY+kM_u T+k(1-M_u)Cu,\\
 K&=\rho d_s[m(e^s-\hat y)+k(1-bs)]-(p/b)C_vd_s
      +(d_s-\tfrac12-e^s)C_v\\
 &\hspace{10mm}+(\rho d_s C_v+D_s C_{vv})q_s-D_s C_v c e^{\gamma(s-v)} .
\end{aligned}
$$

Indeed $D u'=-(r+J)$, $r'=b(H-r-ku')$, $K=F_v-C_v(e^s+k)-(p/b)C_vd_s$, and $\Psi_v=C_vJ/b+kC/c+\int_v^u K\,ds$. No division by $p$ enters this calculation.

## 2. Product derivative in the forward orientation

For $u>v$, put $h=e^s$, $\Delta_s=d_s-d_*$ and split off

$$
 K_0=m\rho d_s(h-\hat y)-C_v h,\qquad
 A=\max(1,R/(1+pR)).
$$

If $h\le\hat y$, then $K_0\le-C_v h$. If $h\ge\hat y$, use $\rho d_*=(1+pR)C_v$ to write

$$
\begin{aligned}
 K_0+C_v\hat y
 &=m\rho\Delta_s(h-\hat y)+(m-1+mpR)C_v(h-\hat y)\\
 &\le m\rho A [\Delta_s h+p d_s(h-\hat y)]
 =m\rho A\,\partial_s[\Delta_s(h-\hat y)] .
\end{aligned}
$$

Here $R C_v\le\rho A d_s$ on this segment and $m\le1$. Integrate the derivative only on the part with $s\ge\hat u$. The lower endpoint contributes a nonpositive term since the product is nonnegative. If that segment is empty, $G\Delta$ is still nonnegative. Thus

$$
 q\int_v^u [K_0+C_v\min(e^s,\hat y)]\,ds
 \le .32\,mG\Delta/b ,
$$

because $0\le bq\le.24$ and $\rho A\le1.32$. There is no factor $\rho/p$, even at $p=0$.

### The mixed term

Define $\widetilde K=K-K_0-C_v\min(e^s,\hat y)$ for $u>v$ and $\widetilde K=K$ for $u\le v$. With $k=1/2$ the following lower bound holds for the last three terms of (3).

$$
 mG\Delta/b-ku\Delta-q\int_v^u K\,ds
 \ge -\epsilon T-q\int_v^u\widetilde K\,ds,\qquad
 \epsilon=\begin{cases}.003&u>v,\\ .035&u\le v.\end{cases} \tag{B}
$$

Indeed $|\Delta|\le(d_*/\hat y)|G|\le1.24|G|$ and $|\hat u|\le |C|/(m\cdot.66)\le1.64|C|$. As in Section 8 of the previous theorem,

$$
 b|u-\hat u|\le \frac{(1+.44)/14+.64}{.66}|G|\le1.13|G|
$$

using $\log1.54<.44$. This leaves at least $(.68m-.565)G\Delta/b\ge0$ for $u>v$, and $(m-.565)G\Delta/b\ge.36G\Delta/b$ otherwise, before charging $-k\hat u\Delta$.

For $u\le v$, completing the square costs at most $.82^2(1.24)C^2/(14\cdot4\cdot.36)\le.035T$. For $u>v$, the only adverse case $\hat u\Delta>0$ requires $v<0$ and $u>\hat u>0$. Indeed $v\ge0$ would force $\hat u\le0$ and $\Delta\ge0$. In the adverse case $b|u-\hat u|\le b|G|$, $|\hat u|\le |C|/m$, $|\Delta|\le.5|G|$ and $C^2\le.5T$. Use $.68m-b/2\ge.59$ instead of the coarser coefficient. The cost is at most $.54^2(.5)C^2/(14\cdot4\cdot.59)\le.003T$. This proves (B).

## 3. Remaining comparison below the diagonal

Write $I=q\int_v^u\widetilde K\,ds$. We must show

$$
 U-\epsilon T-I>0\qquad\text{if }(u,v)\ne(0,0). \tag{4}
$$

For both orientations we use $bu^2\le(b+.64)L$ by (1) and $t/(1-e^{-t})\le1+t$ at $t=-u>0$, with the simpler $u^2\le L$ for $u\ge0$. Thus $k(m-b)L-bk^2u^2\ge.25L$. When $|u|\le1$ we may use $u^2\le2L$ and improve $.25$ to $.39$.

Suppose first $u\le v$, so $\widetilde K=K$ and $\epsilon=.035$. Write

$$
 h=e^s,\quad W_s=\frac{\rho d_s}{C_v}=(1+pR)(h/\hat y)^p,\quad
 A_s=m(h-1)+d_*-\tfrac12bs,\quad
 B_s=\rho d_s+D_s C_{vv}/C_v .
$$

These are auxiliary functions. In particular $W_s$ is distinct from the original state variable. Since $q_s\le0$ and $B_s\ge0$,

$$
 K/C_v\le W_s A_s-h-.5+(1-p/b)d_s+B_s q_s. \tag{5}
$$

**Case $v\le0$.** Here $h\le1$, $d_s\le.5$, $\hat y\ge1$, $R\le.54$ and $W_s\le1.27$. For $h\le.1$, $A_s\le-(13/14)(.9)+.5+.32<0$. Otherwise $-\log h\le\log10<2.4$, so $A_s\le(13/14)(h-1)+.5+2.4/28\le.59h$. Hence $K\le0$, giving $I\le0$ with the reversed integral. Both $CY$ and $(1-M_u)Cu$ are nonnegative, so (4) follows.

**Case $v>0$.** Here $0<v<.49$, $d_s\le13/16$ and $d_*\ge.5$. We first prove

$$
 K/C_v\le d_s-.296-4.5p\,d_s+B_s q_s . \tag{6}
$$

If $A_s\le0$, (5) suffices. If $A_s>0$, then

$$
 A_s-h=-bh-m+d_*-\tfrac12 bs\le -13/14+13/16+.32.
$$

It suffices to absorb $(W_s-1)A_s$ by $9.5p\,d_s$ because $1/b\ge14$. We need only consider $W_s>1$.

* If $h\le1$, then $W_s\le(1+1.32p)(1/.66)^p\le1+2.1p$, $A_s\le13/16+.32$ and $d_s>d_* /(1+pR)\ge.5/1.66$. These give the stated absorption.
* If $1\le h\le13/8$, then $W_s\le(1+1.32p)((13/8)/.66)^p\le1+3.22p$, $A_s\le5/8+13/16$ and $d_s\ge.5$. Again the absorption holds.

Both linear bounds follow from the chord between $p=0$ and $p=1/2$ for the indicated convex majorants. This proves (6).

For $p\ge.15$, the right side of (6) is nonpositive since $(1-4.5\cdot.15)(13/16)<.296$. For $p\le.15$ we have $C_{vv}/C_v\ge.85(1-.15\cdot1.32^2)/(1+.15\cdot1.32)^2>.43$ and $B_s\ge.215+1.28d_s$. For $r_s=|q_s|$, the affine expression $d_s-.296-(.215+1.28d_s)r_s$ on $[0,13/16]$ is negative at zero and at most $.52-1.24r_s$ at $13/16$. Therefore in either case

$$
 (K/C_v)_+\le(.52-1.24\cdot.89c(v-s))_+ .
$$

Here $t_+=\max(t,0)$. Integrating the triangular bound and using $|q|\le c(v-u)$ yields

$$
 I\le C_v(v-u)\frac{.52^2}{2\cdot1.24\cdot.89}\le .1(v-u). \tag{7}
$$

If $u<-1$, then $|Y|\ge.63$, $mY^2+CY\ge.63[(13/14).63-5/16]>.17$, $L\ge.63|u|$ and $k(1-M_u)Cu\ge-.017|u|$. Thus $U-.035T\ge.17+(.25\cdot.63-.017)|u|>.1(|u|+.49)$, which proves (4).

For $-1\le u\le v$, use the sharper bound $K/C_v\le.234$. Indeed when $A_s>0$ replace $.32$ in $A_s-h$ by $1/28$, using the same absorption. For $A_s\le0$ use (5) and $h\ge1/e>1/3$. Consequently

$$
 I\le.234\,c\,C_v(v-u)^2
 \le .117 C_v(v^2+u^2)\le .15 T+.096 u^2.
$$

For this last step, $C_{vv}\le C_v$ gives $C\ge(1-e^{-v})C_v$ by integration, so $v C_v\le1.27 C$ by monotonicity of $v/(1-e^{-v})$ and $v\le\log(13/8)$. Also $C^2\le.65T$ by $C\le(e^v-1)/2$ and the increasing secant on the same interval. Bound $CY\ge-.72Y^2-C^2/(4\cdot.72)$ and $|Cu|\le L+.325T$. Since $1-M_u\in[0,.108]$,

$$
 U-.035T\ge(m-.72)Y^2+(.39-.054)L+
 \left(.446-.035-\frac{.65}{4\cdot.72}-.054\cdot.325\right)T .
$$

The coefficient of $T$ exceeds $.16$. Since $.096u^2\le.192L$, this proves (4) throughout the reversed orientation.

## 4. Remaining comparison above the diagonal

Now $u>v$ and $\epsilon=.003$. Keep $h,W_s,B_s$ from Section 3. Using the definition of $\widetilde K$ and discarding the two terms $-(p/b)d_s$ and $-D_s c e^{\gamma(s-v)}$ after division by $C_v$ gives

$$
 \widetilde K/C_v\le \tfrac12(1-bs)W_s+d_s-.5-\min(h,\hat y)+B_s q_s,\qquad
 0\le B_s\le \rho(.5+2d_s). \tag{8}
$$

**Case $v\ge0$.** Here $0\le s\le u$. Since $W_s\le (1.66/\sqrt{.66}) e^{s/2}$ and $d_s\le(13/16)e^{s/2}$,

$$
 \widetilde K/C_v\le e^{s/2}[1.84+2.125\cdot.28(s-v)] .
$$

It follows that $I\le(13/16)\cdot.28e^{u/2}u^2[1.84+2.125\cdot.14u]\le.48Y^2$, using $Y\ge u e^{u/2}$ and $u e^{-u/2}\le2/e<.75$. We have $CY\ge0$, $C\le.65v$ and $k(1-M_u)Cu\ge-.06\cdot.65L$. This suffices for (4).

**Case $v<0$.** Put $t=-v$, so $\hat y\ge1$, $R\le.54$, $C_v\le.5$ and $C^2\le.5T$. We will use

$$
 C_v t\le|C|,\qquad \rho C_v t^2\le1.27|C|. \tag{9}
$$

The first follows by integrating the increasing derivative $C_v$. For the second, $C_v\le.625\rho e^{-\rho t}$ since $\hat y^p\le\sqrt{1.54}<1.25$. Also $1-e^{-\rho t}=2|C|+e^{-\rho t}(\hat y^p-1)\le(2+p/m)|C|\le2.54|C|$ by concavity. Apply $e^r-1\ge(5/4)r^2$ at $r=\rho t$, using $r+r^3/6\ge(2/\sqrt6)r^2$ in the Taylor expansion.

On $v\le s\le0$ we have $d_s\le.5\sqrt h$, hence $d_s-h\le1/16$, and $\min(h,\hat y)=h$. If $s\le-.54$, then $W_s\le(1+.54p)e^{ps}\le1$. If $-.54\le s\le0$, then $W_s\le1.27$ and $d_s-h\le.5-e^{-.54}<-.08$. Since $.135(1+.54/14)-.08<1/16$, both cases give

$$
 \widetilde K/C_v\le \tfrac12 b|s|+1/16+1.5\rho\cdot.28(s-v).
$$

Integrate this nonnegative upper bound up to zero even if $u<0$. Using $bt\le.64$, $u_+=\max(u,0)$ and (9), the cost from the negative part of the interval is at most

$$
\begin{aligned}
 I_-&=q\int_v^{\min(u,0)}\widetilde K\,ds\\
 &\le .28 C_v(u_++t)\left[.223 t+.21\rho t^2\right]
 \le .138(T+|C|u_+).
\end{aligned} \tag{10}
$$

If $v<u\le0$, this is all of $I$. Now $CY\ge0$, $0\le Cu\le T$, and $M_u\ge1$, so $M_u T+(1-M_u)Cu\ge T$. This proves (4).

If $v<0<u$, on $0\le s\le u$ we have $W_s\le1.27 e^{s/2}$, $d_s\le.5e^{s/2}$ and $\min(h,\hat y)\ge1$. Thus (8) gives

$$
 \widetilde K/C_v
 \le1.135(e^{s/2}-1)+.42\rho e^{s/2}(s+t)
 \le e^{s/2}[.5675s+.42\rho(s+t)] .
$$

Integrating and using $q\le.28(u+t)$ yields

$$
\begin{aligned}
 I_+&=q\int_0^u\widetilde K\,ds
 \le .28 C_v (u+t)e^{u/2}(.494u^2+.42\rho tu)\\
 &\le .18Y^2+.15|C|Y.
\end{aligned}
$$

For the last line expand the product. The $u^3$ term uses $C_v\le.5$, $u e^{u/2}\le Y$ and $u e^{-u/2}<.75$. The $tu^2$ term uses $C_v t\le|C|\le.5$ and $u^2 e^{u/2}\le Y^2$. The $\rho t^2u$ term uses (9) and $u e^{u/2}\le Y$.

Combining with (10) and $M_u\ge1$, $Cu<0$, $u\le Y$, we obtain

$$
 U-.003T-I
 \ge .748 Y^2+.25 L+.359 T-1.288 |C|Y>0
$$

since $C^2\le.5T$ and $.5(1.288)^2<4\cdot.748\cdot.359$. This finishes (4).

## 5. Conclusion

By (3), (B) and (4) the derivative is strictly negative on $\Omega$ unless $u=v=0$. There $J=0$, $r=1-x$ and $D=1$, so the derivative is still strictly negative unless $x=1$. At a minimum of $\mathcal E$ on $\Omega$ its derivative along the complete trajectory must vanish. Hence the equilibrium belongs to $\Omega$. Local asymptotic stability gives convergence, and the smooth inverse transformation preserves both stability and convergence.

Combining the ranges specified at the start proves the theorem. It excludes nonconstant positive periodic solutions on this parameter slice. It gives no uniform convergence time as a parameter tends to zero and makes no assertion at $b=0$ or $\gamma=0$.
