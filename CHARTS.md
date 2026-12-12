# An exact sign certificate for the fourth-root energy

We prove both [reference inequalities](QUARTER.md) by expansion and sign tests on polynomials. The argument includes all the boundaries in the theorem. The [checker](quarter.py) uses only Python integers. Run `python3 -I -B quarter.py` from the repository root with assertions enabled to reproduce [the output](quarter.txt).

## 1. The quadratic

Here $t$ and $v$ denote the two reference arguments called $t$ and $w$ in (2) of the [theorem](QUARTER.md). Write $F=S/\ell_0$, $s=t-1$, $r=v-1$, $Y=t^4-1$ and $H=v^4-1$. First use $J=t-v$ and define $E=(1+v^4)\mathcal Q(J)/2$. Then
$$
80E=AF^2+BF+C,
$$
$$
 A=27(H+2)>0,\quad B=9[4s-(3H+2)Y],\quad
 C=4(Y+s)Y+20HY-28Hs+48Hr .
$$

We need strict positivity except at $t=v=1,F=0$. For $t<1$ allow all real $F$. For $t\ge1$ impose $F\le U=(10-Y)/9$. Completing the square gives a sufficient test $P=(4AC-B^2)/27>0$. When $t\ge1$ we may also use a second test. If $w=(2AU+B)/3<0$ then the minimum on the allowed interval occurs at $U$, so we only need $Q=240 E(U)>0$.

## 2. The unmodified test for $t,v\ge1$

Expansion gives
$$
\begin{aligned}
P={}&20Y^2+80Ys-48s^2+192H(H+2)r\\
 &+H[(H+2)(80Y-112s)-(27H+20)Y^2+88Ys],\\
w={}&20(H+2)+12s-(11H+10)Y .
\end{aligned}
$$
When $w\ge0$, the inequality $Y\ge4s\ge0$ bounds the square bracket from below by $YJ_0$ with $J_0=52(H+2)-(27H+20)Y+88s$. This is nonnegative because
$$
 (11H+10)J_0=(27H+20)w+(32H+120)(H+2)+(644H+640)s .
$$
Hence $P>0$ whenever $s>0$ or $r>0$. At $t=v=1$ the quadratic reduces to $54F^2$.

For $w<0$, use
$$
 Q=20(Y^2-5Y+10)+120s+H[10(Y-3)^2+10t^4-84s+144r].
$$
The first term is strictly positive. The identity $27t^4-256s=(3t-4)^2(3t^2+8t+16)$ gives $10t^4-84s\ge(73/64)t^4$. Thus $Q>0$.

## 3. The other three sectors

The checker expands $P$ in the following coordinates. In every row $0\le u\le1$. Use the basis $u^i(1-u)^{m-i}$ for the first coordinate. For $z\in[0,1]$ use $z^j(1-z)^{n-j}$ and for $z\ge0$ use $z^j$. The variable $z$ is local to these polynomial substitutions.

| $(t,v)$ | $z$ | $(m,n)$ | Positive indices | Smallest positive coefficient |
|---|---|---|---|---|
| $(1-u,1-z)$ | $[0,1]$ | $(8,12)$ | $i+j\ge2$ | 32 |
| $(1-u,1+uz)$ | $[0,1]$ | $(16,9)$ | $i\ge2$ | 52 |
| $(1-u,1+u+z)$ | $[0,\infty)$ | $(16,9)$ | $i+j\ge2$ | 192 |
| $(1+uz,1-u)$ | $[0,1]$ | $(16,8)$ | $i\ge2$ | 192 |
| $(1+u(1+z),1-u)$ | $[0,1]$ | $(16,8)$ | $i\ge2$ | 464 |
| $(1+2u+z,1-u)$ | $[0,\infty)$ | $(16,8)$ | $i+j\ge2$ | 13 |

All remaining coefficients are zero. Replace each power $u^k$ by $X^k(1+X)^{m-k}$ and similarly for bounded $z$, leaving unbounded powers unchanged. The resulting monomial coefficients are the coefficients in the specified basis. The script also reconstructs every polynomial directly from that basis.

The two rows for $t\le1\le v$ split at $v-1=u=1-t$. The three rows for $v\le1\le t$ split at $t-1=u$ and $2u$, with $u=1-v$. In each row the terms with $i=m$ give strict positivity whenever $u>0$, using $j=0$ or $j=n$ as appropriate. If $u=0$, the rows with $i\ge2$ have $t=v=1$. In the other rows $j=n$ gives strict positivity for $z>0$. These tests did not restrict $F$.

## 4. The stronger drift when $t\ge v\ge1$

Replace $J=t-v$ by $t^4/v^3-v$. The constant term of the quadratic becomes $C_4/v^3$, where

$$
 C_4=v^3 C-48H(t^4-tv^3).
$$

The two tests are now

$$
\begin{aligned}
 R_4&=4AC_4-v^3 B^2>0,\quad\text{or}\\
 -w&>0\quad\text{and}\quad L_4=81C_4+v^3[9B(10-Y)+A(10-Y)^2]>0 .
\end{aligned}
$$

In the last expression $L_4$ is $81v^3$ times the modified quadratic at $U$. The derivative test $w$ is unchanged. For $s=t-1>0$ write $v=1+sz$, where $0\le z\le1$. When $s=0$ we have $t=v=1$ and the quadratic is $54F^2$.

The checker proves the following signs on closed angular intervals. At the switch both tests apply.

| $z$ | Switch $h$ | $0<s\le h$ | $s\ge h$ |
|---|---|---|---|
| $[0,1/4]$ | $11/20$ | $R_4>0$ | $-w>0$, $L_4>0$ |
| $[1/4,1/2]$ | $23/50$ | $R_4>0$ | $-w>0$, $L_4>0$ |
| $[1/2,1]$ | $23/50$ | $R_4>0$ | $-w>0$, $L_4>0$ |

For the middle row, split the test for $L_4$ once more at $s=1/2$. Map each bounded interval affinely to $[0,1]$ and each unbounded interval by translation to $[0,\infty)$. Clear the positive denominators by multiplying by $100^m 4^n$, where $m,n$ are the polynomial degrees in $s,z$. Use the bounded bases of Section 3 and ordinary powers on the unbounded intervals. The [output](quarter.txt) records the ten expansions. The script checks each expansion in both directions, including that all its coefficients are nonnegative.

For bounded radial coordinates $u$, the coefficients at $(m,0)$ and $(m,n)$ are positive. They ensure strict positivity at every $u>0$ including $u=1$. For intervals starting at a strictly positive radius the coefficients at $(0,0)$ and $(0,n)$ are also positive. They cover the left endpoint, and on an unbounded interval these two terms alone give strict positivity on the entire interval. In each case the two angular endpoints ensure positivity at every angle in between. This proves the alternative tests throughout the sector, with no restriction on how large $t,v$ can be.

The calculations establish polynomial inequalities on the full stated domains. The [Lyapunov argument](QUARTER.md) connects these signs to the original ODE. A separate [Lean calculation](PACKING.md) uses signed integer encodings and direct kernel reduction to verify the same inequalities.
