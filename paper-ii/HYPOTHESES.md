# What changes from one trial to the next?

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Verification](VERIFICATION.md)

We keep the equations, parameters, clock and measurement rule fixed. We change only the starting point on the **separating periodic orbit** and the specified full relative gap. This choice is essential. Simply moving along two already perturbed trajectories would discard a prefix of their original record.

## Reference motion

We study [Pierre Gabriel's limiting equations](https://arxiv.org/abs/1406.1807) in [Taprooted's example and coordinates](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). See [147as001's numerical observations](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453#issuecomment-7670454282), [Paper I](https://github.com/bdolan02/reduced-prion-stability/blob/4cf785f0198ce3b5278ac99140d3465bb6415842/Paper-I.pdf) and [the proof at the interior parameter](../witness-count/README.md). The parameters are

```math
\lambda=\mu=M_p=1,\qquad
\delta=1/16384,\qquad \tau=1/8192,\qquad \omega=512,\qquad
p=0,\qquad \gamma=1/640.
```

On the open positive octant let

```math
x=\log(2W^{640}Q),\quad y=\log(2Q),\quad
H=128(V/8192-1)+e^x/128.
```

Recover $`V=8192+64H-e^x/2,\ W=\exp((x-y)/640),\ Q=e^y/2`$. Put
$`m=1/128,\ E=e^x,\ K=32768e^y,\ D=1+mK`$. In scaled time $`\sigma=t/128`$ the flow $`\Phi_\sigma`$ satisfies

```math
z'=f(z)=\left((H-mE-K)/D,\ 1-mH-(1-m^2)E,\ 128(W-1)\right),\qquad z=(x,H,y).
```

We give all quoted times, including phase displacements, in the **original model clock** $`t`$. No conversion to days or experimental measurements is available.

There are two attracting limits, the equilibrium $`e`$ and periodic orbit $`A`$. The stable surface $`\Sigma`$ of the saddle periodic orbit $`S`$ separates their basins. A point on $`\Sigma`$ approaches $`S`$. The exact mark $`s`$ of $`S`$ is at $`x=-1,H<0`$ in the published saddle box. One revolution takes $`P=128L`$ with $`P`$ between $`1587.244755240196446150`$ and $`1587.244755240196446151`$. The transverse return multipliers are approximately $`1.70396412517`$ and $`.04054826840`$. Write $`\Lambda`$ for the larger one. The period $`P_A`$ of $`A`$ is approximately $`1839.86715466817`$.

## Matched pairs

Choose $`\theta\in[0,P)`$ and $`0<d\le10^{-6}`$. Write $`a=\theta/128`$, $`z(a)=\Phi_a(s)`$, $`V_a=V(z(a))`$, $`e_H=(0,1,0)`$ and $`j=\pm1`$. At the new clock origin set

```math
 z_j(0)=z(a)+\varepsilon_j e_H,\qquad
 \varepsilon_j=j V_a d/128 .
```

The two values of $`V`$ are $`V_a(1\pm d/2)`$. The pair has identical $`W`$ and $`Q`$ at launch, and both starts are positive. The signs always refer to the change in $`V`$. They do not name the eventual outcomes. The fractions $`\theta/P`$ describe phase relative to this mark. Use the circle when taking a distance. The excluded value $`d=0`$ puts both starts on $`S`$ at every phase.

## Measurements and the clock

The observed coordinate is $`Y=y=\log(2Q)`$. Thus $`|Y_+-Y_-|=\log B(t)`$ for
$`B(t)=\max(Q_+/Q_-,Q_-/Q_+)`$. A *pairwise* comparison concerns these two
signals. In the [decision problem](INVERSE.md), any positive state may
compete, and each candidate must fit the whole observed prefix.

For the numerical decision theorems, take $`b=\log(1.01)`$. Each reading
may have any absolute error up to $`b/2`$ in log units. The comparison
radius against the exact true output is $`mb/2`$ with $`m=1`$ for a centered
record and $`m=2`$ for a guarantee against all permitted errors. This use of
$`m`$ is separate from the constant $`1/128`$ in the differential equation.
See [the table of notation](GUIDE.md) and the [sampling hypotheses](decision/UNIVERSAL.md).

The [shooting certificate](results/seed.out) fixes the reference orbit.
Printed decimals are enclosures or illustrations. Replacing the exact
mark by a nearby decimal changes the experiment.
