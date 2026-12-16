# Reading the time bounds at a chosen phase

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Verification](VERIFICATION.md)

From the directory containing [estimate.py](estimate.py), use Python 3.9 or later. The reader uses the standard library and the supplied interval tables. It runs offline without a compiler or third-party packages.

```sh
python3 -I -B estimate.py
python3 -I -B estimate.py --phase root1 --gap 1e-6 --turns 20
python3 -I -B estimate.py --phase 1/3 --gap 3e-7 --turns 10
python3 -I -B estimate.py --phase edge2 --gap 1e-8 --turns 25
```

### Input

* `--phase` is a fraction of one revolution in $`[0,1)`$. The default is the exact reference mark, 0. Use exact fractions such as `1/3` or decimals such as `0.25`. The tokens `root1` and `root2` select the two exact zeros of the linear response. Their rounded decimal displays are not substitutes for the exact phases. The tokens `edge1` or `edge2` instead select the corresponding edge of **each sign separately**. The two rows then describe different starting phases.
* `--gap` is the full initial relative difference $`d`$ between the two $`V`$ values. The reader accepts $`10^{-36}`$ through $`10^{-6}`$. The lower limit bounds the work of this optional reader. The theorem itself permits every positive gap through $`10^{-6}`$.
* `--turns` is an integer from 1 to 128. At this many saddle periods after launch, the program encloses the **fraction of the whole phase circle** still needing more time. This input does not limit the individual timing calculation.

### Interpretation

The [experiment](HYPOTHESES.md) uses fixed equations, parameters and a fresh launch on the exact separating motion. The recorded output is $`\log(2Q)`$. Each log reading can err by at most $`\log(1.01)/2`$. Use a continuous record or a regular grid of step 64, with any fixed offset. The [two tests](INVERSE.md#1-the-change-of-question) differ in the record. The centered test uses exact readings as data and the same allowance for fitting all other states. The guarantee must work with every admissible error sequence. Neither requires identifying the original state.

The first two rows give the outcome and an interval in original model time for each copy. The lower time bound alone cannot certify an outcome. Printed values are rounded out. The last two pairs of rows concern the circle, separately for either sign. Each mean is in **saddle turns**. A late fraction is between 0 and 1. It describes length, not an assumed distribution. Very small values can round down to zero in the display even though the exact late fraction is positive.

For example at the first exact response zero and a one-part-per-million gap both launches approach the same attracting oscillation. For each sign the guaranteed decision time is greater than 46,442 and at most 46,873. With a 20-turn request the phase fraction still waiting for that guarantee is between .0005602 and .0008564. This last statement is about all starts on the circle. At either exact signed edge there is no finite decision. For a decimal too close to an uncertain edge, an unresolved output is deliberately allowed. A finite precision calculation that cannot separate a number from an edge has not established equality.

### How the reader works

The reader checks the example and length hash lists, obtains enclosing node values and uses the derivative enclosures on the panel containing the requested phase. It intersects with the known signed edge location, the secant estimate and the distance comparison from [the phase-length proof](decision/LENGTH.md#3-bounding-the-late-arcs). At a response zero the interval for the signed displacement of its own edge is known in multiples of $`d`$. Applying the derivative bounds along this arc retains accuracy when displayed phase locations overlap. At the 130 tabulated phases it also intersects with the certified projection distance when available.

Each endpoint follows by monotonicity of the four-row rule. With uncertain distance the displayed interval can cover several rows or indices and so exceed the width guaranteed with exact input. The phase average uses the all-gap proof with outward power bounds, intersected with the more specific results at the four tabulated gaps. The phase length uses the full cell cover. The reader does not infer a state from supplied experimental data.

Run `python3 -I -B check_reader.py` for [consistency checks](check_reader.py). These include the 2,080 examples, 512 fraction rows, eight mean bounds, exact roots and edges, near-edge inputs, non-grid phases and an independent log series check. This utility depends on the proved estimates. Nothing in the proof depends on its output.
