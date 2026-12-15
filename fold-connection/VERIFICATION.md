# Reproducing the connection and the disk

[bdolan02](https://github.com/bdolan02) · AI-assisted mathematics with OpenAI Codex (GPT-6)

These calculations support the written [fold proof](README.md) and [surface proof](surface/README.md). They cover intervals of the two parameters in [Gabriel's reduced equations](https://doi.org/10.3934/mbe.2015.12.789), starting with the example and coordinates of [Taprooted](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/453). The earlier counterexample and the global first-loss theorem have separate proofs.

## Run locally

Use Python 3.9 or later with assertions on, a C++20 compiler with 64-bit long and signed and unsigned 128-bit integer support, and GMP with its C++ bindings. The Python scripts use the standard library. No network access, package installation, Lean installation or floating-point ODE solver is needed during the replay. The figure is illustrative.

From the repository root or the unpacked offline kit, run

~~~sh
shasum -a 256 -c fold-connection/SHA256SUMS
shasum -a 256 -c fold-connection/prior.sha256
python3 -I -B fold-connection/verify.py --scope all --jobs 2
~~~

On systems with sha256sum the equivalent checksum command is `sha256sum -c` followed by the same file name. The first inventory covers this directory except the inventory itself. The second covers six [earlier inputs](prior.sha256) at [revision a85401b](https://github.com/bdolan02/reduced-prion-stability/tree/a85401b61b2444f1d3b4f63737e81081a3f6fcc3). Keep the sibling directories in place.

Set `CXX` to a compiler executable if needed. Set `GMP_PREFIX` to a prefix containing the include and lib directories for GMP if it is outside the system search path. The driver also recognizes the usual Apple Silicon Homebrew prefix. The checks were developed with Python 3.9.6, Apple Clang 21 and GMP 6.3.0. Use a trusted local compiler, headers, libraries and temporary directory. The optional argument `--jobs` accepts 1, 2 or 3 and defaults to 1. It limits simultaneous independent row calculations. Allow tens of minutes for a full run, depending on the hardware.

A successful full run ends with `PASS all`. A nonzero exit, timeout or interrupted job is incomplete. No precomputed binary or cached partial integration is used. The [driver](verify.py) checks the six inputs before and after, compiles in a fresh temporary directory and requires exact byte matches. The [arithmetic notes](ARITHMETIC.md) explain the one temporary degree change in an earlier header. The stored outputs alone do not certify the checks. In particular the four derivative inequalities in [tiles.cpp](surface/tiles.cpp) are required before PASS, without printing individual bounds.

## Shorter replays

Replace `all` with a scope below. A partial run prints its own scope at the end.

| Scope | What is replayed | What still needs a separate replay |
|---|---|---|
| `connection` | 48 segments, 47 joins and four point checks, including the original two boxes, peak and other crossing at the same height | Right continuation, fixed powers, surface and alternate calculation |
| `cap` | Connection plus one surface rectangle near the peak | Extends the conclusion only for $p_0\le p\le p_m$ in this component |
| `curve` | Cap plus the other 37 segments, all 84 joins, six point boxes, powers, geometry and figure | Full tiling and alternate calculation |
| `disk` | 693 rectangles, all seams, edges, marked-state and period tests | Needs the extended curve to identify the height and its two zeros |
| `periods` | Period range, two stationary points, sample enclosures and loop diagram | Needs the curve, disk and period comparison for the extrema on the component |
| `alternate` | Independent clock and arithmetic at ten points, eleven certificates | Requires the main curve for the continuous connection |

For the continuous proofs, `curve`, `disk` and `periods` together cover the main calculations. The alternate check uses [a different clock](alternate/README.md) and [its own interval code](alternate/binary.hpp). It also runs without GMP via `python3 -I -B fold-connection/alternate/verify.py`. It corroborates selected points, including the peak and both zero endpoints. It does not independently integrate the entire surface.

## Where each claim is checked

| Evidence | Role in the proof |
|---|---|
| [Four anchors](anchors.out), [second zero](right.out), [fixed-power maximum](power.out) | Strict contraction into the point boxes with derivative and stability checks |
| [Original joins](joins.out) and [extended joins](extended.out) | Rational identities on every common face and inclusion of whole boxes |
| [First 48 segments](curve.out) and [final 37](descending.out) | Uniform existence, uniqueness, fold orientation, tangent, curvature and period tests |
| [Small cap](surface/cap.out) and [attachment](surface/cap_links.out) | Short route to all circles from the old incidence level up to the maximum |
| [693 tiles](surface/tiles.out) and [seam checks](surface/links.out) | 42 slabs, 651 within-slab joins and 1,560 cross-slab comparisons including shared corners |
| [Integer powers](powers.out) and [geometry](geometry.out) | Strict crossing brackets, parameter rectangles, width and area |
| [Period range](periods/range.out) and [critical points](periods/stationary.out) | Global extrema on this disk by exact restriction of the surface models and two augmented shooting calculations |
| [Closed loops](periods/loops.svg) | Drawn from [period enclosures](periods/periods.csv) for three fixed incidence levels |
| [Different clock](alternate/result.txt) | Independent point enclosures and correspondence with the first calculation |
| [Diagram](folds.svg) | Regenerated by [figure.py](figure.py) from the checked predictors and point data |

Read the [period comparison](QUANTITATIVE.md), [extremum argument](periods/README.md), [ray argument](POWER.md), [persistence proof](ROBUSTNESS.md) and [global boundary criterion](BOUNDARY.md) for the analytical deductions. The [earlier global proof](../fold-threshold/THEOREM.md) and [nearby first-loss theorem](../fold-threshold/NEARBY.md) enter only the corresponding first-loss statements. Those earlier computations have their [own instructions](../fold-threshold/VERIFICATION.md). The replay here does not rerun that history or establish the proposed exclusion at the upper zero.

Separate AI reviewers examined the geometry and arithmetic. These checks are computer-assisted mathematics, with no new Lean verification or external peer review. The exact orbit counts are for one connected component. Other compact invariant sets elsewhere remain possible.
