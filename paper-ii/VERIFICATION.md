# Reproducing the Paper II calculations

[Paper II](../Paper-II.pdf) · [Supplement](README.md) · [Proof map](GUIDE.md) · [Phase reader](READER.md)

Start at the root of an extracted repository or a clean checkout. Keep the directory structure and the original line endings. A download of `paper-ii/` alone omits the earlier sources. Git, network access and a GitHub account are unnecessary after extraction.

## Check the stored results

Use Python 3.9 or later with assertions enabled. The standard library is enough for this step. The commands in this guide assume a POSIX shell.

```sh
python3 -I -B paper-ii/verify.py
```

The last line should be `PASS Paper II archive and arithmetic checks. No new flow integrations.` The command exits with an error on a failed check. The `-I` and `-B` options isolate Python from user packages and suppress bytecode files. Do not enable `-O` or `-OO`. For the available options use `python3 -I -B paper-ii/verify.py --help`.

## What the checks cover

1. [SHA256SUMS](SHA256SUMS) lists all supplied files **in this directory and its subdirectories** except itself. [outputs.sha256](outputs.sha256) identifies the 46 core and 15 decision results. The driver checks that the two lists agree on every result. The [baseline](inputs/baseline.sha256) and [extra](decision/extras.sha256) lists name 33 and two distinct files relative to the **repository root**. These 35 earlier inputs include source, mathematical documentation, starting boxes and prior numerical bounds.
2. [tables.py](tables.py) reconstructs the phase and timing tables from stored results. [check_paper.py](qa/check_paper.py) checks cited bounds and arithmetic, including the first separating samples, limiting profiles, signed edges, decision margins, phase lengths and means. [check_reader.py](check_reader.py) tests the phase reader against 2,080 cases, 512 fraction rows, eight mean bounds and boundary cases.
3. The driver compares additional exact calculations for the [half-orbit](review/max/constants.py), [curvature](review/max/bend_constants.py), [fixed](review/analytic/finite/check.py) and [shifted](review/analytic/uniform/check.py) twelve-reading bounds. These cross-checks are outside the count of 61.
4. Three decision scripts check their own input lists, validate the worked cases and recompute rational conclusions using the saved interval data. They run in temporary directories. See [the decision checks](#the-15-decision-outputs).

The 61 reference results preserve the byte sequences used for the paper. The portable driver, paths and documentation are specific to this public edition. The scripts compare regenerated results to saved data, so an output used by a later calculation can itself be checked in a separate job. The order of the jobs does not define the mathematical dependency order.

## Rebuild the calculations

Use a C++20 compiler, the GMP C++ and C libraries with their development headers, and Python. The reference toolchain used Python 3.12.16, Apple Clang 21.0.0 and GMP 6.3.0. The compiler defaults to `c++`. An alternative `CXX` must name a single executable. If GMP is outside the compiler’s default paths, set `GMP_PREFIX` to the parent of `include/` and `lib/`.

Choose **one** of these commands. Each starts with the archive checks. The last one can take hours on a single core.

```sh
python3 -I -B paper-ii/verify.py --parts seed phase bends edges
python3 -I -B paper-ii/verify.py --decisions
python3 -I -B paper-ii/verify.py --paper
python3 -I -B paper-ii/verify.py --full
```

| Mode | Core outputs rebuilt | Decision outputs rebuilt | Use |
|---|---:|---:|---|
| `--parts NAME ...` | Named parts only | 0 | Use the stems in `results/`, without the extension. |
| `--decisions` | 0 | 15 | Rerun just the decision calculations. |
| `--paper` | 15 | 15 | Rebuild the manuscript selection. |
| `--full` | 46 | 15 | Reproduce the broader study in §16.2. |

A full success ends with `PASS rebuilt 46 core and 15 decision outputs.` The driver compares the actual bytes. A different transcript needs investigation even if the numerical claim looks plausible. Keep the reference digests unchanged.

- The default is serial. `--jobs 3` allows three concurrent **core** jobs after the decision scripts finish. Each uses its own temporary directory. The programs require a writable temporary directory that allows execution.
- A normal replay regenerates the proposed subdivisions for `history`, `channels` and `grid`. `--saved-trees` selects the supplied subdivisions for the affected parts. In either case the checker tests the covering and all required inequalities. Platform differences can affect the proposal generator.
- `--ubsan` adds `-fsanitize=undefined -fno-sanitize-recover=all` to the compiled C++ programs. This optional run requires compiler and runtime support. It does not rebuild Python or GMP. The sanitizer can expose implementation errors but cannot verify the mathematical argument.

For example, a focused instrumented run is

```sh
python3 -I -B paper-ii/verify.py --parts seed phase --ubsan
```

## The 46 core outputs

The [driver](verify.py) and [build rules](replay.py) give the exact commands. The manuscript selection is `seed aseed phase bends edges constants returns rotation spacing modes charts history flight quiet windows`. Other parts record related comparisons from the wider study. The paper uses one measured coordinate. Extra channel and timing experiments are included for reproducibility.

| Output names | Count | Contents |
|---|---:|---|
| `seed aseed charts history constants` | 5 | Shooting boxes, chart derivatives, six transfer covers and scalar margins |
| `phase bends edges` | 3 | Normal response, signed roots, graph curvature and finite edges |
| `grazing example quiet` | 3 | Early windows, sample trajectories and all-time comparisons |
| `earliest horizon`, each with suffix empty, `7`, `8` or `9` | 8 | Local extrema and full phase sweeps at four gap caps |
| `flight windows latest sample` | 4 | Return-time derivatives, visibility intervals, late endpoints and offsets |
| `attractor lag outer core tangent` | 5 | Attracting cycle, limiting lag and same-cycle visibility at $`10^{-6}`$ |
| `prefix extension`, each with suffix `71 72 81 82 91 92` | 12 | Long-time transfer for each smaller gap and band |
| `returns rotation spacing modes` | 4 | Limiting profiles, phase offsets, regular and irregular observations, variational modes |
| `channels grid` | 2 | Two-coordinate and sampled comparisons |

[spacing.py](spacing.py) combines [returns.cpp](returns.cpp) with [spacing.cpp](spacing.cpp). [history.py](history.py), [channels.py](channels.py) and [grid_check.py](grid_check.py) drive the cover calculations. The [edge proposals](inputs/edges.csv) identify test points. Their validity follows from the [sign checks](results/edges.out) and [uniqueness argument](PHASE_PROOF.md).

## The 15 decision outputs

| Driver | Count | Results |
|---|---:|---|
| [reproduce.py](decision/reproduce.py) | 8 | `record lower upper displacement growth shadow uniform` plus `margins` |
| [check_examples.py](decision/check_examples.py) | 1 | [2,080 examples](tables/decision_examples.csv) |
| [check_length.py](decision/check_length.py) | 6 | `fractions phase_length durations mean` and [two](review/analytic/length/bounds.out) [cross-checks](review/max/length/check.out) |

The corresponding lists are [checks.sha256](decision/checks.sha256), [example-pins.sha256](decision/example-pins.sha256) and [length-pins.sha256](decision/length-pins.sha256). To isolate a decision calculation, run its driver from the root, for example `python3 -I -B paper-ii/decision/reproduce.py --full`. Without `--full` a decision driver uses the stored interval data.

## Regenerate the four figures

Only this optional step needs ReportLab. The reference version is 4.4.10. Use a fresh output directory because the [drawing program](figures/figures.py) writes four PDFs next to its own copy.

```sh
out=$(mktemp -d)
cp paper-ii/figures/figures.py "$out/"
python3 -I -B "$out/figures.py" "$PWD/paper-ii" > "$out/figures.txt"
diff -u paper-ii/figures/reference.txt "$out/figures.txt"
printf 'Figures in %s\n' "$out"
```

[reference.txt](figures/reference.txt) contains the hashes of the input data and the four vector PDFs. A different ReportLab or compression version may change PDF bytes. The figures illustrate the proof and are never used as interval inputs.

## Limits of a successful replay

The proof uses the [classification from Paper I](../witness-count/README.md) with its [dated corrections](../ERRATUM-2026-12-15.md). Checking the 35 input hashes establishes which earlier files were used. Rechecking the earlier classification is a [separate task](../witness-count/verify_all.py).

The numerical argument relies on the interval implementation, explicit rounding and truncation bounds, enclosures of the full time and parameter ranges, and the stated integer range bounds. It also relies on the compiler and runtime. Reproducing the transcripts checks computational repeatability. A reader must still examine the analytical steps and the validity of each enclosure. See the [proof map](GUIDE.md) for that path and [authorship and review status](README.md#scope-and-attribution) for the disclosures.
