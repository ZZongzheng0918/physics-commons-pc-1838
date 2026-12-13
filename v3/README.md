# PC-1838 · Working paper v3

Zongzheng Zhang · Tsinghua University · 13 December 2026

[Paper](output/pdf/kinetic-dirac-v3.pdf) · [LaTeX archive](output/kinetic-dirac-v3-LaTeX.zip) · [Source](src/main.tex) · [Revision log](log.md) · [中文证明导读](research/log_gap.md) · [Checksums](SHA256SUMS)

## Reading guide

For each fixed integer $q\ge1$, Theorems 1 and 2 address the worst excess over the Dirac coefficient for prescribed states. At kinetic budget $w\le x^2$ and density budget $u\le\eta$, with $0<\eta\le kx^3$, the proposed order as $x\downarrow0$ is $x\sqrt{\log(4/x)}$. Particle number is unrestricted. The examples have definite finite particle counts tending to infinity.

- Sections 6–7 estimate a signed variance defect after integrating over window centers. See [the frequency argument](src/frequency.tex) and [the masked adjoint estimate](src/covariance.tex).
- Section 8 passes to normal Fock states with finite mean number and kinetic energy, and optimizes over common phases.
- Section 9 constructs many layers of [coherent excitations](src/coherent.tex). Section 10 supplies separate explicit examples for one or more spin labels.
- Sections 11–12 treat spatial localization and numerical comparisons. The table and chart use the fully explicit formula (3). The sharper asymptotic bound (2) has an unspecified prefactor.

The written proof awaits independent review. The optimal separate dependence on density variation and the leading constant in the kinetic regime remain open.

## Reproduction

Run from this directory with Python 3, NumPy and assertions enabled.

```sh
python -I -B verification/constants.py
python -I -B verification/car_finite_dim.py
python -I -B verification/gaussian_integrals.py
python -I -B verification/sharpness.py
python -I -B verification/ball_kernel.py
python -I -B verification/thresholds.py
python -I -B verification/coherent.py
python -I -B verification/frequency.py
```

The [replay](trace/replay.jsonl) records commands and outputs. The [saved results](records) include the threshold CSV. Floating-point residuals can vary. The thresholds script also regenerates the LaTeX table. The supplied chart can be regenerated with `python -I -B verification/figure.py` in an environment with ReportLab.

For the PDF run `pdflatex -interaction=nonstopmode -halt-on-error main.tex` three times from [src](src) or the extracted LaTeX directory. The bibliography and figure are included. Timestamps can change a rebuilt PDF's hash.

The finite-dimensional tests and numerical checks are auxiliary. They do not establish the continuum theorems.
