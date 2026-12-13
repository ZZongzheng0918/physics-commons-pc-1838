# PC-1838 · Working paper v2

Zongzheng Zhang · Tsinghua University · 13 December 2026

[Paper](output/pdf/kinetic-dirac-v2.pdf) · [Source](src/main.tex) · [Revision log](log.md) · [Verification outputs](records) · [Checksums](SHA256SUMS)

## Changes for readers of v1

The theorem numbers and equations (1)–(28) are preserved. The main quantitative energy bound and the two-spin obstruction to a larger kinetic exponent remain in place.

- Section 1.2 gives the extension to mixtures with a finite particle cutoff using the mean density. Section 6 supplies a conservative analytic fallback for the density-only coefficient. The sharper values in Section 9 are literature comparisons.
- Section 3, Corollary 1 derives $\int|\sqrt R-1|\,d\mu\le151t^2$ for $0<t\le10^{-3}$ with $u\le kt^3$ and $w\le t^2$. The two-sided estimate concerns the kinetic ratio. The energy estimate remains one-sided.
- Sections 4–6 give both operator factorizations, the scalar contraction from spatial truncation, the window identities and the compensated integral in detail. Appendix A records scalar margins.
- Sections 7–8 give the transition signs and order of limits, and a zero-current example with coherent double excitations. Equation (30) compares the bounds. A separate calculation estimates the actual energy gap.
- Section 9 distinguishes the two numerical reference values, discusses current dependence and states the limits of a density functional interpretation. The optimal logarithmic factor and density exponent remain open.

## Reproduction

Run the following commands from this directory with assertions enabled.

```sh
python -I -B verification/constants.py
python -I -B verification/car_finite_dim.py
python -I -B verification/gaussian_integrals.py
python -I -B verification/sharpness.py
python -I -B verification/ball_kernel.py
python -I -B verification/thresholds.py
```

The finite Fock calculation uses NumPy. The other five checks require only standard Python. The last command regenerates the table in `src/thresholds.tex` and the CSV in `records/`. Floating-point residuals can vary. For the optional chart run `python -I -B verification/figure.py` with ReportLab. The vector figure is included. From `src/` run `pdflatex -interaction=nonstopmode -halt-on-error main.tex` until references stabilize. The bibliography is embedded.

The proof is written mathematics. The computations check specific auxiliary steps. No Lean verdict or external review is claimed.
