# Kinetic control of the indirect Coulomb energy near the Dirac limit

Zongzheng Zhang · Tsinghua University · Working paper, 13 December 2026

[Paper](output/pdf/kinetic-dirac.pdf) · [LaTeX](src/main.tex) · [中文说明](中文研究说明.md) · [Review guide](REVIEW.md) · [Log](log.md) · [Verification record](trace/README.md)

## Scope

Proposed full solution of the [revised PC-1838 problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1838). The [official catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) marks its former Lean target as defective. The present argument is written mathematics and has no official verdict.

Theorem 1 gives a dimensionless power-log bound, uniform in particle number. Theorem 2 gives a pure two-spin example ruling out a kinetic power greater than one half. Theorem 3 gives a ballwise version with an explicit surface and interaction penalty. The logarithmic factor, density-variation exponent and prefactors are not claimed optimal.

[Ruogu Li's earlier contribution](https://github.com/ruoguli/physics-commons-solutions/blob/f87487ce308ed4e0875853c4ff28de013912ec24/problems/PC-1838/BOUND.md) already established a qualitative modulus at the corrected endpoint. Its variables and the compensated integration technique are credited in the paper. The present advance is the quantitative and converse analysis. We do not claim a new universal density-only constant.

## Reproduce

From the package root, run with assertions enabled.

```sh
python -I -B checks/constants.py
python -I -B checks/profile.py
python -I -B checks/fermions.py
```

- [Scalar bounds](records/constants.txt) use Python integer and rational arithmetic with explicit square-root enclosures. They audit the numerical inequalities and two finite packet sums.
- [Profiles](records/profile.txt) use floating point for display. Both thresholds must hold at once. The last comparison uses the earlier draft envelope with additive term $18\max((u/k)^{1/24},w^{1/18})$.
- [Fermionic regression tests](records/fermions.txt) require NumPy. They build annihilators directly on finite Fock spaces and use complex matrices, spatial cutoffs and coherent pair blocks. The absolute residual is machine dependent. No finite test establishes the continuum theorems.

The first two scripts require only standard Python 3. Local checks used Python 3.7.3 with NumPy 1.16.2. Later versions should also work.

## Typeset

The figure is included. From `src` run `pdflatex -interaction=nonstopmode -halt-on-error main.tex` twice, or until all references stabilize. The source uses the standard AMS packages, Latin Modern, mathtools, geometry, microtype, booktabs, fancyhdr, graphicx, xcolor and hyperref. The bibliography is embedded. Regenerate the vector chart from the root with `python -I -B checks/figure.py` if ReportLab is available. The chart evaluates the stated analytical function.

The proof, code and typeset document were prepared with OpenAI Codex assistance. Independent mathematical review remains necessary.
