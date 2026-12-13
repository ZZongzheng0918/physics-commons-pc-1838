# Work log for PC-1838

Working manuscript prepared on 13 December 2026. The goal is a quantitative result for the revised mathematical question. This log records the main steps, sources and limits of the checks. The [selected execution trace](trace/README.md) documents the local commands.

## Starting point

Read the [catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), the [2014 question](https://arxiv.org/abs/1406.4475), the [challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/302) and [Li's proof](https://github.com/ruoguli/physics-commons-solutions/blob/f87487ce308ed4e0875853c4ff28de013912ec24/problems/PC-1838/BOUND.md). Adopted the corrected one-sided tail and credited the earlier qualitative result. Used 1.5765 from [Lewin, Lieb and Seiringer](https://arxiv.org/pdf/2203.12473) as a reference value. The complete list of references is in the [manuscript](src/references.tex).

## Development

1. An earlier local draft used an error $18\max((u/k)^{1/24},w^{1/18})$. Its effect was confined to very small inputs. The new proof is self-contained and uses that draft only for the illustrative comparison in the supporting files.
2. Introduced even localization in log density to cancel the linear mismatch of two moments. Used a bounded kinetic multiplier with an exact interior to control the weighted occupation defect.
3. Split the particle and hole transfers into complementary rectangles and retained the scalar anticommutator due to the cutoff. Used a factorial moment at short scales and a variance commutator at long scales. Integrated compensated Gaussian windows.
4. Constructed coherent opposite-spin double excitations and estimated their summed matrix elements by the inverse Coulomb form. Chose a smooth isometric embedding of the periodic modes to avoid any assumption about the periodic Coulomb energy.
5. Derived a local version by retaining particles in balls, taking the boundary limit and averaging over a probability law for the diameter. Tested its interpretation on two separated cubes.
6. Added a plot, explicit numerical thresholds, Chinese reading notes and a [referee guide](REVIEW.md). The paper discloses AI assistance.

## Verification status

The initial finite-dimensional test required a newer NumPy random-number API. It was changed to seeded RandomState for compatibility. The resulting [fermion checks](records/fermions.txt), [rational inequalities](records/constants.txt) and [profile calculation](records/profile.txt) completed successfully. The 14-page document was compiled with pdfLaTeX, rendered and inspected.

No applicable official checker verdict is available for the revised statement. The earlier Lean target is marked defective by the catalog. Independent review is pending.
