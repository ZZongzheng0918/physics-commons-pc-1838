# Referee guide

[Manuscript](output/pdf/kinetic-dirac.pdf) · [Problem and statements](src/main.tex) · [Reproduction](README.md)

The proposed solution concerns the revised [written question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1838). [Li](https://github.com/ruoguli/physics-commons-solutions/blob/f87487ce308ed4e0875853c4ff28de013912ec24/problems/PC-1838/BOUND.md) established qualitative convergence with the same tail condition. Review the explicit estimate and the converse as separate claims. The converse is independent of the transfer estimate.

## What must hold simultaneously

* Theorem 1 bounds the negative of the indirect energy divided by $I$. The bound must be uniform in the particle number. The state need not be a determinant. The required small quantity is the weighted positive excess of the square root of the local kinetic ratio. Convergence in probability alone is insufficient.
* The large-excess branch uses the universal bound in [Lewin, Lieb and Seiringer](https://arxiv.org/pdf/2203.12473), Theorem 1, Remark 2 and equation (79). The interpolation retains this fallback for every input.
* In Theorem 2 each wave function has definite particle number. That number grows along the sequence. The obstruction applies to bounds with constants independent of particle number.
* Theorem 3 uses mixtures because retaining particles inside a spatial cutoff changes particle number. The Hartree term is formed from the mean density.

## Upper estimate

1. [Section 2](src/levels.tex) uses a continuous family of levels. Verify the Jacobian and the symmetry that equates the moments with powers 1 and 5/3. Only the truncated gradient has a uniform squared integral. The gradient remainder has an integrated $L^1$ bound. Squaring that remainder could lose control of exceptional kinetic energy.
2. [Section 3](src/momentum.tex) uses the capped dispersion. Check its exact interior, the radial flux calculation with a signed kernel and the use of the Pauli bound on the localized state. The weighted defect is $O(t^2)$. Its unweighted version is $O(t)$.
3. [Section 4](src/transfer.tex) partitions all crossing pairs exactly once. Only the particle estimate encounters the unbounded outer band. The reverse ordering has a scalar contraction from the factor $\chi^2$. Removing this factor as if the bands stayed orthogonal under multiplication would invalidate the argument.
4. [Section 5](src/windows.tex) estimates small windows using a factorial moment. The retained state is used for the leading square. Both mixed contractions and the long-window commutator refer to the original dilated state. In particular the averaged transfer norm must be available for a center-dependent contraction.
5. [Section 6](src/integral.tex) integrates the Gaussian decomposition. Compensation precedes restriction to positive-density centers and truncation of the large-radius tail. The long-scale term in $V^{3/2}/\sqrt{kr}$ gives precisely a logarithm after integration against $dr/r^5$.

### Detail on the tail bound in Section 5

Put $a=ks$. The mass beyond $s$ for one filled ball including spin is
$$
\frac6\pi\int_a^\infty\frac{(\sin v-v\cos v)^2}{v^4}\,dv.
$$
For $a\le2$ use the total mass one. For $a\ge2$ integrate the mixed term by parts. The integral without its prefactor is
$$
\int_a^\infty\frac{\cos^2 v}{v^2}\,dv
+\frac{\sin^2 a}{a^3}-2\int_a^\infty\frac{\sin^2 v}{v^4}\,dv.
$$
Write $\cos^2 v=(1+\cos(2v))/2$ and integrate the oscillating term once. The expression is at most $1/(2a)+1/(2a^2)+1/a^3\le1/a$. Multiplying by $6/\pi$ gives the required bound $2/a$.

## Converse and localization

* [Section 7](src/sharpness.tex) embeds periodic orbitals isometrically into full space before applying the Coulomb form. Verify pointwise equality of the two configuration densities, the sign of the off-diagonal term and the survival probability of every exchange summand. The gradient calculation uses opposite boosts. The boundary estimate for the packets is needed for the sum over all packets. First send the box size to infinity at fixed amplitude, then choose a diagonal sequence as the amplitude tends to zero. The limiting lower coefficient exceeds $1/250$.
* [Section 8](src/local.tex) passes from smooth retention to balls for almost every radius. Check the factor one half in the kinetic surface term, normalization of the diameter law, and the removed diagonal $N/(2a)$.

## Remaining uncertainties

The power obstruction does not establish the optimal logarithm, the density exponent or the best constants. [Section 9](src/discussion.tex) quantifies how small both inputs must be for this particular bound to improve the chosen reference. The three scripts are checks of auxiliary calculations. The infinite-dimensional argument requires mathematical review.
