# Long wavelengths on the two original BIMOND backgrounds

Grammar 1789935 ran bfa2bd0. It extends the [rate restrictions](../scalar_volumes_1789876/)
to the rest of the positive wavenumber axis. The calculation uses the
ordinary dust clock, both algebraic shifts, and the original scalar
action with perfect-fluid radiation. The two backgrounds are fixed
local solutions. The dimensionless comoving k is the argument of the
Fourier convention in the code. It has no direct calibration in inverse
megaparsecs here.

## Full five-field kinetic form

For positive Z the critical k lies strictly between 1.182346755310
and 1.182346755311. Below it the kinetic form has four positive and
one negative eigenvalue. Above it there are three positive and two
negative eigenvalues. At the critical k a single eigenvalue vanishes.
The remaining negative direction persists by continuity. The singular
equations need a separate constraint treatment there. For negative Z
there are three positive and two negative eigenvalues for every k > 0.

Thus neither background supplies an interval of positive scalar kinetic
energy. Merely selecting longer wavelengths cannot rescue these local
solutions. This says nothing about a different background, an extended
action, or the separate nonrelativistic QUMOND galaxy calculations.

## How the bounds follow

For each background the shift determinant is a nonzero constant times
k². The determinant of the full bordered matrix is k² times a linear
polynomial in k². For positive Z the constant is positive and the
slope negative. For negative Z both are positive. Rational interval
bounds on the coefficients verify the signs on both sides of each
reported root. The matrix is real symmetric and varies continuously
at positive k. A simple zero changes the inertia by one. We count
negative eigenvalues at the lower bracketing point and at k = 10,
subtracting the shift inertia each time. The analysis excludes k = 0.

For positive Z the three isotropic rates alone have their second
negative direction above a critical k between 1.557183649207 and
1.557183649208. For the two spatial log scale rates alone it appears
between 5.200289331726 and 5.200289331727. These last two values
describe the restrictions. Neither is another singularity of the
full kinetic matrix. For negative Z the three isotropic rates already
span two negative directions throughout k > 0.

All six full matrices at k = 10, 100 and 1000 agree with the
[original independent constraint audit](../scalar_constraints.json)
to a maximum entrywise discrepancy of 2.38e−75 or less, scaled by
the larger of one and the absolute reference entry. All four algebra
tests and both manifests passed in the job directory. The artifact
manifest passes here. The JSON field interval reports the preliminary
coefficient-sign screen. The long_waves field supplies the extension
and the brackets.
