# Scalar kinetic signs in the two original backgrounds

Grammar 1789876 ran c4ccd42. It supersedes 1789754 and 1789828, which
exhausted 4 and 12 GiB while constructing the symbolic test. Keeping the
radical and logarithm formal through the characteristic polynomial reduced
peak batch memory to 124092 KiB in this run. All four algebra tests passed.
Both manifests passed on Grammar. The artifact manifest also passes here.

Use ordinary dust time and zero ordinary spatial shear. The two spatial
log scale rates are the ordinary zeta rate and the common rate of twin
zetahat and ellhat. The third isotropic rate is the twin lapse perturbation
rate. The symbolic identity 2 Pᵀ Kd P = H relates these rates to the
homogeneous velocity Hessian H in the order U, V, W. The factor two
undoes spatial averaging over one Fourier period. The radiation rate is
an isolated positive direction in the kinetic form. Shear and the
isotropic rates decouple in Kd before solving for the shifts.

For any rate restriction P, form the symmetric matrix with blocks
Pᵀ Kd P, Pᵀ C, Cᵀ P and Ay. Subtracting the inertia of Ay gives the
inertia of the constrained kinetic matrix restricted to P. Thus the
test always solves both shift constraints. It does not set the shifts
to zero. The sign counts at k = 10 use characteristic polynomials.
A determinant with nonzero coefficients of one sign in k² or k²−100
extends the count across the reported interval by continuity.
The JSON gives counts in positive, negative, zero order.

| Rate subspace after solving for shifts | Positive Z, k ≥ 10 | Negative Z, k > 0 |
| --- | --- | --- |
| Ordinary and twin log scale | 0, 2, 0 | 1, 1, 0 |
| Both log scales and relative lapse | 1, 2, 0 | 1, 2, 0 |
| Full scalar system | 3, 2, 0 | 3, 2, 0 |

For negative Z, each scale rate alone has negative quadratic form, yet
the two-dimensional restriction has only one negative eigenvalue. Counting
negative diagonal entries would give the wrong answer. Both backgrounds
already have a negative two-dimensional subspace when the twin shear rate
and the radiation rate vanish. These are quadratic-form restrictions and
need not be invariant under evolution. The calculation covers two fixed
backgrounds in the original action. It does not cover the retuned extended
interaction, gravitating twin dust or the whole family of BIMOND theories.
