# Local scalar kinetic feasibility with two supplementary invariants

Grammar 1772639 (aa1786c) solved the fixed-jet problem described in
[the inertia test](../curvature_inertia_1772598/README.md). Grammar 1772708
checked the three signs at all sampled wavenumbers. The columns in
signs.txt are geometry index, argument sign, trace weight, square-invariant
weight, root, then positivity of scalar kinetic, tensor kinetic and tensor
gradient matrices. Run sha256sum -c artifacts.sha256 results.sha256 here.

Of the 56 positive-density backgrounds, 13 have multiple negative directions
on the fixed subspace. In another 31, the shift floor excludes a positive
reduced kinetic form. These numerical exclusions refer to k = 10 and an
invertible algebraic shift at fixed rational interaction derivatives.

The other 12 backgrounds admit local coefficients constructed at k = 10.
With those same coefficients at k = 10, 100 and 1000, all 36 full reductions
passed the background checks and the three positivity checks. All 12 use
sq_weight = -1. The coefficients and expansion centres differ by background.
They are local examples, not a single cosmological history. The previous
negative baseline and finite coefficient scans are compatible with this
result. Scalar propagation, vectors, time evolution and a consistent
cosmological initial mode remain open.
