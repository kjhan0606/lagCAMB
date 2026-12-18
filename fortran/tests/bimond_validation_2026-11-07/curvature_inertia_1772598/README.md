# BIMOND local scalar kinetic form at fixed background and first derivatives

Grammar 1772598 completed in 13 min 43 s at ecf774b. All 168 regular
evaluations have at least one negative kinetic eigenvalue at the baseline.
The counts with one, two and three negative eigenvalues are 55, 80 and 33.
The sample covers three scale geometries, two signs of the interaction
argument and k = 10, 100, 1000. Multiple wavenumbers share a background.

The augmented quadratic form includes the algebraic shift S. The four
derivatives with respect to Msecond, trace_curvature, sq_curvature and
mixed_curvature annihilate five independent symbolic directions. A nonzero
exact minor of the stacked derivatives establishes generic rank three.
Special backgrounds may have a larger kernel.

On the five-dimensional subspace the numerical compression has one
negative eigenvalue in 48 cases and none in 120. The shift coefficient
can vary. Eliminating one invertible shift can remove at most one negative
direction, so this particular lower bound is zero in all 168 cases.
The bound alone cannot certify stability or exclude a positive kinetic
form. The earlier constraint-compatible directions in
[1767557](../curvature_nullspace_1767557/README.md) give a stronger
obstruction in 48 cases. The compression bound does not invalidate them.

## Follow-up at fixed rational derivatives

The fixed-jet experiment varies only the supplementary two-invariant
Hessian. Let P span the kernel of its derivatives and Q the orthogonal
complement. Write the augmented matrix in those coordinates as blocks
A, B, B-transpose, C. Only C changes. For invertible A, congruence gives
the inertia of A plus that of H = C - B-transpose A-inverse B. If A has
two negative directions, eliminating S leaves at least one. If A has one,
a positive reduced kinetic form requires H positive definite and the
shift diagonal negative. For q = Q-transpose e_S, the shift diagonal
equals a fixed floor plus q-transpose H q. A positive floor excludes
that combination. A negative floor allows a small positive H when the
three coefficients span all symmetric two-by-two matrices. For positive
A, a positive H gives a positive augmented matrix. Singular or poorly
resolved cases require separate treatment.

The runner constructs coefficients at k = 10, then re-solves the background
constraints and tests those same coefficients at all three wavenumbers.
Local kinetic feasibility alone says nothing definitive about scalar
gradients, global time evolution or primordial transfer functions.
