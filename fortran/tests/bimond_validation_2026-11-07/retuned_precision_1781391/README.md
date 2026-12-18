# Retuned candidate 0: scalar normalization and tensor principal form

Grammar job 1781391 completed with revision `d336edf`. Its input and output
manifests were verified in the isolated run directory. The test reconstructs
the retuned positive equal-mass background instead of using rounded output
as the numerical background input.

At k = 10, 100, 1000 and 10000, the seven-dimensional reduced scalar kinetic
matrix has inertia (7 positive, 0 negative, 0 zero). A check with the
augmented matrix and the algebraic shift block gives the same inertia. The
results agree at 60 and 80 decimal digits to the 45 digits reported. The
smallest-eigenvalue direction has twin-dust component fraction above 0.9998;
its eigenvalue scales approximately as 1/k² over these samples. Rescaling
the twin displacement by k preserves the inertia and gives a smallest
eigenvalue near 0.0199748 across the four sampled k values.

The frozen tensor principal kinetic eigenvalues are about 0.603 and 1.413;
the gradient eigenvalues are 0.5 and 1.0. The two generalized squared speeds
are about 1.589 and 0.369 in the chosen coordinate and action normalization.
These values are local, and no gravitational-wave observational constraint
or late-time propagation prediction follows from this point alone.

These tests assess only a fixed initial background and the specified
quadratic forms. They do not establish scalar, vector or tensor stability
throughout a cosmological history, nor do they provide transfer functions.
