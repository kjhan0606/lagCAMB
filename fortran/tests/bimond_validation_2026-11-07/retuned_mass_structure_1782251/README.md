# BIMOND mass dependence of a local scalar kinetic diagnostic

Grammar job 1782251 completed successfully with revision `375bc45`. The
artifact checksums were verified. This is an experimental fixed-geometry,
equal-coordinate-mass diagnostic and does not implement or validate BIMOND
cosmological transfer functions.

The symbolic calculation checks that the anchored augmented kinetic matrix
does not depend on the vacuum parameter or ordinary dust density, and that
its twin-mass derivative is the stated rank-one dust term. It checks the
separation of the twin-dust axis from the three tested curvature directions.
At the chosen geometry and k=10, numerical mass samples reproduce the
mass-dependent shift-floor identity to better than 1.1e-79 in the calculation.

For root 0, the necessary mass upper bound in these units is approximately
0.09751. Two lower-mass fixed-mass completions found by the diagnostic do
not satisfy the required vacuum-retuning mass relation: their mass residuals
are approximately 1.50 and 1.44. They are therefore not self-consistent
background solutions. For root 1, the floor remains positive for all
nonnegative masses within this fixed local construction.

These statements do not rule out other actions, backgrounds or cosmological
histories. In particular, they do not establish physical stability, scalar
propagation, initial conditions, or a match to the lagRamses force law.
`retuned_mass_structure.json` contains the numerical values and scope.
