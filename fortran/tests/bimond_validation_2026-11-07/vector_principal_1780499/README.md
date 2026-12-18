# Frozen principal vector characteristics for candidate 1

Grammar 1780499 ran revision `79b6ee1` on the initial background of
candidate 1. The calculation fixes P = 0, averages one transverse
Fourier polarization and eliminates the algebraic common shift after
checking the relevant identities symbolically. It keeps only terms with
two perturbation derivatives and freezes the background coefficients.
The time ansatz is exp(lambda tau), with the dimensionless k and tau
used by the diagnostic.

At both k = 1000 and k = 10000, the roots for lambda²/k² are
approximately +0.06896379 and −6.25245003. The positive root gives
real rates lambda/k of approximately ±0.26261 in the frozen principal
gravitational system. The other root gives imaginary rates of magnitude
approximately 2.50049. The reduced gravitational kinetic matrix is
positive on this fixture, but positive kinetic eigenvalues alone do not
exclude a growing principal branch.

At three trial rates for each wavenumber, the calculation checks both
the characteristic polynomial and the determinant of the original
three-variable system against the shift-reduced form to relative
tolerance 1e-60. The source, parameters and matrices are archived in
`vector_structure.json` and the associated Git revision.

This is a local, frozen-background gravitational diagnostic. It excludes
ordinary and twin matter vorticity, their constraint equations and all
lower-derivative time-dependent terms. The result is evidence of a
growing branch in the specified reduced gravitational principal system,
not a completed stability proof or a no-go theorem for general BIMOND.
