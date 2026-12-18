# Row-wise audit of sourced transverse constraints

Grammar job 1780708 tested revision `c76311d`. An independent Astra review
of 1780683 confirmed the static-source signs and recommended separate row
and momentum errors and an explicit check that the displacement's linear
time term drops out. Across the two independent momentum sources and two
wavenumbers, every row-wise residual was below 1.7e-80, both momentum errors
were below 1.1e-81, and the linear-time coefficient vanished in 80-digit
arithmetic. These are algebraic consistency diagnostics, not physical
prediction uncertainties.

Unit momentum is only a response normalization: physical linear perturbations
require a sufficiently small amplitude. The result uses one frozen background,
pressureless currents and gravitational principal terms. It does not test
whether vorticity excites the growing mode or evolves in a full cosmology.
