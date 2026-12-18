# Vector action on the extended BIMOND fixture

Grammar job 1780416 evaluated revision `ed1df73` at the initial background
of candidate 1 and k = 10000. The calculation averages one transverse
Fourier polarization and fixes the common spatial gauge by P = 0. The
linear vector action and the linear perturbation of the interaction
argument vanish in the symbolic calculation.

For velocities ordered as Q, S and T, the gauge-fixed gravitational
velocity Hessian has eigenvalues approximately 0, 0.05 and 0.31640625.
The declared numerical rank is two at a relative threshold of 1e-40.
The S,T block is 0.025 times [[1,-1],[-1,1]]. Thus the observed null
direction is the common shift in this coordinate basis. The numerical
matrices and threshold are recorded in `vector_structure.json`.

This is a single-time, single-wavenumber gravitational calculation. The
nonzero Hessian of the relative shift changes the constraint analysis
from the single-invariant example. The calculation excludes ordinary
and twin matter vorticity, does not solve the remaining vector
constraints, and cannot establish physical stability or mode counts.
