# Can zero initial matter rates exclude the fastest frozen mode?

Grammar 1779040 at 68fb94e reproduced the [frozen eigenvalues](../fixed_spectrum_1772709/).
The [analytic controls](../excitation_test_1779049/) cover both a real growing
root and a complex conjugate pair. The [summary](../excitation_summary_1779112/)
reports the resolved roots.

In the ordinary dust clock use the state y = (x, dx/d(kt)) in the field
order stored in spectrum.json. A real three-row matrix R maps y to the
rates of ordinary density contrast, twin count contrast in the ordinary
volume chart, and twin proper density contrast. The common shift comes
from the algebraic constraint. Setting the first two rates to zero sets
both longitudinal coordinate currents to zero in that chart. The third
condition also removes the instantaneous change of the twin proper
density contrast. None of these conditions prescribes the density
amplitudes or eliminates independent metric and radiation data.

The orthogonal projector P = I − Rᵀ(RRᵀ)⁻¹R has rank 11. For each
fastest root take a left eigenvector w of unit norm, written as a row.
The growing amplitude vanishes for all allowed states only if wP = 0.
We normalize the larger of the real and imaginary parts of wP to
construct a real column y₀ with Ry₀ = 0 and |w y₀| > 0. The test
checks the left residual and the response of the right eigenvector
to all three matter functionals. The actual coefficient for a right
eigenvector v requires division by wv. The recorded real_amplitude
is |w y₀|, not that coefficient.

These witnesses establish existence separately for each root. They
are not unique or sampled from a physical distribution. Only the
zero versus nonzero test is invariant under nonsingular changes of
state variables with correspondingly transformed constraints.
