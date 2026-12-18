# Transverse dust elimination audit

Grammar job 1780674 tested revision `4ffeef9`, extending 1780657 in response
to the independent Astra review. Both dust kinetic coefficients are positive:
about 0.78179 and 0.27641 in the chosen mode normalization. For two nonzero
trial rates at k=1000 and k=10000, Schur elimination of the two transverse
dust variables recovers the original unfixed gravitational principal
matrix to relative residual at most 1.1e-80. The common gauge identity,
zero weighted dust momenta and reference growing-mode residual are also
checked. Input and result hashes were verified in the isolated job directory.

This is a numerical local frozen-background check with pressureless dust.
It does not assess the zero-rate sourced-vorticity sector, radiation,
time-dependent coefficients, full lower-order dynamics or viability of
BIMOND cosmologies. The growing rate is taken from the independent earlier
gravity-only result rather than solved again in this job.
