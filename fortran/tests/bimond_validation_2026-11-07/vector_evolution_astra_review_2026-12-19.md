# Astra review of the evolving vector diagnostic

Astra checked the finite-k P=0 vector Routhian and confirmed the conserved
momentum source (0, p_ordinary+p_twin, -p_twin). Nonzero ordinary transverse
momentum extends the scalar calculation's irrotational dust clock to
particle dust. Homogeneous radiation's vector contribution vanishes in this
gauge, but must be included when checking the unfixed gauge identity.
Radiation vorticity and anisotropic stress remain absent.

Astra also checked the centered trajectory differences and the reduced
kinetic expression K_dd - c*c.T/D_SS. The intended gate checks finite
coefficients and local regularity, not positive definiteness: eigenvalues
and the positivity flag must be read separately. The step-halving error
ratio 0.4 is looser than the 0.25 expected for ideal second-order
convergence. Matrix-norm results apply only near the sampled time; they do
not establish per-entry accuracy, regularity throughout an interval, or
successful evolution. The independent gauge identity and actual integration
are still needed.
