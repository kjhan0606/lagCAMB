# Candidate 1 crosses a singularity of the shift elimination

Grammar 1779696 used 80 decimal digits at k = 10000. The scalar
reduction forms K = Kd - C Ay^(-1) Cᵀ. A nonzero scalar Ay has
condition number one even when its inverse is becoming unbounded.
The test therefore follows Ay itself and the symmetric matrix J
with diagonal blocks Kd and Ay and off-diagonal blocks C and Cᵀ.
It checks the determinant and inertia identities at every sample.

After 24 bisections Ay changes from -0.407 to +1.074 between
t = 4.7949235886e-7 and 4.7949239612e-7 in the diagnostic time
coordinate. The coupling norm stays near 26803. The two endpoint
determinants of J are both near -4.42214e-4, and J has one
negative eigenvalue on each side. The reduced matrix changes
from zero to one negative eigenvalue. No sign change of det J was
detected on the sampled grid.

This is evidence for a pole in the reduced description. It does
not show that the full constrained evolution is regular at the
crossing or that the negative mode is harmless. Do not use this
trajectory as a validated transfer function. Evolution across the
crossing needs an independent formulation that does not divide by Ay.
