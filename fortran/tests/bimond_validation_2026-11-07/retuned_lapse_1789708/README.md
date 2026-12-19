# Reconstructing the ordinary dust density from the lapse equation

Grammar 1789708 ran revision 8aa20ce on the [archived short evolution](../retuned_scalar_evolution_1782159/)
of retuned candidate 0. The scalar evaluator compiled 12,530 terms
for the density and 12,531 terms for the original lapse equation.
The initial and final states at k = 10000 use the same rate units
as the original calculation after multiplying the archived rates by k.
The final time is 0.00001 in units of the inverse reference Hubble rate.

At each endpoint the operator reconstructs the common shift and its
derivative, solves for the dust multiplier and divides it by the local
homogeneous dust density. We subtract the initial contrast. The second
estimate uses the archived integral of k times the shift minus three
times the change in the ordinary spatial log scale perturbation.
The two estimates share the evolved states. They use different equations
to obtain the contrast change.

| Steps | Change from lapse | Change from continuity | Absolute difference |
| ---: | ---: | ---: | ---: |
| 2 | −0.373892080503104 | −0.373892080561825 | 5.8721e−11 |
| 4 | −0.373892080566310 | −0.373892080566539 | 2.2909e−13 |
| 8 | −0.373892080566556 | −0.373892080566557 | 8.9458e−16 |

Halving the time step reduces the difference by about 256 in both
comparisons. The maximum scaled residual is below 3.7e−82 for the lapse
and 6.1e−79 for the other equations at the reconstructed endpoints.
The original states have 45 significant digits. We use 80 decimal digits
for reconstruction. These residuals measure internal consistency only.

The initial contrast is approximately −2.65e8 under the arbitrary
normalization of this linear test vector. Its initial dust rates are
nearly zero despite its large density offset. A physical perturbation
would require a separate mode prescription and normalization. The
number −0.374 cannot be interpreted as a fractional cosmological growth
of 37 per cent. The kinetic form is positive at the endpoints for this
extended action. The [frozen growth rates](../retuned_spectrum_1781990/)
still require a dynamical stability analysis.

The input and artifact manifests passed in the run directory. The
artifact manifest also passes here.
