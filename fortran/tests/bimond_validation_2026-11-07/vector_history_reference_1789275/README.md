# Time integration of the sourced BIMOND vector fixture

Grammar 1789275 ran 9f79624 on the original candidate 1 at k = 10000.
DOP853 evolves four variables and reconstructs the common shift from its
algebraic constraint. It shares the background, source and operator with
the collocation integrator. We interpolate the operator at Chebyshev
nodes in the square root of normalized time, while integrating in
normalized time. All 61 distinct endpoints on both meshes are included.

| Steps | Uniform peak error | Quadratic peak error |
| ---: | ---: | ---: |
| 8 | 1.478e-5 | 8.004e-8 |
| 16 | 2.272e-6 | 1.919e-9 |
| 32 | 2.002e-7 | 3.193e-11 |

These are maximum relative discrepancies in the scaled state against
the degree-128 reference at relative tolerance 1e-12. Both rates are
divided by k. We divide the Euclidean norm of the difference by the
larger state norm and omit the constant affine coordinate. Quadratic
spacing resolves early evolution more accurately at these endpoints.

The peak change in reference states between degrees 64 and 128 is
4.36e-16. The maximum relative error in the degree-64 matrix on
interleaved held-out nodes is 7.50e-16. Changing the relative integration
tolerance from 1e-9 to 1e-12 at degree 128 changes the states by up to
6.43e-12. These differences provide sensitivity checks only. They are
not bounds on the true trajectory error. Endpoint agreement does not
establish the accuracy of derivatives between endpoints.

The inputs include histories from jobs 1782216 and 1782633. The source
and output manifests passed in the original job directory. The output
manifest also passes here. This comparison does not resolve the negative
scalar kinetic directions, provide physical primordial modes, or validate
transfer functions for a nonlinear zoom calculation.
