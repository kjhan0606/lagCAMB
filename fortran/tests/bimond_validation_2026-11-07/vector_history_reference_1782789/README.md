# Independent time integration and early time resolution

Grammar 1782789 (e0e9f6a) reconstructs the common shift algebraically
and integrates the remaining four variables with DOP853. The comparison
uses the same background, source, and vector operator at k = 10000 as
1782216. It checks the integrator only. At each endpoint the error is
the Euclidean difference divided by the larger norm, after scaling
both rates by 1/k and omitting the affine coordinate.

| Steps | Peak discrepancy from degree-64 DOP853 on uniform mesh | Peak dense defect on uniform mesh | Peak dense defect on quadratic mesh |
| ---: | ---: | ---: | ---: |
| 8 | 1.478e-5 | 7.690e-3 | 8.640e-4 |
| 16 | 2.272e-6 | 5.203e-3 | 2.217e-4 |
| 32 | 2.002e-7 | 2.475e-3 | 2.781e-5 |

Grammar 1782633 (4e84cfe) used t/T = (i/N)^2. At 32 steps its largest
normalized stage constraint is 2.111e-10. Dense defects sample the RHS
at fractions 1/4 and 3/4 within each interval. They are distinct from
endpoint discrepancies. The reference changes by at least 3.79e-8 at
one endpoint between interpolation degrees 32 and 64. It has no samples
at most quadratic endpoints. A higher-resolution interpolation check
is needed for the quadratic trajectory. The jobs predate the small-Z
primitive repair. Neither provides cosmological initial conditions.

Both manifests were verified in each original run directory. The archived
source manifests refer to staged source trees and the shared input receipt.
