# Uniform time refinement across the shift crossing

Grammar 1780609 used candidate 1, k = 10000, four Gauss stages, 80
decimal digits and 20 common sample times through code time 1e-5.
The two initial derivative checks evaluate the same fundamental matrix.
With the differential equations providing the derivative, the scaled
residual is 2.47e-79 and the kinematic mismatch is zero. Differentiating
the interpolating polynomial at the initial boundary gives the large
kinematic mismatch in the last column.

| Steps | Endpoint change | Maximum change on grid | Initial kinematic mismatch |
| ---: | ---: | ---: | ---: |
| 4 | — | — | 0.99934 |
| 8 | 3.79e-4 | 0.18063 | 0.99766 |
| 16 | 7.79e-5 | 0.05685 | 0.98682 |
| 32 | 8.71e-6 | 0.00882 | 0.87793 |

Each change compares successive resolutions using the larger of the
two matrix norms and unity as denominator. The 32-step result still
has a maximum midpoint defect of 0.01679. Endpoint agreement thus
overstates accuracy near the initial boundary. An independent run
with cubic time spacing tests whether extra early samples help.
No transfer function or physical primordial mode follows from this test.
