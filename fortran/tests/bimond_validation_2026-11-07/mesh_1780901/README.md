# Cubic spacing resolves much of the initial scalar transient

Grammar 1780901 checked the source and artifact manifests of
[1780609](../gauss4_1780609/) and [1780860](../gauss4_1780860/).
The backgrounds agree byte for byte. Both integrations used candidate 1,
k = 10000, four Gauss stages and 20 fixed sample times from zero
through code time 1e−5. The graded nodes have t_i = t_end (i/N)^3.

| Diagnostic at N = 32 | Uniform | Cubic |
|---|---:|---:|
| Initial kinematic mismatch from polynomial | 0.87793 | 3.70e−11 |
| Largest midpoint defect | 1.679e−2 | 1.484e−5 |
| Maximum constraint residual | 7.13e−7 | 8.63e−10 |
| Largest sampled change from N = 16 | 8.823e−3 | 4.500e−6 |
| Endpoint change from N = 16 | 8.712e−6 | 1.238e−10 |

The initial derivative from the equations passed at every resolution.
The large initial residual in the uniform run arose when differentiating
the interpolant. Even with cubic spacing, the sampled interior change
greatly exceeds the endpoint change. No error bound between samples
follows. This is a short fundamental-matrix test on a single background.
It cannot select a primordial mode, establish physical stability or
supply a transfer for cosmological initial conditions.
