# Time evolution of the fastest initial scalar mode

Grammar 1789989 completed at a466dbe. Both manifests passed in the
original run directory. The artifact manifest passes here. The source
revision predates the Python style changes in 9760d0e.

The initial seven-field system uses the extended retuned candidate 0.
For each dimensionless comoving k we selected the fastest real eigenmode
of the initial frozen system. The initial state has unit Euclidean norm
in the coordinates (x, dx/d(k tau)). The background and perturbations
then evolve together at linear order up to k tau = 2. Thus the duration
in tau decreases as 1/k. A four-stage Gauss method uses 4, 8 and 16
steps at each k. We compare the final norms against the initial
eigenvalue prediction for fixed coefficients.

| k | Frozen gain | Evolving gain | Relative change in final state, 8 to 16 steps |
| ---: | ---: | ---: | ---: |
| 10000 | 32.3471 | 30.5160 | 9.94e−10 |
| 100000 | 33.8492 | 33.6025 | 3.08e−10 |
| 1000000 | 34.0054 | 33.9799 | 2.09e−10 |

All sampled kinetic minima are positive and the common shift coefficient
stays negative at the sampled points. This sampling cannot exclude a
crossing between nodes. The rapid amplification of the full state persists
over these short intervals. It is not a proof of an asymptotic dispersion
relation or a growth factor for ordinary matter.

At k = 10000 the ordinary density contrast in these arbitrary units
changes from 62885.83 to 62882.80, while the twin proper contrast changes
from −0.215 to −6.714. The final changes from lapse reconstruction and
integrated ordinary continuity differ by 3.47e−10 in absolute units.
The corresponding discrepancies at the two higher k values are 1.90e−12
and 2.37e−15. The two routes share the evolved states.

The unit normalization gives an enormous initial ordinary density offset.
The response can be rescaled linearly. This initialization supplies no
primordial mode or physical amplitude. The results do not authorize
transfer functions or zoom initial conditions.
