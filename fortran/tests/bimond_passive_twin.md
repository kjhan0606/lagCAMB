# Passive twin dust on a fixed scalar history

The optional `--passive-twin` argument after the full revision in
`run_bimond_dust_current.sbatch` adds endpoint responses to each branch
in `current.json`. The original ordinary dust diagnostics remain unchanged.
Use Grammar Slurm for physical archives. The runner verifies the archive
digest and reads three checkpoints per branch at dimensionless k = 10.

For a cosine lapse perturbation and a sine shift T, the linear time
geodesic force on the covariant spatial momentum p follows from
−∂z(X phihat cos(kz)). With primes denoting derivatives in tau = H_ref t,
the sine amplitudes satisfy

    p' = k X phihat
    v = X p / b² − T

The linear spatial volume perturbation is 2 zetahat + ellhat.
Particle conservation for the coordinate number contrast D gives

    D = delta + 2 zetahat + ellhat
    D' = −k v

For the ten original basis columns the initial p and delta vanish.
Consequently D starts at the initial volume perturbation. The final two
columns carry independent unit initial delta and p on zero perturbations
of the metric. Output velocities are coordinate rates dz/dtau.

Each panel interpolates the force, mobility X/b² and shift separately
as quadratics. Integration of the resulting cubic momentum and its product
with mobility is exact for the interpolants. A single panel cannot bound
the error from sparse sampling. The exponential lapse test checks fourth
order convergence on a synthetic smooth history.

Both backgrounds retain two negative kinetic directions. The test current
has zero gravitational weight. A coupled two-sector calculation still
requires twin stress in the background and perturbed field equations,
constraint and stability tests, and physical primordial mode selection.
Do not export the response columns as cosmological initial conditions.

## Matching coordinate counts and drift at the initial slice

The passive option also reports ordinary minus twin responses in
`initially_matched_ordinary_minus_twin`. In the ordinary dust time
coordinate, write S and T for the two sine shift coefficients and
m = X/b². The fractional perturbations in counts per coordinate volume
and the coordinate velocities are

    D_o = delta_o + 3 zeta                 v_o = −S
    D_t = delta_t + 2 zetahat + ellhat     v_t = m p − T.

At the initial slice set delta_t = D_o − 2 zetahat − ellhat and
p = (T − S)/m. The two homogeneous test-current columns supply the
adjustment for each of the ten metric responses. Matching proper
density contrasts would leave a count difference whenever the two
volume perturbations differ. Equal fractional counts also require
equal background coordinate mass densities for cancellation of the
absolute mass perturbations at fixed coordinate volume.

Let d = D_o − D_t and u = v_o − v_t. The continuity and momentum
equations give d' = −k u and

    u' = T' − S' − m k X phihat − (X'/X − 2 b'/b) m p.

Consequently d and d' start at zero but d'' = −k u' can be nonzero.
The initial derivative uses the archived shift derivatives. The final
count uses the reconstructed ordinary density and the integrated twin
response. The final number rate follows from the velocity difference.
Endpoint differences can include quadrature error.

A synthetic example sets k = 3, m = 1 + tau, S = 1 + 2 tau,
T = 4 + 5 tau and k X phihat = 2. Then u = −2 tau − 2 tau² and
d = 3 tau² + 2 tau³. A common shift alone cancels. Both checks run
in test_bimond_test_current.py without reading physical histories.

The lagRamses uniform-grid counterflow test starts with nonzero relative
velocity, so a count difference appears already at first order in the
drift interval. The matched diagnostic tests a distinct second-order
onset. Neither construction specifies a physical normalization, a
matching of relativistic coordinates to a simulation frame or a
self-consistent twin stress tensor. No particle data are written.
