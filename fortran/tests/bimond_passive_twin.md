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
