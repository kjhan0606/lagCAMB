# Retuned candidate 0: frozen finite-k scalar spectrum

Grammar job 1781990 completed at revision `48760cd`; its source and artifact
manifests passed in the isolated directory. It supersedes failed job 1781669,
which hit a Python recursion limit while compiling an unused dust-density
reconstruction. The revised test reconstructs the common shift and its time
derivative for the retained equations without compiling that unused quantity.

For the previously tested retuned positive-density background, the largest
real part of the scaled frozen scalar rate lambda/k is approximately 43.372,
3.9804, 1.5429 and 1.7383 at k=10, 100, 1000 and 10000, respectively. The
seven-field kinetic matrix remains positive in the earlier audit, illustrating
that this condition alone does not rule out growing frozen scalar solutions.
All 14 reduced-pencil roots were compared at 60 and 80 decimal digits; the
largest scaled discrepancy was 2.12e-56. At each wave number the fastest
mode was reconstructed in the original retained equations, including the time
derivative of the eliminated common shift, and passed the recorded residual
checks. The omitted lapse/dust-density equation is not checked in this run.

At k=10000 the test also constructs a state with three instantaneous dust
count/density rates zero and a nonzero projection onto the fastest frozen
mode. That local construction does not set all density, radiation or metric
perturbations to zero and is not a primordial initial condition. The
projection coefficient is not itself a predicted matter growth amplitude.

The rates are for one frozen background; they vary with k and do not prove an
asymptotic rate or an instability throughout a time-dependent cosmology.
Radiation vorticity, the full Boltzmann hierarchy and physical transfer
functions remain unimplemented in this diagnostic.
