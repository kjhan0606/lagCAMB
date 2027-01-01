# Fixed matter inputs in the retuned BIMOND scalar solution

Grammar job 1918158 uses the same background as the [scalar growth calculation](../retuned_growth_1802189/README.md).
At each of two dimensionless wavenumbers, \(10^4\) and \(10^5\), the
[diagnostic](../../verify_bimond_retuned_matter_inputs.py) finds initial
perturbations that leave both proper dust density contrasts, both
coordinate velocities, and the radiation scalar and its scaled time
derivative fixed. A second calculation also fixes the coordinate particle
number perturbation of each dust species. The spatial coordinates and
the time convention match the archived solution.

The diagnostic measures the overlap with the fastest left eigenvector
and verifies the equal inputs by adding its projected direction to a
common reference state. It advances each admissible direction to
\(k\tau=2\) and \(4\). The error check compares the resulting dimensionless
field and scaled-derivative vectors after halving the timestep.
Synthetic checks exercised a rank-deficient input matrix, a direction
with zero admissible overlap, and the additional refinement when the
first timestep comparison failed.

The [batch script](../../bimond_retuned_matter_inputs.sbatch) requests
one CPU and 12 GiB for each wavenumber, with a 45 minute limit for the
combined job. The [scheduler record](scheduler.txt) shows the job pending
on priority immediately after submission. It writes compact JSON results
and logs. The [native preflight](native_preflight.txt) records the
estimated start returned by the scheduler's test mode.
