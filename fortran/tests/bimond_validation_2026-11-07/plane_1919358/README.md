# Two-sector gravity with finite spatial gradients

## What the existing linear response implies

The [retuned background](../retuned_background_1781288_1781315/README.md)
has equal coordinate masses. The two scale factors differ.
[Job 1782042](../static_response_1782042/static_response.json)
applied an independent sinusoidal coordinate mass perturbation to
each sector. Let \(M\) denote its response matrix from the two cosine
amplitudes to \(k^2(\phi,\hat\phi)\). For a common source amplitude
\(\mu\), the sine coefficients of the two coordinate accelerations
in the same time coordinate satisfy

\[
 \frac{k}{\mu}
 \begin{pmatrix} A \\ \hat A \end{pmatrix}
 = \operatorname{diag}(a^{-2}, X^2/b^2)\,
 M\begin{pmatrix}1\\1\end{pmatrix}
 \simeq \begin{pmatrix}-0.7320123\\+0.0784148\end{pmatrix}.
\]

Here \(a=1,\ b=1/\sqrt{2},\ X=\sqrt{2}\). The signs differ even
though both sources have the same phase. In the native positive-EH
lagRamses kernel, identical sources make the difference potential
constant on a periodic mesh. Both accelerations then follow the
same Newtonian sum. The static equations therefore predict different
relative motion for this choice of sources.

A second test removes the choice of units. Divide the diagonal response
to each source by the response of that sector with interactions off
at the same metric values. The factors converting lapse to acceleration
cancel. The two ratios are \(-2a M_{11}\simeq 1.56033\) and
\(-2b M_{22}\simeq 0.02043\). A change of mass, length or time units
applied consistently to each source and its control leaves these
numbers unchanged.

Even a prescribed uniform differential field in the
[native rational law](https://github.com/kjhan0606/LagRamses/blob/dcbd6e862ad8f80428967f245cbdbeb926954063/provenance/results/bimond_weak_plane_1918725/README.md)
would give the same diagonal ratio \((1+C)/2\) in both sectors.
For field strength \(y>0\) in units of \(a_0\), the minimum over
wave directions is reached along the field, where
\(C=(4+y)^2/[y(8+y)]>1\). A uniform field cannot produce the twin
suppression in this static response. At zero imposed field a
one-sector source has a square-root difference response, so that
a finite derivative at equality does not exist.

These statements concern a frozen high-wavenumber limit and two
independently prescribed sources. They exclude a direct identification
of these local force laws. They do not exclude other backgrounds or
determine the sources selected by a physical primordial perturbation.

## Calculation with finite gradients

[Grammar job 1919358](job.txt) uses the [plane solver](../../../../camb/bimond_plane.py)
and [comparison script](../../verify_bimond_plane.py) at the
[submitted revision](revision.txt). The solver freezes the metric
values and background rates. It keeps the spatial gradients of both
lapses, shifts and spatial metrics in the connections. It evaluates
the full signed rational derivative and both supplementary invariants
before varying the gradient action. The curvature centres stay fixed.
The constant vacuum offset has no gradient derivative.

For a coordinate mass perturbation \(\mu_i\cos(kz)\), write \(v=q_{,z}\)
and \(P=\partial L/\partial v\). In the order of the eight scalar fields
in [the action](../../../../camb/bimond_symbolic.py), the integrated
equations are

\[
 P(v)-P(0)=c-(\mu,0,0,0,X\hat\mu,0,0,0)^{\mathsf T}\sin(kz)/k,
 \qquad \langle v\rangle=0 .
\]

After removing two common gauge directions the solver determines six
integration constants from periodicity. In particular, a shift gradient
can have an even component. The code checks the residual in all eight
equations. It recovers the two independent small-amplitude columns
from the Hessian and checks the flat single-potential solution against
[archived lagRamses harmonics](../crosscode_plane_1782087/README.md).

The [first submission](../plane_1919351/README.md) checked the flux
derivative at each phase. Even when each local derivative is invertible,
the response to a constant flux can cancel on averaging over the period.
The revised solver checks the smallest singular value of the mean
inverse derivative against the mean norm of the local inverses.
An unresolved mean response stops continuation at that amplitude.
The [regression test](../../../../camb/tests/bimond_plane_test.py)
includes exact and near cancellation between two invertible matrices.

For each of four source directions, the script increases the amplitude
from \(10^{-5}\) towards \(10\) in units with \(a=a_0=1\). Each step
uses 64, 128 and 256 phases. It reports the signed first and third
harmonics and the first unresolved amplitude. The stopping tests
check the sign of the sampled interaction argument, the reduced
tangent, nonlinear convergence and resolution. A stop does not prove
that a physical branch ends there. A converged solution need not be
unique or dynamically stable. In particular, this static problem
does not evolve density and velocity perturbations or define initial
conditions for the G451 zoom.

The submission requests one CPU, 1 GiB and five minutes. The
[preflight](preflight.txt) reports a scheduling estimate. The
[scheduler record](scheduler.txt) gives the state after submission.
No simulation snapshots or backups are requested.
The [previous job](previous.txt) had no dependencies and had used zero
runtime when we held it. We replaced that submission and checked
[both job IDs](accounting.psv).
