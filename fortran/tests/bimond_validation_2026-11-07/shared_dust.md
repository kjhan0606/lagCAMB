# Scalar perturbations of two equal dust backgrounds

## Domain of the calculation

The [operator](../../../camb/bimond_shared_dust.py) takes the infinitesimal
limit at fixed nonzero comoving wavenumber. The two flat FLRW metrics
coincide. Each sector has density \(\rho\) in units with \(8\pi G=c=1\).
Both Einstein–Hilbert coefficients equal one. The bare signed rational
interaction has \(M'(0)=1/2\) and \(a_0^2 M(0)=-2\Lambda\).
There are no supplementary invariants, radiation or gas pressure.
Thus \(3H^2=\rho+\Lambda\) and \(\dot H=-\rho/2\).
The interaction argument starts at second order in the perturbations.
Its second derivative with respect to amplitude therefore requires
only the first derivative of the interaction function at zero.

The order of limits matters. [Milgrom (2010), sections II–III](https://arxiv.org/abs/1006.3809)
derives a nonlinear equation for the difference field in the
nonrelativistic limit. The [lagRamses plane calculation](https://github.com/kjhan0606/LagRamses/blob/dcbd6e862ad8f80428967f245cbdbeb926954063/provenance/results/bimond_weak_plane_1918725/README.md)
measures the corresponding square-root response to a weak source.
The calculation below keeps terms proportional to the background curvature.
Its validity at finite amplitude cannot be inferred by sending \(k\)
to infinity in the linear operator.

## Relative action and equations to check

Use cosine amplitudes for the lapse, spatial metric and particle counts,
and sine amplitudes for shifts and velocities. Write \(f,S,z,l,D\) for
ordinary minus twin differences of \(\phi,S,\zeta,\ell,D\) in the
[symbolic metric](../../../camb/bimond_symbolic.py) and
[particle action](../../../camb/bimond_scalar.py). The count \(D\)
refers to coordinate volume. Define \(A=\Lambda-\rho/2\) and
\(C=\Lambda+\rho/2\). At quadratic order the interaction cancels the
relative connection products in the Einstein–Hilbert action. Contracting
the background Ricci tensor with the perturbed inverse metrics gives the
following candidate action up to boundary terms. The last term comes from
the two dust components.

\[
\frac{16 L_-}{a^3} =
 A(-f+2z+l)^2+C[2(f+l)^2+(f+2z-l)^2-2a^2S^2]
 +2\rho[a^2(S-\dot D/k)^2-f^2-2fD].
\]

For \(Z=4\Lambda-\rho\) and \(\Delta=Z^2-3\rho^2\) the spatial and lapse
constraints give \(z=l\), \(2z+l=-6\rho^2 D/\Delta\) and
\(f=2\rho ZD/\Delta\). A relative canonical momentum per unit mass
\(W=a^2(S-\dot D/k)\) then gives

\[
 S=\frac{\rho W}{Ca^2},\qquad
 \dot D=-\frac{k A}{Ca^2}W,\qquad \dot W=k f .
\]

These variables allow zero \(A\). The constraint at \(\Delta=0\)
needs a separate analysis. For positive vacuum density this occurs at
\(\Lambda/\rho=(1+\sqrt{3})/4\). Before advancing between two scale factors,
call the interval check even if both endpoints admit a local solution.

At \(\Lambda=0\) the proposed equations give
\(\ddot D+2H\dot D-(k/a)^2D=0\). The proper density contrast difference
is then \(-2D\). The sign of the gradient term suggests rapid growth,
even though exactly equal initial perturbations keep the difference
zero. This is a provisional prediction for this particular branch.
It gives no primordial normalization and does not justify using a
growing solution for galaxy initial conditions.

## Common mode and the coordinate transformation

Choose Newtonian gauge for the mean metric. For the mean lapse
\(\Psi\) and mean canonical momentum \(U\), the common equations are
\(\dot\Psi=\rho U/(2k)-H\Psi\) and \(\dot U=k\Psi\).
The [verification script](../verify_bimond_shared_dust.py) varies eight
metric fields and two particle displacements before applying the gauge.
It compares five differences of the equations to the relative action,
then substitutes the runtime solution into all ten original equations
and checks both continuity equations. Grammar job 1920051 pins revision
2fa2536c30e905bce6de5e822b4bac9dd422d30d. It was pending at 21:42 KST
on 1 January 2027.

The later coordinate conversion uses the ordinary dust clock offset
\(T=(U+W/2)/k\). Its time derivative equals the ordinary lapse perturbation.
A spatial shift of amplitude \(L=3(\zeta_o-HT)/k\) then cancels the
ordinary volume perturbation. Both counts change by \(-kL\) and both
coordinate velocities by \(\dot L\). The twin proper density generally
differs from the transformed twin count. The implementation cancels the
large common terms analytically before evaluating long waves.

Nine [tests](../test_bimond_shared_dust.py) passed with the following
command and the [lagRamses unit converter](https://github.com/kjhan0606/LagRamses/blob/c82f9ca789f09f567d593880977b413bfc9d45bd/tests/bimond/current_units.py).
The unit-box test supplies synthetic mode columns. The check of the
clock and volume differentiates the transformation independently.
These tests cover the interface and algebraic limits. The queued
variation checks the equations before this coordinate conversion.

    BIMOND_LAGRAMSES=/path/to/pinned/LagRamses python -IsB fortran/tests/test_bimond_shared_dust.py -v

No simulation initial conditions or changes to G451 follow from this check.
