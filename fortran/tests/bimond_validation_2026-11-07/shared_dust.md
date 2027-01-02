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
and checks both continuity equations.

Grammar job 1920051 failed at the ordinary continuity equation. SymPy
identified the mean momentum with the background expansion rate because
both used the real symbol `U`. The chain rule then differentiated the
same variable twice. The spurious residual was
\(-3H(2k\Psi-\rho)/(2k)\). The former relative momentum also shared
the name of a background lapse rate, although that rate had already
been set to zero. The corrected check assigns independent symbols to
all four perturbation amplitudes and rejects any overlap with the
background. The evolution equations and the scalar action are unchanged.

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
These tests cover the interface and algebraic limits. The symbolic
variation checks the equations before this coordinate conversion.

    BIMOND_LAGRAMSES=/path/to/pinned/LagRamses python -IsB fortran/tests/test_bimond_shared_dust.py -v

No simulation initial conditions or changes to G451 follow from this check.

## How long can a regular difference wave follow the linear solution?

In the matter limit define conformal time \(\eta=2/(aH)\) and \(x=k\eta\).
The proposed difference equation becomes \(D_{xx}+2D_x/x-D=0\).
Requiring a finite coordinate count as \(x\to0\) removes the
\(\cosh(x)/x\) solution. The remaining solution has

\[
D=D_*\,\frac{\sinh x}{x},\qquad
W=aD(\coth x-1/x).
\]

The regular common solution has constant \(\Psi\) and \(U=2k\Psi/(3H)\).
Regularity alone does not select the ratio of \(D_*\) to \(\Psi\).
The [implementation](../../../camb/bimond_dust_growth.py) uses
logarithms for the growth factor and a series at small \(x\).
It accepts only the matter limit. Neither the regular condition nor the
formal exponential growth determines a physical primordial spectrum.

### A local test of the first nonlinear correction

Take a single relative mode with vanishing common perturbations. Write
\(B=a_0^2 Z_2\) for the quadratic contribution to the connection invariant.
For the rational interaction, the first term beyond \(B/2\) from the
nonanalytic part of the action per background volume is
\(-B\sqrt{|B|}/(12a_0)\). This follows by integrating
\(M'(Z)=2/(4+\sqrt{|Z|})\) at small \(|Z|\). Vary this term with respect
to the relative lapse \(f\) before imposing any spatial phase. At a
cosine crest, \(B=\dot D^2\). For nonzero \(\dot D\), the proposed
contribution to the lapse equation, in the convention
\(\partial L/\partial f-d(\partial L/\partial\dot f)/dt
-\partial_z(\partial L/\partial f_z)\) divided by \(a^3\), is

\[
\frac{(4H\dot D + k^2D/a^2)|\dot D|}{8a_0}.
\]

Divide its magnitude by the explicit matter source \(\rho |D|/2\).
Along the regular branch this gives

\[
R=\frac{|\dot D|\,|4H\dot D+k^2D/a^2|}{12a_0 H^2 |D|}.
\]

The [check](../verify_bimond_dust_growth.py) separately differentiates
the full quadratic invariant in the symbolic metric description.
It tests the coefficient above and the time derivatives of all four
regular amplitudes. It uses \(R=0.01\) as an illustrative comparison
level at each endpoint. The inferred initial amplitude is the value
that would give this ratio at the selected endpoint under linear
evolution. The ratio tests one contribution to one equation at a crest.
It omits other nonlinear terms, nodes, mode coupling and the response
of the perturbed fields. It gives no error bound on the solution.

### Relation to G451 and execution record

The calculation samples 1, 8, 64, 512 and 2048 cycles across
\(25\,h^{-1}\mathrm{Mpc}\) from \(a=0.01\) to
\(a=0.011699877790578905\). The G451 QUMOND input from stage 1912083
supplies only the length, starting epoch, reference Hubble constant
\(67.36\,\mathrm{km\,s^{-1}\,Mpc^{-1}}\) and the density normalization
\(0.0493017\). We use this density in each sector and take
\(a_0=1.2\times10^{-8}\,\mathrm{cm\,s^{-2}}\) from run 1914869.
The reference Hubble constant sets units. We drop the QUMOND vacuum
density for this analytic calculation. The short waves sample scales
within the refined region. They do not describe a uniform resolution
across the zoom or imply that G451 contains any particular relative mode.

Five [algebra and precision tests](../test_bimond_dust_growth.py)
passed. Slurm cancelled job 1920095 before it ran when the first
variation failed. On 2 January 2027 at 11:46 KST we submitted the
[variation](../bimond_shared_dust.sbatch) as job 1924782 and the
[growth calculation](../bimond_dust_growth.sbatch) as job 1924783.
Both scripts matched revision `a20b7e61815307aa23aeb3df7ed9083653c8a0bc`
in Slurm. The first job includes the pinned lagRamses unit conversion.
The second requires success of the first through `afterok:1924782`
and checks its completion marker, revision, source and output digests.
Each requests one CPU and 2 GiB for ten minutes without snapshots.
Job 1924782 passed. Job 1924783 rejected the earlier expression
\(6H\dot D\) for the scaled variation. The residual was
\(k^2D/a^2-2H\dot D\). The dust equation
\(\ddot D+2H\dot D=k^2D/a^2\) identifies this term as \(\ddot D\).
The revised check also varies the action directly before evaluating
the crest and tests the resulting ratio at three wavenumbers.

## Relative growth with positive vacuum density

The matter solution fixes the regular branch at early times. For finite
vacuum density define \(u=\Lambda a^3/\mathrm{mass}\),
\(x=2k\sqrt{3a/\mathrm{mass}}\), \(r=W/(aD)\),
\(s=4u-1\) and \(\mu=(2u-1)/(2u+1)\). With primes denoting
derivatives with respect to \(\ln a\), the equations above give

\[
(\ln |D|)'=-\frac{x\mu r}{2\sqrt{1+u}},\qquad
r'=\frac{x}{2\sqrt{1+u}}\left[\frac{2s}{s^2-3}+\mu r^2\right]-r.
\]

The [lagCAMB calculation](../../../camb/bimond_early_growth.py) starts
with \(r=\coth x-1/x\) at \(u\le10^{-20}\). It integrates up to the
requested initial epoch and resets the logarithm there. It stops short
of \(u=1/4\), where the relative lapse coefficient changes sign.
This restriction keeps the calculation on the early growing branch.
Three [unit tests](../test_bimond_early_growth.py) passed, including
a comparison with direct integration of both relative variables.

Grammar job 1924827 depends on successful scalar variation in job
1924782. The submitted [script](../bimond_early_growth.sbatch) matched
lagCAMB revision 6452e35d618cf2066a5dffa9490971818784e4f7 and pins
lagRamses revision fb25aebd4f33ddfb547a1bb0228d632a1dccba68.
The [comparison](../verify_bimond_early_growth.py) uses the same five
wavelengths and epochs as the matter test with a vacuum density of
0.9506983 in units of three times the squared reference Hubble rate.
The native solver advances the linear equations twice with different
step sizes. At each segment boundary it divides both amplitudes by the
current count difference. Summing the logarithmic gains avoids overflow.
This tests propagation from the supplied momentum ratio. It does not
independently select that ratio, fix the primordial amplitude or account
for radiation. The cross-code results were pending on 2 January 2027.
