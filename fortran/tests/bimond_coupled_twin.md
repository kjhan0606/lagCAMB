# Positive-EH scalar operator with gravitating twin dust

Use the Python symbolic action with ordinary matter and call
`constrained_scalar_system(action, twin_dust=True)`. Set alpha and beta to
one. Supply a strictly positive constant `twin_mass` equal to the physical
twin density times b³ in the ordinary density normalization. Omitting
the switch retains the five-field reduction. A zero-mass sixth field
would have a singular kinetic term. The opposite-sign homogeneous
Fortran evaluator and the CAMB Boltzmann API remain separate.

For the extended-action candidate 1 at k = 10000, the common-shift
coefficient changes sign during the tested interval. The
[unreduced-matrix diagnostic](bimond_validation_2026-11-07/kinetic_crossing_1779696/)
places the crossing near tau = 4.795e-7. Earlier reduced-coordinate
histories propagated across that interval cannot establish a valid
evolution or transfer function. `ScalarHistory` now rejects a shift
determinant sign change sampled at a step's endpoints, midpoint and
collocation points. Equal sampled signs do not exclude an even number
of zeros between samples. Resolving the crossing requires an independent
formulation that does not divide by the vanishing coefficient.

`BorderedScalarHistory` is an experimental implementation of that
approach. It evolves the fields, their rates and the shifts together,
using the differentiated shift constraint and the full bordered matrix.
The initial shift block must still be invertible to construct independent
basis states. The implementation measures the original constraint drift,
the differentiated-constraint residual and the collocation defect. The
`bordered_original_equations` diagnostic also evaluates the original
gauge-fixed Euler–Lagrange equations without eliminating the shifts.
Synthetic systems pass through a vanishing shift coefficient and agree
with an analytic solution. These tests do not establish convergence on
a physical BIMOND background, physical stability or a transfer function.

Take cold single-stream twin particles labelled by uniform coordinate
position q. Write the longitudinal trajectory as
z = q − D sin(kq)/k. The coordinate number contrast is D cos(kq).
The proper density contrast amplitude is D − 2 zetahat − ellhat.
The conserved mass per coordinate volume C adds −CX to the homogeneous
Lagrangian at fixed particle labels. The energy constraint gains CX
and the right side of the log-lapse equation gains −CX. The linear
twin lapse coefficient gains −CX. Ordinary lapse reconstruction has
no direct twin source when the two metric lapses vary independently.

Expanding the proper-time action along each displaced trajectory and
averaging over q gives the additional quadratic coefficient

    C/4 [ b²/X (T − D'/k)² − X (phihat² + 2 phihat D) ].

The product of lapse and displacement comes from evaluating the lapse
at z rather than q. The shift and lapse variations feed momentum and
density back into the metric. With p = b²/X (T − D'/k), the number
equation gives p' = k X phihat. The independent synthetic expansion
checks the Fourier normalization. A mock kinetic operator checks the
two shift constraints and the ten- and twelve-column history paths.
The mock operator supplies no physical stability information.

The Grammar runner takes a full Git revision. It fixes equal conserved
coordinate masses at the initial slice by solving the energy constraint
again on each sign of Z. Equal masses are a test choice. The geometry
and radiation normalization follow the existing two fixtures. The
runner compares two and four integration steps at k = 10 through
tau = 0.001. It reports kinetic eigenvalues, geodesic and field residuals,
and ordinary and twin basis responses. Numerical success permits
negative kinetic directions. A stability claim requires separate
kinetic and gradient tests across the relevant range. Identity basis
data do not select primordial modes or set a cosmological power spectrum.
No lagRamses initial conditions are produced.

## Negative kinetic directions at a fixed background

At one instant hold the complete background and all derivatives fixed.
Let x contain the five original field velocities and y the two shifts
(S,T). For the kinetic test set field amplitudes to zero after the
integration by parts used in the scalar reduction. Write H for the
symmetric bordered matrix of x and y with the explicit twin velocity
term omitted, and A for the shift block of H. The additional term is

    w (T − D'/k)² / 2,     w = C b²/(2X) > 0.

For k nonzero, replace D' by D' − kT as an independent variable in
the bordered quadratic form. The change is invertible and leaves H
plus one positive square. Thus the full bordered matrix and H have
the same number of negative eigenvalues. The shift block at fixed
original velocities is B = A + w e eᵀ with e = (0,1)ᵀ.

Let n− count negative eigenvalues. Completing the square in the two
shifts gives the coupled reduced count n−(H) − n−(B) for invertible B.
For invertible A the five-field reference has count n−(H) − n−(A).
The difference n−(A) − n−(B) is either zero or one. Positivity of the
update prevents a new negative shift direction. Restriction to the
line perpendicular to e leaves the shift form unchanged, so at most
one negative shift direction can disappear. Consequently the explicit
twin velocity term cannot remove a negative kinetic direction at
fixed background. A singular A removes the five-field comparison
while a singular B invalidates the coupled shift elimination.

The Grammar verifier compares the bordered count with the spectrum
of the directly reduced six-field matrix at every sampled time. The
synthetic tests also restrict D' to k times the stationary reference
shift T. On the resulting five-dimensional subspace the coupled
kinetic form reproduces the reference form exactly.

The reference retains the coupled background, including accelerations
and the allocation of ordinary and twin mass. A separately evolved
ordinary-only cosmology generally has different coefficients. No
inequality between the two cosmological histories follows from the
fixed-background count. Positive kinetic energy alone also leaves
gradient stability untested.

## Coordinate currents in the coupled basis

For each of the twelve columns, the output gives the sine amplitudes
ordinary_dz_dtau = −S and twin_dz_dtau = −D′/k in the ordinary dust
clock. The count contrasts use cosine amplitudes. Ordinary count is
the proper density contrast reconstructed from the lapse plus 3 zeta.
Twin count is D. The twin covariant momentum is b² (T − D′/k) / X.

At each accepted Gauss stage the code integrates −k times each
coordinate velocity and the momentum drive k X phihat. The midpoint
and endpoint changes from the initial slice must agree with the
cumulative integrals to a relative row norm of 1e−10 with a 1e−30
scale floor. Each row retains its signed residuals. Ordinary count
compares an algebraic density reconstruction against integrated flux.
Twin count tests the collocation kinematics since D′ belongs to the
integrated state. The momentum check also probes the time dependence
of the twin geometry and shift.

The coordinate velocities depend on gauge. They are neither velocities
in km/s nor transfer functions for an initial-condition generator.

## Initially matched coupled currents

At the initial time form two rows on the complete twelve-column basis.
The first row is ordinary count contrast minus D. The second is
−S + D′/k, the difference of the two coordinate velocities. Both
ordinary observables include the response to the gravitating twin
perturbation. Solving the two conditions jointly accounts for the
feedback missing from a passive test particle.

The free coordinates form a unit basis in ten dimensions. The default
dependent coordinates are D and D′. Each row is divided by its largest
absolute entry. If the preferred absolute minor is at most 1e−30,
the solver uses the largest absolute minor of the scaled rows.
An unresolved rank or a failed residual check stops the diagnostic.
The report records the free and dependent labels and the full 12 by 10
map. Compare columns only after checking the labels and normalization.

The initial map stays fixed at all checkpoints. For ordinary minus
twin coordinate velocity v, the relative count obeys N′ = −k v and
N″ = −k v′. Hence N and N′ start at zero while the leading quadratic
coefficient is −k v′(0)/2. A nonzero row of v′(0) would show that at
least one matched perturbation immediately separates. A vanishing row
at one instant cannot establish preservation over a finite interval.
The integrated relative inflow tests N independently of the initial
cancellation in the count rows.

Proper density contrasts can differ initially because the two spatial
volume perturbations can differ. Matching counts and coordinate
velocities specifies a diagnostic subspace on the dust slicing.
The full kinetic audit still uses all six fields. Matching does not
remove ghosts, select primordial modes or normalize a power spectrum.

## Single spatial chart for both number currents

Keep the ordinary dust slicing and introduce a common spatial coordinate
z_new = z + J sin(kz)/k with J = 3 zeta. At linear order the coordinate
volume changes by 1 + J cos(kz). The ordinary spatial determinant now has
zero first-order perturbation in its square root. This condition fixes
volume, not spatial curvature. The number contrasts and sine velocities
become

    N_o = delta_o,       N_t = D - J,
    v_o = -S + J'/k,    v_t = -D'/k + J'/k.

The two counts lose the same Jacobian. Their difference and the difference
of the coordinate velocities are unchanged. The twin proper density
contrast remains D - 2 zetahat - ellhat. For equal background coordinate
masses the bias in replacing the count difference by the proper contrast
difference is 2 zetahat + ellhat - J. With unequal masses the source
requires separate mass weighting. The report stores the bias and its
time derivative in ordinary_volume_chart. A matched perturbation can
have nonzero bias even when the coordinate count difference vanishes.

The verifier integrates both transformed velocity rows at the Gauss
nodes and compares with endpoint count changes. The synthetic test
pushes a uniform lattice through a displacement and a time-dependent
coordinate transformation, then projects the number and velocity modes.
The calculation leaves the two metric scale factors, lapse and ordinary
dust time intact. A spatial change alone cannot establish a Newtonian
equation of motion, set a conversion to km/s or select physical initial
conditions for the static lagRamses kernel.

### Canonical drift check

In ordinary dust time the free drift factors integrate 1/a² and X/b².
Starting from the initial twin momentum, integrate k X phihat to each
Gauss node, carrying completed kicks across step boundaries. Integrate
the resulting momentum times X/b² and subtract the integrated shift
T − 3 zeta'/k. Multiplication by −k gives the predicted change of
twin count in the ordinary volume chart, including **−3 Δzeta**.
Compare with the direct velocity integral at the three sampled endpoints.
The two paths share the scalar solution and quadrature nodes.

The common_clock_bias row gives the displacement change from substituting
1/a² for X/b² at fixed kicks and shift. Ordinary comoving dust has zero
canonical momentum. A synthetic free column with nonzero momentum tests
the clock difference. No particle update or initial condition is exported.

### Does the particle state determine acceleration?

For the ordinary volume chart, let U, V and W denote the logarithmic
rates of a, b and X in ordinary dust time tau. The diagnostic returns
Z = z'' + 2 U z' for each sine mode. In the RAMSES time coordinate
the unit-box acceleration is (Href T)^2 Z/B, with T proportional to a²
and constant comoving box B. For the transformed shifts S and T_hat
subtract 3 zeta'/k from each original shift. Then

    Z_o = −S' − 2 U S
    Z_t = (X/b²) [ k X phihat + (2 U + W − 2 V) p_t ] − T_hat' − 2 U T_hat.

Check the sum against the direct derivative of each coordinate velocity.
The lapse force alone misses the drift factor derivative and the chart
terms. The output describes a coordinate acceleration.

At each sampled time stack the two count and two velocity rows on the
original twelve columns. Normalize each nonzero row. Project the ordinary,
twin and relative acceleration rows onto the complement of the row space.
A resolved nonzero residual supplies a unit vector in initial basis
coordinates with vanishing particle currents and nonzero acceleration.
Report the witness, normalized current leakage and response. The test
applies to the full diagnostic basis, including any negative kinetic
directions. It does not restrict to primordial modes. Residual size depends
on the basis normalization. A null result at one time cannot prove closure
over an interval. Ambiguous ranks or response amplitudes remain unresolved.

### Initial radiation and volume controls

The same Grammar job reads coupled.json and writes fixed_radiation.json.
The initial unit basis at tau = 0 identifies columns 4 and 10 (zero-based)
with chi and chi_dot. A perturbation invisible to the four dust currents
may still change the radiation field. Test the relative acceleration row
with three nested sets of zero initial changes.

1. Fix both coordinate counts and both coordinate velocities.
2. Also fix chi and chi_dot.
3. Also fix the relative volume perturbation and its first time derivative.
   With equal coordinate counts and velocities, the last two constraints
   also fix the proper density contrast difference and its rate.

Each test selects the unit vector maximizing the absolute relative response
in the remaining subspace. The directions can differ across tests. Retain
each initial vector at both later samples. Project the evolved count gap,
velocity gap, relative acceleration and independently integrated relative
number inflow onto that same vector. The continuity error compares the
change since the initial sample with the projected inflow.

A signal only in the first test admits an explanation through the initial
radiation variables on the sampled basis. Fixing those variables at one
time leaves subsequent radiation evolution free. Even a signal in all
three tests does not establish an observable extra mode. The calculation
includes kinetic directions with no primordial or stability selection.
The initial projection uses the 45-digit archive. Its rank and residual
guards are deliberately looser than the in-memory 100-digit diagnostic.

### Particle replay on each fixed initial direction

The coupled runner extracts the lagRamses diagnostic from revision
e6fd79f15df66afcd806bbf8530208c13a2aaa5a. The two repositories share
one isolated working directory. The source manifest covers both.
No particle dump or initial-condition file is produced.

The output mesh_replay.json records signed errors for all twelve basis
columns in a periodic box of length B = 2 pi / k in chart coordinates.
The mesh clock obeys d tau / d t_code = a squared. The replay advances
the two displacements with prescribed acceleration samples in one or
two steps. The second step retains the first predicted velocity.

The output mesh_modes.json projects ordinary minus twin errors on the
same unit direction selected at the initial epoch for each constraint
set. A missing direction retains the original projection status.
The reference count is the change in the relative coordinate count.
The reference drift is the final relative chart velocity times a squared
divided by B. The reference offset is the integrated relative count
inflow divided by minus k B. Each entry compares the absolute error
with the absolute reference. Equal magnitudes fail the strict comparison.
A vanishing signal cannot pass even with zero error.

The projection uses high precision on binary64 replay errors. Cancellation
in the original basis can dominate a small projected signal. The comparison
provides no statistical significance or guarantee of convergence. The
COMPLETE file records execution only. Neither the linear replay nor a
nonzero relative acceleration selects a stable primordial mode.

## Information needed to predict sampled accelerations

The coupled runner writes force_memory.json for each interaction branch.
Let A map the 12 initial coefficients to supplied data and B map the
same coefficients to sampled ordinary and twin coordinate accelerations.
The number of additional independent linear measurements required to
recover B exactly on the full diagnostic basis is

    rank([A stacked above B]) - rank(A) = rank(B restricted to ker A).

Any proposed extra measurements must separate the responses on the
kernel. A basis for the residual rows of B supplies enough measurements.
The count concerns the sampled outputs only. It does not identify a
minimal set of dynamical fields or establish a stable physical solution.

Compare four input choices in order. Start from the two counts and two
coordinate drifts. Add the initial radiation perturbation and rate plus
the proper versus coordinate count difference and rate. Then supply
both initial accelerations. Finally supply both middle accelerations
as well. Only epochs with unsupplied accelerations enter B. Positive
rank in fixed_initial_forces means equal initial data including forces
can lead to different sampled future accelerations in the linear basis.

Normalize nonzero rows separately. Check the stacked rank increment
against the rank after projection. Singular values between 1e-30 and
1e-18 trigger an unresolved result. A resolved positive increment
retains one unit initial direction and its unnormalized force response.
The basis and row scaling determine the direction. The calculation
uses coordinate forces, so gauge and stability checks remain necessary
before interpreting a direction physically. Synthetic tests cover a
constant force, a delayed two-direction response, and ambiguous rank.
No simulation initial conditions or physical spectra are exported.

### Common and relative response after matching both initial forces

The delayed_channels diagnostic uses the same constraints as
fixed_initial_forces. At the middle and final epochs the common
response is half the sum of the ordinary and twin coordinate
accelerations. The relative response is ordinary minus twin.
Let P and D denote the ranks of the common and relative response
rows restricted to the initial constraint kernel. Let J denote
the corresponding joint rank from fixed_initial_forces.

The intersection of the two restricted row spaces has dimension
P + D - J. The common and relative channels require J - D and
J - P additional linear measurements beyond the other channel,
respectively. A single perturbation can drive both channels.
Adding P and D would count the shared information twice.
The split remains unresolved for inconsistent ranks or a nonzero
channel smaller than 1e-18 times the larger sector row norm.

For each resolved channel of positive rank, follow one fixed initial
direction through all three epochs. The evolution records both
accelerations, the relative drift, the number difference, integrated
relative inflow, and continuity residual. The proper density contrast
difference includes the volume correction in the ordinary chart.
The two witnesses need not coincide. Each witness tests a linear
response on the diagnostic basis, without selecting physical modes.

## Kinetic inertia between sampled wavenumbers

At each of the three background times, kinetic_band tests the
dimensionless interval 1 <= k <= 1000 around k0 = 10. Hold the
background and all time derivatives fixed. The test checks the
symbolic powers of k before using the following reduction. After
removing the explicit positive twin square, the five-field velocity
block is independent of k, the velocity-shift block is linear in k,
and the shift block has the form A0 + k² A2. The coupled shift block
has the same form with the twin weight added to the second diagonal
entry of A0. Extract the constant term from the polynomial only.
No homogeneous perturbation or inverse at k = 0 is required.

Rescale both shift variables by k0/k. The stripped bordered matrix
and the coupled shift matrix each become a rank-at-most-two update

    M(t) = M(0) + t E U Eᵀ,    t = (k0/k)² - 1.

Here E selects the last two coordinates and U is the appropriate
constant shift block. The determinant ratio is exactly

    1 + t tr(L) + t² det(L),    L = Eᵀ M(0)⁻¹ E U.

Check both endpoints and any interior minimum. A strictly positive
minimum for both ratios keeps both inertias fixed by continuity,
so the reduced negative count equals the count at k0 throughout
the interval. Checking endpoints alone can miss a double zero.
The numerical test withholds a count for ill-conditioned reference
matrices or marginal minima. The guards are precision diagnostics,
not rigorous interval arithmetic.

A positive negative-direction count rules out positive kinetic
energy on the tested band at the given epoch. A zero count supplies
no gradient or growth-rate test. The check gives no information
between epochs, on other backgrounds, or on other BIMOND actions.
The synthetic case K_eff,00 = 1 - k²/100 resolves the interval
[1,9] and withholds a constant count on [1,20].

When the full interval remains unresolved, the optional partition
locates separated simple roots of the two determinant ratios.
For 1 + bt + at² use q = −(b + sign(b) sqrt(b² − 4a))/2 with
positive sign at b = 0. Roots are 1/q and q/a, omitting the second
root for a linear polynomial. Convert t back to k in increasing k
order. A bordered zero with regular shifts marks a singular reduced
kinetic matrix. A shift zero invalidates the reduction at the pole.

On each open interval count negative eigenvalues of both updated
matrices at the midpoint in t and subtract the shift count. Verify
the original count at the reference interval and a single change
in the corresponding matrix index at every crossing. Withhold the
partition for ambiguous or coincident roots, endpoint zeros and
ill-conditioned probes. No count is assigned at a root. The full
interval retains unresolved status even when the subintervals have
counts. In the synthetic example above the partition splits at
k = 10. A second example with shift coefficient 1 − k²/100 and
coupling k/10 separates a bordered zero at sqrt(50) from a shift
pole at 10. Both examples test the algorithm on artificial operators.

## Transport in particle and auxiliary coordinates

The chart_transport record in coupled.json compares a two-step basis
propagation with the four-step solution at the same k and background.
At each epoch let F and G denote the fine and coarse fundamental matrices.
Let R contain the four fine current rows and two fine acceleration rows.
R times inverse(F) gives the instantaneous linear readout in the original
scalar variables. The first four rows are the two number contrasts and
two coordinate drifts in the ordinary volume chart.

At the initial epoch pivot on four independent scalar columns of the
current rows and keep the other eight named scalar fields or rates as
auxiliary coordinates. Use the same eight names at all three epochs.
The resulting square chart matrix S maps scalar variables to currents
and auxiliary coordinates. A singular or poorly conditioned chart leaves
the comparison unresolved. Eight extra coordinates preserve the entire
12-dimensional basis and need not be minimal for predicting forces.

From sample i to j advance the state with

    S_j G_j inverse(S_i G_i).

Initialize once with S_0 F_0. No later reference state replaces the
propagated solution. The last two local readout rows times inverse(S_j)
give the two accelerations at each destination. Compare all 12 columns
against R_j. Divide each error norm by max(1, reference row norm).
The two maps share the instantaneous chart and background. The test
measures propagation error under a coordinate change, without an
independent validation of the field equations. The maps require the
precomputed linear histories. No nonlinear particle closure follows.

The synthetic test propagates an initially hidden variable, perturbs
the coarse drift and checks the accumulated error at the second step.
The Grammar calculation remains necessary for the coupled backgrounds.
No branch receives a stability or physical initial-condition designation.

The coupled Grammar runner also archives the unit-box replay from
LagRamses 93777f91cc218ef9cbbaa0b8dce386c6b3e6795a. Inspect chart_replay.json
separately from mesh_replay.json. The chart replay advances the augmented
state through supplied linear maps. The earlier leapfrog replay instead
uses endpoint accelerations. Only the former compares double precision
row errors with the high precision propagation. A missing or unresolved
chart cannot support an inference about force accuracy.

Set BIMOND_LAGRAMSES to the pinned source tree when running
test_bimond_chart_bridge. The manufactured cases inject opposite
drift errors across the two branches and exercise both endpoint clocks.

### Longitudinal modes in a periodic box

The compiled lattice entry point accepts an integer wave vector n,
mesh size, comoving box length L and physical mode label k in the
producer's dimensionless coordinates. Require k L = 2 pi |n| and
each component strictly below the mesh Nyquist frequency in magnitude.
The displacement amplitude is minus the number contrast divided by
2 pi |n|. Convert coordinate rates and accelerations with a²/L
and a⁴/L. Retain all eight auxiliary coordinates for each basis column.

The runner writes lattice_chart.json for four embeddings of the same
k = 10 transfer in different boxes. The comparison tests the norm and
box factors in the scalar update, including nonaxial mode labels.
Unresolved branches carry no error estimate. No vector orientation
or force deposition is tested. Different physical wavenumbers in
one box still require distinct producer histories. No physical initial
spectrum or nonlinear evolution is implied.

The separate chart_field_replay.json record compares native Fortran
cell contrasts and upper face vectors to a Python finite-volume
reconstruction for mode (-1, 2, 3). For each resolved branch and
epoch retain the largest scaled discrepancy across all 12 basis
columns per sector and component. The component order is count,
then displacement, drift and acceleration in xyz order. The
projection uses supplied scalar dynamics and does not evolve a live
matter distribution.

The endpoint_status.txt diagnostic records matched, mismatch or unresolved
for the lagCAMB endpoint comparison. COMPLETE records execution and quotes
this status even when the comparison fails. Read chart_field_replay.json
for the signed count, count rate and acceleration divergence residuals in
code time for both sectors and their difference. Matching requires both
branches and a relative infinity norm error at most 1e-9 for each row.
Cancellation below the numerical resolution of the sector amplitudes
leaves a row unresolved. A detected mismatch takes precedence. The bridge
test checks both unbiased propagation and the signed effects of a known
integration bias through the second step.

### Two wavelengths in one box

The optional --two-scales argument after the revision generates
coupled_k5.json alongside coupled.json. Both signs start with the same
background at both dimensionless wavenumbers within each branch.
Each wavenumber has its own scalar integration, local coordinates and
transition matrices. The original single-scale diagnostics still use
k = 10. No additional kinetic or stability assumption is made at k = 5.

For each initial basis column, the two_scales.json replay advances the
two trajectories without endpoint resets. The compiled RAMSES kernel
adds both waves before projection on the 16 cubed mesh. The vectors
(1,1,0) and (-2,0,2) share box length 2 pi sqrt(2) / 5. Distinct
cell-average windows normalize the two projections. The diagnostic
compares signed number contrast, negative velocity divergence and
acceleration divergence with each producer history for ordinary matter,
twin matter and the difference. Endpoint status gives precedence to a
mismatch and then an unresolved branch. Read both JSON reports for
individual statuses. The synthetic bridge test injects a drift error
only at k = 10 and checks both reconstructed modes.

This exercises superposition of linear scalar responses on prescribed
backgrounds. Neither mode carries a primordial weighting. The replay
does not test mode coupling, a live particle force or nonlinear growth.

The two-scale replay assigns phases 0.37 and -1.13 radians in order
of increasing k. Each sector uses the same phase for a given wave.
The independent complex Fourier synthesis places one coefficient and
its conjugate on the periodic lattice. It translates the Fourier origin
to the cell centre and advances by half a cell along each upper face
normal. Cell averaging multiplies three sinc windows. Face averaging
uses only the two tangential windows.

For each sector, combined_field_errors records ten maxima in the order
count, displacement xyz, drift xyz and acceleration xyz. Each entry is
the maximum absolute native minus FFT discrepancy across cells divided
by the larger of unity and the channel's maximum absolute FFT value,
then maximized over all twelve basis columns. Both k rows carry the
same combined-field result at a given branch and epoch. An error above
1e-11 stops the replay. This check takes the propagated amplitudes as
given. Accuracy of the amplitudes is a separate endpoint comparison.

### Can the mesh counts source the relative force?

In the quasistatic two-sector prescription the common phantom force
cancels from the acceleration difference. A necessary continuum test
in the shared volume chart is

    div(g_o - g_t) = -A N_o + B N_t

with positive sector coefficients A and B at a fixed epoch. The two
counts are dimensionless contrasts. The divergence uses code time and
unit-box coordinates. Allowing both coefficients to float relaxes the
mass normalization and omits particle assignment and force interpolation.

The density_closure entries in two_scales.json require endpoint agreement
for both waves before evaluating the relation. Each fit uses the twelve
signed basis columns, first at each k and then stacked at fixed branch
and time. Normalize each wavelength by the norm of the relative force
divergence and each design column to unit length before the SVD. Report
the fitted coefficients in the original units. Relative residuals above
1e-7 indicate a failure of the span test. Residuals at most 1e-9 with
positive fitted coefficients indicate consistency on the tested columns.
Near cancellation, poor rank and intermediate residuals can leave the
test unresolved. The tolerances are numerical diagnostics.

A single-wave failure supplies a normalized initial direction with
vanishing coordinate count changes at the tested endpoint and a
nonzero relative force divergence. A shared fit alone can fail because
the coefficients differ across k. Such a failure supplies no single-wave
witness. Neither test selects physical initial modes, removes kinetic
instabilities or checks the common acceleration. The full diagnostic
basis can contain directions excluded by a physical primordial model.

### Independent check before subtraction of the two sector forces

The two-scale report retains mesh_status and a separate producer
comparison. Use 65 decimal digits for arithmetic on the archived
45-digit rows. Subtract the two acceleration amplitudes before
multiplying by k times a to the fourth power. Normalize each wave
as in the mesh fit, then orthogonalize the signed count columns by
Gram-Schmidt. Report the two fitted coefficients and per-wave
residual norms as decimal strings. Extra arithmetic precision cannot
restore missing digits in the archive.

Retain an outside-span classification only when the producer residual
also exceeds 1e-7. For one wavelength, apply the same mesh witness to
the producer rows. Require normalized count leakage at most 1e-10,
positive signed relative response and agreement within 1e-8 of the
producer relative-force norm. For small residuals require agreement
on the sign of the smaller normalized coefficient away from zero.
Disagreement leaves the result unresolved. A producer fit never
overrides a mesh cancellation or failed endpoint comparison.

### Equal comoving mass in the supercomoving Poisson equation

The coupled fixture sets equal conserved comoving dust masses. Test
the additional hypothesis of a common Newtonian coupling in the ordinary
volume chart. The periodic difference source in lagRamses subtracts
the twin mass per cell from the ordinary mass per cell. With fixed
reference density and supercomoving time the continuum limit requires

    div(g_o - g_t) = C a (N_t - N_o),   C > 0.

The constant includes the mean density of one sector in code units.
Allow C to vary between background branches. Fit a single value across
both wavelengths at each epoch, then across both epochs in
equal_mass_history. A free positive coefficient still relaxes the
absolute mass calibration. The hypothesis need not hold for two
relativistic metrics with distinct clocks.

Set x = a (N_t - N_o) and y = k a^4 (f_o - f_t) for each twelve-column
producer block. Check both differences against the native mesh before
using the decimal rows. For c = dot(x,y)/dot(x,x) and relative residual
r = norm(y-c x)/norm(y), the relative tolerance e permits

    |C-c| <= norm(y)/norm(x) sqrt(e^2-r^2)

when r <= e. Intersect all intervals with the positive half-line.
A lower endpoint of zero is open. A common interval at 1e-9 passes
the diagnostic. An empty intersection at 1e-7 fails. Intermediate
precision, severe cancellation, projection disagreement or an
unverified endpoint prevents a definite classification. No fit
establishes stability, a primordial spectrum or a nonlinear force law.

### Linear particle consistency

The coupled runner pins lagRamses 085332c and enables --particles
for the k = 10 single-mode field replay. Each propagated chart column
also passes through the inverse face average on two vertex lattices.
The linear CIC deposit supplies count, count rate and negative
acceleration divergence. Reverse the last sign before comparison
with the lagCAMB endpoint. See vertex_cic_tangent for the signed rows
and endpoint_status for the combined check. The optional two-scale
superposition also tests finite CIC deposits below. No finite primordial particle
realization or nonlinear gravity evolution follows from linear agreement.

### Finite displacements in the two-mode embedding

For --two-scales, require agreement with the lagCAMB endpoints from
both the combined native mesh and the vertex CIC tangent before
testing force closure. Store signed errors for the two sectors and
the difference at each wave number. Each particle_mix record follows
one branch and epoch. Columns follow the producer basis order.

Within each column rescale both sectors and both waves together for
a maximum displacement component of 0.04 cell. A zero displacement
has no finite-amplitude test. Deposit equal tracer weights at plus and
minus the chosen displacement and at half amplitude. Keep all tracers
inside the same CIC stencil. With D the deposited contrast and
O(s) = [D(s) - D(-s)]/2, the linear part at unit amplitude equals
[8 O(1/2) - O(1)]/3. The even part scales quadratically. Check both
relations and the mean count before measuring residuals.

Report the real and imaginary parts of cell-centred quadratic Fourier
coefficients at the sum and difference wave vectors. Normalize by
the cell count. The coefficients include the input phases. The test
with perpendicular waves compares the coefficients to the product
of independent one-dimensional densities. Identical sectors cancel
in the difference. Opposite displacements cancel the even term.
Leave the fractional error undefined for unresolved linear signals.

The higher powers arise from the particle representation alone.
The diagnostic sets a new amplitude at each endpoint. No physical
mode growth, primordial spectrum or nonlinear force law follows.

### Named scalar perturbations at fixed particle data

In chart_transport.auxiliary_response, let A be the initial map from
the twelve scalar coefficients to four particle currents and eight
named auxiliary coordinates. For auxiliary index j, form inverse(A)
times the jth unit vector and normalize in the original scalar basis.
Check the initial map on each direction. Both number counts, both
drifts and all seven other auxiliary perturbations must vanish.
A unit perturbation of a bare scalar coefficient generally violates
the fixed-current condition.

Compare the signed ordinary, twin and relative responses from the
fine fundamental solution with propagation from the initial chart.
At the initial epoch the force uses the same readout, so only later
epochs test transport. Scale each pair by the larger sector row norm.
A resolved force exceeds 100 times the transport error and reaches
at least 1e-18 of the scale. A silent signal stays below 1e-30 with
error at most 1e-18 in scaled units. Keep ambiguous signals separate.
The first resolved epoch requires silent or zero earlier operators.
An absent epoch can indicate uncertainty. Inspect the channel statuses.

In two_scales.json, auxiliary_check applies the same directions to
native mesh and particle CIC responses at each destination. The count,
drift and acceleration factors are 1, -k a² and k a⁴. Record relative
sector differences before taking norms. Near cancellation can prevent
a relative check in double precision. A mismatch above the operator
tolerance prevents the corresponding force closure test. Missing or
unresolved individual witness signals do not certify agreement.

Eight coordinate directions span the hidden space only for a regular
initial chart. Several directions can give dependent force responses.
Use force_memory.json for the independent rank at k = 10. A response
on the unrestricted basis establishes neither excitation by primordial
conditions nor stability of a mode.

### Local count acceleration of the two particle loads

The current.curvature entry in each particle mixture checks the second
derivative of the cell count on a fixed CIC stencil. Apply one amplitude
to both sectors and all three vertex fields. For a nonzero displacement,
set the peak offset to 0.03 cell. Otherwise use unit amplitude. Choose a
common time step so the larger of peak drift times the step and peak
acceleration times the squared step reaches 0.03 cell.

For offset d, drift u and coordinate acceleration f in the scaled units,
write J(d,u) for the upper-face count flux. The second count derivative
is the negative divergence of

    J(d,f) + [J(d+u,u) - J(d-u,u)] / 2.

The first term is linear in acceleration. The second comes from changes
in the transverse weights along the drift. At fixed offset, reversing
the drift preserves the second term. Independently deposit the particles
at d + t u + t^2 f / 2 for integer t from -3 through 3. The offset stays
within 0.255 cell per axis. Each trilinear weight has degree at most six
in t, so the centred seven-point second derivative is exact in real
arithmetic. Compare both sectors before forming the signed difference.

Reported maxima use the scaled time unit and amplitude at each endpoint.
The check concerns local transport of a prescribed coordinate acceleration.
No live gravity solve, cosmological growth rate or nonlinear interaction
between the sectors can be inferred from the quadratic trajectory.

### Finite count transport between propagated endpoints

In the second epoch of two_scales.json each scalar column has an interval
record for tau = 0.0005 to 0.001. A single amplitude sets the largest
absolute displacement across both endpoints and sectors to 0.04 cell.
Use unit amplitude for zero displacement. Positions use the periodic
unit box. Integrate the CIC face current along the unwrapped straight
chord between the two displacements. With fixed transverse weights
linear in the chord parameter, the flux is quadratic. Two Gauss nodes
therefore suffice. Check that the integrated divergence cancels the
independently deposited count change in each sector to 2e-12.

Separately approximate the time integrals of the actual endpoint
currents, coordinate drifts and code accelerations by a trapezoid.
Each endpoint weight is half the dust-time interval divided by its
own a squared because d tau = a squared d t_code. Record the maximum
absolute residual in mean-normalized cell counts, unit-box offsets
and code velocities. Subtract sectors before taking the relative
maximum. The chord tests discrete conservation. Its face flux need
not match the actual curved trajectory. The temporal residuals mix
sampling error and transport error, so they do not change the existing
endpoint verdict or establish convergence from one interval.

### Newtonian sum required by the positive-EH rational solver

The lagRamses rational static branch solves a Newtonian equation for
the sum of potentials and a nonlinear equation for their difference.
The earlier equal_mass_history check targets the Newtonian difference
in the common-phantom prescription. A result for one combination cannot
establish consistency of the other.

For a proposed embedding of the rational branch with equal conserved
comoving masses in the same ordinary volume chart and code clock, test

    div(g_o + g_t) = -C a (N_o + N_t),   C > 0.

The two half factors in the separate potentials cancel on addition.
Use x = -a (N_o + N_t) and y = k a^4 (f_o + f_t) on each initial
basis. Apply the same precision, endpoint checks and positive interval
intersection as for the difference. The two-scale replay stores
rational_sum by epoch and rational_sum_history across both epochs.

When the relative residual exceeds 1e-7 within a block, normalize
y minus its projection on x. This initial direction cancels the total
coordinate count perturbation at the endpoint. Require normalized
leakage below or equal to 2e-10 on both producer and mesh and at least
99 percent of the predicted response on the mesh. A wrong sign or
incompatible coefficients across blocks can fail without such a direction.

The continuum test asks whether the two dust counts alone could supply
the Newtonian sum with this clock. Radiation, metric contributions and
differences between the two physical volume elements can invalidate this
hypothesis. A mismatch does not reject relativistic BIMOND. Agreement
would still leave the nonlinear difference equation, absolute coupling,
physical mode selection and cosmological evolution unverified.

### Controlling the initial radiation and volume in the sum test

The rational_controls entries in two_scales.json ask a stricter
question at each verified wavelength and epoch. Can the summed force
divergence change at fixed endpoint counts and drifts in both sectors?
All rows act on the same twelve initial coefficients. Project the
ordinary plus twin acceleration row off the four endpoint current rows.
Then constrain the initial radiation coordinates chi and chi_dot to
zero. Finally constrain the initial relative volume and its rate
using the two proper_minus_count_difference rows. The constraints
accumulate. Each projection chooses a new direction, so these tests
do not track a single perturbation over time.

For every resolved independent direction, compare the signed producer
response multiplied by k a^4 with the native mesh and the linear CIC
particle response. Require relative error at most 1e-7 and projected
current leakage at most 1e-9 of each scaled producer row norm, with a
1e-50 denominator floor. Severe cancellation of the force sum leaves
the test unresolved. Unverified endpoints skip the test entirely.

A surviving response would rule out a unique summed acceleration from
the four instantaneous dust inputs on the tested linear subspace.
Initial restrictions do not suppress subsequently generated radiation
or metric perturbations. The witness can include unphysical modes.
Failure to find a witness does not establish the sign, normalization
or time dependence required by the rational solver.

### Evolution from the initial positive kinetic eigenspace

For each branch and dimensionless wavenumber, use the four positive
eigenvectors of the initial reduced kinetic matrix as a basis for
initial displacements and coordinate rates separately. Propagate each
basis with the full scalar evolution operator. At each checkpoint,
project the propagated displacements and rates onto the two negative
kinetic eigenvectors at that time. The reported fraction is the
Euclidean spectral norm of the projected block divided by that of the
full propagated block in the same reduced coordinates.

At dimensionless time 0.001, initial rates in the positive eigenspace
produce the following negative projections in the rate block.

| Wavenumber | Interaction branch | Rate projection fraction |
| --- | --- | --- |
| 5 | Positive | 0.024884 |
| 5 | Negative | 0.010944 |
| 10 | Positive | 0.025587 |
| 10 | Negative | 0.009992 |

At the initial checkpoint the projected norms are below 1e-80.
Across all channels and checkpoints the absolute norm of the change in
the projected block between two and four integration steps is below
1.2e-22. The initial positive eigenspace therefore fails to evolve
into the instantaneous positive eigenspace on all four fixtures.
The fractions depend on the reduced coordinate basis. This test
concerns the full instantaneous eigenspace prescription and leaves the
existence of smaller invariant subspaces and physical primordial modes
open.

Grammar job 1765419 ran lagCAMB revision `a050998` and verified the
spectra in both checkpoints from job 1764167. The report is
`/gpfs/kjhan/RAR_QUMOND/analysis/bimond_kinetic_transport_1765419/kinetic_transport.json`
with SHA-256
`7b50193674231284dd22aa0b8d6937be2163209527f7622c2e54d93bfa3bf71a`.

### Common kernel at four later times

To test whether a smaller subspace survives, use the eight initial
coefficients for fields and rates in the positive eigenspace. Stack
the four negative projection rows (two for fields and two for rates)
at times 0.00025, 0.00050, 0.00075 and 0.00100. Any initial state
that stays entirely in the instantaneous positive eigenspace at all
times must lie in the kernel of this 16-by-8 matrix.

| Wavenumber | Interaction branch | Smallest singular value | Four-to-eight-step matrix difference norm |
| --- | --- | --- | --- |
| 5 | Positive | 1.67e-10 | 2.96e-40 |
| 5 | Negative | 2.07e-8 | 4.56e-26 |
| 10 | Positive | 1.44e-9 | 5.07e-39 |
| 10 | Negative | 1.39e-8 | 3.75e-26 |

All four matrices have resolved rank eight with both step sizes.
The cutoff is the larger of 1e-25 times the largest singular value
and 32 times the measured refinement difference. Under this
instantaneous eigenspace condition even a smaller common nonzero
initial subspace is excluded numerically on these fixtures, so there
are no force-carrying directions to pass to the mesh under the
condition. The calculation uses the archived reduced coordinates and
tests simultaneous restrictions on fields and rates. The finite
refinement comparison is a numerical check, and the result does not
classify phase-space constraints or independently selected primordial
modes for other BIMOND backgrounds.

Grammar job 1765431 used lagCAMB revision `696e655` with the same
verified inputs as job 1765419. Its report is
`/gpfs/kjhan/RAR_QUMOND/analysis/bimond_kinetic_transport_1765431/kinetic_transport.json`
with SHA-256
`f18d44f3a0d039650e6a38b20c5e69049d4f89a61f09d00e2d2836cdee135c11`.

### Confinement with rates tangent to the moving eigenspace

The preceding test constrains the field and rate independently.
A field in the moving positive kinetic subspace can carry a rate
with a negative component. Let (U_+) and (U_-) have orthonormal
eigenvectors of the reduced kinetic matrix (K) as columns.
Write the initial displacement as (q=U_+c). Requiring
(U_-^{\mathsf T} q=0) and differentiating the constraint gives
(U_-^{\mathsf T}\dot q=\Gamma c), where

```text
Gamma_ij = (U_minus.T @ K_dot @ U_plus)_ij / (lambda_plus_j - lambda_minus_i).
```

We test two initial spaces. The tangent space permits the required
negative component and all positive components of the initial
rate. The full space permits all twelve initial field and rate
components. At intervals of (0.000125) in (\tau), we project only
the propagated displacement onto the instantaneous negative
eigenspace. The analysis uses eight nonzero times for the tangent
space and includes (\tau=0) for the full space. The exact
(\dot K) comes from the reduced scalar operator. A fourth-order
forward difference of the negative projector along the on-shell
background verifies the rotation term. A synthetic rotating kinetic
matrix independently verifies the sign in the tangent constraint.

| Wavenumber | Interaction branch | Tangent-space rank | Full-space rank | Minimum singular value, tangent space | Minimum singular value, full space |
| --- | --- | ---: | ---: | ---: | ---: |
| 5 | Positive | 8 / 8 | 12 / 12 | 8.48e-18 | 4.51e-18 |
| 5 | Negative | 8 / 8 | 12 / 12 | 5.39e-16 | 2.83e-16 |
| 10 | Positive | 8 / 8 | 12 / 12 | 4.13e-18 | 2.18e-18 |
| 10 | Negative | 8 / 8 | 12 / 12 | 7.30e-16 | 3.85e-16 |

All ranks agree between eight and sixteen collocation steps.
The singular values exceed the refinement difference and the
adopted cutoff in every case. The full-space rank excludes a
nonzero initial displacement and rate whose subsequent
displacement lies in the instantaneous positive kinetic space
at all sampled times. Continuous confinement on the tested interval
would require satisfying each sampled restriction. The result is
specific to the four archived fixtures, reduced coordinates and
kinetic prescription. A different physical constraint, background
or primordial-mode prescription remains a separate problem.

Grammar array 1766711 completed all four cases in 1 minute 48 seconds
to 2 minutes 19 seconds per case. The
[archived JSON and checksums](bimond_validation_2026-11-07/kinetic_tangent_1766711)
record the fixture and source revisions. The jobs read the scalar
fixtures and did not generate particle initial conditions.
