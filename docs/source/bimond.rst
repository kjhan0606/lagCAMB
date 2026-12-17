BIMOND homogeneous evolution
============================

The experimental ``camb.bimond`` module evolves the homogeneous equations of a
specified bimetric modified Newtonian dynamics (BIMOND) action. The ordinary
sector contains pressureless baryons and radiation. The twin matter sector is
empty. Both metrics remain dynamical. The module provides a background initial
value problem, not BIMOND CMB spectra or density and velocity transfer functions.
The standard ``CAMBparams`` and Einstein--Boltzmann equations remain separate.

Action and units
----------------

We select the action of `Milgrom, equation 15
<https://arxiv.org/html/0912.0790>`_ with :math:`\alpha=-1`,
:math:`\beta=1`, :math:`f(\kappa)=1`, and
:math:`Z=-g^{\mu\nu}\Upsilon_{\mu\nu}/(2a_0^2)`.
The Ricci convention in equation 8 of the source reverses the usual modern GR
sign. Removing the Einstein--Hilbert boundary terms gives a negative ordinary
scale-factor kinetic term and a positive twin scale-factor kinetic term.

The flat metrics and reduced fluid action are

.. math::

   ds_g^2=-N^2dt^2+a^2d\mathbf{x}^2,\qquad
   ds_{\hat g}^2=-X^2dt^2+b^2d\mathbf{x}^2,

   8\pi G L=-\frac{3a\dot a^2}{N}
      +\frac{3b\dot b^2}{X}
      +a_0^2\sqrt{NX}(ab)^{3/2}M(Z)
      -8\pi G N(\rho_{b0}+\rho_{r0}/a).

The dimensional expression uses :math:`c=1`. The implementation uses an explicit
reference rate :math:`H_{\rm ref}`, dimensionless time
:math:`\tau=H_{\rm ref}t`, and parameters

.. math::

   \bar a_0=\frac{a_{0,\rm physical}}{cH_{\rm ref}},\qquad
   B=\frac{8\pi G\rho_{b0}}{H_{\rm ref}^2},\qquad
   R_r=\frac{8\pi G\rho_{r0}}{H_{\rm ref}^2}.

The densities are mass densities, including radiation energy density divided by
:math:`c^2`. The reference rate is a choice of units. The reference rate need not
equal a fitted present-day Hubble rate. Baryon and radiation densities evolve as
:math:`\rho_b=\rho_{b0}a^{-3}` and :math:`\rho_r=\rho_{r0}a^{-4}`.

Free function
-------------

The positive-:math:`Z` branch uses the simple QUMOND interpolation function

.. math::

   \nu(y)=\frac12+\sqrt{\frac14+\frac1y}.

We specify the negative branch by the signed continuation

.. math::

   M(Z)=M_0+\operatorname{sgn}(Z)\int_0^{|Z|}
         [\nu(\sqrt x)-1]dx.

The continuation is an additional research assumption. Galactic QUMOND does not
select the negative branch or :math:`M_0`. The constant :math:`M_0` contributes
to both metric equations through the mixed volume element and cannot be
identified directly with an ordinary cosmological constant.

For :math:`Z\ne0`,

.. math::

   M'=\frac{\sqrt{1+4/\sqrt{|Z|}}-1}{2},\qquad
   M''=-\frac{\operatorname{sgn}(Z)}
      {2|Z|^{3/2}\sqrt{1+4/\sqrt{|Z|}}}.

The implementation evaluates the primitive analytically. A convergent small-
:math:`\sqrt{|Z|}` series avoids subtractive cancellation. The numerical domain
excludes :math:`|Z|\le Z_{\min}`. The exclusion terminates evolution near the
nonanalytic surface and never smooths or replaces the selected free function.

Equations and constraint
------------------------

Define :math:`n=\ln N`, :math:`q=(u,v,w)=(\ln a,\ln b,\ln(X/N))`, and
:math:`(U,V,W)=dq/d\tau`. The common lapse derivative cancels exactly. With

.. math::

   s=e^{2(v-u-w)},\quad k=\frac{3}{2\bar a_0^2},\quad
   Q=2U^2-(3+s)UV+(1+s)V^2+(s-1)VW,

   T=-3e^{3u}U^2+3e^{3v-w}V^2,\quad
   C=\bar a_0^2 e^{3(u+v)/2+w/2},\quad R=B+R_r e^{-u},

the dimensionless reduced Lagrangian is

.. math::

   \mathcal L=e^{-n}T+e^n C M(ke^{-2n}Q)-e^nR.

After varying the common lapse, set :math:`N=1`. The three remaining
Euler--Lagrange equations and the common-lapse constraint become

.. math::

   H_{ij}\ddot q_j=\mathcal L_{,q_i}
         -\mathcal L_{,\dot q_i q_j}\dot q_j,
   \qquad H_{ij}=\mathcal L_{,\dot q_i\dot q_j},

   E=T+C[2ZM'-M]+R=0,\qquad Z=kQ.

Conservation of an arbitrary nonzero :math:`E` is insufficient. Initial states
must satisfy :math:`E=0`. The numerical integrator evolves all three equations
without projection onto the constraint. The reported constraint residual
measures the error in the omitted lapse equation.

Initial conditions may specify :math:`q,U,V` and solve
:math:`2ZM'-M=-(T+R)/C` for a selected signed branch. The resulting
:math:`Z` fixes :math:`W` when :math:`V(s-1)\ne0`. The initial constraint
solver does not adjust the model densities or :math:`M_0`.

Numerical and scientific domain
-------------------------------

The current ODE system requires a nonsingular velocity Hessian. In particular,
:math:`s=1` removes the :math:`w` row and column even for nonzero :math:`Z`.
The interface rejects singular or ill-conditioned Hessians and states near
:math:`Z=0`. A singular branch requires a separate constrained analysis.
The signs of the homogeneous Hessian do not establish the presence or absence
of ghosts in spatially varying perturbations.

The domain checks also apply to internal Runge--Kutta trial stages. A failed
trial stage can precede an accepted trajectory endpoint. Repeating the same
interval with a smaller ``max_step`` distinguishes overshoot from a persistent
approach to a singular surface. A failed trial alone does not locate a physical
singularity.

An unequal-metric background also requires a derivation of the local weak-field
limit before coupling to the existing lagRamses QUMOND operator. A regular
background integration alone does not validate the nonrelativistic matching.
Cosmological scalar evolution, regular initial modes, relativistic stability,
recombination coupled to the selected expansion, and observable transfer
functions remain implementation requirements.

The source-level checks compare the Fortran action derivatives with independent
symbolic differentiation, verify the signed primitive by quadrature, and evolve
constraint-satisfying initial states over the same interval at increasing
accuracy. Such checks establish the numerical implementation within the stated
domain, not observational viability.

Tensor perturbations of the selected action
-------------------------------------------

The principal tensor action supplies a separate physical stability test.
For one transverse traceless polarization with
:math:`e_{ij}e_{ij}=2`, define :math:`\mathbf H=(h,\hat h)` and

.. math::

   r=b/a,\qquad s=r^2/X^2,\qquad t=r^3/X,\qquad
   m=\sqrt X\,r^{3/2}M'(Z)>0.

Direct contraction of the connection differences gives

.. math::

   S^{(2)}_{\rm principal}=\frac1{32\pi G}\int dt\,d^3x\,a^3
      \left[\dot{\mathbf H}^{\mathsf T}K\dot{\mathbf H}
      -a^{-2}\partial_i\mathbf H^{\mathsf T}G_T\partial_i\mathbf H\right],

   K=\begin{pmatrix}1-m&ms\\ms&-t-m(2s-1)\end{pmatrix},\qquad
   G_T=\begin{pmatrix}1-m&m\\m&-t/s-m\end{pmatrix}.

The first-order tensor variation of :math:`Z` vanishes by isotropy and
tracelessness. The coefficient :math:`M''` therefore contributes no principal
quadratic tensor term. The independent verification script constructs the
connections from metric derivatives and compares the contracted action with
both matrices.

Positive tensor kinetic energy requires :math:`K>0`, hence :math:`m<1`.
However,

.. math::

   \det G_T=-\frac ts(1-m)-m<0

for positive :math:`s,t,m` and :math:`m<1`. Such a background has a tensor
gradient instability. A nonsingular kinetic matrix outside the positive-definite
region instead has a tensor mode with negative kinetic energy relative to
ordinary matter. A singular kinetic matrix requires a separate constrained
analysis. No regular region of the selected action and continuation supplies
two propagating tensor modes free of both instabilities.

The obstruction applies to both signs of :math:`Z`, because the specified
continuation has :math:`M'>0` on both branches. The obstruction does not exclude
other BIMOND actions. The implemented homogeneous module remains a research
realization of the declared action and cannot supply a demonstrated viable
BIMOND replacement for the standard cosmology. A different action requires a
new derivation of the background, perturbations, and local force limit.

API
---

An arbitrary dimensionless example constructs a regular local initial state
without changing the supplied model densities.

.. code-block:: python

   import numpy as np
   from camb.bimond import (
       BIMONDParameters, constraint_initial_velocity, integrate_background,
       tensor_principal_matrices,
   )

   parameters = BIMONDParameters(a0bar=1.0, baryons=0.3, radiation=0.02)
   q = np.array([0.0, 0.2, -0.1])
   velocity = constraint_initial_velocity(
       q, 1.0, 0.65, parameters, branch=1, z_bracket=(1e-8, 1e6)
   )
   solution = integrate_background(
       parameters, np.concatenate((q, velocity)), (0.0, 0.01),
       sample_times=np.linspace(0.0, 0.01, 21), rtol=1e-11, atol=1e-13,
       max_step=0.01,
   )
   tensors = tensor_principal_matrices(q, solution.z[0], parameters)

The example parameters are numerical fixtures, not a cosmological fit.

Validation on 7 November 2026
----------------------------

Grammar Slurm job ``1274024`` built the complete lagCAMB library with gfortran
13.2.0. Ten BIMOND tests, nine independent symbolic tensor identities, and all
18 default CAMB regression tests passed. The source archive starts from lagCAMB
``d65514d5b99390d5f96cdb8546e9a45e7b422ae9`` and forutils
``1e4a56713c1b42c3d007fa175b8a32ccf7803cb3``. The archive SHA256 is
``8a1b5249e2abaa4647c6b688acd3ac973bbb61d656d783263bd9a2147cd344a4``.

The maximum scaled difference between the Fortran derivatives and independent
symbolic differentiation was :math:`1.89\times10^{-15}`. Independent quadrature
of the primitive agreed to :math:`6.67\times10^{-16}` relative error over
:math:`10^{-10}\le|Z|\le10^{10}`. On the fixed interval
:math:`0\le\tau\le0.01`, the tight integrations had maximum normalized
constraint errors of :math:`2.17\times10^{-16}` for the regular positive branch
and :math:`2.84\times10^{-14}` for the negative branch. Decreasing tolerances
reduced the negative-branch errors. The positive-branch runs used identical
steps and reached roundoff precision, so the positive fixture does not measure
a convergence order.

A separate positive-branch initial state with :math:`V=0.4` reached the
homogeneous Hessian exclusion near :math:`\tau=0.00320474627`. Grammar job
``1274015`` reproduced the approach using maximum steps of :math:`10^{-3}` and
:math:`10^{-4}`. The failed trajectory remains an explicit rejection test.
The successful positive fixture uses :math:`V=0.65` over the original interval.

Both successful numerical fixtures have a negative tensor kinetic eigenvalue.
The source-independent connection contraction confirms the broader tensor
obstruction for the specified action. Numerical integration success does not
remove the physical instability.

Compact reports reside in ``fortran/tests/bimond_validation_2026-11-07/``.

.. automodule:: camb.bimond
   :members:

Scalar and vector variational equations
--------------------------------------

The separate ``camb.bimond_symbolic`` module generates the quadratic action for
general Einstein--Hilbert coefficients :math:`\alpha,\beta` and :math:`f=1`.
The generator expands both inverse metrics, both connections, the ordinary
contraction of :math:`\Upsilon_{\mu\nu}`, and the three volume factors through
second order. The resulting action retains background terms and terms with one
derivative as well as the principal terms. No gauge or perturbation constraint
is imposed during generation.

The scalar coordinates are
:math:`(\phi,S,\zeta,\ell,\hat\phi,T,\hat\zeta,\hat\ell)`.
The ordinary lapse is :math:`e^\phi`, the twin lapse is :math:`Xe^{\hat\phi}`,
and the ordinary spatial metric is
:math:`a^2\operatorname{diag}(e^{2\zeta},e^{2\zeta},e^{2\ell})`.
The twin spatial metric uses :math:`b,\hat\zeta,\hat\ell`.
The contravariant longitudinal shifts are :math:`S,T`. Both shifts and both
lapse perturbations remain in the generated action.

The vector coordinates are :math:`(P,S,Q,T)` for a wave along the third spatial
axis and one transverse component along the first axis. The off-diagonal
spatial metric perturbations are :math:`a^2P` and :math:`b^2Q`, with
:math:`P=\partial_z F_x` and :math:`Q=\partial_z\hat F_x`. The contravariant
transverse shifts are :math:`S,T`. Quadratic ADM shift terms in the temporal
metric components are retained.

Grammar job ``1274098`` verified 19 identities for the gravitational generator.
The checks recover the general-lapse homogeneous action, the common lapse
constraint direction, both scalar principal gauge directions, and the
independently derived vector action. The full vector action has no shift
velocity Hessian and no antisymmetric shift symplectic pair. The scalar output
contains eight-field principal matrices and the complete unreduced quadratic
action. Eigenvalues of the unreduced scalar Hessian do not constitute a scalar
stability test.

Positive Einstein--Hilbert candidate
-----------------------------------

A subsequent research candidate uses :math:`\alpha=\beta=1`, conventional
positive matter actions, and

.. math::

   M'(Z)=\frac2{4+\sqrt{|Z|}},\qquad
   M(Z)=M_0+\operatorname{sgn}(Z)
       \left[4\sqrt{|Z|}-16\ln\left(1+\frac{\sqrt{|Z|}}4\right)\right].

The interaction scalar still contracts with the ordinary inverse metric alone.
Equal Einstein--Hilbert coefficients therefore do not make the action
exchange-symmetric. The fixed numerical ``camb.bimond`` background model
retains the earlier :math:`\alpha=-1,\beta=1` action. The symbolic generator
keeps the two candidates distinct.

For the positive-coefficient candidate, let
:math:`u=\dot F-S`, :math:`v=\dot{\hat F}-T`, and
:math:`d=\dot F-\dot{\hat F}`. The principal vector action for one transverse
component is

.. math::

   L_{V,\mathrm{principal}}=\frac{a^3k^2}{32\pi G}
       [(1-m)u^2+2muv+(t-m)v^2-2m(1-s)dv].

Eliminating the principal shift constraints gives

.. math::

   L_{V,\mathrm{reduced}}=\frac{a^3k^2}{32\pi G}C_Vd^2,\qquad
   C_V=-\frac{m^2(1-s)^2(1-m)}{t-m(1+t)}.

The near-equal metric-coefficient region has :math:`t-m(1+t)>0` for the
specified function and finite nonzero :math:`Z`. A generic displacement with
:math:`s\ne1` therefore has a negative relative-vector kinetic coefficient.
The region

.. math::

   0<s<1,\qquad 0<m<1,\qquad ms<t(1-m)<m

can pass the principal tensor and vector kinetic conditions. The interaction
and background equations determine :math:`m,s,t` jointly. The inequalities do
not establish a cosmological solution. The vector has zero principal spatial
speed, so lower-order terms remain necessary for finite-frequency evolution.
The surfaces :math:`s=1` and :math:`t-m(1+t)=0` require a separate constrained
analysis.

The optional scalar matter completion supplies irrotational dust and a
radiation scalar,

.. math::

   L_d=-\frac12\sqrt{-g}\,\lambda
       (g^{\mu\nu}\partial_\mu T_d\partial_\nu T_d+1),\qquad
   L_r=\sqrt{-g}\,\kappa Y^2,\quad
   Y=-\frac12g^{\mu\nu}\partial_\mu\chi\partial_\nu\chi.

Positive dust density and :math:`\kappa>0,Y>0` provide healthy material
kinetics for a constrained scalar calculation. The radiation scalar has
:math:`p_r=\rho_r/3` and sound speed squared :math:`1/3`. The matter completion
serves a kinetic and constraint calculation. Photon and neutrino hierarchies,
anisotropic stress, baryon thermodynamics, and recombination remain necessary
for physical transfer functions.

Constrained scalar result at two local backgrounds
-------------------------------------------------

Grammar Slurm job ``1274137`` repeated all 19 gravitational identities after
adding the matter action and evaluated two local backgrounds at 80-digit
precision. The backgrounds use :math:`M_0=0`, :math:`\bar a_0=1`,
:math:`a=1`, :math:`b=1/\sqrt2`, :math:`X=\sqrt2`, :math:`U=1`, and
:math:`V=1/2`. The selected values
:math:`Z=\pm[4(\sqrt2-1)]^2` give :math:`s=t=m=1/4`, inside the principal
tensor/vector-admissible region. Radiation density is :math:`0.02`, with
:math:`\dot{\bar\chi}=1` and :math:`\kappa=2/75` in the declared units.

The homogeneous constraint fixes positive dust densities of approximately
:math:`2.56018` and :math:`3.77482` for positive and negative :math:`Z`.
The homogeneous equations fix both scale-factor accelerations and the relative
lapse acceleration. The full matter-completed linear action vanishes modulo
boundaries on both local solutions. The maximum normalized tadpole residuals
are :math:`4.01\times10^{-80}` and :math:`3.61\times10^{-79}`.

The dust clock fixes the common time coordinate, and :math:`\ell=\zeta` fixes
the common scalar spatial coordinate. Variation of the dust multiplier imposes
:math:`\phi=0`. The ordinary lapse equation reconstructs the dust density
perturbation. Both shifts pass the auxiliary-variable checks. Integration by
parts retains background time derivatives before eliminating the shifts at
finite wavenumber. The remaining variables are
:math:`(\zeta,\hat\phi,\hat\zeta,\hat\ell,\delta\chi)`.

At dimensionless wavenumbers :math:`k=10,100,1000`, both backgrounds have a
nonsingular five-variable kinetic matrix with two negative eigenvalues.
At :math:`k=100`, the negative eigenvalues are approximately
:math:`(-64936.24,-0.111006)` for positive :math:`Z` and
:math:`(-27576.50,-0.708438)` for negative :math:`Z`.
The eigenvalue magnitudes depend on coordinate normalization and are not
instability rates. The number of negative physical kinetic directions is
invariant under nonsingular changes of field variables.

The radiation kinetic block is exactly :math:`K_{\chi\chi}=0.04` with zero
kinetic cross terms. The saved negative-direction certificates have zero
radiation component. The two negative directions therefore occupy the metric
and dust-clock sector. The nonsingular reduced kinetic matrix leaves no
additional local primary constraint capable of removing the negative
directions. Both tested backgrounds contain scalar ghosts. The result excludes
the two local backgrounds, not the whole positive-coefficient action or other
BIMOND theories. No characteristic growth rate or transfer function has been
computed.

The complete record is
``fortran/tests/bimond_validation_2026-11-07/scalar_constraints.json``.
The generator and standalone audit can be run on an allocated compute node
with

.. code-block:: bash

   python fortran/tests/verify_bimond_scalar_vector.py camb/bimond_symbolic.py NEW_RESULT_DIRECTORY
   python fortran/tests/audit_bimond_scalar_constraints.py --output NEW_SCALAR_REPORT.json

Both commands preserve existing result files. The audit rejects singular
inverses and reports unresolved null sectors without a stability verdict.

.. automodule:: camb.bimond_symbolic
   :members: QuadraticAction, quadratic_action, principal_part

Complete local scalar operator
------------------------------

``camb.bimond_scalar.constrained_scalar_system(action)`` accepts the full
matter-completed scalar action and exports the finite-wavenumber coefficient
blocks. The dynamical variables are
:math:`x=(\zeta,\hat\phi,\hat\zeta,\hat\ell,\chi)` and the auxiliary variables
are the two contravariant shifts :math:`y=(S,T)`. After integrating shift
velocities by parts, the quadratic action is

.. math::

   L_2=\frac12\dot x^T K_d\dot x+\dot x^T B_d x+\frac12x^T D_d x
       +\dot x^T C y+x^T E y+\frac12 y^T A_y y.

Eliminating the shifts gives

.. math::

   K_{\rm eff}&=K_d-CA_y^{-1}C^T,\\
   B_{\rm eff}&=B_d-CA_y^{-1}E^T,\\
   D_{\rm eff}&=D_d-EA_y^{-1}E^T.

The complete retained equations are

.. math::

   K_{\rm eff}\ddot x+
   (\dot K_{\rm eff}+B_{\rm eff}-B_{\rm eff}^T)\dot x+
   (\dot B_{\rm eff}-D_{\rm eff})x=0.

The evaluator computes background accelerations from the homogeneous
Euler--Lagrange equations and jerks by differentiating those equations.
Coefficient derivatives include the evolving metric rates, dust density,
radiation rate, and interaction-function derivatives through
:math:`\mathcal M^{(4)}`. The supplied interaction derivatives must describe
one consistent local function. No rate is frozen. The export retains exact
symbolic blocks and derivative rules without expanding a large symbolic
matrix inverse.

``ScalarOperator.reconstruct`` returns the shifts, their first derivatives,
and the dust density perturbation from the original lapse equation. The
evaluator rejects failed background constraints or tadpoles, nonalgebraic
shift sectors, and unresolved inverses. It does not regularize those cases.
This is a local operator and reconstruction API; it does not evolve a
cosmological history or prescribe initial modes. The two previously tested
backgrounds still have ghosts. Perfect-fluid radiation does not provide
photon or neutrino transfer functions.

The standalone validation/export command is intended for an allocated
compute node:

.. code-block:: bash

   python fortran/tests/verify_bimond_scalar_operator.py \
       --output NEW_OPERATOR_REPORT.json \
       --coefficients NEW_SYMBOLIC_COEFFICIENTS.json --dps 80

It tests the two established local backgrounds at :math:`k=10,100,1000`,
checks the full action and Euler--Lagrange identities, reconstructs the
retained and lapse equations, and compares coefficient derivatives with
local directional differences along the evolving background. These
directional probes are not additional background evolutions. Both output
files use exclusive creation.

Grammar Slurm job ``1274186`` completed the operator validation in 65 seconds
with peak recorded memory of 185056 KiB. Both exact action/Euler--Lagrange
identities and all six local sign/wavenumber cases passed at 80-digit precision.
The maximum normalized original-equation residual was
:math:`1.56\times10^{-75}`, and the maximum lapse-reconstruction residual was
:math:`3.49\times10^{-81}`. Central directional differences along the evolving
background agreed with the analytic coefficient derivatives to
:math:`2.05\times10^{-33}` in the specified scaled norm. Every local fixture
retained two negative scalar kinetic directions. Off-shell matter-density
inputs were rejected. The compact record is
``fortran/tests/bimond_validation_2026-11-07/scalar_operator.json``.
The exact coefficient export remains a reconstructable local operator, not
a cosmological time integration or transfer calculation.

.. automodule:: camb.bimond_scalar
   :members: constrained_scalar_system, ScalarSystem, ScalarOperator, ScalarReconstruction

Finite-interval scalar histories
-------------------------------

``camb.bimond_history`` supplies an arbitrary-precision background history
and the fundamental matrix of the complete scalar differential operator.
This implementation uses the positive-Einstein--Hilbert research candidate,
:math:`\alpha=\beta=1`, with

.. math::

   \mathcal M(Z)=M_0+\operatorname{sgn}(Z)
       \left[4\sqrt{|Z|}-16\ln\left(1+\frac{\sqrt{|Z|}}4\right)\right].

The ordinary matter inventory is irrotational dust and perfect radiation;
there is no twin matter. The negative-argument continuation remains an
explicit research specification. This module does not use the earlier
double-precision Fortran background for the negative-Einstein--Hilbert
candidate.

``BackgroundHistory`` evolves
:math:`(\ln a,\ln b,\ln X,U,V,W)` with the homogeneous equations at arbitrary
precision. Its inputs must be exact symbolic numbers, integers, or declared
decimal strings. Binary floating-point seeds and symbolic expressions
containing floating-point approximations are rejected. Converting a
double-precision trajectory to decimal strings would not restore its
precision or establish its constraint accuracy.

Dust density times :math:`a^3` and the background radiation-field rate times
:math:`a` are conserved through the exact matter continuity integrals. The
lapse constraint is monitored without projection or density adjustment.
The default calculation uses 80 working decimal digits and a background
Taylor tolerance of :math:`10^{-65}`. Every actual scalar collocation point,
accepted endpoint, and diagnostic query must pass the existing on-shell
operator tolerance of :math:`10^{-45}`, the signed-branch check, and the
matrix-conditioning checks. Interaction derivatives through fourth order
are evaluated from the analytic function at each state.

The background and linear perturbations are coupled in one direction:
first-order perturbations do not alter the homogeneous solution. A separate
dense background solve is therefore sufficient. The Taylor derivative
callback preserves the integrator's temporary guard precision. Its error
must be checked by independent precision/tolerance refinement; a small
constraint residual alone does not measure trajectory error.

``ScalarHistory`` integrates the ten-dimensional fundamental matrix with
arbitrary-precision Gauss--Legendre collocation. Its coordinate order is

.. math::

   (x,\dot x),\qquad
   x=(\zeta,\hat\phi,\hat\zeta,\hat\ell,\chi),

where derivatives refer to :math:`\tau=H_{\rm ref}t` and the radiation field
retains the normalization of :math:`P(Y)=\kappa Y^2`. The wavenumber is the
constant dimensionless comoving :math:`k` appearing in the cosine/sine
decomposition. The initial identity matrix specifies mathematical basis
responses. It is not an adiabatic-mode prescription, a physical perturbation
realization, or a density/velocity transfer table. No negative kinetic
direction is projected out.

With six Gauss stages, accepted endpoints have order twelve. The dense
collocation polynomial has lower accuracy; its differential defect is
evaluated away from the collocation nodes and reported separately.
Step refinement compares both absolute and relative fundamental-matrix
errors. Precision refinement uses the same exact initial expressions and
a separately generated tighter background.

``shift_second_derivative`` differentiates the reconstructed shift-rate
function along the coupled background/scalar tangent using guarded
fourth-order directional differences and Richardson extrapolation. Both
shift accelerations are supplied explicitly to dust-density reconstruction.
The interaction jets are recomputed from the analytic function at each
directional probe. This also supplies any higher interaction derivative
needed by differentiating the shift rate; independent jet entries are not
held fixed during that differentiation.
The verification checks difference-step and precision refinement and an
independent time difference of shift rates along the numerical history.
Directional probes depart from the constraint surface at second order in
their tiny displacement; they remain subject to the same on-shell gate and
are not additional evolved background states. The report's conservative
maximum constraint diagnostic includes these probes as well as the actual
history queries.

The bounded verification uses only the two established local backgrounds,
:math:`k=10`, and :math:`0\leq\tau\leq0.001`. It compares two, four, and
eight steps and 80 versus 100 working digits, checks the original retained
and lapse equations along the trajectory, and retains the kinetic-signature
evidence. Run on an allocated Grammar CPU node using

.. code-block:: bash

   python fortran/tests/verify_bimond_scalar_history.py \
       --output NEW_SCALAR_HISTORY.json --dps 80

The accompanying ``run_bimond_scalar_history.sbatch`` creates a new private
run directory, copies the source into an isolated snapshot, and records
source and result hashes. Its required ``BIMOND_EXPECTED_REVISION`` must
identify the reviewed source base. Outputs use exclusive creation.

A finite history on these ghost-bearing states is an equation and numerical
instability diagnostic. It does not admit the states as viable cosmologies.
Regular cosmological initial modes, photon/neutrino hierarchies,
recombination, observable transfer functions, and matching cosmological
nonlinear force equations remain separate requirements.

Grammar job ``1274830`` passed the bounded verification in 6 minutes
32 seconds, with peak recorded memory of 209628 KiB. The following errors
apply only to the two established backgrounds, :math:`k=10`, and
:math:`0\leq\tau\leq0.001`:

.. list-table:: Measured history convergence
   :header-rows: 1
   :widths: 48 26 26

   * - Quantity
     - Positive branch
     - Negative branch
   * - Four-versus-eight-step endpoint matrix difference, absolute
     - :math:`1.18\times10^{-38}`
     - :math:`5.42\times10^{-25}`
   * - Same endpoint difference, relative
     - :math:`3.20\times10^{-39}`
     - :math:`2.97\times10^{-26}`
   * - Eight-step endpoint difference, 80 versus 100 digits, relative
     - :math:`8.46\times10^{-74}`
     - :math:`1.61\times10^{-71}`
   * - Background refinement at collocation/query points, absolute
     - :math:`1.20\times10^{-72}`
     - :math:`7.38\times10^{-71}`
   * - Eight-step dense scalar differential defect, scaled
     - :math:`6.59\times10^{-22}`
     - :math:`1.92\times10^{-15}`
   * - Independent trajectory check of shift acceleration, absolute
     - :math:`3.04\times10^{-16}`
     - :math:`1.27\times10^{-9}`
   * - Same shift-acceleration check, relative
     - :math:`6.39\times10^{-20}`
     - :math:`1.37\times10^{-14}`

The negative-branch endpoint error is controlled by time discretization,
not arithmetic precision. The lower-order dense-polynomial defect and the
trajectory check of shift acceleration must not be replaced by the much
smaller endpoint precision difference when quoting accuracy.

At the final history checkpoints the normalized lapse-constraint residuals
are :math:`3.37\times10^{-75}` and :math:`8.10\times10^{-74}`. The conservative
maximum including directional probes is :math:`4.02\times10^{-55}`, below
the :math:`10^{-45}` gate. The largest normalized original retained-equation
and lapse-reconstruction residuals at the reported checkpoints are
:math:`1.44\times10^{-78}` and :math:`5.86\times10^{-81}`, respectively.
Both branches retain two negative kinetic directions at every reported
checkpoint. Binary64 initial seeds, off-shell dust densities, deliberately
unresolved conditioning, and a changed :math:`Z` branch were rejected.

The complete measured report is
``fortran/tests/bimond_validation_2026-11-07/scalar_history.json``.
``scalar_history_execution.json`` records the scheduler result, source base,
scope, and the preserved failed run ``1274824``. That earlier run stopped
because its precision-comparison endpoint rounded beyond the tighter
history's endpoint. The correction compares matching endpoint fractions;
the evolution method and physical interval did not change. Source and
artifact checksum files identify the successful frozen Grammar snapshot.

Principal tensor and vector checks on the archived history
-----------------------------------------------------------

``positive_eh_tensor_vector`` evaluates the principal coefficients of the
:math:`\alpha=\beta=1` candidate with :math:`f=1`. The positive twin
Einstein--Hilbert coefficient supplies the :math:`t` and :math:`t/s`
terms. The interaction contraction is the same as in the tensor derivation
above, giving

.. math::

   K=\begin{pmatrix}1-m&ms\\ms&t+m(1-2s)\end{pmatrix},\qquad
   G_T=\begin{pmatrix}1-m&m\\m&t/s-m\end{pmatrix}.

The vector coefficient is :math:`C_V` from the reduced action above. Its
evaluation returns ``None`` when :math:`s=1` or the shift determinant
:math:`t(1-m)-m` vanishes.

The checkpoint verifier checks the archived input SHA256, reconstructs the
tensor quadratic forms from the separate action terms, and solves the two
vector shift equations directly. The largest absolute discrepancy with the
diagnostic coefficients was :math:`4.22\times10^{-81}` at 80 working digits.
This measures algebraic agreement at the stored backgrounds. Each range
below spans the three checkpoints at :math:`\tau=0,0.0005,0.001`.

.. list-table:: Principal coefficients at the archived checkpoints
   :header-rows: 1

   * - Quantity
     - :math:`Z>0`
     - :math:`Z<0`
   * - Smaller tensor kinetic eigenvalue
     - 0.364327 to 0.364858
     - 0.364858 to 0.365820
   * - Smaller tensor gradient eigenvalue
     - 0.499192 to 0.500000
     - 0.498291 to 0.500000
   * - Relative-vector kinetic coefficient :math:`C_V`
     - 0.421875 to 0.425183
     - 0.403597 to 0.421875
   * - Negative scalar kinetic directions per checkpoint
     - 2
     - 2

These samples pass the principal tensor positivity and vector kinetic checks.
The vector sector has zero principal spatial speed. Its finite-frequency
evolution requires lower-order terms. The two negative scalar kinetic
directions at every checkpoint prevent using either history as a stable
cosmological background for physical transfer functions.

The verification reads the existing checkpoints without evolving them.
Use Python 3.10 or later with ``mpmath`` installed.

.. code-block:: bash

   python fortran/tests/verify_bimond_tensor_vector_checkpoints.py \
       --output NEW_TENSOR_VECTOR_CHECKPOINTS.json

The measured output is
``fortran/tests/bimond_validation_2026-11-07/tensor_vector_checkpoints.json``.
An archive replay with Python 3.13.11 and mpmath 1.3.0 reproduced this file
byte for byte. Its SHA256 is
``b211d3f6dfde4080036a3912e04a136759e1aa9b8479c60cacf3ccc9f3144f47``.

Principal tensor speeds relative to the two metrics
---------------------------------------------------

For the positive Einstein--Hilbert candidate above, let :math:`u` denote
the squared characteristic speed in units of the ordinary light speed.
The tensor action gives the characteristic polynomial

.. math::

   P(u)=\det(G_T-uK),\qquad
   P(1)=-m^2(1-s)^2,\qquad
   P(1/s)=m(1-m)(1-1/s)^2.

Assume positive definite kinetic and gradient forms, positive coupling,
and :math:`0<s<1`. The polynomial is positive at zero, negative at the
ordinary light cone and positive at the twin light cone. The two roots
therefore satisfy

.. math::

   0 < u_- < 1 < u_+ < 1/s .

At equal cones the two matrices coincide. Both tensor speeds then equal
the ordinary light speed, provided the kinetic form remains positive
definite. The vector constraint analysis remains separate. The ordering
describes the principal part alone. A prediction for arrival times also
needs source coupling, propagation over the cosmological background,
and detector response. The scalar kinetic instability persists.

Ordinary tensor source and readout
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A speed alone does not determine whether a mode couples to ordinary
matter. Freeze the background coefficients and let :math:`e=(1,0)^T`
select the ordinary transverse traceless metric for both a unit source
and a readout. Suppressing the common action normalization and spatial
wavenumber factor gives

.. math::

   D_{oo}(u)=e^T(G_T-uK)^{-1}e
       =\frac{(G_T)_{22}-uK_{22}}{P(u)}
       =\frac{w_-}{u_--u}+\frac{w_+}{u_+-u}.

With :math:`K=LL^T`, let :math:`q_i` be orthonormal eigenvectors of
:math:`L^{-1}G_T L^{-T}`. The weights are
:math:`w_i=(q_i^T L^{-1}e)^2` and their sum equals
:math:`(K^{-1})_{11}`. A vanishing weight at a simple root would
require the numerator to vanish. At that root the determinant would
then equal :math:`-m^2(1-su)^2`, which cannot vanish for either of
the two roots in the interval above. Thus both modes enter the
ordinary response. This result gives no lower bound on their
relative strengths. At coincident cones only the combined weight at
:math:`u=1` is basis independent.

This calculation assumes minimal coupling to the ordinary metric.
It leaves out cosmological evolution, source spectra and detector
geometry. It neither removes the negative scalar kinetic directions
nor supplies initial conditions for the two-sector gravity solver.

The optional checkpoint diagnostic solves the symmetric generalized
eigenproblem by Cholesky reduction and checks both polynomial residuals.
It also checks the weighted response against direct solves at
:math:`u=-1,0,1`.
The default report retains the original archive format.

.. code-block:: bash

   python fortran/tests/verify_bimond_tensor_vector_checkpoints.py \
       --characteristics --output NEW_TENSOR_SPEEDS.json

.. automodule:: camb.bimond_history
   :members: BackgroundHistory, ScalarHistory, SignedRationalInteraction, positive_eh_tensor_vector, ordinary_tensor_poles, shift_second_derivative, reconstruction_residuals

Metric dependence of the tensor and vector conditions
------------------------------------------------------

For the positive Einstein--Hilbert candidate with the signed rational
interaction, one can test the tensor and vector conditions before
integrating a background. Write :math:`r=b/a`, :math:`y=\sqrt{|Z|}`,
:math:`s=r^2/X^2` and :math:`t=r^2\sqrt{s}`. Then
:math:`m=r^2s^{-1/4}2/(4+y)`. Away from coincident cones and singular
shift constraints, positivity of the tensor gradient form and the
relative-vector kinetic coefficient requires

.. math::

   ms<t(1-m)<m.

These inequalities imply :math:`s<1` and :math:`m<1`. They also suffice
for the principal tensor kinetic test because

.. math::

   \det K = t(1-m)-ms + m(1-s)[1-m(1-s)] > 0.

Since :math:`t/m=s^{3/4}(4+y)/2`, the open interval for :math:`y` is

.. math::

   \max\{0,2(s+t)s^{-3/4}-4\}< y < 2(1+t)s^{-3/4}-4.

The lower boundary at positive :math:`y` has a singular gradient form.
The upper boundary has a singular shift system. The interval is empty
if the upper limit is nonpositive. For :math:`r=1` and
:math:`\ln X=\epsilon\to0^+`, the lower and upper limits scale as
:math:`\epsilon^2/2` and :math:`4\epsilon`, respectively. Thus a fixed
nonzero :math:`Z` cannot remain in this window along that path.
The exactly coincident case requires a separate constraint analysis.

``camb.bimond_history.tensor_vector_window`` returns these endpoints
for the supplied metric logarithms. The window places no constraint on
the sign of :math:`Z`. The background equations must still realize the
specified metrics and interaction argument together. The test leaves
the scalar kinetic instability of the sampled histories unresolved and
does not authorize density or velocity transfers to lagRamses.

Extending a scalar kinetic count in wavenumber
---------------------------------------------

The optional diagnostic in ``fortran/tests/verify_bimond_scalar_band.py``
uses the same two local background solutions as the scalar constraint
audit. Let :math:`K_d,C,A_y` be the velocity, mixed velocity--shift and
algebraic shift blocks after integration by parts. Define

.. math::

   B=\begin{pmatrix}K_d&C\\ C^T&A_y\end{pmatrix},\qquad
   K_{\rm red}=K_d-C A_y^{-1} C^T .

For invertible :math:`A_y`, block elimination by congruence gives
:math:`n_-(K_{\rm red})=n_-(B)-n_-(A_y)`. At :math:`k=10` the code
counts negative eigenvalues of each real symmetric matrix :math:`H`
by sign changes in the coefficients of :math:`\det(xI+H)`. All roots
are real. The two inertia counts remain constant on a connected interval
where both determinants stay nonzero.

The diagnostic tests whether all nonzero coefficients of each
determinant have the same sign as polynomials in :math:`k^2`, then
in :math:`k^2-100` if needed. For the second test it also requires a
nonzero constant. Rational bounds enclose the square root of two and
the natural logarithm of two in the coefficients. A null interval in
the report means the sign test was inconclusive. Mixed signs alone
do not imply a zero. Singular shifts would require a fresh constraint
analysis. This calculation varies the wavenumber at fixed background
and does not establish stability or instability on other backgrounds.

Ordinary dust current on the scalar checkpoints
-----------------------------------------------

In the dust time gauge the ordinary dust four-velocity is normal to the
time slices. The contravariant shift gives the coordinate velocity
:math:`dz/d\tau=-S\sin(kz)`. In the spatial gauge
:math:`\ell=\zeta`, the fractional spatial volume perturbation is
:math:`3\zeta\cos(kz)`. Write :math:`\delta=\delta\lambda/\bar\rho_d`
using the instantaneous homogeneous dust density. Since
:math:`a^3\bar\rho_d` is constant, current conservation requires

.. math::

   [\delta+3\zeta]_{\tau_0}^{\tau_2}
      = k\int_{\tau_0}^{\tau_2} S(\tau)\,d\tau .

The diagnostic in ``fortran/tests/verify_bimond_dust_current.py`` compares
the lapse reconstruction with this integral for ten basis columns.
It uses three equally spaced checkpoints, with endpoint shift rates
and accelerations for successive Hermite quadratures exact through
degrees three, five and seven. The report includes separate residuals
for reversed flow and omitted volume. The norm scale is the largest
of the norms of the density change, volume change and integrated inflow.
Agreement across these rules is a sensitivity check on a single interval.
It supplies no rigorous integration error bound.

Submit ``fortran/tests/run_bimond_dust_current.sbatch FULL_REVISION``
on Grammar to inspect the archived histories. The dust here is the
ordinary pressureless fluid. Its coordinate velocity depends on the
choice of slicing and spatial gauge. The history has no twin matter
current, and the two negative scalar kinetic directions remain present.
These quantities cannot initialize the two-sector particle solver.

Local spherical matching to lagRamses
-------------------------------------

The diagnostic ``camb.bimond_history.spherical_force_limits`` compares
the two local field laws for a regular spherical source without an
external field. Let :math:`a,b` denote the Newtonian inward accelerations
from the ordinary and twin enclosed masses in units of :math:`a_0`.
Write :math:`x=|a-b|` and :math:`s=\operatorname{sgn}(a-b)` locally.

For the positive Einstein--Hilbert candidate, the weak-field action on
a common Minkowski background gives a Newtonian sum and a nonlinear
difference. See `Milgrom, equation 12 <https://arxiv.org/pdf/1006.3809>`_.
Integrating the radial flux from the centre gives

.. math::

   g+\hat g=a+b,\qquad y=|g-\hat g|,\qquad
   x=[1-2M'(y^2)]y=\frac{y^2}{4+y}.

For :math:`x>0` the positive root gives

.. math::

   (g,\hat g)=(a+D,b-D),\qquad D=\frac{4s}{1+\sqrt{1+16/x}}.

The original opposite-sign lagRamses branch has a Newtonian difference.
Both sectors receive the same phantom acceleration,

.. math::

   (g,\hat g)=(a+P,b+P),\qquad P=\frac{2s}{1+\sqrt{1+4/x}}.

Both corrections vanish continuously at equality. For :math:`(a,b)=(2,0)`
the rational candidate gives :math:`(3,-1)`, whereas the simple QUMOND
branch gives :math:`(1+\sqrt{3},\sqrt{3}-1)`. Even the sign of the
twin test-particle acceleration differs. A positive rescaling of
:math:`a_0` cannot repair the sign discrepancy. The calculation checks
local equations only. A nonspherical source requires a field solve.
The positive-coefficient perturbation histories cannot initialize
the opposite-coefficient gravity solver as a matched cosmology.

The experimental lagRamses option ``bimond_rational=.true.`` implements
the positive-coefficient static law on a uniform periodic CPU mesh.
At lagRamses revision e22e68e, the optional cross-check in
``tests/bimond/test_rational_fortran.py`` compares the two Fortran
potential gradients with the local limits above. Antisymmetric periodic
plane sources fix the integration constant. Substitution of the measured
difference gradient into the interaction derivative independently
checks the input flux. The test pins the lagCAMB history module from
revision d098c4f.

Validation of the lagRamses force law and evolution
---------------------------------------------------

A `three-dimensional continuum test
<https://github.com/kjhan0606/LagRamses/tree/4ea3616bee3bb12a5a55052f3183df6a36b5f872/provenance/results/bimond_continuum_1766081>`_
prescribes distinct oblique modes for the sum and difference
potentials. On :math:`16^3`, :math:`32^3` and :math:`64^3` meshes,
the relative force errors in the :math:`L^2` norm fall from 1.22
to 0.317 and 0.080 per cent for the Newtonian sum, and from 5.84
to 1.85 and 0.550 per cent for the nonlinear difference.
A separate `particle test
<https://github.com/kjhan0606/LagRamses/tree/90f0dccd435ebed8522413618b321171987bb2d6/provenance/results/bimond_rational_restart_1764161>`_
advances 4096 particles per sector in a nonexpanding periodic box
and verifies the restart and the Newtonian acceleration sum.
The continuum test uses prescribed densities. The restart test uses
local particle dynamics.

Initial conditions for a cosmological run
-----------------------------------------

The coupled scalar diagnostic includes an independent twin dust
perturbation. Both reduced kinetic matrices retain two negative
directions on the tested backgrounds. We initialize fields and
rates in the positive eigenspace and propagate all eight allowed
coefficients. The negative projections at four later times give
a matrix of rank eight for each of the two interaction signs at
both sampled wavenumbers. Under the tested instantaneous
eigenspace restriction only the zero initial perturbation has zero
projection at all sampled times. See the `archived scalar
projection test
<https://github.com/kjhan0606/lagCAMB/blob/3b564484730b298bf259fd3a752f65b6560fd48f/fortran/tests/bimond_coupled_twin.md#common-kernel-at-four-later-times>`_.

A later test allows the initial rates to follow the moving positive
kinetic eigenspace. The test projects only the scalar displacements
at the later times. The tangent-space projection has rank eight.
The projection from the unrestricted twelve-component initial state
has rank twelve on each of the four fixtures. The
`tangent-space analysis
<https://github.com/kjhan0606/lagCAMB/blob/codex/bimond-background/fortran/tests/bimond_coupled_twin.md#confinement-with-rates-tangent-to-the-moving-eigenspace>`_
tests confinement in the archived reduced-coordinate basis over the
same short background interval.

Neither validated local force branch has a matched cosmological
initial-condition export. A physical export requires a specified
regular primordial mode and stable scalar evolution, with the
density and peculiar velocity of each matter sector expressed in
the coordinates used by the particle solver. The two-sector force
law must also agree with the corresponding weak-field limit. The
archived histories provide diagnostic responses for the specified
backgrounds. The instantaneous projection test leaves other
backgrounds and primordial-mode prescriptions open.

Independent connection-trace interaction
----------------------------------------

The extended BIMOND class admits independent invariants of the
connection difference :math:`C^\alpha_{\mu\nu}`. We implement one
additional invariant from `Milgrom, equations 9 and 55
<https://arxiv.org/abs/2208.10882>`_, using contractions with the
ordinary metric as in the existing rational candidate.
Define :math:`B^\alpha=g^{\mu\nu}C^\alpha_{\mu\nu}` and
:math:`S_3=g_{\alpha\beta}B^\alpha B^\beta`. The interaction in
:math:`8\pi G L` becomes

.. math::

   (|g||\hat g|)^{1/4}\left[a_0^2M(Z)+\lambda S_3\right],
   \qquad \lambda=\mathrm{constant}.

For a static weak field on a common Minkowski background, the
single-potential metric difference is :math:`h^-_{\mu\nu}=-2(\phi-\hat\phi)\delta_{\mu\nu}`.
Its linearized contracted connection is
:math:`B^\alpha=\partial_\nu h^{-\alpha\nu}-\tfrac12\partial^\alpha h^-=0`.
The new invariant and its first variation therefore vanish on the
single-potential solution at the leading nonrelativistic order. At
that order the existing rational two-sector galactic force law
continues to apply. By contrast, on the flat unequal-metric FLRW
background with ordinary lapse one the new term in the reduced
Lagrangian is

.. math::

   -\lambda\sqrt{X}(ab)^{3/2}
       \left[W+3\left(U-\frac{b^2 V}{a^2 X^2}\right)\right]^2.

The background constraint and Euler--Lagrange equations must be
derived with the extra term. The new invariant also changes the
scalar shift velocity Hessian. Activate the extension via
``quadratic_action('scalar', include_matter=True, trace_interaction=True)``.
``constrained_scalar_system`` retains the relative shift :math:`R=S-T`
as a dynamical coordinate and eliminates the common shift only after
its velocity and symplectic gates pass. Supply a nonzero constant
``trace_weight`` to the evaluator and background integrator. The
extended scalar operator is not interchangeable with the original
five-variable operator or its stored perturbation histories.

Run ``fortran/tests/bimond_trace_interaction.sbatch FULL_REVISION``
on Grammar to check the homogeneous contraction, static weak-field
variation, complete finite-wavenumber quadratic action and kinetic
signs on local constraint-satisfying backgrounds. The constant
coefficient is a research choice. The test does not establish a viable
cosmology, the stability of all relativistic sectors, or consistent
primordial transfer functions. The extra term can persist in the
relativistic high-acceleration regime even though the leading static
force is preserved.

The `trace-interaction report
<https://github.com/kjhan0606/lagCAMB/tree/codex/bimond-background/fortran/tests/bimond_validation_2026-11-07/trace_interaction_1767130>`_
contains 84 local fixtures with both signs of :math:`Z`, fourteen
nonzero coefficients and three nonzero comoving wavenumbers. Of the
84 cases, 69 have positive matter mass and pass the on-shell and
conditioning gates. The other 15 fail the positive-mass condition.
The regular scalar kinetic matrices have one, two or three negative
eigenvalues in 20, 28 and 21 cases, respectively. The additional
relative shift is retained explicitly. None of the regular fixtures
has positive kinetic energy in all seven dynamical directions.
These tests exclude the sampled local backgrounds for the chosen
constant-coefficient extension. Other independent invariants or
backgrounds require their own analysis.

Two independent additional interaction invariants
-------------------------------------------------

A further term can be added without changing the leading static
single-potential equations. We use the ordinary-metric contractions
of the connection differences and the combination from `Milgrom,
equation 55 <https://arxiv.org/abs/2208.10882>`_

.. math::

   S_q=\frac12(3S_1-2S_2-S_3-S_4+S_5),
   \qquad C_\mu=C^\alpha_{\mu\alpha},
   \qquad B^\mu=g^{\alpha\beta}C^\mu_{\alpha\beta},

   S_1=g^{\mu\nu}C^\alpha_{\mu\beta}C^\beta_{\nu\alpha},
   \quad S_2=B^\mu C_\mu,\quad S_4=g^{\mu\nu}C_\mu C_\nu,

   S_5=g_{\alpha\beta}g^{\mu\rho}g^{\nu\sigma}
       C^\alpha_{\mu\nu}C^\beta_{\rho\sigma}.

The mixed-volume term now contains :math:`a_0^2 M(Z)+\lambda S_3+
\xi S_q`. Both extra coefficients are constant. On the flat
homogeneous background, write :math:`A=U-b^2V/(a^2 X^2)` and
:math:`B=U-V`. The additional homogeneous term is

.. math::

   3\xi\sqrt{X}(ab)^{3/2}(A-B)(A+B+2W).

Use ``quadratic_action('scalar', include_matter=True,
trace_interaction=True, sq_interaction=True)`` for the two-invariant
action. Supply ``trace_weight`` and ``sq_weight`` as the two constants.
The special surface with zero trace coefficient requires a separate
constraint reduction with ``trace_interaction=False``. The
``tensor`` sector computes the two principal tensor matrices for one
cross polarization along the same propagation axis as the scalar
and vector calculations. The test compares the full action against
independent FLRW and principal-tensor contractions and checks both
additional terms in the static weak-field limit.

The Grammar runner ``fortran/tests/bimond_sq_interaction.sbatch``
checks the coupled scalar system and both tensor forms across three
metric geometries. It evaluates the scalar constraint structure
separately on the zero-trace surface. Positive scalar and tensor
kinetic forms together with a positive tensor gradient form are
necessary conditions on each regular background. Even a positive
local result would still require vector stability, scalar propagation,
background evolution and cosmological mode selection before use as
an initial-condition model.

The scalar reduction gives an isolated relative-shift kinetic
coefficient :math:`K_{RR}=\lambda a^2\sqrt{X}(ab)^{3/2}` in the
spatially averaged action. The relative-shift velocity has zero
kinetic couplings to other coordinates and zero velocity coupling
to the algebraic common shift. Therefore a negative :math:`\lambda`
introduces a negative kinetic direction on every regular branch
admitted by the reduction, independently of :math:`\xi`.

The `two-invariant report
<https://github.com/kjhan0606/lagCAMB/tree/codex/bimond-background/fortran/tests/bimond_validation_2026-11-07/sq_interaction_1767215_1767228>`_
checks positive and zero :math:`\lambda` with thirteen values of
:math:`\xi`, both signs of :math:`Z`, three wavenumbers and three
metric geometries. Of the 1638 cases, 1329 have positive matter
mass and pass the constraint and numerical conditions. The scalar
kinetic form retains one, two or three negative directions in 310,
929 and 90 cases respectively. Both tensor forms are positive in
783 regular cases. No regular case has a positive scalar kinetic
form. The results constrain the sampled local backgrounds in the
constant-coefficient family. Cosmological scalar initial modes and
transfer functions are unresolved.

Additional scalars inside the rational interaction function
----------------------------------------------------------

A different two-coefficient candidate replaces the interaction
argument by

.. math::

   Z_* = Z+\lambda\frac{S_3}{a_0^2}+\xi\frac{S_q}{a_0^2},
   \qquad \mathcal L_{\rm int}=a_0^2\mathcal V M(Z_*).

The added scalars vanish on the leading static single-potential
solution and leave the rational galactic force law unchanged. Unlike
constant additive terms, the coupling coefficients in the principal
action now contain the local derivative of the rational function.
The high-acceleration limit requires large :math:`|Z_*|` and still
needs a relativistic analysis because cancellations among the
invariants can leave the argument small.

Set ``combined_argument=True`` when constructing the quadratic
scalar or tensor action with the two independent invariants. The
returned interaction jets refer to :math:`Z_*`; the existing local
background equations differentiate the function of that combined
argument. The homogeneous lapse-rate condition is now generally
quadratic. The diagnostic ``bimond_combined_argument.sbatch``
resolves both regular real roots of the prescribed local argument,
solves the equal-coordinate-mass background constraint and then
checks scalar and tensor kinetic forms. A separate zero-trace
reduction retains the correct algebraic shift structure. No
cosmological transfer-function prescription is assumed.

The `completed combined-argument report
<https://github.com/kjhan0606/lagCAMB/tree/codex/bimond-background/fortran/tests/bimond_validation_2026-11-07/combined_argument_1767337_1767403>`_
contains 1560 regular cases across three metric geometries. The scalar
kinetic matrix contains one, two or three negative eigenvalues in 334,
966 and 260 cases respectively. The tensor kinetic form is positive
in 1284 cases, and all tensor-gradient forms are positive. No sampled
case passes the common stability gate. A more general interaction
function may have independent second derivatives with respect to the
three arguments. The completed scan constrains the rank-one Hessian
of the rational function of a single combined argument.

Independent supplementary curvature at a local background
----------------------------------------------------------

The combined-argument candidate restricts the second derivative of the
interaction with respect to independent scalars to a rank-one form.
We can measure the effect of two additional independent curvature
directions without changing the interaction value or its first
derivatives at the chosen local background. Define
:math:`s=S_3/a_0^2`, :math:`q=S_q/a_0^2`, and constant centres
:math:`s_c,q_c`. The diagnostic adds

.. math::

   \Delta\mathcal L = \frac{a_0^2\mathcal V}{2}
   \left[\kappa_s(s-s_c)^2+\kappa_q(q-q_c)^2
   +2\kappa_{sq}(s-s_c)(q-q_c)\right].

The correction changes the background Hessian and the quadratic
scalar action. The constant centres are fixed for the local derivative
calculation and set to the background invariant values when selecting
an initial fixture. The common lapse condition is solved again and the
background accelerations and jerks follow from the full equations.
The tensor principal action is unchanged at the centre because the
supplementary scalars have no linear tensor perturbations in FLRW.

Use ``independent_curvatures=True`` with the combined argument and both
supplementary invariants. The ``bimond_independent_curvatures.sbatch``
test verifies the anchored action, tensor limit, common-shift constraint
and time derivatives before evaluating local kinetic matrices. The
quadratic correction represents a local curvature experiment. A
physical global completion would require an interaction function with
an appropriate high-acceleration limit, stable propagating modes and
a consistent background history.
