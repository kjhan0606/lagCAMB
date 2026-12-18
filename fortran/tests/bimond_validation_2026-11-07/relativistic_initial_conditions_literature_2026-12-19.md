# Relativistic MOND initial conditions: theory and matching requirements

This note records research choices; it does not select a new theory or
validate a transfer function. The first production question remains the
specified Lambda-CDM/QUMOND comparison. The present QUMOND cosmological
seed uses a baryon-only GR transfer and is a phenomenological experiment.

## Separate the theories and the code branches

- The existing lagCAMB background implementation in `camb/bimond.py` uses
  alpha=-1, beta=1, f=1 and an empty twin background. The separate research
  `BackgroundHistory` in `camb/bimond_history.py` accepts the positive
  alpha=beta=1 candidate and the coupled tests use ordinary and twin dust.
  Their results are not interchangeable. The current lagRamses two-sector
  default quasi-static design uses alpha+beta=0, beta=1. A separate
  `bimond_rational=.true.` option on the `codex/rar-qumond-amr-history`
  experimental branch implements the positive-Einstein--Hilbert basic
  rational static force law on a uniform periodic CPU mesh. Its planar-force
  and flux checks, 3D prescribed-density convergence, and nonexpanding
  particle restart are documented in the lagCAMB BIMOND documentation.
  The option is not a verified cosmological realization of the later
  independent-curvature action: the full weak-field derivation on that
  background and its comparison with the implementation remain necessary.
- Milgrom's symmetric BIMOND fluctuation calculation has equal background
  populations in its stated model. The density-sum and density-difference
  systems behave differently; in its deep-MOND regime the difference
  equation remains nonlinear even for weak perturbations. This is a result
  for that branch and regime, not a transfer function for every BIMOND
  action. [Milgrom 2010](https://arxiv.org/abs/1006.3809).
- Additional connection-difference invariants can share a MOND-like local
  limit while affecting relativistic phenomena differently. The extra
  curvature parameters used in the current research diagnostic are a
  candidate ansatz, not evidence of a viable or unique cosmology.
  [Milgrom 2022](https://arxiv.org/abs/2208.10882).
- A separate generalized Einstein-aether analysis derives matching equations
  across background, linear and nonlinear regimes and emphasizes that a
  galactic MOND limit does not by itself fix cosmological behaviour. Its
  equations are for that theory class and cannot automatically be substituted
  for the current BIMOND or QUMOND solver. [Thomas, Mozaffari and Zlosnik
  2023](https://arxiv.org/abs/2303.00038).
- The khronon construction of Blanchet and Skordis is another relativistic
  theory, not BIMOND. For specified functions the authors report a stationary
  galactic MOND limit and linear cosmological agreement; their Minkowski
  Hamiltonian analysis also reports an unbounded very-low-wavenumber sector.
  It supplies an alternative research path, not a validation of the current
  lagCAMB/lagRamses coupling. [Blanchet and Skordis 2024](https://arxiv.org/abs/2404.06584),
  [Hwang and Noh 2024](https://arxiv.org/abs/2410.10205).

## Initial fields and covariance

For a chosen, physically admitted linear regime, define the complete
transfer matrix for ordinary and twin density and velocity divergences in a
specified gauge, units and Fourier convention. If primordial modes are
R_a(k), the outputs must have the form X_i(k,z)=sum_a T_ia(k,z) R_a(k),
where X includes every required density and velocity component. The
primordial cross-spectrum matrix P_ab(k) must be Hermitian and positive
semidefinite. The output covariance is P_X=T P T^dagger; the matter--twin
cross-spectrum is therefore a model input/output, not a consequence of using
the same pseudorandom seed. A single adiabatic mode is a special assumption,
not a general two-sector prescription.

Record which matter species, gauge and velocity convention are represented,
the physical expansion rate and normalization, the primordial amplitudes and
cross-correlations, and the model's linear-domain boundary. Verify the IC
writer and both lagRamses sector readers against the resulting density,
velocity and cross spectra. Demonstrate that the same action and parameters
lead to the evolution kernel and background used by the simulation. If the
relevant weak-field regime is nonlinear, evolve the required initial field
system rather than label a fixed linear response an exact MOND transfer.

## Admission gates

1. Specify the complete action, coefficients and matter content, including
   twin-sector perturbations and the signed continuation of free functions.
2. Check background equations, gauge constraints, scalar/vector/tensor
   propagating modes, conditioning and time convergence on the intended range.
   The current finite-time candidates and frozen diagnostics do not supply
   those checks for a cosmological prediction.
3. Derive the nonrelativistic two-sector limit from that same action and
   compare signs, normalization, boundary conditions and acceleration scale
   with lagRamses. Do not import the positive-EH candidate's spectra into the
   alpha+beta=0 solver without that matching.
4. Generate and validate the full density/velocity cross-covariance and phase
   realization only after those checks. Equal phases alone do not imply equal
   physical perturbations, and GR-derived baryon-only seeds must retain their
   current provisional label.

## Independent review

Astra reviewed the branch labels, sector assumptions, covariance statement,
and the cited symmetric-BIMOND and khronon results on 2026-12-19. The review
found no clear error or overstatement. This is a research check, not a proof
that the current implementation realizes a physically viable cosmology.

## Scope of the experimental positive-EH force match

The added independent-curvature terms are anchored so their value and first
invariant derivatives vanish at a chosen FLRW background. Their centres are
fixed parameters, not automatically the Minkowski values. At a different
background, including zero supplementary invariants, the curvature term may
have a nonzero constant and nonzero invariant derivatives. This observation
alone does not prove a different force law; the full field variation and
background equations must be checked. Existing single-potential checks for
S3 and constant-coefficient Sq do not establish the full weak-field limit of
the general centred interaction with spatially varying coefficients. In
particular, the exact force coefficients, high-acceleration behaviour and
cosmological AMR evolution need a theory-specific comparison before a
matched zoom is claimed. Astra independently confirmed this distinction.
