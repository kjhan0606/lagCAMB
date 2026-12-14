.. _transfer-variables:

Matter power spectrum and matter transfer function variables
=============================================================

The various matter power spectrum functions, e.g. :func:`~camb.get_matter_power_interpolator`, can calculate power
spectra for various quantities. Each variable used to form the power spectrum has a name as follows:

=====================  ======  =====================================================================
name                   number  description
=====================  ======  =====================================================================
k/h                      1     :math:`k/h`
delta_cdm                2     :math:`\Delta_c`, CDM density
delta_baryon             3     :math:`\Delta_b`, baryon density
delta_photon             4     :math:`\Delta_\gamma`, photon density
delta_neutrino           5     :math:`\Delta_r`, for massless neutrinos
delta_nu                 6     :math:`\Delta_\nu` for massive neutrinos
delta_tot                7     :math:`\frac{\rho_c\Delta_c+\rho_b\Delta_b+\rho_\nu\Delta_\nu}{\rho_c+\rho_b+\rho_\nu}`,
                               CDM+baryons+massive neutrino density
delta_nonu               8     :math:`\frac{\rho_c\Delta_c+\rho_b\Delta_b}{\rho_b+\rho_c}`, CDM+baryon  density
delta_tot_de             9     :math:`\frac{\rho_c\Delta_c+\rho_b\Delta_b+\rho_\nu\Delta_\nu +\rho_{ de}\Delta_{de}}{\rho_c+\rho_b+\rho_\nu}`,
                               CDM+baryons+massive neutrinos+ dark energy (numerator only)  density
Weyl                    10     :math:`k^2\Psi\equiv k^2(\phi+\psi)/2`,
                               the Weyl potential scaled by :math:`k^2` to scale in :math:`k` like a density.
v_newtonian_cdm         11     :math:`-v_{N,c}\, k/{\cal H}` (where :math:`v_{N,c}` is the
                               Newtonian-gauge CDM velocity)
v_newtonian_baryon      12     :math:`-v_{N,b}\,k/{\cal H}` (Newtonian-gauge baryon velocity :math:`v_{N,b}`)
v_baryon_cdm            13     :math:`v_b-v_c`, relative baryon-CDM velocity
delta_dm_dr             14     Interacting DM density (also populated by the legacy FDM path)
delta_dark_rad          15     Dark radiation density
delta_fdm               16     Effective-fluid FDM synchronous density contrast
v_newtonian_fdm         17     :math:`-k(v_{\rm fdm}+\sigma)/\mathcal H` for the FDM fluid
=====================  ======  =====================================================================

The number here corresponds to a corresponding numerical index, in Fortran these are the same as *model.name*,
where *name* are the Transfer_xxx variable names:
Transfer_kh=1,Transfer_cdm=2, Transfer_b=3, Transfer_g=4, Transfer_r=5, Transfer_nu=6, Transfer_tot=7,
Transfer_nonu=8, Transfer_tot_de=9, Transfer_Weyl=10, Transfer_Newt_vel_cdm=11, Transfer_Newt_vel_baryon=12,
Transfer_vel_baryon_cdm = 13, Transfer_dm_dr = 14, Transfer_dark_rad = 15,
Transfer_fdm = 16, Transfer_Newt_vel_fdm = 17.

Rebuild the Fortran library with the Python wrapper. The two appended columns
are zero outside the active FuzzyDM fluid. Neither column includes a mass
fraction weight. The CDM velocity omits the fluid velocity in synchronous
gauge. For a matter transfer table multiply both FDM entries by the square
of the comoving wavenumber in inverse Mpc (use :math:`k=h(k/h)`) to recover
the dimensionless evolution variables. The velocity column encodes a scaled
divergence, not a peculiar speed in km/s. These outputs do not validate the
early frozen-field approximation or the transition to oscillations.

The pure FuzzyDM reader test writes a separate ``density_frames.json``
diagnostic at redshifts 99, 49, and 19. Restore the dimensionless
transfer columns before converting frames. In the flat model define
:math:`V_b=-k(v_b+\sigma)/\mathcal H` with :math:`k` and
:math:`\mathcal H=aH/c` in inverse Mpc. The code stores
:math:`V_c=-k\sigma/\mathcal H` in ``v_newtonian_cdm`` even
when the CDM mass vanishes. The independent check uses
:math:`V_c=V_b+k v_b/\mathcal H`, with :math:`v_b` from
``v_baryon_cdm``. The synchronous shear transforms by adding the
frame shift. Setting the shift to :math:`-\sigma` removes the shear.
For each species with background density proportional to :math:`a^{-3}`,
the resulting Newtonian gauge density contrast is

.. math::

   \delta_i^{\rm N}=\delta_i^{\rm syn}
   -3\mathcal H\sigma/k
   =\delta_i^{\rm syn}+3(\mathcal H/k)^2 V_c .

The common correction cancels in the gas minus wave density.
The diagnostic compares conversion before and after interpolation
in log wavenumber. The signed reader files retain synchronous
densities. A transformation of density alone does not establish
the volume convention of a Newtonian simulation or the validity
of a primordial mode through the oscillation transition.

The file ``coordinate_counts.json`` tests each species separately.
The direct evolution routine returns dimensionless density and velocity
columns without the transfer table division by :math:`k^2`. In a flat
background the Newtonian spatial volume perturbation is :math:`-3\Phi`.
For the pressureless background after oscillations begin,

.. math::

   \Phi = {\rm etak}/k + (\mathcal H/k)^2 V_c,\qquad
   \Delta_i = \delta_i^{\rm N}-3\Phi = \delta_i^{\rm syn}-3\,{\rm etak}/k,
   \qquad \frac{d\Delta_i}{d\ln a}=V_i .

A five-point derivative with spacing 0.04 in log scale factor probes
the common metric term lost in the relative continuity test. The report
compares the derivative with a three-point estimate and records a
single-precision storage scale. The five per cent tolerance is diagnostic.
Continuity alone cannot identify the gravitational source for a Newtonian
Poisson solver. The export retains the original density columns.

The companion ``gravity_sources.json`` reports signed contributions
to :math:`k^2\Phi` and :math:`k^2\Psi` in inverse Mpc squared.
The flat test uses a cosmological constant, massless neutrinos and
FDM for all dark matter. Write :math:`E={\rm etak}/k` and
:math:`B_i=8\pi G a^2\rho_i` in units with :math:`c=1`. Then

.. math::

   k^2\Phi = -\tfrac12\sum_i B_i\delta_i^{\rm syn}
              -3\mathcal H^2\,dE/d\ln a,\qquad
   k^2\Psi = 2\,{\tt Weyl}-k^2\Phi .

The density sum includes photons and massless neutrinos. The diagnostic
checks the sum against ``delta_tot_de`` times the matter background.
The metric derivative estimates the total momentum term. Subtracting
:math:`\tfrac32(\mathcal H/k)^2\sum_{i=b,{\rm fdm}} B_i(V_i-V_c)`
leaves an estimate of the radiation momentum contribution. Time sampling
can alias rapid oscillations. Inspect the change between derivative
stencils and the residual of the spatial potential constraint before
interpreting the remainder. Single precision in ``Weyl`` and the velocity
columns also limits the precision of a small inferred potential slip.

The two matter-only Poisson estimates use synchronous density or coordinate
mass contrast. Each estimate is compared with the temporal potential
:math:`k^2\Psi` governing nonrelativistic acceleration. The comparison
uses continuum operators and excludes mesh assignment, finite differences
and the FDM pressure force. A simulation still requires an independent
test of the discrete gravitational response.

So for example, requesting var1='delta_b', var2='Weyl' or alternatively var1=model.Transfer_b, var2=model.Transfer_Weyl
would get the power spectrum for the cross-correlation of the baryon density with the Weyl potential.
All density variables :math:`\Delta_i` here are synchronous gauge.

For transfer function variables (rather than matter power spectra), the variables are normalized corresponding to
unit primordial curvature perturbation on super-horizon scales. The
:meth:`~camb.results.CAMBdata.get_matter_transfer_data` function returns the above quantities
divided by :math:`k^2` (so they are roughly constant at low :math:`k` on super-horizon scales).

The  `example notebook <https://camb.readthedocs.io/en/latest/CAMBdemo.html>`_  has various examples of getting the
matter power spectrum, relating the Weyl-potential spectrum to lensing, and calculating the
baryon-dark matter relative velocity spectra. There is also an explicit example of how to calculate the matter
power spectrum manually from the matter transfer functions.

When generating dark-age 21cm power spectra (do21cm is set) the transfer functions are instead the *model.name*
variables (see equations 20 and 25 of `astro-ph/0702600 <https://arxiv.org/abs/astro-ph/0702600>`_)

========================  ======  =====================================================================
name                      number  description
========================  ======  =====================================================================
Transfer_kh                 1     :math:`k/h`
Transfer_cdm                2     :math:`\Delta_c`, CDM density
Transfer_b                  3     :math:`\Delta_b`, baryon density
Transfer_monopole           4     :math:`\Delta_s+(r_\tau-1)(\Delta_{b}-\Delta_{T_s})`, 21cm monopole source
Transfer_vnewt              5     :math:`r_\tau kv_{N,b}/\mathcal{H}`, 21cm Newtonian-gauge velocity source
Transfer_Tmat               6     :math:`\Delta_{T_m}`, matter temperature perturbation
Transfer_tot                7     :math:`\frac{\rho_c\Delta_c+\rho_b\Delta_b+\rho_\nu\Delta_\nu}{\rho_c+\rho_b+\rho_\nu}`,
                                  CDM+baryons+massive neutrino density
Transfer_nonu               8     :math:`\frac{\rho_c\Delta_c+\rho_b\Delta_b}{\rho_b+\rho_c}`, CDM+baryon  density
Transfer_tot_de             9     :math:`\frac{\rho_c\Delta_c+\rho_b\Delta_b+\rho_\nu\Delta_\nu +\rho_{ de}\Delta_{de}}{\rho_c+\rho_b+\rho_\nu}`,
                                  CDM+baryons+massive neutrinos+ dark energy (numerator only)  density
Transfer_Weyl              10     :math:`k^2\Psi\equiv k^2(\phi+\psi)/2`,
                                  the Weyl potential scaled by :math:`k^2` to scale in :math:`k` like a density.
Transfer_Newt_vel_cdm      11     :math:`-v_{N,c}\, k/{\cal H}` (where :math:`v_{N,c}` is the
                                  Newtonian-gauge CDM velocity)
Transfer_Newt_vel_baryon   12     :math:`-v_{N,b}\,k/{\cal H}` (Newtonian-gauge baryon velocity :math:`v_{N,b}`)
Transfer_vel_baryon_cdm    13     :math:`v_b-v_c`, relative baryon-CDM velocity
========================  ======  =====================================================================

If use_21cm_mK is set the 21cm results are multiplied by :math:`T_b` to give results in mK units.
