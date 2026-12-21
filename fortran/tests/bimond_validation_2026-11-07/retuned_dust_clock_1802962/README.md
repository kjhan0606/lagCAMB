# Proper dust densities in the fastest local scalar mode

At the initial epoch the two conserved proper dust densities obey d ln ρₒ/dτ = −3U and d ln ρₜ/dτ = −3V. Here U = d ln a/dτ = 1 and V = d ln b/dτ = 0.5 in the common coordinate time τ. The twin proper-time rate would contain a further inverse lapse. A common shift of the time coordinate adds a term proportional to U or V to each fractional density contrast. The difference S = δₜ − (V/U)δₒ is invariant under the shift. A perturbation produced solely by a common local time displacement has S = 0. The signed ratio below equals one for such a displacement with nonzero ordinary contrast. The ratio is evaluated in ordinary dust time and is independent of the arbitrary eigenvector normalization. Only the zero or nonzero value of S is needed for the common-time test.

| Dimensionless k | δₜ divided by (V/U)δₒ in the ordinary dust gauge |
| ---: | ---: |
| 10,000 | −6.82581 × 10⁻⁶ |
| 100,000 | −6.81430 × 10⁻⁷ |
| 1,000,000 | −6.81313 × 10⁻⁸ |

The fastest local scalar eigenvector has a relative dust density perturbation at all three wavenumbers. The ordinary and twin proper contrasts were also checked against their coordinate number and spatial metric perturbations. Grammar job 1802962 read the [signed dust currents](../retuned_currents_1802351/) and [initial scalar states](../retuned_growth_1802189/) from the same retuned trial background. The file sources.sha256 identifies the three archived inputs.

This test concerns the initial slice of a short-wavelength local calculation. A primordial adiabatic perturbation can develop relative density perturbations later. Establishing a physical zoom input requires a regular large-scale solution, its normalization, and its subsequent transfer into signed density and velocity fields. Gravity initializations on a trial background do not fix that history. Job 1802978 tests the finite-wavelength constraints for a common spatial dilation on this background, with the wave number decreased from 0.1 to 0.0001. The radiation perturbation and all initial scalar rates in that trial are zero.
