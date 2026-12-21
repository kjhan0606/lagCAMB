# Mean dust currents after matching the initial density perturbations

Grammar job 1803825 used the [density-matched evolution](../matched_densities_1803432/) over the interval from 0 to 0.004 in dimensionless ordinary dust time τ = H_ref t. The ordinary mean comes from integrating the longitudinal flux. The twin mean comes from the change in coordinate particle number. The continuity check compares the ordinary mean from flux with the ordinary mean from the endpoint counts. All amplitudes use the same unit initial spatial curvature.

| Local wavenumber | Ordinary mean | Twin mean | Twin minus ordinary mean | Ordinary continuity check |
| ---: | ---: | ---: | ---: | ---: |
| 0.01 | −3.75200e−5 | −3.75200e−5 | +1.26e−13 | 2.71e−10 |
| 0.001 | −3.75200e−6 | −3.75200e−6 | +1.26e−16 | 2.71e−11 |

The two sectors have the same leading mean current to the precision of the continuity check. Simpson averages of the directly sampled relative current give +1.27e−13 and +1.27e−16. Changing the time resolution shifts the sampled relative currents by at most 6.34e−15 and 6.34e−18. The endpoint number balances alone cannot determine the sign of such a small difference. The local coordinate currents have no dimensional peculiar-velocity calibration.

The checksums in artifacts.sha256 cover the archived outputs. The input manifest identifies the density solution on Grammar.
