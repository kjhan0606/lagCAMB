# Evolution after matching the initial dust and radiation densities

Grammar job 1803432 varied the initial twin particle number contrast and the radiation field rate while keeping the initial metric perturbations of the [spatial dilation](../dilation_history_1803348/) fixed. The perturbations have unit initial spatial curvature. The initial conditions satisfy both common-time density relations. For twin dust the residual is the twin density contrast minus the ordinary dust contrast multiplied by the instantaneous expansion-rate ratio V/U. For radiation the residual is the radiation contrast minus four thirds of the ordinary dust contrast.

The ordinary scale factor grew from 1 to 1.004069 on the local trial background. The table gives the final residual for each species. The numerical check gives the largest absolute change at the sampled times when doubling the number of time steps from four to eight.

| Local wavenumber | Twin residual | Twin numerical check | Radiation residual | Radiation numerical check |
| ---: | ---: | ---: | ---: | ---: |
| 0.01 | −1.38910e−6 | 2.29e−13 | −2.85e−14 | 5.78e−13 |
| 0.001 | −1.38910e−8 | 2.29e−15 | +1.39e−16 | 5.78e−15 |

The twin residual grows from numerical zero to a resolved value at both wavenumbers. The endpoint radiation residual lies below the numerical check at each wavenumber. The twin residual decreases by a factor of 100 across the selected decade. The kinetic form has one negative direction at every sampled time. Matching the initial densities on a single slice does not establish a regular primordial mode. The calculation supplies no cosmological transfer functions for a zoom simulation.

[The companion current measurement](../wave_currents_1803825/) uses the same two solutions. The checksums in artifacts.sha256 cover the local output files. The input manifest refers to the original Grammar working directory.
