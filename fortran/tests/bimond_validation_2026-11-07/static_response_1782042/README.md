# Retuned BIMOND candidate 0: two-sector static principal response

Grammar job 1782042 completed at revision `10f5f91`; the source and artifact
hashes passed. The test uses one on-shell retuned unequal-FLRW background and
the gravitational eight-field scalar derivative-principal action. Ordinary
and twin coordinate mass perturbations are independent external sources. For
real Fourier modes their source term is `-(mu*phi + X*muhat*phihat)/2` in
the documented 8πG action convention.
Each column is a separate unit coordinate-mass source; it is not a claim
that the two sectors contain equal physical densities.

The measured response, in the fixture's units and common time coordinate, is

```text
k² [phi, phihat]^T = [[-0.780166, +0.048154],
                       [+0.034050, -0.014446]] [mu, muhat]^T.
```

The two sampled wave numbers give the same `k²`-scaled response because this
is the derivative-principal calculation. Two common-gauge choices yield the
same lapse response; the unfixed matrix has rank six with the two expected
gauge nulls, and all eight reconstructed equations pass their residual
checks. The response in the conjugate variables `(phi, X*phihat)` is
symmetric. With the interaction terms disabled, the separate-sector Poisson
normalizations are recovered. That GR control uses the same metric values;
it is not a separately solved GR cosmology.

This is a local static high-k response, not a finite-k conserved-source
calculation. The ordinary and twin coordinate accelerations have different
scale and lapse factors, and the direct symmetry check applies to the
conjugate source-response variables, not to raw accelerations. The unequal
off-diagonal lapse coefficients do not violate reciprocity. It does not
establish an initial transfer function, a full nonlinear weak-field limit or
matching to the zero-spatial-gradient lagRamses rational kernel tested in
`../crosscode_plane_1782087`.
