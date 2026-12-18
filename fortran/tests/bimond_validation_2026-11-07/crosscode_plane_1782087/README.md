# Native lagRamses rational BIMOND: plane-source amplitude response

Grammar job 1782087 completed with lagCAMB revision `6cd0d64` and the native
lagRamses kernel at `4c3f17b70c91088231550940463b9df1a6479ea4`. The source
and artifact manifests, including the compiled library, were checked in the
isolated run directory. No simulation snapshots were created.

On unit periodic cubes at 32³ and 64³, the test applies ordinary density
`1 + epsilon*cos(2*pi*x)` and uniform twin density 1, with G=a0=1. The
measured link flux agrees with the independently integrated discrete plane
equation to relative L2 error below 1.4e-10. The fourth-order cell force
agrees with the discrete nonlinear prediction below 1.2e-10. The Newtonian
sum field is independently checked against the discrete Poisson solution.
Swapping the two density perturbations reverses the difference field and
preserves the sum field to the recorded numerical accuracy.

For epsilon = 1e-5, 1e-4, 1e-3 and 1e-2, successive log slopes of the
fundamental difference-force amplitude are about 0.501, 0.503 and 0.509
on both meshes. In the smallest-amplitude 64³ case the third-to-first
harmonic amplitude is 0.142885, close to the limiting 1/7. These results
measure the nonlinear zero-spatial-gradient branch; they do not establish a
linear transfer matrix at that point.

This periodic static test does not identify its zero-gradient background
with the unequal-FLRW background used by the lagCAMB linear response. It
does not supply a matching prescription, physical cosmological initial
conditions or a full BIMOND time evolution.
