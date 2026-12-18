# Retuned candidate 0: finite-k vector gauge identity

Grammar job 1781477 completed successfully at revision `eb63095`. The source
and artifact manifests were verified in the isolated run directory. The
check reconstructs the retuned interaction constant and equal positive dust
mass before solving the background constraint at the initial point.

At k=10000 the four derivative coefficients in the unfixed vector Ward
identity have normalized residuals below 8e-79. If homogeneous radiation
pressure is intentionally omitted, the undivided P-column residual is
-33.3333333333, matching the independently calculated -k a³ κ r⁴/8 at
this point. This control confirms that the radiation term is required by
the identity in this fixture.

The residuals are algebraic checks at 80-digit working precision, not
uncertainties on an observable. The test covers one point on one background;
it excludes radiation vorticity and anisotropic stress. It does not test
physical mode growth, a full Boltzmann hierarchy or a transfer function.
Subsequent jobs test the evolving background without assuming that this
initial-point identity proves stability.
