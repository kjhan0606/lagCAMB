# Unreduced time-dependent vector action blocks

Grammar job 1780775 tested revision `a3b3a5d` on the initial on-shell
candidate-1 background at k=10000. Direct Euler-Lagrange variation agrees
with the assembled unreduced blocks. K, B and D agree with independently
archived finite-k matrices to relative errors below 1.5e-45. The shared
shift is kept algebraic and the two conserved particle momenta appear as
sources. The algebraic verification uses the same background derivative
routine on both sides; the dependent trajectory-difference job 1780845 tests
the derivatives separately.

This is a single-background coefficient check, not a vector time integration
or a transfer function. The ordinary transverse particle current extends the
scalar irrotational dust clock; radiation vorticity and anisotropic stress
are absent. An unfixed Ward identity still requires the radiation term.
