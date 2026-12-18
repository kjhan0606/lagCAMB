# Bordered vector equation on an evolving original candidate

Grammar job 1780942 completed successfully. Input and artifact manifests
were verified in its isolated directory. It tests the original candidate 1
without the separate vacuum retuning, at t=5e-6 and k=10000.

Halving the central-difference step reduced the two coefficient-derivative
errors from 3.63e-5 to 9.07e-6 and from 7.46e-6 to 1.86e-6. A separate
finite-difference check of the original shift constraint decreased from
1.81e-8 to 4.51e-9. These ratios are consistent with second-order central
differences at the tested point. The reconstructed bordered equations and
constraint also pass their recorded algebraic residual checks.

This is one prescribed instantaneous state, not an integrated vector mode
or a test of the retuned candidate 0. It establishes neither cosmological
stability nor a transfer function. The continuation job 1781055 was already
submitted with an `afterok` dependency on this verified result.
