# Original candidate 1: short sourced vector history, convergence unresolved

Grammar job 1781597 completed at revision `49ee4f6`; input and artifact
manifests passed in the isolated directory. This is the original unretuned
candidate 1, with the prescribed source vector `(0, 3e-7, -2e-7)` and an
arbitrary small initial vector state. It is separate from the source-free
retuned candidate-0 evolution in `../vector_growth_retuned_1781585`.

The calculation ran to the requested endpoint but did not demonstrate useful
time-step convergence. The largest normalized internal-stage constraint
residual decreases from 1.48e-5 to 6.10e-6 to 2.02e-6 for 2, 4 and 8 steps.
The largest scaled state change at common endpoints falls from 1.17e-4 for
2 versus 4 steps to 4.61e-5 for 4 versus 8 steps. The maximum dense-output
defect is approximately 0.0078, 0.0086 and 0.0077; it does not decrease
monotonically over these runs. The output marker records successful completion
of the measurement, not a passed accuracy requirement.

These data should not be used as a reliable time-dependent prediction.
Additional step refinement and an independent investigation of coefficient
variation, constraint conditioning and dense-output defects are required.
No physical instability, cosmological transfer function or comparison with
the retuned source-free evolution follows from this result.
