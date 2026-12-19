# Original sourced BIMOND vector history: additional refinement

Grammar job 1782216 completed at revision `628ac0a`. The job verified its
input and artifact manifests. It refines the same unretuned candidate-1
fixture and sourced initial state used in `../vector_history_1781597`.
The eight-step endpoints reproduce the earlier archived trajectory to the
recorded precision. The successful job marker means the measurement ran;
it is not an accuracy or physical-viability certification.

| Steps | Maximum normalized stage constraint | Maximum dense-output defect |
|---:|---:|---:|
| 8 | 2.022e-6 | 7.690e-3 |
| 16 | 5.124e-7 | 5.203e-3 |
| 32 | 9.626e-8 | 2.475e-3 |

The largest normalized change at common endpoints decreases from
1.773e-5 for 8 versus 16 steps to 2.939e-6 for 16 versus 32. The largest
dense-output defect occurs in the first interval at each resolution. Its
reduction is encouraging but does not itself establish a target accuracy
or convergence over the full trajectory. The maximum bordered matrix
condition is approximately 1.39e9 in these coordinates. Source magnitude,
state normalization and the short dimensionless interval are fixture choices.

This test contains neither a complete radiation hierarchy nor primordial
initial modes. It does not establish a cosmological transfer function, a
stable BIMOND cosmology, or a physical instability. Further work must
investigate the first-interval defect and compare an independent integration
method or tighter tolerances before using this history as a prediction.
