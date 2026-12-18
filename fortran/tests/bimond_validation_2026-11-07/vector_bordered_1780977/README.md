# Manufactured vector evolution through a shift crossing

Grammar job 1780977 tested revision `bac9e31`; all six tests passed. An
independent Astra review confirmed the affine source augmentation and the
constraint-derivative identity, and prompted separate tracking of internal
stage and endpoint constraints. The test evolves a manufactured action with
nonzero conserved momentum, using 7 and 15 Gauss-collocation intervals.
The shift coefficient vanishes inside an interval in both cases. Relative to
the exact endpoint solution, the state norm error falls from 1.46e-7 to
1.63e-9. The maximum internal-stage constraint residual falls from 1.87e-4
to 1.15e-5; endpoint residuals are at the 60-digit roundoff level for this
particular linear-time constraint.

An earlier job 1780953 failed only because it required the finer of two
roundoff-level endpoint residuals to be strictly smaller. The assertion was
changed to a roundoff-aware bound and the stronger 7/15-step source and stage
checks were subsequently added. The earlier result remains on Grammar.

This is an analytic manufactured problem, not an integration of an actual
BIMOND cosmology. Small endpoint constraint residuals in this special case
must not substitute for monitoring stages and dense output on real backgrounds.
