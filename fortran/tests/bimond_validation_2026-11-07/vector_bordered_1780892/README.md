# Manufactured bordered vector equation tests

Grammar job 1780892 tested revision `664a3c9`. All three tests passed: a
time-dependent manufactured action with conserved sources, a regular point
where the common-shift coefficient vanishes, and rejection of a singular
bordered system. They validate algebra at selected states, not a numerical
integration through a crossing or an actual BIMOND background.

Astra independently checked the differentiated constraint signs. Generic
Runge-Kutta predictor states need not satisfy the original constraint to
1e-30, so a constraint-consistent method or separate stage treatment is
required before using this RHS in an integrator. Later revisions add further
coefficient and direct-variation checks.
