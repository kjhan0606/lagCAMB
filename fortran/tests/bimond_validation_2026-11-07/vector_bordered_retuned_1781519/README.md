# Retuned candidate 0: bordered vector derivative check

Grammar job 1781519 completed at revision `6bb304d`; source and artifact
checksums passed. It reconstructs the retuned interaction and dust masses
with `retuned_fixture` and passes the resulting interaction object explicitly
to `BackgroundHistory`. At t=5e-6, k=10000, halving the finite-difference
step reduces the two coefficient derivative errors from 6.25e-9 to 1.56e-9
and from 1.19e-9 to 2.97e-10. The independent shift-constraint derivative
error decreases from 6.45e-11 to 1.61e-11. The original equations and
differentiated constraint satisfy the recorded algebraic residual checks.

**Metadata correction:** the archived JSON field `interaction_constant_shift`
is wrong. The source reused the name `shift` for the computed common shift
after constructing the correct interaction, so the JSON records -1.4573e-5
instead of the actual interaction offset +1.21855372431528. This affects the
report field, not the interaction object passed to the background solver.
The archived JSON is preserved without alteration. Revision `48760cd`
separates these variables for future reports. Jobs 1781585 and 1781707 build
their own interaction from the original fixture and do not use the erroneous
report field as numerical input.

This is an instantaneous constraint check on one short background history,
not evidence that a physical mode grows or that a cosmological transfer
function is valid.
