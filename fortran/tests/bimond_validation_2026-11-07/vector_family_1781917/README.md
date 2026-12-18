# Restricted BIMOND vector principal-family classification

Grammar job 1781917 completed at revision `f0825c4`; its source and artifact
manifests passed. An earlier job, 1781871, verified the symbolic matrix
identities but failed when a numerically equivalent expression was not
simplified before conversion. The rerun simplified that expression, repeated
the checks and completed both examples.

For the positive-Einstein–Hilbert, anchored-curvature action and a fixed FLRW
background, the calculation derives the transverse principal matrices from
the original action. It verifies the algebraic common-shift denominator,
the reduced vector matrices, tensor identities, and the quartic characteristic
and discriminant. In the regular region `u,L,l,beta > 0`, the `alpha < 0`
branch has one positive squared growth rate. For `alpha > 0` and `d != 0`,
both squared rates are negative. The symbols and exact coefficients are in
`vector_family.json`; degenerate boundaries require separate treatment.

The previous candidate has `q=-1/4` and squared rates approximately
-6.25245 and +0.0689638. Keeping the same geometric ratios and changing
only the effective coefficient to `q=1/16` gives positive vector and tensor
kinetic eigenvalues, positive tensor gradient eigenvalues and negative
squared vector rates approximately -1.21313 and -0.024640. This is a local
coefficient-space counterexample to a universal principal growth claim.

The second example is **not** an on-shell cosmological model: its background,
positive matter densities, scalar constraints, global action and evolution
have not been solved. Moreover, the frozen reduced energy is indefinite when
the reduced D form is positive; absence of an exponentially growing frozen
root does not establish positive energy or stability. This result does not
give initial conditions or exclude growth in the full time-dependent system.
