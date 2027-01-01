# Tensor response for coincident BIMOND metrics

Consider the positive Einstein–Hilbert branch with the signed rational
interaction and coincident flat FLRW metrics. The connection difference
is zero in the background. Because the argument \(Z\) is quadratic in
the connection difference, \(Z\) starts at second order in the metric
perturbations. The interaction therefore has a quadratic term from
\(M(Z)-M(0)=Z/2+O(|Z|^{3/2})\). The coefficient follows from the
limiting value of \(M'\).

In the [principal matrices](../../../camb/bimond_history.py) the two
scale factors agree and the lapse ratio is one. Both matrices have
eigenvalue one for the common tensor perturbation and eigenvalue
\(1-2M'\) for the relative tensor perturbation. At \(Z=0\) the relative
mode has zero coefficients for both second derivatives. The two
supplementary invariants in the current action leave this result
unchanged. The connection trace vanishes at first order for the tensor
polarization. The supplementary contraction denoted by \(S_q\) has a
principal tensor term proportional to \(-5B^2+6AB-A^2\), with \(A=B\)
on coincident metrics. Both supplementary invariants start at second
order. Their fixed curvature terms can only change the weights of the
same second-order invariants in the quadratic action.
[Symbolic principal-matrix check](../verify_bimond_sq_interaction.py).

The same coefficient appears in the isolated spherical force law.
Write \(x\) for the difference in Newtonian accelerations and \(y\) for
the difference in BIMOND accelerations, each expressed as a positive
magnitude in units of \(a_0\). The spherical branch satisfies
\(x/y = 1-2M'(y^2)=y/(4+y)\). The common-metric tensor matrices evaluated
at this derivative have the same relative eigenvalue. The algebraic
comparison uses the spherical force only to set the derivative in the
tensor matrices.

The [regression test](../test_bimond_characteristics.py) checks this
identity at three finite contrasts. It also checks that the ordinary
response at finite contrast has a pole with unit squared speed and
weight \((1+y/x)/2\). The weight diverges toward the zero-field limit.
At the exact limit the two-mode pole calculation rejects the singular
principal matrices. A cosmological calculation on this branch requires
a separate constraint analysis of the relative perturbation before it
can supply a general tensor transfer function.
