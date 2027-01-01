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
principal matrices. The lower-order equation then determines the
relative perturbation.

## Relative tensor equation on the shared FLRW solution

Take both metrics to share a flat FLRW solution with identical
isotropic background stresses. Let \(H=\dot a/a\) in the common proper
time and \(d=h-\hat h\) for one transverse polarization. Use the action
normalization of the [symbolic implementation](../../../camb/bimond_symbolic.py).
The two Einstein–Hilbert terms, their isotropic matter terms and the
constant vacuum term give the usual on-shell tensor action for each
metric. In the relative channel the coefficient of the GR action is
\(a^3/8\) for \(\dot d^2-a^{-2}(\partial_z d)^2\).
[Quadratic GR tensor action, Eq. (2.3)](https://doi.org/10.1007/JHEP08(2022)225).

Write \(\eta_q\) for the effective coefficient multiplying \(S_q\) in
the quadratic action. For the combined argument of the current code
the coefficient is \(\mathrm{sq\_weight}/2 -\mathrm{sq\_curvature}\,
\mathrm{sq\_centre}-\mathrm{mixed\_curvature}\,\mathrm{trace\_centre}\).
At coincident metrics the connection-difference term cancels the two
derivative-squared terms. The remaining terms before integration by
parts are

\[
\frac{L_{\rm rel}}{a^3}=(2\eta_q-1/2)H d\dot d-\eta_qH^2d^2.
\]

Integrating the mixed term by parts gives \(L_{\rm rel}=a^3 B d^2\)
with \(B=(1/4-\eta_q)\dot H+(3/4-4\eta_q)H^2\). The source-free
equation sets \(d=0\) wherever \(B\ne0\). For pure radiation, pure matter
and de Sitter expansion the coefficient can vanish at \(\eta_q=1/8\),
\(3/20\) and \(3/16\), respectively. At constant scale factor the
coefficient is zero. The result describes the relative tensor on the
common background and leaves the scalar and vector constraints open.

[The full-action check](../verify_bimond_coincident_tensor_constraint.py)
evaluates the connection invariants with the archived symbolic generator
and verifies the cancellation and the remaining coefficient. Grammar
job 1919708 pins lagCAMB revision `8a01098196a797cee084234280285674ac226ce8`.
It requests one CPU, 2 GiB and up to ten minutes of symbolic calculation.
The calculation was pending at submission. The scheduled output consists
of the symbolic coefficients and logs.
