# BIMOND invariant at equal expansion rates

Write D = U − V and s = exp(2 log(b N / (a X))). The invariant reduces to

    Z = 1.5 / a0bar² × [2 D² + (s − 1) V (W − D)].

At U = V the first term vanishes. For W = 0 the evaluator must reject
the excluded surface before assessing the Hessian. The probe lowers zmin
to 1e-20 and relaxes the condition limit to expose roundoff at that surface.
The regression test uses the default condition limit. At W = ±1e-6 the
probe tests the signed result against the reduced expression.

Grammar job 1777278 ran check.py against build 1769150 (9042408).
For U = V = 1.1 and W = 0 the expanded polynomial gave a spurious
6.66e-16. The default zmin of 1e-12 would have excluded that value.
At U = V = 1.5 the relative error was about 7.20e-10 for the two
nonzero W values.

Revision 896ed9e factors the polynomial and uses the same variables in
the velocity derivatives and Python inverse. Near s = 1 the Fortran
routine evaluates s − 1 with the hyperbolic sine identity.
The action and all default rejection thresholds are unchanged.

Grammar 1777283 built 896ed9e with forutils 1e4a5671 in isolation.
All 13 BIMOND tests, 18 default CAMB tests and 9 tensor checks passed.
Grammar 1777287 verified the artifact manifest and repeated the probe.
All three zero cases reached the excluded surface. The maximum relative
error for the six nonzero cases fell from 7.20e-10 to 2.22e-16.
The tensor checks verify the identities, including the instability
criterion. They do not establish a viable cosmological transfer function.
