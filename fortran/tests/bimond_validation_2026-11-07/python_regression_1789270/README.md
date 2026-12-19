# Signed rational interaction near zero

Grammar 1789270 ran 07010c6 and compared the primitive to 2b59001.
At Z = ±1e-200 and M0 = 0, the previous evaluator lost the entire
increment. The ratio M/Z changed from 0 to 0.5 at both 40 and 80
decimal digits. See primitive.log for the less extreme ±1e-60 case.
The four derivative values agree exactly between implementations at
these test points. The implementation still rejects Z = 0 because the
higher derivatives diverge there.

For |Z| ≤ 1 the code now evaluates the integral of M' as
(Z/2) 2F1(1, 2, 3, -sqrt(|Z|)/4). Independent quadrature after the
substitution Z' = Z u² checks both signs below, at and above the switch.
An offset test checks the additive constant and derivative invariance.

All 61 tests passed (12 interaction, spherical and characteristic tests,
6 vector, 9 bordered scalar, 3 crossing, 13 BIMOND background and 18
default CAMB). The Python source was staged from the tested revision.
The runner verified and reused the unchanged Fortran library from
1777283. The separate opposite-sign background report matches the
archived 1780108 report byte for byte. The CAMB test warnings about
Halofit and lmax also appear in that earlier run.

Source and artifact manifests passed in the run directory. The artifact
manifest can also be checked here. This regression covers numerical
evaluation. It does not validate primordial modes, cosmological transfer
functions or matching to nonlinear gravity.
