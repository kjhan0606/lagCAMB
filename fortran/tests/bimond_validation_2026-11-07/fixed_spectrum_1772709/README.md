# Frozen scalar modes of the twelve local kinetic candidates

Grammar 1772709 reconstructed all twelve candidates from
../fixed_jet_1772639 at revision 70ecb54. The script compared the smallest
kinetic eigenvalue at the archived wavenumbers to relative tolerance 1e-18.
For each mode it checked the normalized residual of the original quadratic
eigenproblem against 1e-28. Both checks passed. The source manifest was
verified on Grammar. Run sha256sum -c artifacts.sha256 here.

Every candidate has a growing frozen mode at k = 10000. The largest
real part of λ/k ranges from 0.15351 to 7.37330 across the twelve cases.
The state is (x, dx/dt divided by k) in time kt. Positive kinetic forms
alone therefore do not establish stable scalar propagation. Some rates
still vary substantially with k. Finite samples cannot establish the
asymptotic growth law, and a frozen background does not describe a
cosmological trajectory. These local coefficients differ between cases.
No case is cleared for generating cosmological transfer functions.
