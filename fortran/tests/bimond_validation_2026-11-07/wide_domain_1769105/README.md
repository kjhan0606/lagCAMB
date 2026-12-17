# Interaction-function numerical range

Grammar Slurm job `1769105` independently checked the compiled Fortran
interaction from the frozen build `1768842`, whose source revision was
`221ab6296c2d709ef89dab6693099419aa740fe7`. The job verified the archived
build manifest before execution and completed with exit code `0:0`.

The script evaluated 366 signed inputs at three-decade intervals over
`1e-240 <= |Z| <= 1e306`. It compared the primitive, first derivative and
second derivative with 500-digit mpmath values. Normal floating-point results
had maximum relative errors of `4.04e-16`, `2.21e-16` and `3.47e-16`,
respectively. Subnormal outputs were checked with an absolute tolerance of two
smallest subnormal values. These are sampled inputs, not an exhaustive proof
over the entire floating-point domain.

The test script SHA256 is
`eb8cc42d425a9f70df449765aaff6638b5b482c50aedc0c73415506b126585dc`.
The Slurm script used one CPU, 2 GiB and at most 10 minutes and wrote no
simulation snapshots. This range test does not establish physical stability,
linear perturbations or cosmological transfer functions.
