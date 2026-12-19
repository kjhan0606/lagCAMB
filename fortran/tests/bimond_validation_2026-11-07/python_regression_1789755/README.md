# Large scalar expressions in the BIMOND reduction

Grammar 1789755 tested 1e20b98. All 47 BIMOND and 18 default CAMB
tests passed. The tensor and vector checkpoint report and the
background report match [1789354](../python_regression_1789354/) byte
for byte. The runner checked the unchanged Fortran library from
1777283. Both manifests passed in the job directory. The artifact
manifest also passes here.

The original retuned spectrum calculation 1781669 exceeded the Python
recursion limit when compiling the density reconstruction. The
[spectrum calculation](../retuned_spectrum_1781990/) omitted this
reconstruction. For long scalar sums the evaluator now compiles the
individual terms together and calls mpmath.fsum at the active precision.
It leaves the recursion limit and matrix output shapes unchanged.

The regression compares a 4096-term geometric polynomial against its
closed form at real and complex arguments. It reuses the same compiled
expression at 40 and 80 decimal digits. The tests also check missing
inputs, short sums and column matrices. This exercises the compiler
path. The physical dust continuity relation needs a separate comparison.
