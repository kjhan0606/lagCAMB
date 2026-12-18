# CAMB regression after adding bordered scalar evolution

Grammar 1780108 ran revision `3a543a9` in an isolated directory. The
script reused the verified Fortran library from build 1777283 after
checking the library checksum and the Fortran and forutils source
identity. The current Python package came from the pinned revision.

The bordered algebra and synthetic crossing tests passed 5 cases. The
sampled-pole guard passed 3 cases. The existing BIMOND background suite
passed 13 tests and the default CAMB suite passed 18 tests. These tests
do not establish a viable BIMOND cosmology or a transfer function.
The later revision `92bab80` added one two-shift synthetic test and
checks the bordered linear-solve residual. The later changes were not
part of this job. Their local unit tests passed separately.

The preceding job 1780052 failed because its isolated archive omitted
the CAMB high-ell template. Revision `3a543a9` included that file. Both
jobs are preserved. The result manifest covers the logs and report;
the source manifest records the tested source files and library.
