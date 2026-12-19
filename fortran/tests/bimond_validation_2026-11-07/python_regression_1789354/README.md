# Nearly coincident BIMOND tensor cones

Grammar job 1789354 tested 5b5884d. All 63 tests passed, including
45 BIMOND tests and 18 default CAMB tests. The runner reused the
verified, unchanged Fortran library from 1777283. The background report
matches 1789270 byte for byte. Both checksum manifests passed in the
original run directory. The artifact manifest also passes here.

With 60 decimal digits, a nonzero log separation of order 1e-80 can
round to a unit ratio. The principal coefficient routine now requests
higher precision in this case. Exact coincidence still requires separate
constraint analysis. For ln(X) = ±1e-50 and a = b = 1, the determinant
and relative vector kinetic term at 60 digits agree with an independent
160-digit shift solve to relative error below 1e-55 for both tested
interaction derivatives (0.25 and 0.5).

At the six archived checkpoints on the two signed branches, the maximum
absolute reconstruction error is 4.217e-81 or less. All physical entries
shared with tensor_vector_checkpoints.json agree at the reported precision.
Only the reconstruction error at the final negative-Z sample differs.
The new report also includes pole weights and squared characteristic speeds.

Each sampled background still has two negative scalar kinetic directions.
The tests validate the numerical diagnostics. They do not establish a
stable cosmology or supply transfer functions for initial conditions.
