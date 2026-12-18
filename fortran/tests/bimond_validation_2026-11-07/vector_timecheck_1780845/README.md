# Evolving vector coefficients: independent time-difference check

Grammar job 1780845 tested revision `b87aa29` at code time 5e-6 and k=10000
on candidate 1. Halving the centered-difference increment reduced the
matrix-norm relative errors of K-dot and B-dot from 7.79e-6 and 7.84e-6
to 1.95e-6 and 1.96e-6. The roughly fourfold decrease is consistent with
second-order behavior for these two samples. Background energy and tadpole
residuals were below 2.3e-60 and 1.1e-57.

At this single time, the reduced vector kinetic eigenvalues are approximately
0.0250 and 0.1527 and its condition number is 6.11. These values do not
establish positivity or regularity over a time interval, complete matter
stability, or a transfer function. The job used the original timecheck
revision; later revision `42761f4` adds explicit finite checks and a relative
shift-coefficient gate. Its result does not claim those later gates ran here.
The dependent real-background bordered equation check is job 1780942.
