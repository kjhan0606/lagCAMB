# Recovery preflight for the evolving scalar probes

Grammar 1779448 ran the test path of b2cce0c against job 1779147 while
that job was live. Candidate 0 passed the scalar summary checks and the
three curvature comparisons. Its archived bytes match reused.sha256.
The test identified indices 1 through 11 as pending at that time.
It also detected an incomplete JSON record and rejected a copy with the
wrong trace curvature. No independent integration ran in this preflight.

The scheduler permits 1779454 after an unsuccessful exit of 1779147.
The script requires accounting state TIMEOUT before starting any solver.
It rechecks the original sources and scans the final set of completed
cases. It runs only missing or truncated cases in a new directory with
up to four separate processes. Job 1779455 checks the combined set on
success. The original successful path uses 1779201. The preflight does
not certify the parallel solver or the full set of trajectories.
