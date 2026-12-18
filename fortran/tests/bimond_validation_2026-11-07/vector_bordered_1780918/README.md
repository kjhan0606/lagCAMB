# Extended manufactured bordered vector tests

Grammar job 1780918 tested revision `3b98f5c`; all five tests passed. In
addition to a regular zero-shift-coefficient point and conservation-source
fixture, the suite compares the bordered RHS to a direct symbolic variation
of a general time-dependent quadratic action and rejects a singular crossing
and nonfinite condition limit. Astra reviewed the differentiated constraint
and source signs. Gates for shift algebraicity use each matrix's own scale.

Job 1780908 failed the new direct-variation test because substituting the
numerical time changed the unknown shift function before solving for it.
Revision `3b98f5c` replaces the independent fields and derivatives with
symbols before substituting values. The failure and output remain on Grammar.

These are manufactured-state checks. An actual BIMOND trajectory, numerical
integration through a shift crossing, and constrained intermediate stages
remain untested. A generic RK stage is not guaranteed to pass the RHS's
on-constraint-state gate; integration must address this explicitly.
