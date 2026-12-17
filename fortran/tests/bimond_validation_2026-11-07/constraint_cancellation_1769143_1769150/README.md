# Cancellation in the BIMOND lapse constraint

Grammar job 1769143 reproduced the original double-precision evaluation of
`2*Z*M'(Z)-M(Z)` using the verified lagCAMB build 1768842. The relative error
was approximately 6.19e-6 at `Z=±1e24`, and the computed result was zero at
`Z=±1e40` where the 100-digit reference was ±89.1034037197618.

Revision `90424089cbe6071fc9d349f30cd5288cb8747613` uses an algebraically
equivalent expression for the large-argument term and evaluates the
small-argument primitive without its additive constant before the final
subtraction. Both the Fortran background energy constraint and Python initial
lapse-rate root use the same stable term. The original three-element
interaction-function interface is preserved.

Grammar job 1769150 built the pinned revision and forutils revision
`1e4a56713c1b42c3d007fa175b8a32ccf7803cb3` in an isolated directory. All 12
BIMOND tests, all 18 default CAMB tests, and the nine independent tensor
principal-symbol checks passed. The cancellation regression compares both
signs and two additive constants with 500-digit values over ten magnitudes
from 1e-240 through 1e306 at relative tolerance 2e-12. It includes points on
both sides of the small-argument series boundary. The artifact manifest was
verified after the job completed. No cosmological IC products or simulation
snapshots were created. The tested action's tensor instability remains a
separate physical limitation.
