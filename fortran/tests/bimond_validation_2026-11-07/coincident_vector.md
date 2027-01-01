# Transverse momentum on a common BIMOND background

The [tensor calculation](coincident_tensor_limit.md) leaves open what
happens to the two transverse shifts when the FLRW metrics coincide.
The usual calculation for unequal metrics divides by a singular constraint
matrix in this limit. We instead start with equal scale factors, unit
lapses and identical background stresses in the positive Einstein–Hilbert
model. We assume a flat FLRW solution with no anisotropic stress or
radiation vorticity. Both dust components may carry transverse momentum.
For the motivation for studying this symmetric background see
[Milgrom (2010)](https://arxiv.org/abs/1006.3809). The equations below
use the specific interaction implemented here.

## Variables and normalization

Use ordinary proper time and a comoving mode with \(k>0\). Let \(P,Q\)
multiply the cosine in the off-diagonal spatial metrics and let \(S,T\)
multiply the sine in the contravariant shifts. Define

\[
c=(P+Q)/2,\quad s=(S+T)/2,\quad p=P-Q,\quad y=a(S-T),\quad D=k/a .
\]

The two conserved Fourier momenta \(J_o,J_t\) include the spatial average
as in [the dust Routhian](../../../camb/bimond_vector_evolution.py).
The common mode has Lagrangian \(a^3(\dot c-ks)^2/4+(J_o+J_t)s\).
Varying the shift gives \(\dot c-ks=2(J_o+J_t)/(a^3 k)\). The other
common equation expresses conservation of this momentum.

For the signed rational interaction, \(M'(0)=1/2\). Both supplementary
invariants begin at quadratic order in the perturbations. Write
\(t,q\) for their effective trace and \(S_q\) coefficients, including
the derivatives of the curvature terms at the origin. After integration
by parts our proposed relative action is

\[
L_- = \frac{a^3}{2}
\left[Bp^2 + Cy^2 + t(\dot y+4Hy+Dp)^2\right]+\frac{J_o-J_t}{2a}y ,
\]
\[
B=\frac{\dot H+3H^2}{4}-q(\dot H+4H^2),\qquad
C=-\frac{\dot H+3H^2}{4}+q(3\dot H+4H^2).
\]

In particular, the coefficient of the relative spatial metric agrees
with that of the relative tensor. The trace term involves the divergence
of the connection difference and supplies a time derivative of the shift.

## Constraints and time evolution

Set \(m=t(\dot y+4Hy+Dp)\). The two equations give

\[
Bp+Dm=0,\qquad \dot m=Hm+Cy+\frac{J_o-J_t}{2a^4}.
\]

With no supplementary terms and \(B\ne 0\), the solution is algebraic.
Here \(p=0\) and \(y=(J_o-J_t)/(2a^4B)\). Equal transverse momenta then
source only the common shear. For nonzero \(t\) and \(B\), the
[implementation](../../../camb/bimond_coincident.py) evolves \(y,m\)
using \(p=-Dm/B\) and \(\dot y=m/t-4Hy-Dp\).
This formulation stays finite at \(B+tD^2=0\). It does not settle a
crossing of \(B=0\). A zero of \(C\) also requires separate treatment
when \(t=0\). The implementation refuses these unresolved cases.

## Verification status

Seven [interface tests](../test_bimond_coincident.py) passed, including
reconstruction of the equations at two scale factors and exchange of
the two matter components. The [independent check](../verify_bimond_coincident_vector.py)
varies the original action before eliminating any vector variables.
It absorbs the constant vacuum term into each sector's total background
pressure, \(-(2\dot H+3H^2)\) in action units. It tests all four equations
and the common transverse gauge identity. Grammar job 1920021 was pending
at 21:35 KST on 1 January 2027. Its script matched the [source at
c75e24f](https://github.com/kjhan0606/lagCAMB/blob/c75e24f9dfe575eaf93fc55ee871aa24214491b5/fortran/tests/bimond_coincident_vector.sbatch).
The job requests one CPU, 2 GiB and ten minutes. It writes no snapshots.

This derivation is provisional pending the full variation. The vector
calculation cannot establish scalar stability or provide the density
and longitudinal velocity transfer functions needed for the zoom.
