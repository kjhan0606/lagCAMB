"""Transverse modes on a shared flat FLRW solution of positive-EH BIMOND.

The two metrics and their background stresses coincide. These equations
use M'(0)=1/2, constant effective interaction weights, and the Fourier
momentum convention of bimond_vector_evolution.vector_routhian. They do
not apply to merely coincident light cones on distinct backgrounds.
"""

from dataclasses import dataclass

import mpmath as mp


def effective_weights(trace_weight, sq_weight, trace_centre, sq_centre, trace_curvature, sq_curvature, mixed_curvature):
    """Linear coefficients of the two invariants at zero connection difference."""
    return (
        trace_weight / 2 - trace_curvature * trace_centre - mixed_curvature * sq_centre,
        sq_weight / 2 - sq_curvature * sq_centre - mixed_curvature * trace_centre,
    )


def relative_coefficients(h, h_dot, eta_q):
    """Coefficients B of (P-Q)^2 and C of a^2 (S-T)^2 after integration by parts."""
    base = (h_dot + 3 * h**2) / 4
    return base - eta_q * (h_dot + 4 * h**2), -base + eta_q * (3 * h_dot + 4 * h**2)


@dataclass(frozen=True)
class CoincidentVector:
    """One nonzero Fourier mode at a given ordinary proper time.

    Call at each integration stage with the current a, H and dH/dt.
    The common shear is d[(P+Q)/2]/dt - k(S+T)/2. The relative variables
    are p=P-Q, y=a(S-T), m=eta_trace*(dy/dt + 4*H*y + k*p/a).
    The momentum of y in the spatially averaged action is a^3*m.
    """

    h: mp.mpf
    physical_k: mp.mpf
    eta_trace: mp.mpf
    b: mp.mpf
    c: mp.mpf
    common_shear: mp.mpf
    source: mp.mpf

    @classmethod
    def at(cls, a, h, h_dot, k, eta_trace, eta_q, ordinary_momentum=0, twin_momentum=0):
        values = [mp.mpf(x) for x in (a, h, h_dot, k, eta_trace, eta_q, ordinary_momentum, twin_momentum)]
        a, h, h_dot, k, eta_trace, eta_q, po, pt = values
        if not all(map(mp.isfinite, values)) or a <= 0 or k <= 0:
            raise ValueError("Require finite inputs, a positive scale factor and a nonzero positive comoving k")
        b, c = relative_coefficients(h, h_dot, eta_q)
        # Subtraction near a rank change can leave an apparent pivot at roundoff.
        scale = abs(h_dot) + 4 * h**2
        if abs(b) <= 64 * mp.eps * scale * (1 + abs(eta_q)):
            raise ValueError("Unresolved relative metric constraint B")
        if not eta_trace and abs(c) <= 64 * mp.eps * scale * (1 + 3 * abs(eta_q)):
            raise ValueError("Unresolved algebraic shift constraint C")
        return cls(h, k / a, eta_trace, b, c, 2 * (po + pt) / (a**3 * k), (po - pt) / (2 * a**4))

    def algebraic(self):
        """Return (p,y) when the trace term vanishes and both constraints fix the fields."""
        if self.eta_trace:
            raise ValueError("A nonzero trace coefficient requires relative initial data")
        return mp.mpf(0), -self.source / self.c

    def rates(self, y, m):
        """Return (dy/dt, dm/dt, p) without dividing by B + eta_trace*(k/a)^2."""
        if not self.eta_trace:
            raise ValueError("The relative vector is algebraic for zero trace coefficient")
        y, m = mp.mpf(y), mp.mpf(m)
        if not (mp.isfinite(y) and mp.isfinite(m)):
            raise ValueError("Nonfinite vector state")
        p = -self.physical_k * m / self.b
        return m / self.eta_trace - 4 * self.h * y - self.physical_k * p, self.h * m + self.c * y + self.source, p
