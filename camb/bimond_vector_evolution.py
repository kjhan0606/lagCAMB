"""Unreduced BIMOND vector equations on an evolving FLRW background.

This diagnostic constructs the finite-wavenumber gravitational action in
ordinary spatial-shear gauge and retains the common shift as an algebraic
field. Conserved transverse dust momenta enter as sources. Background
constraints, invertibility and a physical Boltzmann hierarchy must be
checked by the caller; this module alone does not compute transfer functions.
The ordinary nonzero transverse momentum extends the scalar model's
irrotational dust clock to independent particle dust. Homogeneous radiation
enters the background, while radiation vorticity and anisotropic stress are
absent. In this P=0 gauge the homogeneous radiation vector term vanishes;
it must be restored for an unfixed gauge-identity audit.
"""

from dataclasses import dataclass

import sympy as sp


@dataclass(frozen=True)
class VectorRouthian:
    """Unreduced coefficients of K*qdd + (Kdot+B-B.T)*qd + (Bdot-D)*q = source."""

    fields: tuple
    velocities: tuple
    momenta: tuple
    lagrangian: sp.Expr
    kinetic: sp.Matrix
    mixed: sp.Matrix
    potential: sp.Matrix
    kinetic_dot: sp.Matrix
    mixed_dot: sp.Matrix
    source: sp.Matrix


def vector_routhian(action, background_system):
    """Construct exact raw blocks; potentially expensive, call on a compute node.

    The supplied vector action must describe the same fixed BIMOND interaction
    and conventions as background_system. Fields are Q, common shift S, and
    relative shift R=S-T. Momentum sources are canonical Fourier-mode momenta
    after spatial averaging. Background-only terms in the dust Routhians do not
    enter the linear vector equations and are omitted here.
    """
    if action.sector != "vector" or action.include_matter:
        raise ValueError("Expected the gravitational vector action")
    for name in ("a", "b", "X", "U", "V", "W", "a0bar", "Mbar", "Mprime", "Msecond"):
        if action.symbols[name] != background_system.symbols[name]:
            raise ValueError(f"Incompatible background symbol: {name}")
    for name in ("trace_weight", "sq_weight", "trace_centre", "sq_centre", "trace_curvature", "sq_curvature", "mixed_curvature"):
        if action.symbols.get(name) != background_system.symbols.get(name):
            raise ValueError(f"Incompatible interaction symbol: {name}")
    if action.Z0 != background_system.z:
        raise ValueError("Vector and background actions have different interaction arguments")
    P, S, Q, T = action.fields
    Pd, Sd, Qd, Td = action.time_derivatives
    Pz, Sz, Qz, Tz = action.spatial_derivatives
    R, Rd = sp.symbols("R_shift R_shift_dot", real=True)
    po, pt = sp.symbols("vector_p_ordinary vector_p_twin", real=True)
    k = background_system.symbols["k"]
    cosine, sine = sp.symbols("mode_cosine mode_sine", real=True)
    modes = {P: 0, Pd: 0, Pz: 0, Q: Q * cosine, Qd: Qd * cosine, Qz: -k * Q * sine,
             S: S * sine, Sd: Sd * sine, Sz: k * S * cosine,
             T: (S - R) * sine, Td: (Sd - Rd) * sine, Tz: k * (S - R) * cosine}
    raw = sp.expand(action.lagrangian2.subs(modes, simultaneous=True))
    gravity = sp.expand((raw.subs({cosine: 1, sine: 0}) + raw.subs({cosine: 0, sine: 1})) / 2)
    lagrangian = gravity + po * S + pt * (S - R)
    fields, rates = (Q, S, R), (Qd, Sd, Rd)
    K = sp.hessian(lagrangian, rates)
    B = sp.Matrix([[sp.diff(lagrangian, speed, item) for item in fields] for speed in rates])
    D = sp.hessian(lagrangian, fields)
    if any(sp.expand(K[1, i]) != 0 for i in range(3)) or sp.expand(B[1, 1]) != 0:
        raise ValueError("The common shift is not algebraic")
    source = sp.Matrix([sp.diff(lagrangian, item).subs({field: 0 for field in fields + rates}) for item in fields])
    if source != sp.Matrix([0, po + pt, -pt]):
        raise ValueError("Unexpected transverse momentum sources")
    return VectorRouthian(fields, rates, (po, pt), lagrangian, K, B, D,
                          K.applyfunc(background_system.dt), B.applyfunc(background_system.dt), source)
