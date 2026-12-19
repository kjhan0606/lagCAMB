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

    def bordered_derivatives(self, background_system):
        """Return B double-dot and D dot along the supplied on-shell flow.

        Use the same background system that generated these blocks. This
        symbolic construction can be expensive and belongs on a compute node.
        """
        return (self.mixed_dot.applyfunc(background_system.dt), self.potential.applyfunc(background_system.dt))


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
    for name in (
        "trace_weight",
        "sq_weight",
        "trace_centre",
        "sq_centre",
        "trace_curvature",
        "sq_curvature",
        "mixed_curvature",
    ):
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
    modes = {
        P: 0,
        Pd: 0,
        Pz: 0,
        Q: Q * cosine,
        Qd: Qd * cosine,
        Qz: -k * Q * sine,
        S: S * sine,
        Sd: Sd * sine,
        Sz: k * S * cosine,
        T: (S - R) * sine,
        Td: (Sd - Rd) * sine,
        Tz: k * (S - R) * cosine,
    }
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
    return VectorRouthian(
        fields,
        rates,
        (po, pt),
        lagrangian,
        K,
        B,
        D,
        K.applyfunc(background_system.dt),
        B.applyfunc(background_system.dt),
        source,
    )


def _bordered_vector_solve(
    kinetic,
    mixed,
    potential,
    kinetic_dot,
    mixed_dot,
    mixed_ddot,
    potential_dot,
    state,
    source,
    *,
    tolerance="1e-30",
    max_condition="1e40",
    require_constraint=True,
):
    """Evaluate constrained vector rates without dividing by the shift coefficient.

    Fields are (Q,S,R), with state (Q,R,Qdot,Rdot,S). The source must be
    time-independent. Differentiating the common-shift constraint gives a
    bordered 3-by-3 solve for (Qddot,Rddot,Sdot), which remains applicable
    when the instantaneous shift coefficient crosses zero if the full system
    is regular. Callers must use sufficient precision, supply on-shell
    coefficient derivatives, and monitor the constraint along integration.
    No regularization or projection is performed. This evaluates states on
    the constraint surface; generic Runge-Kutta predictor stages can leave
    that surface and require a constraint-consistent integration method.
    """
    import mpmath as mp

    matrices = [mp.matrix(x) for x in (kinetic, mixed, potential, kinetic_dot, mixed_dot, mixed_ddot, potential_dot)]
    K, B, D, Kd, Bd, Bdd, Dd = matrices
    y, f = mp.matrix(state), mp.matrix(source)
    if any((matrix.rows, matrix.cols) != (3, 3) for matrix in matrices) or y.rows != 5 or y.cols != 1:
        raise ValueError("Expected 3x3 vector blocks and a five-component state")
    if (f.rows, f.cols) != (3, 1) or any(not mp.isfinite(value) for matrix in matrices + [y, f] for value in matrix):
        raise ValueError("Vector blocks, state and source must be finite")
    tol, limit = mp.mpf(tolerance), mp.mpf(max_condition)
    if not mp.isfinite(tol) or not mp.isfinite(limit) or not 0 < tol < 1 or limit <= 1:
        raise ValueError("Invalid vector tolerance or condition limit")
    for matrix in (K, Kd):
        entries = [matrix[1, i] for i in range(3)] + [matrix[i, 1] for i in range(3)]
        if max(map(abs, entries)) > tol * max(1, mp.norm(matrix)):
            raise ValueError("The common shift is not an algebraic variable")
    for matrix in (B, Bd):
        if abs(matrix[1, 1]) > tol * max(1, mp.norm(matrix)):
            raise ValueError("The common shift has a nonzero self-mixed term")
    dyn = (0, 2)
    x, velocity, shift = mp.matrix([y[0], y[1]]), mp.matrix([y[2], y[3]]), y[4]
    H, G, Gd = Kd + B - B.T, Bd - D, Bdd - Dd
    C = mp.matrix([[H[1, i] for i in dyn]])
    Cd = mp.matrix([[(Bd - Bd.T)[1, i] for i in dyn]])
    R = mp.matrix([[G[1, i] for i in dyn]])
    Rd = mp.matrix([[Gd[1, i] for i in dyn]])
    A, Ad = G[1, 1], Gd[1, 1]
    residual = A * shift + (R * x)[0] + (C * velocity)[0] - f[1]
    constraint_scale = max(1, abs(A * shift), abs((R * x)[0]), abs((C * velocity)[0]), abs(f[1]))
    if require_constraint and abs(residual) > tol * constraint_scale:
        raise ValueError("Vector state violates the common-shift constraint")
    system = mp.matrix(3, 3)
    rhs = mp.matrix(3, 1)
    for row, i in enumerate(dyn):
        for col, j in enumerate(dyn):
            system[row, col] = K[i, j]
        system[row, 2] = H[i, 1]
        rhs[row] = f[i] - sum(H[i, j] * velocity[col] + G[i, j] * x[col] for col, j in enumerate(dyn)) - G[i, 1] * shift
    for col in range(2):
        system[2, col] = C[col]
    system[2, 2] = A
    rhs[2] = -(Cd * velocity)[0] - (Rd * x)[0] - (R * velocity)[0] - Ad * shift
    singular = mp.svd(system, compute_uv=False)
    if min(singular) <= 0:
        raise ValueError("Singular bordered vector system")
    condition = max(singular) / min(singular)
    if not mp.isfinite(condition) or condition > limit:
        raise ValueError("Unresolved bordered vector system")
    solved = mp.lu_solve(system, rhs)
    linear_residual = mp.norm(system * solved - rhs) / max(1, mp.norm(rhs), mp.norm(system) * mp.norm(solved))
    if linear_residual > tol:
        raise ValueError("Bordered vector solve did not meet the residual gate")
    return mp.matrix([velocity[0], velocity[1], solved[0], solved[1], solved[2]]), {
        "constraint_residual": abs(residual) / constraint_scale,
        "linear_residual": linear_residual,
        "bordered_condition": condition,
    }


def bordered_vector_rhs(
    kinetic,
    mixed,
    potential,
    kinetic_dot,
    mixed_dot,
    mixed_ddot,
    potential_dot,
    state,
    source,
    *,
    tolerance="1e-30",
    max_condition="1e40",
):
    """Evaluate the vector RHS at a state satisfying the original constraint."""
    return _bordered_vector_solve(
        kinetic,
        mixed,
        potential,
        kinetic_dot,
        mixed_dot,
        mixed_ddot,
        potential_dot,
        state,
        source,
        tolerance=tolerance,
        max_condition=max_condition,
    )


def bordered_vector_operator(
    kinetic,
    mixed,
    potential,
    kinetic_dot,
    mixed_dot,
    mixed_ddot,
    potential_dot,
    source,
    *,
    tolerance="1e-30",
    max_condition="1e40",
):
    """Return an affine evolution matrix and the undifferentiated constraint.

    The augmented state is (Q,R,Qdot,Rdot,S,1). Off-constraint collocation
    stages are permitted, but their constraint drift must be monitored by the
    integrator. The source is fixed in time. A verified differentiated
    constraint does not by itself establish an accurate evolution.
    """
    import mpmath as mp

    blocks = (kinetic, mixed, potential, kinetic_dot, mixed_dot, mixed_ddot, potential_dot)
    f, zero = mp.matrix(source), mp.zeros(5, 1)
    options = dict(tolerance=tolerance, max_condition=max_condition, require_constraint=False)
    offset, offset_diagnostics = _bordered_vector_solve(*blocks, zero, f, **options)
    maximum_linear_residual = offset_diagnostics["linear_residual"]
    maximum_condition = offset_diagnostics["bordered_condition"]
    matrix = mp.zeros(6)
    for column in range(5):
        basis = mp.zeros(5, 1)
        basis[column] = 1
        rate, basis_diagnostics = _bordered_vector_solve(*blocks, basis, mp.zeros(3, 1), **options)
        maximum_linear_residual = max(maximum_linear_residual, basis_diagnostics["linear_residual"])
        maximum_condition = max(maximum_condition, basis_diagnostics["bordered_condition"])
        matrix[:5, column] = rate
    matrix[:5, 5] = offset
    Kd, B, D, Bd, Bdd, Dd = (
        mp.matrix(x) for x in (kinetic_dot, mixed, potential, mixed_dot, mixed_ddot, potential_dot)
    )
    H, G, Gd = Kd + B - B.T, Bd - D, Bdd - Dd
    Hdot = Bd - Bd.T  # The common-shift row of Kdot is identically zero.
    constraint = mp.matrix([[G[1, 0], G[1, 2], H[1, 0], H[1, 2], G[1, 1], -f[1]]])
    constraint_dot = mp.matrix([[Gd[1, 0], Gd[1, 2], Hdot[1, 0], Hdot[1, 2], Gd[1, 1], 0]])
    residual = mp.norm(constraint_dot + constraint * matrix) / max(
        1, mp.norm(constraint_dot), mp.norm(constraint) * mp.norm(matrix)
    )
    if residual > mp.mpf(tolerance):
        raise ValueError("Bordered vector constraint derivative identity failed")
    diagnostics = {
        "constraint_derivative_residual": residual,
        "maximum_linear_residual": maximum_linear_residual,
        "bordered_condition": maximum_condition,
    }
    return matrix, constraint, diagnostics
