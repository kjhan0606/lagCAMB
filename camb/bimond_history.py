"""Arbitrary-precision background and scalar fundamental-matrix diagnostics.

This is a finite-interval evolution of the positive-Einstein--Hilbert research
candidate, not a cosmological transfer function. Identity initial data define
basis responses, not physical primordial modes. No ghost directions are
removed. The complete local operator, matter inventory, gauge, and admission
gates are inherited from ``bimond_scalar``.

Background and scalar evolution are one-way coupled at linear order. A dense
high-precision background supplies every scalar collocation point. Background
constraints are monitored without projection; matter continuity is integrated
analytically. All expensive work occurs on explicit construction/call.
"""

from bisect import bisect_right
from dataclasses import dataclass
from typing import Any

import mpmath as mp
import sympy as sp


class HistoryDomainError(ValueError):
    """The requested diagnostic history left its admitted numerical domain."""


def exact_number(value, name):
    """Accept exact symbolic numbers or declared decimals, never binary64 seeds."""
    if isinstance(value, (bool, float, sp.Float)):
        raise TypeError(f"{name} must be an exact number or decimal string, not a floating-point seed")
    if isinstance(value, sp.Expr):
        if value.free_symbols or value.has(sp.Float):
            raise ValueError(f"{name} must be an exact closed symbolic expression")
        result = mp.mpf(str(value.evalf(mp.mp.dps + 5)))
    elif isinstance(value, (str, int)):
        result = mp.mpf(value)
    else:
        raise TypeError(f"{name} must be an integer, decimal string, or exact SymPy expression")
    if not mp.isfinite(result):
        raise ValueError(f"{name} must be finite")
    return result


@dataclass(frozen=True)
class SignedRationalInteraction:
    """The audited research function M'=2/(4+sqrt(|Z|)), with explicit signed continuation."""

    m0: Any = "0"

    def jet(self, z):
        z = mp.mpf(z)
        if not mp.isfinite(z):
            raise HistoryDomainError("Interaction argument must be finite")
        if z == 0:
            raise HistoryDomainError("Interaction derivatives are singular at Z=0")
        y, sign = mp.sqrt(abs(z)), mp.sign(z)
        denominator = 4 + y
        # x - log(1+x) loses the entire O(x**2) term near zero. Integrating
        # M' with x = sqrt(|Z|)/4 gives Z/2 * 2F1(1,2;3;-x) on both sides.
        if y <= 1:
            increment = z / 2 * mp.hyp2f1(1, 2, 3, -y / 4)
        else:
            increment = sign * (4 * y - 16 * mp.log1p(y / 4))
        return (
            exact_number(self.m0, "M0") + increment,
            2 / denominator,
            -sign / (y * denominator**2),
            1 / (2 * y**3 * denominator**2) + 1 / (y**2 * denominator**3),
            -sign
            * (3 / (4 * y**5 * denominator**2) + 3 / (2 * y**4 * denominator**3) + 3 / (2 * y**3 * denominator**4)),
        )


@dataclass(frozen=True)
class SphericalForces:
    """Inward ordinary and twin accelerations in units of a0 for a regular spherical source."""

    ordinary: mp.mpf
    twin: mp.mpf


def spherical_force_limits(ordinary_newtonian, twin_newtonian) -> tuple[SphericalForces, SphericalForces]:
    """Return positive-EH rational and opposite-EH simple-nu local limits, in that order.

    Assume nonnegative enclosed masses, common Minkowski background, no external
    field, and regular central flux. The input accelerations are separate positive
    Newtonian magnitudes in units of a0. These are local field checks only.
    """
    a = mp.mpf(ordinary_newtonian)
    b = mp.mpf(twin_newtonian)
    if not all(mp.isfinite(x) and x >= 0 for x in (a, b)):
        raise ValueError("Require finite nonnegative Newtonian accelerations")
    delta = a - b
    x = abs(delta)
    if not x:
        equal = SphericalForces(a, b)
        return equal, equal
    # Positive EH: sum is Newtonian, y = |g - g_twin|/a0 obeys
    # x = [1 - 2 M'(y**2)] y = y**2/(4+y). Rationalize (y-x)/2.
    extra = mp.sign(delta) * 4 / (1 + mp.sqrt(1 + 16 / x))
    # Opposite EH: difference is Newtonian, both sectors share the phantom force.
    shared = mp.sign(delta) * 2 / (1 + mp.sqrt(1 + 4 / x))
    return SphericalForces(a + extra, b - extra), SphericalForces(a + shared, b + shared)


@dataclass(frozen=True)
class TensorVectorPrincipal:
    """Principal matrices and the constrained relative-vector kinetic term."""

    s: mp.mpf
    t: mp.mpf
    m: mp.mpf
    tensor_kinetic: mp.matrix
    tensor_gradient: mp.matrix
    vector_shift_determinant: mp.mpf
    vector_relative_kinetic: mp.mpf | None


def tensor_characteristics(principal: TensorVectorPrincipal) -> tuple[mp.mpf, mp.mpf]:
    """Squared principal tensor speeds in ordinary light units on the positive EH branch.

    Require positive kinetic and gradient forms. The tensor eigenproblem remains
    defined at coincident cones, independently of the vector constraint count.
    """
    kinetic, gradient = principal.tensor_kinetic, principal.tensor_gradient
    for matrix in (kinetic, gradient):
        if matrix.rows != 2 or matrix.cols != 2 or matrix != matrix.T or not all(mp.isfinite(x) for x in matrix):
            raise HistoryDomainError("Expected finite symmetric two-dimensional tensor forms")
        if matrix[0, 0] <= 0 or mp.det(matrix) <= 0:
            raise HistoryDomainError("Tensor kinetic and gradient forms must be positive definite")
    inverse = mp.cholesky(kinetic) ** -1
    reduced = inverse * gradient * inverse.T
    roots = mp.eigsy((reduced + reduced.T) / 2, eigvals_only=True)
    if not (0 < roots[0] <= roots[1] and mp.isfinite(roots[1])):
        raise HistoryDomainError("Unresolved tensor characteristics")
    return roots[0], roots[1]


def ordinary_tensor_poles(principal: TensorVectorPrincipal) -> tuple[tuple[mp.mpf, mp.mpf], ...]:
    """Poles (squared speed, weight) for a unit ordinary TT source and readout.

    The response is sum(weight / (speed_squared - u)). Merge coincident
    cones because separate eigenvectors are then basis dependent.
    """
    slow, fast = tensor_characteristics(principal)
    kinetic, gradient = principal.tensor_kinetic, principal.tensor_gradient
    if principal.s == 1:
        if kinetic != gradient:
            raise HistoryDomainError("Inconsistent coincident tensor forms")
        return ((mp.mpf(1), kinetic[1, 1] / mp.det(kinetic)),)
    if not slow < 1 < fast:
        raise HistoryDomainError("Unresolved ordinary tensor poles. Increase precision")
    # For K = L L^T, project L^-1 e_ordinary onto both eigenvectors.
    # Squaring avoids cancellation in the cofactor of a weakly coupled pole.
    inverse = mp.cholesky(kinetic) ** -1
    reduced = inverse * gradient * inverse.T
    _, vectors = mp.eigsy((reduced + reduced.T) / 2)
    amplitudes = vectors.T * inverse[:, 0]
    weights = [a**2 for a in amplitudes]
    if not all(mp.isfinite(w) and w > 0 for w in weights):
        raise HistoryDomainError("Unresolved ordinary tensor weights")
    return ((slow, weights[0]), (fast, weights[1]))


def positive_eh_tensor_vector(log_metric, interaction_derivative) -> TensorVectorPrincipal:
    """Evaluate principal tensor and vector coefficients for alpha=beta=1, f=1.

    log_metric contains ln(a), ln(b), ln(X) for the two flat homogeneous
    metrics. The scalar Z contracts with the ordinary inverse metric. A
    vanishing vector shift determinant or s=1 needs a separate constrained
    calculation and returns None for the relative-vector kinetic coefficient.
    """
    if len(log_metric) != 3:
        raise ValueError("Expected ln(a), ln(b), and ln(X)")
    log_a, log_b, log_x = (mp.mpf(value) for value in log_metric)
    mprime = mp.mpf(interaction_derivative)
    if not all(mp.isfinite(value) for value in (log_a, log_b, log_x, mprime)) or mprime <= 0:
        raise ValueError("Metric logarithms and positive Mprime must be finite")

    log_r = log_b - log_a
    log_s = 2 * mp.fsum((log_b, -log_a, -log_x))
    s = mp.exp(log_s)
    if s == 1 and log_s != 0:
        raise HistoryDomainError("Unresolved tensor cone separation. Increase working precision.")
    t = mp.exp(3 * log_r - log_x)
    log_weight = (log_x + 3 * log_r) / 2
    m = mp.exp(log_weight) * mprime
    kinetic = mp.matrix([[1 - m, m * s], [m * s, t + m * (1 - 2 * s)]])
    gradient = mp.matrix([[1 - m, m], [m, t / s - m]])
    # Near equal metrics, det/t = 1 - m - m/t is small for M' near 1/2.
    # Preserve the changes in both weights before subtracting their unit parts.
    if max(abs(log_weight), abs(log_s)) < 1:
        determinant = t * mp.fsum((1 - 2 * mprime, -mprime * mp.expm1(log_weight), -mprime * mp.expm1(-3 * log_s / 4)))
    else:
        determinant = t * (1 - m) - m
    vector = None
    if log_s != 0 and determinant != 0:
        vector = -((m * mp.expm1(log_s)) ** 2) * (1 - m) / determinant
    return TensorVectorPrincipal(s, t, m, kinetic, gradient, determinant, vector)


def tensor_vector_window(log_metric) -> tuple[mp.mpf, mp.mpf] | None:
    """Open interval in sqrt(abs(Z)) for the signed rational positive EH candidate.

    Require positive tensor kinetic and gradient forms and a positive reduced
    relative-vector kinetic coefficient. Exclude singular shift constraints.
    None denotes an empty regular interval. Coincident cones need a separate
    constraint analysis. This test cannot admit scalar modes or physical ICs.
    """
    if len(log_metric) != 3:
        raise ValueError("Expected ln(a), ln(b), and ln(X)")
    log_a, log_b, log_x = (mp.mpf(value) for value in log_metric)
    if not all(mp.isfinite(value) for value in (log_a, log_b, log_x)):
        raise ValueError("Metric logarithms must be finite")
    log_r = log_b - log_a
    log_s = 2 * mp.fsum((log_b, -log_a, -log_x))
    if log_s == 0:
        raise HistoryDomainError("Coincident cones require a separate vector constraint analysis")
    if log_s > 0:
        return None
    # t/m = s**(3/4)/Mprime. Use expm1 near equal metrics.
    shift = -3 * log_s / 4
    upper = 2 * (mp.expm1(shift) + mp.expm1(2 * log_r - log_s / 4))
    if upper <= 0:
        return None
    lower = 2 * (4 * mp.sinh(log_s / 8) ** 2 + mp.exp(-log_s / 4) * mp.expm1(2 * log_r))
    if lower >= upper:
        raise HistoryDomainError("Unresolved interval endpoints. Increase working precision.")
    return max(mp.mpf(0), lower), upper


class BackgroundHistory:
    """Dense unprojected six-variable background in tau=H_ref*t.

    Supply exact/decimal a,b,X,U,V,W,dust_density,radiation_rate,a0bar and
    radiation_kappa. alpha=beta=1 are explicit defaults for this diagnostic;
    other coefficients are rejected here rather than silently change models.
    Dust density*a**3 and radiation_rate*a are conserved exactly by their
    continuity integrals. This does not solve or project the lapse constraint.
    """

    def __init__(
        self,
        system,
        initial_values,
        *,
        k,
        end_time,
        dps=80,
        background_tolerance="1e-65",
        on_shell_tolerance="1e-45",
        max_condition="1e30",
        zmin="1e-20",
        degree=30,
        interaction=None,
    ):
        if dps < 50:
            raise ValueError("At least 50 working decimal digits are required")
        if degree < 8:
            raise ValueError("Background Taylor degree must be at least eight")
        self.system = system
        self.dps = dps
        self.interaction = interaction or SignedRationalInteraction()
        self.initial_exact = {str(key): value for key, value in initial_values.items()}
        self.background_evaluations = 0
        self.operator_evaluations = 0
        self.maximum_constraint = mp.mpf(0)
        self.maximum_tadpole = mp.mpf(0)
        self.maximum_conditions = {}
        self._operator_cache = {}
        self._unreduced_cache = {}
        self._state_cache = {}
        self.degree = degree
        with mp.workdps(dps):
            self.end_time = exact_number(end_time, "end_time")
            self.k = exact_number(k, "k")
            self.background_tolerance = exact_number(background_tolerance, "background_tolerance")
            self.on_shell_tolerance = exact_number(on_shell_tolerance, "on_shell_tolerance")
            self.max_condition = exact_number(max_condition, "max_condition")
            self.zmin = exact_number(zmin, "zmin")
            if self.end_time <= 0 or self.k <= 0 or self.zmin <= 0:
                raise ValueError("end_time, k, and zmin must be positive")
            if not 0 < self.background_tolerance < self.on_shell_tolerance * mp.mpf("1e-10"):
                raise ValueError("Background tolerance must be at least ten orders below on-shell tolerance")
            if self.background_tolerance < mp.mpf(10) ** (-dps + 10):
                raise ValueError("Working precision needs at least ten guard digits above the background tolerance")
            required = ("a", "b", "X", "U", "V", "W", "dust_density", "radiation_rate", "a0bar", "radiation_kappa")
            initial = {name: exact_number(self.initial_exact[name], name) for name in required}
            for name in ("alpha", "beta"):
                if exact_number(self.initial_exact.get(name, 1), name) != 1:
                    raise ValueError("This history implements only the audited alpha=beta=1 candidate")
                initial[name] = mp.mpf(1)
            for name in ("a", "b", "X", "dust_density", "radiation_rate", "a0bar", "radiation_kappa"):
                if initial[name] <= 0:
                    raise ValueError(f"Positive {name} is required")
            self.constants = {name: initial[name] for name in ("alpha", "beta", "a0bar", "radiation_kappa")}
            if "trace_weight" in system.symbols:
                weight = exact_number(self.initial_exact.get("trace_weight", 0), "trace_weight")
                if weight == 0:
                    raise ValueError("The extended shift system requires a nonzero trace_weight")
                self.constants["trace_weight"] = weight
            elif "trace_weight" in self.initial_exact:
                raise ValueError("Build a trace-interaction operator before supplying trace_weight")
            if "sq_weight" in system.symbols:
                self.constants["sq_weight"] = exact_number(self.initial_exact["sq_weight"], "sq_weight")
            elif "sq_weight" in self.initial_exact:
                raise ValueError("Build an Sq interaction operator before supplying sq_weight")
            # These are action parameters. Recentring the quadratic terms along
            # the trajectory would change both the constraints and the equations.
            curvature = ("trace_centre", "sq_centre", "trace_curvature", "sq_curvature", "mixed_curvature")
            if any(name in system.symbols for name in curvature):
                if not all(name in system.symbols and name in self.initial_exact for name in curvature):
                    raise ValueError("Independent curvature terms require both centres and all three curvatures")
                for name in curvature:
                    self.constants[name] = exact_number(self.initial_exact[name], name)
            elif any(name in self.initial_exact for name in curvature):
                raise ValueError("Build an independent-curvature operator before supplying its parameters")
            if "twin_mass" in system.symbols:
                mass = exact_number(self.initial_exact.get("twin_mass", 0), "twin_mass")
                if mass <= 0:
                    raise ValueError("Coupled twin dust requires positive twin_mass")
                self.constants["twin_mass"] = mass
            elif "twin_mass" in self.initial_exact:
                raise ValueError("Twin mass supplied to an ordinary-only system")
            self.dust_constant = initial["dust_density"] * initial["a"] ** 3
            self.radiation_constant = initial["radiation_rate"] * initial["a"]
            self.initial_state = tuple(mp.log(initial[name]) for name in ("a", "b", "X")) + tuple(
                initial[name] for name in ("U", "V", "W")
            )
            self.branch = None
            _, z = self.values_from_state(self.initial_state)
            self.branch = int(mp.sign(z))
            # The initial state is checked before construction of the dense ODE.
            self.operator_from_state(self.initial_state)
            self._dense = mp.odefun(self._rhs, 0, self.initial_state, tol=self.background_tolerance, degree=degree)

    def values_from_state(self, state):
        """Evaluate model jets using the active precision, including temporary guard precision."""
        if len(state) != 6 or any(not mp.isfinite(value) for value in state):
            raise HistoryDomainError("Invalid six-component background state")
        a, b, X = (mp.exp(value) for value in state[:3])
        values = {self.system.symbols[name]: value for name, value in self.constants.items()}
        values.update(
            zip((self.system.symbols[name] for name in ("a", "b", "X", "U", "V", "W")), (a, b, X, *state[3:]))
        )
        values[self.system.symbols["dust_density"]] = self.dust_constant / a**3
        values[self.system.symbols["radiation_rate"]] = self.radiation_constant / a
        values[self.system.symbols["k"]] = self.k
        z = self.system._evaluate("history_Z", self.system.z, values)
        if abs(z) <= self.zmin or (self.branch is not None and mp.sign(z) != self.branch):
            raise HistoryDomainError("Background reached the excluded Z=0 surface or changed branch")
        values.update(
            zip(
                (self.system.symbols[name] for name in ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth")),
                self.interaction.jet(z),
            )
        )
        return values, z

    def _rhs(self, time, state):
        # mpmath's Taylor generator temporarily raises precision substantially.
        # Do not wrap this callback in workdps(self.dps), which would destroy
        # its high-order derivative calculation.
        self.background_evaluations += 1
        values, _ = self.values_from_state(state)
        H = self.system._evaluate("background_H", self.system.background_hessian, values)
        rhs = self.system._evaluate("background_rhs", self.system.background_rhs, values)
        acceleration = mp.lu_solve(H, rhs)
        return list(state[3:]) + list(acceleration)

    def state(self, time):
        with mp.workdps(self.dps):
            time = mp.mpf(time)
            if not 0 <= time <= self.end_time:
                raise HistoryDomainError("Time outside the explicitly requested finite interval")
            if time not in self._state_cache:
                self._state_cache[time] = tuple(self._dense(time))
            return self._state_cache[time]

    def operator_from_state(self, state):
        """Apply all existing on-shell/conditioning gates at the active precision."""
        self.operator_evaluations += 1
        values, _ = self.values_from_state(state)
        operator = self.system.evaluate(
            values, dps=max(self.dps, mp.mp.dps), tolerance=self.on_shell_tolerance, max_condition=self.max_condition
        )
        self.maximum_constraint = max(self.maximum_constraint, operator.diagnostics["energy_residual"])
        self.maximum_tadpole = max(self.maximum_tadpole, operator.diagnostics["tadpole_residual"])
        for name, value in operator.diagnostics.items():
            if name.endswith("_condition"):
                self.maximum_conditions[name] = max(value, self.maximum_conditions.get(name, 0))
        return operator

    def operator(self, time):
        with mp.workdps(self.dps):
            time = mp.mpf(time)
            if time not in self._operator_cache:
                self._operator_cache[time] = self.operator_from_state(self.state(time))
            return self._operator_cache[time]

    def unreduced_operator(self, time):
        """Evaluate on-shell blocks without eliminating the auxiliary shifts."""
        with mp.workdps(self.dps):
            time = mp.mpf(time)
            if time not in self._unreduced_cache:
                values, _ = self.values_from_state(self.state(time))
                operator = self.system.evaluate(
                    values,
                    dps=max(self.dps, mp.mp.dps),
                    tolerance=self.on_shell_tolerance,
                    max_condition=self.max_condition,
                    reduce=False,
                )
                self.maximum_constraint = max(self.maximum_constraint, operator.diagnostics["energy_residual"])
                self.maximum_tadpole = max(self.maximum_tadpole, operator.diagnostics["tadpole_residual"])
                for name, value in operator.diagnostics.items():
                    if name.endswith("_condition"):
                        self.maximum_conditions[name] = max(value, self.maximum_conditions.get(name, 0))
                self._unreduced_cache[time] = operator
            return self._unreduced_cache[time]

    def flow(self, state, operator=None):
        operator = operator or self.operator_from_state(state)
        return mp.matrix(
            [*state[3:], *(operator.background[self.system.symbols[f"{name}_acc"]] for name in ("U", "V", "W"))]
        )


def first_order_matrix(operator):
    """State order (x,xdot), optionally including D_twin as the last field."""
    n = operator.kinetic_inverse.rows
    result = mp.matrix(2 * n, 2 * n)
    result[:n, n:] = mp.eye(n)
    result[n:, :n] = -operator.kinetic_inverse * operator.stiffness
    result[n:, n:] = -operator.kinetic_inverse * operator.damping
    return result


def gauss_coefficients(stages):
    """Arbitrary-precision Gauss collocation coefficients from Lagrange polynomials."""
    if stages < 2 or stages > 10:
        raise ValueError("Use between two and ten Gauss stages")
    nodes, _ = mp.gauss_quadrature(stages, "legendre")
    nodes = [(item + 1) / 2 for item in nodes]
    polynomials = []
    for j in range(stages):
        polynomial = [mp.mpf(1)]
        denominator = mp.mpf(1)
        for other in range(stages):
            if other == j:
                continue
            updated = [mp.mpf(0)] * (len(polynomial) + 1)
            for power, coefficient in enumerate(polynomial):
                updated[power] -= nodes[other] * coefficient
                updated[power + 1] += coefficient
            polynomial = updated
            denominator *= nodes[j] - nodes[other]
        polynomials.append([coefficient / denominator for coefficient in polynomial])
    integrated = [
        [mp.mpf(0)] + [coefficient / (power + 1) for power, coefficient in enumerate(polynomial)]
        for polynomial in polynomials
    ]
    A = mp.matrix([[mp.polyval(polynomial[::-1], node) for polynomial in integrated] for node in nodes])
    weights = [sum(polynomial) for polynomial in integrated]
    return nodes, weights, A, polynomials, integrated


def solve_multiple(matrix, rhs):
    """One public LU decomposition followed by triangular solves for all columns."""
    P, L, U = mp.lu(matrix)
    result = P * rhs
    for i in range(matrix.rows):
        for column in range(rhs.cols):
            result[i, column] = (result[i, column] - sum(L[i, j] * result[j, column] for j in range(i))) / L[i, i]
    for i in range(matrix.rows - 1, -1, -1):
        for column in range(rhs.cols):
            result[i, column] = (
                result[i, column] - sum(U[i, j] * result[j, column] for j in range(i + 1, matrix.rows))
            ) / U[i, i]
    return result


@dataclass
class CollocationStep:
    start: Any
    width: Any
    initial: Any
    derivatives: list
    polynomials: list
    integrated: list

    def evaluate(self, time):
        theta = (time - self.start) / self.width
        value = self.initial.copy()
        derivative = mp.matrix(self.initial.rows, self.initial.cols)
        for stage, polynomial, integrated in zip(self.derivatives, self.polynomials, self.integrated):
            value += self.width * mp.polyval(integrated[::-1], theta) * stage
            derivative += mp.polyval(polynomial[::-1], theta) * stage
        return value, derivative


def check_shift_samples(samples):
    """Reject a sampled determinant sign change in the eliminated shifts.

    The shift matrix is continuous on an admitted background branch. A sign
    change proves a zero between samples, where the Schur reduction fails.
    Matching signs do not rule out an even number of zeros between samples.
    """
    previous = None
    for time, operator in samples:
        determinant = mp.det(operator.blocks["Ay"])
        if not mp.isfinite(determinant) or determinant == 0:
            raise HistoryDomainError(f"Singular shift block at time {time}")
        if previous is not None and mp.sign(determinant) != mp.sign(previous):
            raise HistoryDomainError("Shift determinant changes sign within the scalar step; reduction is singular")
        previous = determinant


class ScalarHistory:
    """Gauss-Legendre history of the full scalar fundamental matrix.

    The initial identity is a mathematical basis-response normalization only.
    The last half of the coordinates are derivatives with respect to tau=H_ref*t;
    k is the constant dimensionless comoving wavenumber of cos(kz)/sin(kz).
    Endpoint order is twice the number of stages. The dense polynomial has
    lower order and its differential defect is measured separately. Sampled
    shift determinants reject sign changes but cannot exclude all zeros.
    """

    def __init__(self, background, *, steps, stages=6):
        if not isinstance(steps, int) or steps <= 0:
            raise ValueError("steps must be a positive integer")
        self.background = background
        self.dps = background.dps
        self.steps = []
        self.stage_count = stages
        self.maximum_linear_solve_residual = mp.mpf(0)
        self.maximum_dense_defect_absolute = mp.mpf(0)
        self.maximum_dense_defect_relative = mp.mpf(0)
        self.endpoint_times = []
        self.endpoint_matrices = []
        with mp.workdps(self.dps):
            nodes, weights, A, polynomials, integrated = gauss_coefficients(stages)
            width = background.end_time / steps
            size = 2 * len(background.system.dynamic_fields)
            fundamental = mp.eye(size)
            self.endpoint_times.append(mp.mpf(0))
            self.endpoint_matrices.append(fundamental.copy())
            for index in range(steps):
                start = index * width
                stage_times = [start + node * width for node in nodes]
                sample_times = sorted({start, start + width / 2, start + width, *stage_times})
                check_shift_samples([(time, background.operator(time)) for time in sample_times])
                operators = [first_order_matrix(background.operator(start + node * width)) for node in nodes]
                block = mp.eye(size * stages)
                rhs = mp.matrix(size * stages, size)
                for i in range(stages):
                    for row in range(size):
                        for column in range(size):
                            rhs[size * i + row, column] = fundamental[row, column]
                            for j in range(stages):
                                block[size * i + row, size * j + column] -= width * A[i, j] * operators[j][row, column]
                stage_values = solve_multiple(block, rhs)
                residual = mp.norm(block * stage_values - rhs) / max(1, mp.norm(rhs))
                self.maximum_linear_solve_residual = max(self.maximum_linear_solve_residual, residual)
                if residual > background.on_shell_tolerance:
                    raise HistoryDomainError("Collocation stage linear solve failed its residual tolerance")
                derivatives = [operators[i] * stage_values[size * i : size * (i + 1), :] for i in range(stages)]
                step = CollocationStep(start, width, fundamental.copy(), derivatives, polynomials, integrated)
                self.steps.append(step)
                for weight, derivative in zip(weights, derivatives):
                    fundamental += width * weight * derivative
                time = (index + 1) * width
                # Explicitly check the accepted endpoint background as well.
                background.operator(time)
                self.endpoint_times.append(time)
                self.endpoint_matrices.append(fundamental.copy())
                probe_time = start + width / 2
                value, derivative = step.evaluate(probe_time)
                expected = first_order_matrix(background.operator(probe_time)) * value
                absolute = mp.norm(derivative - expected)
                relative = absolute / max(1, mp.norm(derivative), mp.norm(expected))
                self.maximum_dense_defect_absolute = max(self.maximum_dense_defect_absolute, absolute)
                self.maximum_dense_defect_relative = max(self.maximum_dense_defect_relative, relative)

    def evaluate(self, time):
        with mp.workdps(self.dps):
            time = mp.mpf(time)
            if not 0 <= time <= self.background.end_time:
                raise HistoryDomainError("Time outside the scalar history")
            width = self.steps[0].width
            index = min(len(self.steps) - 1, int(mp.floor(time / width)))
            return self.steps[index].evaluate(time)


def bordered_first_order_matrix(operator, max_condition):
    """Evolve fields, rates and shifts without inverting the shift block.

    The differentiated shift constraint and the dynamical equations form one
    bordered system. A solution is physical only if its initial state obeys
    the original, undifferentiated shift constraint. The condition number
    applies to the bordered matrix, not to the shift block by itself.
    """
    blocks, dot = operator.blocks, operator.derivatives
    K, B, D, C, E, Ay = (blocks[name] for name in ("Kd", "Bd", "Dd", "C", "E", "Ay"))
    n, m = K.rows, Ay.rows
    if K.cols != n or Ay.cols != m or (C.rows, C.cols) != (n, m) or (E.rows, E.cols) != (n, m):
        raise HistoryDomainError("Inconsistent bordered scalar dimensions")
    joint = mp.matrix(n + m)
    joint[:n, :n], joint[:n, n:] = K, C
    joint[n:, :n], joint[n:, n:] = C.T, Ay
    singular = mp.svd(joint, compute_uv=False)
    high, low = max(singular), min(singular)
    if low <= 0 or not mp.isfinite(high / low) or high / low > max_condition:
        raise HistoryDomainError("Singular or unresolved bordered scalar system")
    rhs = mp.matrix(n + m, 2 * n + m)
    rhs[:n, :n] = D - dot["Bd"]
    rhs[:n, n : 2 * n] = -(dot["Kd"] + B - B.T)
    rhs[:n, 2 * n :] = E - dot["C"]
    rhs[n:, :n] = -dot["E"].T
    rhs[n:, n : 2 * n] = -(dot["C"].T + E.T)
    rhs[n:, 2 * n :] = -dot["Ay"]
    solved = solve_multiple(joint, rhs)
    residual = mp.norm(joint * solved - rhs) / max(1, mp.norm(rhs))
    matrix = mp.matrix(2 * n + m)
    matrix[:n, n : 2 * n] = mp.eye(n)
    matrix[n:, :] = solved
    constraint = mp.matrix(m, 2 * n + m)
    constraint[:, :n], constraint[:, n : 2 * n], constraint[:, 2 * n :] = E.T, C.T, Ay
    return matrix, constraint, high / low, residual


def bordered_constraint_derivative_residual(operator, matrix, constraint):
    """Check that the bordered system differentiates the shift constraint."""
    dot = operator.derivatives
    n = operator.blocks["Kd"].rows
    derivative = mp.matrix(constraint.rows, constraint.cols)
    derivative[:, :n] = dot["E"].T
    derivative[:, n : 2 * n] = dot["C"].T
    derivative[:, 2 * n :] = dot["Ay"]
    scale = max(1, mp.norm(derivative), mp.norm(constraint) * mp.norm(matrix))
    return mp.norm(derivative + constraint * matrix) / scale


def bordered_original_equations(operator, state, derivative):
    """Return original gauge-fixed Euler–Lagrange residuals for bordered states.

    Columns of state contain fields, field rates and shifts. Columns of
    derivative contain their rates. Auxiliary accelerations are immaterial
    because their Hessian columns are checked to vanish in the reduction.
    The consistency of a field's stored rate with its interpolated
    derivative is a separate kinematic residual.
    """
    with mp.workdps(operator.dps):
        system = operator.system
        n, m = len(system.dynamic_indices), len(system.auxiliary_indices)
        if state.rows != 2 * n + m or derivative.rows != state.rows or derivative.cols != state.cols:
            raise HistoryDomainError("Inconsistent bordered state dimensions")
        q = mp.matrix(len(system.fields), state.cols)
        dq = mp.matrix(len(system.fields), state.cols)
        ddq = mp.matrix(len(system.fields), state.cols)
        for i, index in enumerate(system.dynamic_indices):
            q[index, :] = state[i, :]
            dq[index, :] = state[n + i, :]
            ddq[index, :] = derivative[n + i, :]
        for i, index in enumerate(system.auxiliary_indices):
            q[index, :] = state[2 * n + i, :]
            dq[index, :] = derivative[2 * n + i, :]
        raw = operator.raw_coefficients()
        inertia = raw["K"] * ddq
        velocity = (raw["Kdot"] + raw["B"] - raw["B"].T) * dq
        position = (raw["Bdot"] - raw["D"]) * q
        residual = inertia + velocity + position
        scale = max(1, mp.norm(inertia), mp.norm(velocity), mp.norm(position))
        return residual, mp.norm(residual) / scale


class BorderedScalarHistory:
    """Finite-interval basis evolution with the undivided shift constraint.

    The initial shift block must be invertible to construct a basis from the
    independent fields and rates. Later points need only an invertible
    bordered system. Constraint drift and integration defects are reported;
    this diagnostic does not by itself admit physical primordial modes.
    """

    def __init__(self, background, *, steps, stages=6, grading=1):
        """Place endpoints at end_time * (i / steps)**grading to resolve early transients."""
        if type(grading) is not int or grading < 1:
            raise ValueError("grading must be a positive integer")
        if not isinstance(steps, int) or steps <= 0:
            raise ValueError("steps must be a positive integer")
        self.background = background
        self.dps = background.dps
        self.stage_count = stages
        self.steps = []
        self.endpoint_times = []
        self.endpoint_matrices = []
        self.maximum_linear_solve_residual = mp.mpf(0)
        self.maximum_bordered_condition = mp.mpf(0)
        self.maximum_shift_constraint = mp.mpf(0)
        self.maximum_constraint_derivative_residual = mp.mpf(0)
        self.maximum_dense_defect_relative = mp.mpf(0)
        with mp.workdps(self.dps):
            nodes, weights, A, polynomials, integrated = gauss_coefficients(stages)

            def edge(i):
                return background.end_time * (mp.mpf(i) / steps) ** grading

            initial = background.operator(0)
            n, m = initial.kinetic.rows, initial.blocks["Ay"].rows
            size = 2 * n + m
            fundamental = mp.zeros(size, 2 * n)
            fundamental[: 2 * n, :] = mp.eye(2 * n)
            fundamental[2 * n :, :n] = -initial.auxiliary_inverse * initial.blocks["E"].T
            fundamental[2 * n :, n:] = -initial.auxiliary_inverse * initial.blocks["C"].T
            self.endpoint_times.append(mp.mpf(0))
            self.endpoint_matrices.append(fundamental.copy())

            def point(time, state=None):
                operator = background.unreduced_operator(time)
                matrix, constraint, condition, residual = bordered_first_order_matrix(
                    operator, background.max_condition
                )
                self.maximum_bordered_condition = max(self.maximum_bordered_condition, condition)
                self.maximum_linear_solve_residual = max(self.maximum_linear_solve_residual, residual)
                if residual > background.on_shell_tolerance:
                    raise HistoryDomainError("Bordered scalar solve failed its residual tolerance")
                derivative_residual = bordered_constraint_derivative_residual(operator, matrix, constraint)
                self.maximum_constraint_derivative_residual = max(
                    self.maximum_constraint_derivative_residual, derivative_residual
                )
                if derivative_residual > background.on_shell_tolerance:
                    raise HistoryDomainError("Bordered shift-constraint derivative failed its residual tolerance")
                if state is not None:
                    error = mp.norm(constraint * state) / max(1, mp.norm(constraint) * mp.norm(state))
                    self.maximum_shift_constraint = max(self.maximum_shift_constraint, error)
                return matrix

            point(mp.mpf(0), fundamental)
            for index in range(steps):
                start = edge(index)
                time = edge(index + 1)
                width = time - start
                if width <= 0:
                    raise HistoryDomainError("Time mesh collapsed at the working precision")
                operators = [point(start + node * width) for node in nodes]
                block = mp.eye(size * stages)
                rhs = mp.matrix(size * stages, 2 * n)
                for i in range(stages):
                    for row in range(size):
                        for column in range(size):
                            for j in range(stages):
                                block[size * i + row, size * j + column] -= width * A[i, j] * operators[j][row, column]
                        for column in range(2 * n):
                            rhs[size * i + row, column] = fundamental[row, column]
                stage_values = solve_multiple(block, rhs)
                residual = mp.norm(block * stage_values - rhs) / max(1, mp.norm(rhs))
                self.maximum_linear_solve_residual = max(self.maximum_linear_solve_residual, residual)
                if residual > background.on_shell_tolerance:
                    raise HistoryDomainError("Bordered collocation solve failed its residual tolerance")
                derivatives = [operators[i] * stage_values[size * i : size * (i + 1), :] for i in range(stages)]
                step = CollocationStep(start, width, fundamental.copy(), derivatives, polynomials, integrated)
                self.steps.append(step)
                for i, node in enumerate(nodes):
                    point(start + node * width, stage_values[size * i : size * (i + 1), :])
                for weight, derivative in zip(weights, derivatives):
                    fundamental += width * weight * derivative
                point(time, fundamental)
                self.endpoint_times.append(time)
                self.endpoint_matrices.append(fundamental.copy())
                mid = start + width / 2
                value, derivative = step.evaluate(mid)
                expected = point(mid, value) * value
                relative = mp.norm(derivative - expected) / max(1, mp.norm(derivative), mp.norm(expected))
                self.maximum_dense_defect_relative = max(self.maximum_dense_defect_relative, relative)

    def evaluate(self, time):
        """Evaluate the collocation polynomial and its derivative at one time."""
        with mp.workdps(self.dps):
            time = mp.mpf(time)
            if not 0 <= time <= self.background.end_time:
                raise HistoryDomainError("Time outside the bordered scalar history")
            index = min(len(self.steps) - 1, bisect_right(self.endpoint_times, time) - 1)
            return self.steps[index].evaluate(time)


def shift_and_rate(operator, fundamental):
    """All basis responses of the algebraic shifts and their exact ODE rates."""
    n = operator.kinetic_inverse.rows
    x, xd = fundamental[:n, :], fundamental[n:, :]
    xdd = -operator.kinetic_inverse * (operator.damping * xd + operator.stiffness * x)
    C, E = operator.blocks["C"], operator.blocks["E"]
    shift = -operator.auxiliary_inverse * (C.T * xd + E.T * x)
    rate = -operator.auxiliary_inverse * (
        operator.derivatives["C"].T * xd
        + C.T * xdd
        + operator.derivatives["E"].T * x
        + E.T * xd
        + operator.derivatives["Ay"] * shift
    )
    return shift, rate


def shift_second_derivative(history, time, *, difference_step="1e-28", extra_dps=40):
    """Differentiate the exact shift-rate function along the coupled ODE tangent.

    A symmetric fourth-order directional difference is evaluated with guard
    precision at h and h/2 and Richardson extrapolated. Probes use the actual
    background/scalar tangent; their O(h**2) background-constraint departure
    must still pass the existing on-shell gate. They are derivative probes,
    not replacement background trajectories. Step and precision convergence
    must be checked by the caller/report; neither shift acceleration is zeroed.
    """
    background = history.background
    with mp.workdps(history.dps + extra_dps):
        step = exact_number(difference_step, "difference_step")
        if step <= 0:
            raise ValueError("difference_step must be positive")
        state = mp.matrix(background.state(time))
        fundamental, _ = history.evaluate(time)
        operator = background.operator_from_state(state)
        background_flow = background.flow(state, operator)
        scalar_flow = first_order_matrix(operator) * fundamental

        def value(offset):
            displaced = state + offset * background_flow
            perturbed = background.operator_from_state(displaced)
            return shift_and_rate(perturbed, fundamental + offset * scalar_flow)[1]

        def estimate(h):
            return (value(-2 * h) - 8 * value(-h) + 8 * value(h) - value(2 * h)) / (12 * h)

        coarse, fine = estimate(step), estimate(step / 2)
        result = (16 * fine - coarse) / 15
        absolute = mp.norm(fine - coarse)
        relative = absolute / max(1, mp.norm(result))
        return result, {
            "step_difference_absolute": absolute,
            "step_difference_relative": relative,
            "difference_step": step,
            "working_dps": history.dps + extra_dps,
        }


def reconstruction_residuals(history, time, shift_acceleration):
    """Original retained/lapse residuals for every basis column, with explicit shift acceleration."""
    with mp.workdps(history.dps):
        fundamental, _ = history.evaluate(time)
        operator = history.background.operator(time)
        system = operator.system
        maximum_retained = mp.mpf(0)
        maximum_lapse = mp.mpf(0)
        n = len(system.dynamic_fields)
        density = mp.matrix(1, fundamental.cols)
        for column in range(fundamental.cols):
            reconstruction = operator.reconstruct(
                fundamental[:n, column], fundamental[n:, column], shift_acceleration=shift_acceleration[:, column]
            )
            terms = (
                operator.raw["K"] * reconstruction.raw_acceleration,
                (operator.raw["Kdot"] + operator.raw["B"] - operator.raw["B"].T) * reconstruction.raw_velocity,
                (operator.raw["Bdot"] - operator.raw["D"]) * reconstruction.raw_position,
            )
            retained = mp.norm(operator.retained_residual(reconstruction)) / max(1, *(mp.norm(term) for term in terms))
            local = dict(operator.background)
            local.update(zip(system.fields, reconstruction.raw_position))
            local.update(zip(system.velocities, reconstruction.raw_velocity))
            local.update(zip(system.accelerations, reconstruction.raw_acceleration))
            local[system.dust_symbol] = reconstruction.dust_density_perturbation
            lapse = system._evaluate("history_lapse", system.lapse_equation, local)
            lapse_terms = sp.Matrix(sp.Add.make_args(sp.expand(system.lapse_equation)))
            scale = max(1, sum(abs(item) for item in system._evaluate("history_lapse_terms", lapse_terms, local)))
            maximum_retained = max(maximum_retained, retained)
            maximum_lapse = max(maximum_lapse, abs(lapse) / scale)
            density[0, column] = reconstruction.dust_density_perturbation
        return {"retained_relative": maximum_retained, "lapse_relative": maximum_lapse}, density


def coupled_currents(operator, basis):
    """Sine velocities dz/dtau and twin covariant momentum in the ordinary dust clock."""
    fields = tuple(map(str, operator.system.dynamic_fields))
    if fields != ("zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin") or basis.rows != 12:
        raise ValueError("Expected the coupled six-field scalar system")
    k, b, lapse = (operator.background[operator.system.symbols[name]] for name in ("k", "b", "X"))
    if not all(mp.isfinite(x) and x > 0 for x in (k, b, lapse)):
        raise ValueError("Invalid wavenumber or twin geometry")
    shift, _ = shift_and_rate(operator, basis)
    ordinary_velocity = -shift[0, :]
    twin_velocity = -basis[11, :] / k
    momentum = b**2 / lapse * (twin_velocity + shift[1, :])
    return ordinary_velocity, twin_velocity, momentum


def ordinary_volume_rows(basis, ordinary_delta, vo, vt, k):
    """Common spatial chart at fixed ordinary dust time. No metric or physical velocity conversion."""
    if basis.rows != 12 or not basis.cols or not mp.isfinite(k) or k <= 0:
        raise ValueError("Invalid coupled basis or wavenumber")
    for row in (ordinary_delta, vo, vt):
        if (row.rows, row.cols) != (1, basis.cols) or not all(mp.isfinite(x) for x in row):
            raise ValueError("Expected finite rows on the same basis")
    if not all(mp.isfinite(x) for x in basis):
        raise ValueError("Nonfinite coupled basis")
    # z_new = z + J sin(k z)/k. Both number contrasts lose the SAME Jacobian.
    jac = 3 * basis[0, :]
    shift = 3 * basis[6, :] / k
    twin_volume = 2 * basis[2, :] + basis[3, :] - jac
    twin_volume_rate = 2 * basis[8, :] + basis[9, :] - k * shift
    return dict(
        ordinary_count=ordinary_delta,
        twin_count=basis[5, :] - jac,
        ordinary_dz_dtau=vo + shift,
        twin_dz_dtau=vt + shift,
        proper_minus_count_difference=twin_volume,
        proper_minus_count_difference_rate=twin_volume_rate,
    )


def coupled_transport(history, *, include_volume=False):
    """Integrate two coordinate inflows and the twin lapse drive over every accepted step."""
    with mp.workdps(history.dps):
        nodes, weights, *_ = gauss_coefficients(history.stage_count)
        integrated = mp.zeros(5 if include_volume else 3, 12)
        endpoints = [integrated.copy()]
        for step in history.steps:
            for node, weight in zip(nodes, weights, strict=True):
                time = step.start + node * step.width
                operator = history.background.operator(time)
                basis, _ = step.evaluate(time)
                ordinary, twin, _ = coupled_currents(operator, basis)
                k, lapse = (operator.background[operator.system.symbols[name]] for name in ("k", "X"))
                rates = [-k * ordinary, -k * twin, k * lapse * basis[1, :]]
                if include_volume:
                    # Integrate transformed fluxes at the Gauss nodes, independently of endpoint densities.
                    correction = 3 * basis[6, :] / k
                    rates.extend([-k * (ordinary + correction), -k * (twin + correction)])
                for i, rate in enumerate(rates):
                    integrated[i, :] = integrated[i, :] + weight * step.width * rate
            endpoints.append(integrated.copy())
        return endpoints


def matched_current_basis(count_difference, velocity_difference, *, tolerance="1e-30"):
    """Match two coordinate currents on a coupled identity basis, retaining ten free columns.

    Prefer solving for D_twin and its rate. If the two columns cannot span the
    constraints reliably, select the largest minor after normalizing each row.
    """
    tol = mp.mpf(tolerance)
    if not 0 < tol < 1:
        raise ValueError("Invalid relative pivot tolerance")
    rows = mp.zeros(2, 12)
    for i, row in enumerate((count_difference, velocity_difference)):
        if (row.rows, row.cols) != (1, 12) or not all(mp.isfinite(x) for x in row):
            raise ValueError("Expected a finite twelve-column row")
        size = max(map(abs, row))
        if not size:
            raise HistoryDomainError("Vanishing current constraint")
        rows[i, :] = row / size

    def minor(pair):
        i, j = pair
        return abs(rows[0, i] * rows[1, j] - rows[1, i] * rows[0, j])

    pivots = (5, 11)
    if minor(pivots) <= tol:
        pivots = max(((i, j) for i in range(12) for j in range(i + 1, 12)), key=minor)
        if minor(pivots) <= tol:
            raise HistoryDomainError("Current constraints have unresolved rank")
    free = [i for i in range(12) if i not in pivots]
    transform = mp.zeros(12, 10)
    for j, i in enumerate(free):
        transform[i, j] = 1
    block = mp.matrix([[rows[i, j] for j in pivots] for i in range(2)])
    solved = solve_multiple(block, -rows * transform)
    for i, j in enumerate(pivots):
        transform[j, :] = solved[i, :]
    if mp.norm(rows * transform) > tol:
        raise HistoryDomainError("Inaccurate initial current match")
    return transform, free
