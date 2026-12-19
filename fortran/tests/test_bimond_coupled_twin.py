"""Synthetic polynomial fixtures only. No physical background or archive evaluation."""

import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import (
    HistoryDomainError,
    ScalarHistory,
    coupled_currents,
    coupled_transport,
    matched_current_basis,
    ordinary_volume_rows,
    reconstruction_residuals,
    shift_and_rate,
)
from bimond_scalar import ScalarReductionError, constrained_scalar_system, twin_dust_action
from verify_bimond_coupled_twin import (
    canonical_drift,
    check_geodesic,
    closure_probe,
    mesh_terms,
    operator_inertia,
    twin_inertia,
)


def fixture(coupled):
    """A mock gravitational action with diagonal kinetic terms and nonzero auxiliary block."""
    names = "a b X a0bar U V W alpha beta Mbar Mprime Msecond dust_density radiation_rate radiation_kappa"
    sy = {name: sp.Symbol(name, real=True) for name in names.split()}
    q = sp.symbols("phi S zeta ell phihat T zetahat ellhat tau dlambda chi", real=True)
    dq = tuple(sp.Symbol(f"{x}_dot", real=True) for x in q)
    spatial = tuple(sp.Symbol(f"{x}_z", real=True) for x in q)
    mass = 2 if coupled else 0
    kinetic = sum(sy[name] ** 2 for name in ("U", "V", "W")) / 2
    radiation = sy["a"] ** 3 * sy["radiation_kappa"] * sy["radiation_rate"] ** 4 / 4
    action = SimpleNamespace(
        sector="scalar",
        include_matter=True,
        symbols=sy,
        fields=q,
        time_derivatives=dq,
        spatial_derivatives=spatial,
        Z0=sp.S.One,
        lagrangian0=kinetic + mass + sp.Rational(7, 4) + radiation,
        lagrangian1=mass * q[4] * sy["X"],
        lagrangian2=sum(dq[i] ** 2 for i in (2, 4, 6, 7, 10)) + q[1] ** 2 + q[5] ** 2 - sy["a"] ** 3 * q[9] * q[0],
    )
    system = constrained_scalar_system(action, twin_dust=coupled)
    values = {name: 1 for name in names.split()}
    values.update(U=0, V=0, W=0, k=3)
    if coupled:
        values["twin_mass"] = mass
    return system, values


class CoupledTests(unittest.TestCase):
    def test_mesh_clock(self):
        from unittest.mock import patch

        with mp.workdps(70):
            bg = dict(a=2, b=2, X=mp.mpf(3), U=1, V=2, W=5, k=3)
            basis, acc = mp.zeros(12, 1), mp.zeros(6, 1)
            basis[1], basis[6], acc[0] = 2, 4, 7
            shift, rate = mp.matrix([1, 3]), mp.matrix([2, 1])
            # p=4, p'=18, (X/b^2)'=3/4, v_t=0 and v_t'=15.5 before chart change.
            acc[5] = mp.mpf("-46.5")
            op = SimpleNamespace(
                background=bg, system=SimpleNamespace(symbols={s: s for s in bg}), acceleration=lambda q, dq: acc
            )
            chart = dict(ordinary_dz_dtau=mp.matrix([3]), twin_dz_dtau=mp.matrix([4]))
            with patch("verify_bimond_coupled_twin.history.shift_and_rate", return_value=(shift, rate)):
                terms = mesh_terms(op, basis, chart, mp.matrix([4]))
                self.assertEqual(terms["ordinary"][0], 11)
                self.assertEqual(terms["twin_clock"][0], 9)
                self.assertEqual(terms["twin"][0], mp.mpf("30.5"))
                with self.assertRaisesRegex(AssertionError, "Supercomoving acceleration"):
                    mesh_terms(op, basis, chart, mp.matrix([3]))

    def test_closure(self):
        with mp.workdps(70):
            e = mp.eye(12)
            keys = ("ordinary_count", "twin_count", "ordinary_dz_dtau", "twin_dz_dtau")
            chart = dict(zip(keys, (e[0, :], e[1, :], e[2, :], 5 * e[2, :]), strict=True))
            force = e[0, :] - 3 * e[2, :]
            self.assertEqual(closure_probe(chart, force)["status"], "consistent_with_span")
            probe = closure_probe(chart, force + 2 * e[7, :])
            self.assertEqual(probe["rank"], 3)
            self.assertEqual(probe["status"], "independent_response")
            self.assertAlmostEqual(float(probe["acceleration"]), 2.0)
            self.assertEqual(probe["witness"][7], 1)
            chart[keys[-1]] += mp.mpf("1e-34") * e[7, :]
            self.assertEqual(closure_probe(chart, force)["status"], "unresolved_rank")

    def test_common_chart_particle_fourier(self):
        # Different proper volumes can conceal equal coordinate counts.
        with mp.workdps(70):
            basis = mp.zeros(12, 1)
            basis[0], basis[2], basis[3], basis[5], basis[6] = 2, 1, -1, 7, 4
            basis[8], basis[9] = 3, -1
            vo, vt = mp.matrix([-3]), mp.matrix([2])
            k = 5
            chart = ordinary_volume_rows(basis, mp.matrix([1]), vo, vt, k)
            self.assertEqual(chart["ordinary_count"], chart["twin_count"])
            self.assertEqual(chart["proper_minus_count_difference"][0], -5)
            self.assertEqual(chart["proper_minus_count_difference_rate"][0], -7)

            # Push a uniform lattice through the particle displacement then the
            # time-dependent spatial relabelling. Project onto cos and sin.
            def project(e, velocity):
                count, flow = 0, 0
                for j in range(32):
                    phase = 2 * mp.pi * j / 32
                    x = phase - e * 7 * mp.sin(phase)
                    dx = e * k * velocity * mp.sin(phase)
                    y = x + e * 6 * mp.sin(x)
                    dy = dx + e * (12 * mp.sin(x) + 6 * mp.cos(x) * dx)
                    count += mp.cos(y)
                    flow += mp.sin(y) * dy / k
                return mp.matrix([count, flow]) / 16

            e = mp.mpf("1e-20")
            for name, velocity in (("ordinary", vo[0]), ("twin", vt[0])):
                measured = (project(e, velocity) - project(-e, velocity)) / (2 * e)
                self.assertLess(abs(measured[0] - chart[name + "_count"][0]), mp.mpf("1e-35"))
                self.assertLess(abs(measured[1] - chart[name + "_dz_dtau"][0]), mp.mpf("1e-35"))
            with self.assertRaises(ValueError):
                ordinary_volume_rows(basis, mp.matrix([1]), vo, vt, 0)

    def test_joint_initial_match(self):
        with mp.workdps(70):
            e = mp.eye(12)
            # Both reconstructed ordinary currents depend on both twin variables.
            count = e[0, :] + 2 * e[5, :] + e[11, :]
            velocity = e[1, :] + e[5, :] + 3 * e[11, :]
            transform, free = matched_current_basis(count, velocity)
            self.assertEqual(free, [0, 1, 2, 3, 4, 6, 7, 8, 9, 10])
            for row in (count, velocity):
                self.assertLess(mp.norm(row * transform), mp.mpf("1e-65"))
            self.assertLess(abs(transform[5, 0] + mp.mpf(3) / 5), mp.mpf("1e-65"))
            self.assertLess(abs(transform[11, 0] - mp.mpf(1) / 5), mp.mpf("1e-65"))
            scaled, _ = matched_current_basis(count * mp.mpf("1e-45"), velocity * mp.mpf("1e35"))
            self.assertLess(mp.norm(scaled - transform), mp.mpf("1e-65"))
            # Later rows need not annihilate the initial map.
            self.assertEqual(mp.norm((velocity + e[2, :]) * transform - velocity * transform), 1)

    def test_alternative_match_and_rank_loss(self):
        with mp.workdps(60):
            e = mp.eye(12)
            first = e[0, :] + e[5, :]
            second = e[1, :] + e[5, :] + mp.mpf("1e-40") * e[11, :]
            transform, free = matched_current_basis(first, second)
            self.assertIn(11, free)
            self.assertEqual(mp.matrix([list(transform[j, :]) for j in free]), mp.eye(10))
            self.assertLess(mp.norm(first * transform) + mp.norm(second * transform), mp.mpf("1e-50"))
            for other in (first, 0 * second, first + mp.mpf("1e-40") * second):
                with self.assertRaises(HistoryDomainError):
                    matched_current_basis(first, other)
            with self.assertRaises(ValueError):
                matched_current_basis(first, second[:, :10])

    def test_particle_expansion(self):
        # Sample the characteristic at four phases. Exact for harmonics through order two.
        e, m, b, x, k, phi, shift, number, rate = sp.symbols("e m b X k phi T D R", positive=True)
        terms = []
        for phase in (0, sp.pi / 2, sp.pi, 3 * sp.pi / 2):
            angle = phase - e * number * sp.sin(phase)
            lapse = x * sp.exp(e * phi * sp.cos(angle))
            v = e * (shift * sp.sin(angle) - rate * sp.sin(phase) / k)
            proper = -m * sp.sqrt(lapse**2 - b**2 * v**2)
            terms.append(sp.diff(proper, e, 2).subs(e, 0) / 2)
        expected = twin_dust_action(m, b, x, k, phi, shift, number, rate)
        self.assertEqual(sp.simplify(sum(terms) / 4 - expected), 0)

    def test_operator_and_history(self):
        with mp.workdps(60):
            for coupled in (False, True):
                system, values = fixture(coupled)
                n = 6 if coupled else 5
                op = system.evaluate(values, dps=60)
                self.assertEqual(op.kinetic.rows, n)
                self.assertEqual(op.background[system.symbols["W_acc"]], -2 if coupled else 0)
                self.assertEqual(op.diagnostics["energy_residual"], 0)
                self.assertEqual(op.diagnostics["tadpole_residual"], 0)
                background = SimpleNamespace(
                    dps=60,
                    system=system,
                    operator=lambda t: op,
                    end_time=mp.mpf("0.01"),
                    on_shell_tolerance=mp.mpf("1e-45"),
                )
                history = ScalarHistory(background, steps=1, stages=2)
                matrix, _ = history.evaluate(background.end_time)
                self.assertEqual((matrix.rows, matrix.cols), (2 * n, 2 * n))
                shift, rate = shift_and_rate(op, matrix)
                residuals, density = reconstruction_residuals(history, 0, mp.zeros(2, 2 * n))
                self.assertEqual(density.cols, 2 * n)
                self.assertLess(max(residuals.values()), mp.mpf("1e-50"))
                if coupled:
                    # At V=W=0 the geodesic equation is T' - D''/k = k phihat.
                    acc = op.acceleration(matrix[:n, :], matrix[n:, :])
                    self.assertLess(mp.norm(rate[1, :] - acc[5, :] / 3 - 3 * matrix[1, :]), mp.mpf("1e-50"))
                    self.assertLess(check_geodesic(op, matrix), mp.mpf("1e-50"))
                    self.assertEqual(operator_inertia(op)["additional_negative"], 0)
                    self.assertGreater(abs(shift[1, 11]), 0)
                    self.assertGreater(abs(matrix[1, 5]), 0)
                    vo, vt, momentum = coupled_currents(op, matrix)
                    chart = ordinary_volume_rows(matrix, density, vo, vt, 3)
                    terms = mesh_terms(op, matrix, chart, momentum)
                    self.assertEqual(mp.norm(terms["twin_clock"]), 0)
                    self.assertLess(mp.norm(terms["twin_lapse"] - 3 * matrix[1, :]), mp.mpf("1e-50"))
                    self.assertEqual(mp.norm(vo + shift[0, :]), 0)
                    e = mp.eye(12)
                    vo0, vt0, _ = coupled_currents(op, e)
                    transform, _ = matched_current_basis(density + 3 * e[0, :] - e[5, :], vo0 - vt0)
                    self.assertEqual(mp.norm((vo0 - vt0) * transform), 0)
                    self.assertGreater(mp.norm((vo - vt) * transform), 0)
                    self.assertLess(mp.norm(3 * vt + matrix[11, :]), mp.mpf("1e-50"))
                    self.assertEqual(mp.norm(momentum - (vt + shift[1, :])), 0)
                    start, end = coupled_transport(history)
                    self.assertEqual(mp.norm(start), 0)
                    self.assertLess(mp.norm(end[1, :] - matrix[5, :] + mp.eye(12)[5, :]), mp.mpf("1e-50"))
                    _, extended = coupled_transport(history, include_volume=True)
                    self.assertEqual(extended[:3, :], end)
                    for i in range(2):
                        corrected = end[i, :] - 3 * (matrix[0, :] - e[0, :])
                        self.assertLess(mp.norm(extended[3 + i, :] - corrected), mp.mpf("1e-50"))
                    p0 = coupled_currents(op, mp.eye(12))[2]
                    path = canonical_drift(history, p0)[-1]
                    self.assertLess(mp.norm(extended[4, :] + 3 * mp.matrix([path["displacement"]])), mp.mpf("1e-50"))
                    self.assertLess(mp.norm(end[2, :] - momentum + p0), mp.mpf("1e-50"))
                    for bad in (dict(alpha=-1), dict(twin_mass=0), dict(twin_mass=-1)):
                        with self.assertRaises(ScalarReductionError):
                            system.evaluate({**values, **bad})
                else:
                    with self.assertRaises(ValueError):
                        coupled_currents(op, matrix)
                    with self.assertRaises(ScalarReductionError):
                        system.evaluate({**values, "twin_mass": 2})

    def test_integrated_twin_drive(self):
        with mp.workdps(60):
            system, values = fixture(True)
            op = system.evaluate(values, dps=60)
            sy = system.symbols

            def operator(t):
                op.background[sy["a"]] = mp.mpf(2)
                op.background[sy["b"]] = mp.mpf(1)
                op.background[sy["X"]] = 1 + t
                return op

            def evaluate(t):
                basis = mp.zeros(12, 2)
                basis[1, 0] = 2 * t / (3 * (1 + t))
                basis[6, 0] = t
                return basis, None

            steps = [SimpleNamespace(start=mp.mpf(i), width=mp.mpf(1), evaluate=evaluate) for i in range(2)]
            track = SimpleNamespace(dps=60, stage_count=3, background=SimpleNamespace(operator=operator), steps=steps)
            for i, row in enumerate(canonical_drift(track, mp.matrix([[1, 2]]))):
                t = mp.mpf(i)
                free = t + t**2 / 2
                driven = t**3 / 3 + t**4 / 4
                self.assertLess(abs(row["displacement"][0] - free - driven - t**2 / 2), mp.mpf("1e-50"))
                self.assertLess(abs(row["displacement"][1] - 2 * free), mp.mpf("1e-50"))
                self.assertLess(abs(row["common_clock_bias"][1] + 2 * free - t / 2), mp.mpf("1e-50"))

    def test_ordinary_inflow_sign_and_cumulative_time(self):
        with mp.workdps(60):
            system, values = fixture(True)
            op = system.evaluate(values, dps=60)
            # Impose S = zeta in the shift reconstruction of a manufactured history.
            op.blocks["E"][0, 0] = -op.blocks["Ay"][0, 0]

            def evaluate(t):
                basis = mp.eye(12)
                basis[0, 0] = 1 + t**3
                return basis, None

            steps = [SimpleNamespace(start=mp.mpf(i), width=mp.mpf(1), evaluate=evaluate) for i in range(2)]
            history = SimpleNamespace(
                dps=60, stage_count=2, background=SimpleNamespace(operator=lambda t: op), steps=steps
            )
            for t, integral in enumerate(coupled_transport(history)):
                expected = 3 * (t + mp.mpf(t) ** 4 / 4)
                self.assertLess(abs(integral[0, 0] - expected), mp.mpf("1e-50"))
                self.assertEqual(mp.norm(integral[0, 1:]), 0)

    def test_twin_inertia_shift_crossing(self):
        with mp.workdps(65):
            # The third field is D. The stripped two-field form has one negative
            # direction. A positive update can remove one negative shift pivot.
            k, weight = mp.mpf(3), mp.mpf(2)
            kd = mp.diag([-2, 4, weight / k**2])
            c = mp.matrix([[1, 0], [0, 1], [0, -weight / k]])
            for pivot, expected in [(-3, 0), (-1, 1), (1, 0), (0, None)]:
                shifts = mp.diag([2, pivot + weight])
                reduced = kd - c * shifts**-1 * c.T
                report = twin_inertia(kd, c, shifts, reduced, k, weight)
                self.assertEqual(report["additional_negative"], expected)
                if expected is None:
                    self.assertIsNone(report["fixed_jet_reference_negative"])
                else:
                    self.assertEqual(report["fixed_jet_reference_negative"], 1)
                    self.assertEqual(report["reduced_negative"], 1 + expected)
            with self.assertRaisesRegex(ValueError, "velocity square"):
                twin_inertia(kd, -c, shifts, reduced, k, weight)
            with self.assertRaisesRegex(ValueError, "Unresolved"):
                twin_inertia(kd, c, mp.diag([2, 0]), reduced, k, weight)
            with self.assertRaisesRegex(ValueError, "Inconsistent"):
                twin_inertia(kd, c, shifts, mp.eye(3), k, weight)

    def test_off_diagonal_shifts(self):
        with mp.workdps(65):
            for k in (mp.mpf("0.01"), mp.mpf(10), mp.mpf("1e4")):
                for weight in (mp.mpf("0.1"), mp.mpf(5), mp.mpf(20)):
                    base = mp.matrix([[3, 2], [2, -1]])
                    c0 = mp.matrix([[2, -1], [3, 1], [0, -2]])
                    bare = mp.diag([-3, 2, 4])
                    reference = bare - c0 * base**-1 * c0.T
                    eig = list(mp.eigsy(reference, eigvals_only=True))
                    shifts = base + mp.diag([0, weight])
                    c = mp.zeros(4, 2)
                    c[:3, :] = c0
                    c[3, 1] = -weight / k
                    kd = mp.diag([-3, 2, 4, weight / k**2])
                    coupled = kd - c * shifts**-1 * c.T
                    report = twin_inertia(kd, c, shifts, coupled, k, weight)
                    self.assertEqual(report["fixed_jet_reference_negative"], sum(x < 0 for x in eig))
                    self.assertEqual(report["additional_negative"], int(weight > mp.mpf(7) / 3))
                    # Restrict D' to k times the unmodified stationary shift.
                    graph = mp.zeros(4, 3)
                    graph[:3, :] = mp.eye(3)
                    graph[3, :] = -k * (base**-1 * c0.T)[1, :]
                    self.assertLess(mp.norm(graph.T * coupled * graph - reference), mp.mpf("1e-55"))
