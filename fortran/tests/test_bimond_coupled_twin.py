"""Synthetic polynomial fixtures only. No physical background or archive evaluation."""

import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import ScalarHistory, reconstruction_residuals, shift_and_rate
from bimond_scalar import ScalarReductionError, constrained_scalar_system, twin_dust_action
from verify_bimond_coupled_twin import check_geodesic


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
        lagrangian2=sum(dq[i] ** 2 for i in (2, 4, 6, 7, 10)) + q[1]**2 + q[5]**2 - sy["a"]**3 * q[9] * q[0],
    )
    system = constrained_scalar_system(action, twin_dust=coupled)
    values = {name: 1 for name in names.split()}
    values.update(U=0, V=0, W=0, k=3)
    if coupled:
        values["twin_mass"] = mass
    return system, values


class CoupledTests(unittest.TestCase):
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
                    dps=60, system=system, operator=lambda t: op,
                    end_time=mp.mpf("0.01"), on_shell_tolerance=mp.mpf("1e-45")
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
                    self.assertGreater(abs(shift[1, 11]), 0)
                    self.assertGreater(abs(matrix[1, 5]), 0)
                    for bad in (dict(alpha=-1), dict(twin_mass=0), dict(twin_mass=-1)):
                        with self.assertRaises(ScalarReductionError):
                            system.evaluate({**values, **bad})
                else:
                    with self.assertRaises(ScalarReductionError):
                        system.evaluate({**values, "twin_mass": 2})
