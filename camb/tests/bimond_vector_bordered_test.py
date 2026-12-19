"""Manufactured evolving action checks for the bordered vector equations."""

import sys
import unittest
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bimond_history import gauss_coefficients
from bimond_vector_evolution import bordered_vector_operator, bordered_vector_rhs


class BorderedVectorTest(unittest.TestCase):
    def test_time_dependent_action_with_conserved_sources(self):
        with mp.workdps(70):
            t = mp.mpf("0.4")
            a, ad = 3 + t, mp.mpf(1)
            c, cd = 1 + t / 5, mp.mpf(1) / 5
            q, r, vq, vr = map(mp.mpf, ("0.2", "-0.3", "0.6", "0.4"))
            po, pt = mp.mpf("0.3"), mp.mpf("-0.1")
            p = po + pt
            shift = -(p + c * vq) / a
            K = mp.matrix([[1, 0, 0], [0, 0, 0], [0, 0, 1]])
            B = mp.matrix([[0, c, 0], [0, 0, 0], [0, 0, 0]])
            D = mp.matrix([[0, 0, 0], [0, a, 0], [0, 0, 0]])
            Bd = mp.matrix([[0, cd, 0], [0, 0, 0], [0, 0, 0]])
            Dd = mp.matrix([[0, 0, 0], [0, ad, 0], [0, 0, 0]])
            zeros = mp.matrix(3)
            state = mp.matrix([q, r, vq, vr, shift])
            source = mp.matrix([0, p, -pt])
            out, diag = bordered_vector_rhs(K, B, D, zeros, Bd, zeros, Dd, state, source)
            operator, constraint, opdiag = bordered_vector_operator(K, B, D, zeros, Bd, zeros, Dd, source)
            augmented = mp.matrix([*state, 1])
            self.assertLess(mp.norm((operator * augmented)[:5] - out), mp.mpf("1e-60"))
            self.assertLess(abs((constraint * augmented)[0]), mp.mpf("1e-60"))
            self.assertLess(opdiag["constraint_derivative_residual"], mp.mpf("1e-60"))
            mass = 1 - c**2 / a
            mass_dot = -2 * c * cd / a + c**2 * ad / a**2
            expected_a = (p * (cd / a - c * ad / a**2) - mass_dot * vq) / mass
            expected_sdot = -(cd * vq + c * expected_a) / a + (p + c * vq) * ad / a**2
            expected = mp.matrix([vq, vr, expected_a, -pt, expected_sdot])
            self.assertLess(mp.norm(out - expected), mp.mpf("1e-60"))
            self.assertLess(diag["constraint_residual"], mp.mpf("1e-60"))
            self.assertLess(diag["linear_residual"], mp.mpf("1e-60"))
            state[4] += mp.mpf("0.01")
            with self.assertRaisesRegex(ValueError, "constraint"):
                bordered_vector_rhs(K, B, D, zeros, Bd, zeros, Dd, state, source)

    def test_regular_crossing_of_zero_shift_coefficient(self):
        with mp.workdps(70):
            c, cd, ad = mp.mpf("1.2"), mp.mpf("0.2"), mp.mpf(1)
            p, pt, shift = mp.mpf("0.3"), mp.mpf("-0.1"), mp.mpf("0.4")
            vq, vr = -p / c, mp.mpf("0.15")
            K = mp.matrix([[1, 0, 0], [0, 0, 0], [0, 0, 1]])
            B = mp.matrix([[0, c, 0], [0, 0, 0], [0, 0, 0]])
            Bd = mp.matrix([[0, cd, 0], [0, 0, 0], [0, 0, 0]])
            Dd = mp.matrix([[0, 0, 0], [0, ad, 0], [0, 0, 0]])
            zero = mp.matrix(3)
            out, diag = bordered_vector_rhs(
                K, B, zero, zero, Bd, zero, Dd, mp.matrix([0, 0, vq, vr, shift]), mp.matrix([0, p, -pt])
            )
            acceleration = -(cd * vq + ad * shift) / c
            shift_rate = -(acceleration + cd * shift) / c
            self.assertLess(mp.norm(out - mp.matrix([vq, vr, acceleration, -pt, shift_rate])), mp.mpf("1e-60"))
            self.assertTrue(mp.isfinite(diag["bordered_condition"]))

    def test_general_time_dependent_action_against_direct_variation(self):
        with mp.workdps(70):
            t = sp.symbols("t", real=True)
            q, s, r = (sp.Function(name)(t) for name in ("q", "s", "r"))
            qv, sv, rv = (sp.diff(x, t) for x in (q, s, r))
            po, pt = sp.Rational(3, 10), -sp.Rational(1, 10)
            K = sp.diag(2 + t, 0, 3 + t**2)
            B = sp.Matrix(
                [
                    [sp.Rational(1, 5) + t**2, 1 + t, sp.Rational(1, 20)],
                    [sp.Rational(2, 5) + t / 10, 0, sp.Rational(1, 10) - t / 10],
                    [sp.Rational(1, 20) + t, -sp.Rational(3, 10) + t / 5, 0],
                ]
            )
            D = sp.Matrix([[1 + t, t / 7, -t / 3], [t / 7, 4 + t, t / 5], [-t / 3, t / 5, 2 + t**2]])
            fields, rates = sp.Matrix([q, s, r]), sp.Matrix([qv, sv, rv])
            source = sp.Matrix([0, po + pt, -pt])
            action = (rates.T * K * rates)[0] / 2 + (rates.T * B * fields)[0] + (fields.T * D * fields)[0] / 2
            action += (source.T * fields)[0]
            equations = [sp.diff(sp.diff(action, v), t) - sp.diff(action, x) for x, v in zip(fields, rates)]
            q0, r0, vq0, vr0, s0 = sp.symbols("q0 r0 vq0 vr0 s0", real=True)
            replacements = {q: q0, r: r0, s: s0, qv: vq0, rv: vr0}
            values = {
                t: sp.Rational(2, 5),
                q0: sp.Rational(1, 5),
                r0: -sp.Rational(3, 10),
                vq0: sp.Rational(3, 5),
                vr0: sp.Rational(2, 5),
            }
            shift = sp.solve(equations[1].xreplace(replacements).subs(values), s0)[0]
            values[s0] = shift
            unknowns = sp.symbols("qacc racc srate", real=True)
            derivatives = {sp.diff(q, t, 2): unknowns[0], sp.diff(r, t, 2): unknowns[1], sv: unknowns[2]}
            direct_equations = (equations[0], equations[2], sp.diff(equations[1], t))
            direct = sp.solve(
                [expr.xreplace(derivatives).xreplace(replacements).subs(values) for expr in direct_equations],
                unknowns,
                dict=True,
            )[0]

            def as_mp(x):
                return mp.mpf(str(sp.N(x.subs(t, values[t]), 65)))

            def mat(x):
                return mp.matrix([[as_mp(x[i, j]) for j in range(3)] for i in range(3)])

            args = [mat(x) for x in (K, B, D, K.diff(t), B.diff(t), B.diff(t, 2), D.diff(t))]
            state = mp.matrix([as_mp(values[x]) for x in (q0, r0, vq0, vr0, s0)])
            rhs, _ = bordered_vector_rhs(*args, state, mp.matrix([0, as_mp(po + pt), as_mp(-pt)]))
            for actual, unknown in zip(rhs[2:], unknowns, strict=True):
                self.assertLess(abs(actual - as_mp(direct[unknown])), mp.mpf("1e-55"))

    def test_rejects_singular_crossing_and_nonfinite_limits(self):
        with mp.workdps(70):
            zero = mp.matrix(3)
            K = mp.matrix([[1, 0, 0], [0, 0, 0], [0, 0, 1]])
            with self.assertRaisesRegex(ValueError, "Singular bordered"):
                bordered_vector_rhs(K, zero, zero, zero, zero, zero, zero, mp.matrix(5, 1), mp.matrix(3, 1))
            with self.assertRaisesRegex(ValueError, "tolerance or condition"):
                bordered_vector_rhs(
                    K, zero, zero, zero, zero, zero, zero, mp.matrix(5, 1), mp.matrix(3, 1), max_condition="inf"
                )

    def test_collocation_evolves_across_zero_shift_coefficient(self):
        with mp.workdps(60):
            nodes, weights, tableau, *_ = gauss_coefficients(3)
            K = mp.matrix([[1, 0, 0], [0, 0, 0], [0, 0, 1]])
            B = mp.matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]])
            Ddot = mp.matrix([[0, 0, 0], [0, 1, 0], [0, 0, 0]])
            zeros = mp.matrix(3)
            momentum = mp.mpf("0.25")

            def operator(time):
                D = mp.matrix([[0, 0, 0], [0, time - mp.mpf("0.5"), 0], [0, 0, 0]])
                return bordered_vector_operator(K, B, D, zeros, zeros, zeros, Ddot, mp.matrix([0, momentum, 0]))

            def evolve(steps):
                width = mp.mpf(1) / steps
                state = mp.matrix([0, 0, 1, 0, mp.mpf("2.5"), 1])
                max_constraint, max_stage_constraint = mp.mpf(0), mp.mpf(0)
                for step in range(steps):
                    ops = [operator(width * (step + node))[0] for node in nodes]
                    block, right = mp.eye(18), mp.zeros(18, 1)
                    for i in range(3):
                        right[6 * i : 6 * (i + 1), :] = state
                        for j in range(3):
                            block[6 * i : 6 * (i + 1), 6 * j : 6 * (j + 1)] -= width * tableau[i, j] * ops[j]
                    stage = mp.lu_solve(block, right)
                    for i, weight in enumerate(weights):
                        _, stage_constraint, _ = operator(width * (step + nodes[i]))
                        max_stage_constraint = max(
                            max_stage_constraint, abs((stage_constraint * stage[6 * i : 6 * (i + 1), :])[0])
                        )
                        state += width * weight * ops[i] * stage[6 * i : 6 * (i + 1), :]
                    _, constraint, _ = operator(width * (step + 1))
                    max_constraint = max(max_constraint, abs((constraint * state)[0]))
                exact = mp.matrix([mp.mpf("3.5") + mp.mpf("3.75") * mp.log(mp.mpf(1) / 3), 0, -4, 0, mp.mpf("7.5"), 1])
                return mp.norm(state - exact), max_constraint, max_stage_constraint

            coarse, fine = evolve(7), evolve(15)
            self.assertLess(fine[0], coarse[0] / 20)
            self.assertLess(fine[0], mp.mpf("1e-5"))
            # This manufactured invariant is preserved to roundoff; comparing
            # two roundoff-level residuals for monotonicity is meaningless.
            self.assertLess(max(coarse[1], fine[1]), mp.mpf("1e-45"))
            self.assertLess(fine[2], coarse[2])
            self.assertLess(fine[2], mp.mpf("1e-3"))
            print("VECTOR_CROSSING_AUDIT", "coarse", *map(str, coarse), "fine", *map(str, fine), flush=True)

    def test_refuses_singular_bordered_system(self):
        with mp.workdps(70):
            zeros = mp.matrix(3)
            with self.assertRaisesRegex(ValueError, "Singular bordered"):
                bordered_vector_rhs(zeros, zeros, zeros, zeros, zeros, zeros, zeros, mp.matrix(5, 1), mp.matrix(3, 1))


if __name__ == "__main__":
    unittest.main()
